"""
arrhenius_dialog.py - rates against temperature (Kinetics tab > Arrhenius / Eyring): the rate constant of each fitted
series, a temperature typed for each (taken from the series name when it says one: '40C', '25 °C', '313 K'), and

    Arrhenius   ln k = ln A - Ea / (R T)                       -> Ea, A
    Eyring      ln(k / T) = ln(kB / h) + ΔS‡/R - ΔH‡ / (R T)   -> ΔH‡, ΔS‡, ΔG‡ (298 K)   (k converted to s-1)
"""
import math
import re

import numpy as np
from PyQt6 import QtCore, QtWidgets

import fitting
import theme
from plotcanvas import PlotCanvas

_TEMP = re.compile(r'(-?\d+(?:[.,]\d+)?)\s*(°\s*C|ºC|C|K)(?![a-zA-Z])')
PER_SECOND = {'s': 1.0, 'min': 1 / 60, 'h': 1 / 3600}       # a rate per x unit -> per second


def temperature_in(name):
    """°C written in a series name ('40C', '25 °C', 'T_313K' -> 39.85), or None."""
    m = _TEMP.search(name)
    if not m:
        return None
    v = float(m.group(1).replace(',', '.'))
    return v - 273.15 if m.group(2) == 'K' else v


def rate_of(result):
    """(name, (value, error)) of the rate constant of a fit: k, or k1 (the faster) of two exponentials."""
    for p in ('k', 'k1'):
        if p in result.params:
            return p, result.params[p]
    return None, None


class ArrheniusDialog(QtWidgets.QDialog):
    def __init__(self, fits, x_unit, parent=None):
        super().__init__(parent)
        self.setWindowTitle('Rates against temperature: Arrhenius / Eyring')
        self.resize(980, 640)
        self.x_unit = x_unit or 'min'
        rows = [(label, *rate_of(r)) for label, r in fits if r.ok]
        rows = [r for r in rows if r[1]]
        v = QtWidgets.QVBoxLayout(self)
        note = QtWidgets.QLabel(f'The rate constant of each fitted series (per {self.x_unit}). Type the temperature of each '
                                f'(°C); untick a series to leave it out. Eyring uses k in s⁻¹.')
        note.setWordWrap(True)
        v.addWidget(note)
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        self.table = QtWidgets.QTableWidget(len(rows), 5)
        self.table.setHorizontalHeaderLabels(['Use', 'Series', 'Rate', '±', 'T (°C)'])
        self.table.verticalHeader().setVisible(False)
        for i, (label, pname, (k, e)) in enumerate(rows):
            use = QtWidgets.QTableWidgetItem(); use.setCheckState(QtCore.Qt.CheckState.Checked)
            self.table.setItem(i, 0, use)
            for col, text in ((1, label), (2, f'{pname} = {k:.5g}'), (3, f'{e:.2g}' if math.isfinite(e) else '')):
                it = QtWidgets.QTableWidgetItem(text)
                it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
                self.table.setItem(i, col, it)
            t = temperature_in(label)
            self.table.setItem(i, 4, QtWidgets.QTableWidgetItem('' if t is None else f'{t:g}'))
        self.rates = [k for _l, _p, (k, _e) in rows]
        self.table.resizeColumnsToContents()
        self.table.itemChanged.connect(lambda *_: self.calculate())
        split.addWidget(self.table)
        right = QtWidgets.QWidget(); rv = QtWidgets.QVBoxLayout(right); rv.setContentsMargins(0, 0, 0, 0)
        self.plot = PlotCanvas()
        rv.addWidget(self.plot, 1)
        self.results = QtWidgets.QLabel(); self.results.setWordWrap(True)
        self.results.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        rv.addWidget(self.results)
        split.addWidget(right)
        split.setSizes([380, 600])
        v.addWidget(split, 1)
        buttons = QtWidgets.QDialogButtonBox()
        copy = buttons.addButton('Copy results', QtWidgets.QDialogButtonBox.ButtonRole.ActionRole)
        copy.clicked.connect(lambda: QtWidgets.QApplication.clipboard().setText(self.results.text()))
        buttons.addButton(QtWidgets.QDialogButtonBox.StandardButton.Close).clicked.connect(self.accept)
        v.addWidget(buttons)
        self.calculate()

    def points(self):
        """(T in K, k per x unit) of the ticked rows with a temperature."""
        T, k = [], []
        for i, rate in enumerate(self.rates):
            if self.table.item(i, 0).checkState() != QtCore.Qt.CheckState.Checked:
                continue
            try:
                t = float(self.table.item(i, 4).text().replace(',', '.'))
            except (ValueError, AttributeError):
                continue
            T.append(t + 273.15); k.append(rate)
        return np.array(T), np.array(k)

    def calculate(self):
        T, k = self.points()
        a1, a2 = self.plot.layout(2)
        a2.tick_params(labelbottom=True)
        if len(T) < 2:
            for a in (a1, a2):
                a.text(0.5, 0.5, 'Type the temperatures of two series or more', ha='center', va='center',
                       transform=a.transAxes, color=theme.T['muted'])
            self.results.setText('')
            self.plot.style(); self.plot.draw_idle()
            return
        ks = k * PER_SECOND.get(self.x_unit, 1 / 60)
        try:
            ar = fitting.arrhenius(T, k)
            ey = fitting.eyring(T, ks)
        except ValueError as e:
            self.results.setText(str(e)); return
        inv = 1000 / T
        xs = np.linspace(inv.min(), inv.max(), 50)
        col = theme.current_accent
        a1.plot(inv, np.log(k), 'o', color=col)
        a1.plot(xs, ar['intercept'] + ar['slope'] * xs / 1000, '--', color=col)
        a1.set_ylabel(f'ln k  (k in {self.x_unit}⁻¹)')
        a1.set_title('Arrhenius', fontsize=9)
        a2.plot(inv, np.log(ks / T), 's', color=col)
        a2.plot(xs, ey['intercept'] + ey['slope'] * xs / 1000, '--', color=col)
        a2.set_ylabel('ln(k / T)  (k in s⁻¹)'); a2.set_xlabel('1000 / T  (K⁻¹)')
        a2.set_title('Eyring', fontsize=9)
        self.plot.style(); self.plot.draw_idle()

        def fmt(name, d):
            v, e = d[name]
            return f'{name} = {fitting._num(v, e)}'
        lines = [f'{len(T)} temperatures, {T.min() - 273.15:g}–{T.max() - 273.15:g} °C',
                 'Arrhenius: ' + fmt('Ea (kJ/mol)', ar) + f' · A = {math.exp(ar["ln A"][0]):.3g} {self.x_unit}⁻¹ · '
                 + f'R² = {ar["R²"][0]:.4f}',
                 'Eyring: ' + fmt('ΔH‡ (kJ/mol)', ey) + ' · ' + fmt('ΔS‡ (J/mol/K)', ey) + ' · '
                 + f'ΔG‡(298 K) = {ey["ΔG‡ 298 K (kJ/mol)"][0]:.2f} kJ/mol · R² = {ey["R²"][0]:.4f}']
        if len(T) == 2:
            lines.append('(two temperatures: no error estimates)')
        self.results.setText('\n'.join(lines))
