"""
qy_dialog.py - the relative fluorescence quantum yield (Analysis > Quantum yield…).

One row per solution: is it the sample or the standard, its emission spectrum, and its absorbance at the excitation
wavelength (typed, or read from a UV-vis spectrum that is open). The emission is integrated over a common range; one
solution of each gives the single-point result, several give the gradient method (integrated emission against the
light absorbed, lines through the origin) with its error.
"""
import math

import numpy as np
from PyQt6 import QtCore, QtWidgets

import analysis
import spectra
import theme
from analysis_dialogs import COMP_COLORS, _spin, _style
from plotcanvas import PlotCanvas

TYPED = 'typed'
SAMPLE, STANDARD = 'Sample', 'Standard'


class QuantumYieldDialog(QtWidgets.QDialog):
    def __init__(self, fluor, uv, opts, parent=None, rows=None):
        """fluor: the fluorescence traces offered (the ticked first); uv: UV-vis traces to read absorbances from;
        rows: the spectra the table starts with (the last one taken as the standard)."""
        super().__init__(parent)
        self.setWindowTitle('Fluorescence quantum yield')
        self.resize(1200, 800)
        self.fluor, self.uv = list(fluor), list(uv)
        # the emission as shown, but whole: no derivative, no normalising, no masked scatter
        self.opts = spectra.Options(**{**opts.__dict__, 'deriv': 0, 'normalize': False, 'mask_over': False})
        v = QtWidgets.QVBoxLayout(self)

        form = QtWidgets.QGridLayout()
        self.std = QtWidgets.QComboBox()
        for name, phi, solvent, n in analysis.QY_STANDARDS:
            self.std.addItem(name, (phi, solvent, n))
        self.std.addItem('Other (type Φ and n)', None)
        self.std.setToolTip('Literature values (Brouwer, Pure Appl. Chem. 2011); use the value your lab uses')
        self.phi_ref = _spin(0, 1.5, 0.546, 0.01, 3)
        self.solv_ref, self.n_ref = self._solvent_pair()
        self.solv, self.n = self._solvent_pair()
        self.lo = _spin(200, 1000, 400, 5, 0, ' nm'); self.hi = _spin(200, 1000, 800, 5, 0, ' nm')
        self.absorptance = QtWidgets.QCheckBox('Light absorbed as 1 − 10⁻ᴬ')
        self.absorptance.setToolTip('Instead of A itself: more exact when the absorbances are not all small\n'
                                    '(keep them below 0.1 anyway: inner filter)')
        row = [(QtWidgets.QLabel('Standard'), self.std), (QtWidgets.QLabel('Φ standard'), self.phi_ref),
               (QtWidgets.QLabel('its solvent'), self.solv_ref), (QtWidgets.QLabel('n'), self.n_ref)]
        for c, (a, b) in enumerate(row):
            form.addWidget(a, 0, 2 * c); form.addWidget(b, 0, 2 * c + 1)
        row = [(QtWidgets.QLabel('Emission from'), self.lo), (QtWidgets.QLabel('to'), self.hi),
               (QtWidgets.QLabel('Sample solvent'), self.solv), (QtWidgets.QLabel('n'), self.n)]
        for c, (a, b) in enumerate(row):
            form.addWidget(a, 1, 2 * c); form.addWidget(b, 1, 2 * c + 1)
        form.addWidget(self.absorptance, 1, 8)
        form.setColumnStretch(9, 1)
        v.addLayout(form)

        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        top = QtWidgets.QWidget(); tv = QtWidgets.QVBoxLayout(top); tv.setContentsMargins(0, 0, 0, 0)
        self.table = QtWidgets.QTableWidget(0, 6)
        self.table.setHorizontalHeaderLabels(['Solution', 'Emission spectrum', 'Ex (nm)', 'Absorbance from',
                                              'A at Ex', 'Integrated emission'])
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setStretchLastSection(True)
        tv.addWidget(self.table)
        hb = QtWidgets.QHBoxLayout()
        b = QtWidgets.QPushButton('Add a solution'); b.clicked.connect(lambda: self.add_row()); hb.addWidget(b)
        b = QtWidgets.QPushButton('Remove the selected'); b.clicked.connect(self.remove_row); hb.addWidget(b)
        hb.addStretch(1)
        tv.addLayout(hb)
        split.addWidget(top)
        self.plot = PlotCanvas()
        split.addWidget(self.plot)
        split.setSizes([260, 440])
        v.addWidget(split, 1)
        self.result = QtWidgets.QLabel(); self.result.setWordWrap(True)
        self.result.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        v.addWidget(self.result)
        buttons = QtWidgets.QDialogButtonBox()
        buttons.addButton(QtWidgets.QDialogButtonBox.StandardButton.Close).clicked.connect(self.accept)
        v.addWidget(buttons)

        self.std.currentIndexChanged.connect(self._standard)
        for w in (self.phi_ref, self.n_ref, self.n, self.lo, self.hi):
            w.valueChanged.connect(lambda *_: self.compute())
        self.absorptance.toggled.connect(lambda *_: self.compute())
        self._standard()
        rows = list(rows if rows is not None else self.fluor[:1])[:8]
        for k, t in enumerate(rows):
            self.add_row(t, STANDARD if k == len(rows) - 1 and len(rows) > 1 else SAMPLE)
        self._default_range()
        self.compute()

    # ------------------------------------------------------------------------------------------ controls
    def _solvent_pair(self):
        combo = QtWidgets.QComboBox()
        for name, n in analysis.SOLVENTS:
            combo.addItem(name, n)
        combo.addItem('Other', None)
        n = _spin(1.0, 2.0, 1.333, 0.001, 3)
        combo.currentIndexChanged.connect(lambda *_: combo.currentData() and n.setValue(combo.currentData()))
        return combo, n

    def _standard(self):
        d = self.std.currentData()
        if d is None:
            return
        phi, solvent, n = d
        self.phi_ref.setValue(phi)
        i = next((k for k, (name, _n) in enumerate(analysis.SOLVENTS) if name == solvent), -1)
        if i >= 0:
            self.solv_ref.setCurrentIndex(i)
        self.n_ref.setValue(n)

    def add_row(self, trace=None, role=SAMPLE):
        r = self.table.rowCount()
        self.table.insertRow(r)
        rc = QtWidgets.QComboBox()
        for k in (SAMPLE, STANDARD):                     # by data: the text may be translated
            rc.addItem(k, k)
        rc.setCurrentIndex(rc.findData(role))
        sc = QtWidgets.QComboBox()
        for t in self.fluor:
            sc.addItem(t.label, t)
        if trace is not None:
            sc.setCurrentIndex(next(i for i, u in enumerate(self.fluor) if u is trace))
        ac = QtWidgets.QComboBox(); ac.addItem('typed', TYPED)
        for t in self.uv:
            ac.addItem(t.label, t)
        a = _spin(0, 5, 0.05, 0.005, 4)
        for c, w in ((0, rc), (1, sc), (3, ac), (4, a)):
            self.table.setCellWidget(r, c, w)
        for c in (2, 5):
            self.table.setItem(r, c, QtWidgets.QTableWidgetItem(''))
        rc.currentIndexChanged.connect(lambda *_: self.compute())
        sc.currentIndexChanged.connect(lambda *_: (self._read_absorbances(), self.compute()))
        ac.currentIndexChanged.connect(lambda *_: (self._read_absorbances(), self.compute()))
        a.valueChanged.connect(lambda *_: self.compute())
        self.table.resizeColumnsToContents()
        self._read_absorbances()
        self.compute()

    def remove_row(self):
        rows = sorted({i.row() for i in self.table.selectedIndexes()}, reverse=True)
        if not rows and self.table.rowCount():
            rows = [self.table.rowCount() - 1]
        for r in rows:
            self.table.removeRow(r)
        self.compute()

    def _rows(self):
        out = []
        for r in range(self.table.rowCount()):
            role = self.table.cellWidget(r, 0).currentData()
            t = self.table.cellWidget(r, 1).currentData()
            out.append((r, role, t, self.table.cellWidget(r, 3).currentData(), self.table.cellWidget(r, 4)))
        return out

    def _read_absorbances(self):
        """A at the excitation wavelength of each row's emission, from the UV-vis spectrum chosen for it."""
        for r, _role, t, src, spin in self._rows():
            ex = getattr(t, 'excitation', None) if t is not None else None
            self.table.item(r, 2).setText(f'{ex:g}' if ex else '?')
            spin.setEnabled(src == TYPED)
            if src != TYPED and ex:
                x, y = spectra.processed(src, self.opts)
                m = np.isfinite(y) & (np.abs(x - ex) <= 1.0)  # the mean within ± 1 nm
                if m.any():
                    spin.blockSignals(True); spin.setValue(float(np.mean(y[m]))); spin.blockSignals(False)

    def _default_range(self):
        """From 10 nm above the highest excitation (past the scatter) to the end the spectra share."""
        tr = [t for _r, _role, t, _s, _a in self._rows() if t is not None]
        if not tr:
            return
        ends = [float(np.nanmax(t.x)) for t in tr]
        ex = [t.excitation for t in tr if t.excitation]
        starts = [float(np.nanmin(t.x)) for t in tr] + ([max(ex) + 10] if ex else [])
        for w, val in ((self.lo, max(starts)), (self.hi, min(ends))):
            w.blockSignals(True); w.setValue(val); w.blockSignals(False)

    # ------------------------------------------------------------------------------------------ result
    def compute(self):
        lo, hi = sorted((self.lo.value(), self.hi.value()))
        groups = {SAMPLE: [], STANDARD: []}
        curves = []
        for r, role, t, _src, spin in self._rows():
            if t is None:
                continue
            x, y = spectra.processed(t, self.opts)
            F = analysis.integrate(x, y, lo, hi)
            self.table.item(r, 5).setText('' if not math.isfinite(F) else f'{F:.5g}')
            groups[role].append((F, spin.value(), t))
            curves.append((role, t, x, y))
        self._draw(curves, groups, lo, hi)
        s, st = groups[SAMPLE], groups[STANDARD]
        if not s or not st:
            self.result.setText('Needs at least one sample and one standard (set the Solution column).')
            return
        notes = []
        if max(a for _f, a, _t in s + st) > 0.1:
            notes.append('an absorbance above 0.1: the inner filter effect lowers the emission')
        exs = {round(t.excitation or 0) for _f, _a, t in s + st}
        if len(exs) > 1:
            notes.append(f'not all at the same excitation ({", ".join(f"{e:g}" for e in sorted(exs))} nm)')
        slits = {t.slits for _f, _a, t in s + st}
        if len(slits) > 1:
            notes.append('the slits differ between the spectra')
        try:
            q = analysis.quantum_yield([f for f, _a, _t in s], [a for _f, a, _t in s],
                                       [f for f, _a, _t in st], [a for _f, a, _t in st],
                                       self.phi_ref.value(), self.n.value(), self.n_ref.value(),
                                       self.absorptance.isChecked())
        except ValueError as e:
            self.result.setText(str(e)); return
        self.qy = q
        err = f' ± {q.error:.3f}' if math.isfinite(q.error) else ''
        text = (f'Φ = {q.phi:.3f}{err}   ({q.method}: {len(s)} sample, {len(st)} standard solution'
                f'{"s" if len(st) > 1 else ""}; Φ standard {self.phi_ref.value():g}, n {self.n.value():.3f} / '
                f'{self.n_ref.value():.3f}; emission {lo:g}–{hi:g} nm)')
        self.result.setText(text + ('\n⚠ ' + '; '.join(notes) if notes else ''))

    def _draw(self, curves, groups, lo, hi):
        f = self.plot.fig
        self.plot.panels = []; self.plot.twins = {}
        f.clear()
        gs = f.add_gridspec(1, 2, width_ratios=[1.6, 1])
        a0, a1 = f.add_subplot(gs[0, 0]), f.add_subplot(gs[0, 1])
        self.plot.panels = [a0]
        k = {SAMPLE: 0, STANDARD: 0}
        for role, t, x, y in curves:
            base = 0 if role == SAMPLE else 3
            col = COMP_COLORS[(base + k[role]) % len(COMP_COLORS)]
            k[role] += 1
            a0.plot(x, y, color=col, lw=1.2, label=f'{role[:3]}: {t.label}')
            m = (x >= lo) & (x <= hi) & np.isfinite(y)
            a0.fill_between(x[m], 0, y[m], color=col, alpha=0.15, lw=0)
        a0.axvline(lo, color=theme.T['fig_fg'], lw=0.7, ls='--'); a0.axvline(hi, color=theme.T['fig_fg'], lw=0.7, ls='--')
        a0.set_xlabel('Wavelength (nm)'); a0.set_ylabel('Intensity (a.u.)'); a0.set_title('Emission (integrated: shaded)', fontsize=9)
        if curves:
            a0.legend(fontsize=7)
        absorbed = 'light absorbed (1 − 10⁻ᴬ)' if self.absorptance.isChecked() else 'A at Ex'
        for role, col in ((SAMPLE, COMP_COLORS[0]), (STANDARD, COMP_COLORS[3])):
            pts = [(analysis.light_absorbed(a, self.absorptance.isChecked()), F) for F, a, _t in groups[role]
                   if math.isfinite(F)]
            if not pts:
                continue
            xa, ya = np.array(pts).T
            a1.plot(xa, ya, 'o', color=col, label=role)
            s = float(np.sum(xa * ya) / np.sum(xa * xa)) if np.sum(xa * xa) > 0 else 0
            xs = np.array([0, xa.max() * 1.1])
            a1.plot(xs, s * xs, '-', color=col, lw=1)
        a1.set_xlabel(absorbed); a1.set_ylabel('Integrated emission'); a1.set_title('Gradient', fontsize=9)
        a1.set_xlim(left=0); a1.set_ylim(bottom=0)
        if groups[SAMPLE] or groups[STANDARD]:
            a1.legend(fontsize=8)
        _style(f, (a0, a1))
        self.plot.draw_idle()
