"""
analysis_dialogs.py - windows for the analyses of analysis.py:

    BandsDialog     a spectrum as a sum of bands (Spectra tab > Bands…): number, shape, nm or energy, range, baseline;
                    the fit, its components and residuals, and a table of the bands
    SVDDialog       the components of a series (Map tab > Components (SVD)…): singular values, spectral components and
                    their profiles against time / pH / ...
"""
import csv

import numpy as np
from PyQt6 import QtCore, QtWidgets

import analysis
import theme
from plotcanvas import PlotCanvas

COMP_COLORS = ['#1F77B4', '#D62728', '#2CA02C', '#FF7F0E', '#9467BD', '#8C564B', '#E377C2', '#17BECF']


def _spin(lo, hi, val, step, dec, suffix=''):
    s = QtWidgets.QDoubleSpinBox(); s.setRange(lo, hi); s.setValue(val); s.setSingleStep(step); s.setDecimals(dec)
    s.setKeyboardTracking(False)
    if suffix:
        s.setSuffix(suffix)
    return s


def _fill(tb, header, rows):
    tb.clear()
    tb.setColumnCount(len(header)); tb.setRowCount(len(rows))
    tb.setHorizontalHeaderLabels(header); tb.verticalHeader().setVisible(False)
    tb.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
    for r, row in enumerate(rows):
        for c, v in enumerate(row):
            tb.setItem(r, c, QtWidgets.QTableWidgetItem(v if isinstance(v, str) else f'{v:.5g}'))
    tb.resizeColumnsToContents()


class BandsDialog(QtWidgets.QDialog):
    """Band deconvolution of one spectrum (x ascending, y as processed for the display)."""

    def __init__(self, label, x, y, lo, hi, unit, parent=None):
        super().__init__(parent)
        self.setWindowTitle(f'Bands of {label}')
        self.resize(1050, 700)
        m = np.isfinite(y)
        self.x, self.y, self.unit = np.asarray(x)[m], np.asarray(y)[m], unit
        v = QtWidgets.QVBoxLayout(self)
        bar = QtWidgets.QHBoxLayout()
        self.n = QtWidgets.QSpinBox(); self.n.setRange(1, 10)
        self.shape = QtWidgets.QComboBox()
        for k, t in analysis.SHAPES:
            self.shape.addItem(t, k)
        self.energy = QtWidgets.QCheckBox('in energy (cm⁻¹)'); self.energy.setChecked(True)
        self.energy.setToolTip('Absorption bands are symmetric in energy, not in wavelength: fit them on a wavenumber axis\n'
                               '(the results are given back in nm too)')
        self.base = QtWidgets.QComboBox()
        for k, t in (('const', 'constant'), ('linear', 'sloping line'), ('none', 'none')):
            self.base.addItem(t, k)
        x0, x1 = float(self.x.min()), float(self.x.max())
        self.lo = _spin(x0, x1, max(lo, x0), 5, 0, ' nm'); self.hi = _spin(x0, x1, min(hi, x1), 5, 0, ' nm')
        for w, t in ((QtWidgets.QLabel('Bands'), None), (self.n, None), (QtWidgets.QLabel('shape'), None), (self.shape, None),
                     (self.energy, None), (QtWidgets.QLabel('baseline'), None), (self.base, None),
                     (QtWidgets.QLabel('range'), None), (self.lo, None), (QtWidgets.QLabel('–'), None), (self.hi, None)):
            bar.addWidget(w)
        bar.addStretch(1)
        v.addLayout(bar)
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        self.plot = PlotCanvas()
        split.addWidget(self.plot)
        low = QtWidgets.QWidget(); lv = QtWidgets.QVBoxLayout(low); lv.setContentsMargins(0, 0, 0, 0)
        self.info = QtWidgets.QLabel(); lv.addWidget(self.info)
        self.table = QtWidgets.QTableWidget(); lv.addWidget(self.table)
        split.addWidget(low); split.setSizes([480, 200])
        v.addWidget(split, 1)
        buttons = QtWidgets.QDialogButtonBox()
        b = buttons.addButton('Export CSV…', QtWidgets.QDialogButtonBox.ButtonRole.ActionRole); b.clicked.connect(self.export)
        buttons.addButton(QtWidgets.QDialogButtonBox.StandardButton.Close).clicked.connect(self.accept)
        v.addWidget(buttons)
        sel = self._sel()                                   # as many bands as the 2nd derivative shows (2 to 6)
        self.n.setValue(min(6, max(2, self._minima(sel))))
        for w in (self.n, self.lo, self.hi):
            w.valueChanged.connect(lambda *_: self.fit())
        for w in (self.shape, self.base):
            w.currentIndexChanged.connect(lambda *_: self.fit())
        self.energy.toggled.connect(lambda *_: self.fit())
        self.result = None
        self.fit()

    def _sel(self):
        a, b = sorted((self.lo.value(), self.hi.value()))
        return (self.x >= a) & (self.x <= b)

    def _minima(self, sel):
        from scipy import signal
        x, y = self.x[sel], self.y[sel]
        step = float(np.median(np.diff(x))) if len(x) > 1 else 1.0
        w = max(5, int(round(15 / step)) | 1)
        if len(y) <= w + 2:
            return 2
        d2 = signal.savgol_filter(y, w, 3, deriv=2)
        idx, props = signal.find_peaks(-d2, prominence=0.15 * (np.ptp(d2) or 1))   # clear minima only
        return len(idx)

    def fit(self):
        sel = self._sel()
        r = analysis.fit_bands(self.x[sel], self.y[sel], self.n.value(), self.shape.currentData(),
                               self.energy.isChecked(), self.base.currentData())
        self.result = r
        ax, axr = self.plot.layout(2, heights=[3, 1])
        T = theme.T
        ax.plot(self.x, self.y, color=T['fig_fg'], lw=1.0, label='spectrum')
        if r.error:
            ax.text(0.5, 0.5, r.error, ha='center', va='center', transform=ax.transAxes, color=T['err'])
            self.info.setText(r.error)
        else:
            for k, (cmp, b) in enumerate(zip(r.components, r.bands)):
                col = COMP_COLORS[k % len(COMP_COLORS)]
                ax.fill_between(r.x, r.baseline, r.baseline + cmp, color=col, alpha=0.25, lw=0)
                ax.plot(r.x, r.baseline + cmp, color=col, lw=1.1, label=f'{b["centre (nm)"]:.0f} nm')
            ax.plot(r.x, r.total, '--', color=theme.current_accent, lw=1.6, label='sum')
            axr.plot(r.x, r.y - r.total, '.', color=T['fig_fg'], ms=2)
            axr.axhline(0, color=T['fig_fg'], lw=0.7, alpha=0.6)
            self.info.setText(f'{len(r.bands)} {self.shape.currentText().lower()} bands'
                              f'{" (fitted in energy)" if self.energy.isChecked() else ""} · R² = {r.r2:.5f}')
            keys = ['centre (nm)', 'FWHM (nm)', 'height', 'area', 'share (%)']
            if self.energy.isChecked():
                keys += ['centre (cm⁻¹)', 'FWHM (cm⁻¹)']
            self._rows = (keys, [[b[k] for k in keys] for b in r.bands])
            _fill(self.table, ['Band'] + keys, [[str(i + 1)] + row for i, row in enumerate(self._rows[1])])
        ax.set_ylabel(self.unit); axr.set_ylabel('Residual'); axr.set_xlabel('Wavelength (nm)')
        ax.legend(fontsize=8, loc='upper right')
        self.plot.style(); self.plot.draw_idle()

    def export(self):
        if not self.result or self.result.error:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'Export the bands', 'bands.csv', 'CSV (*.csv)')
        if not path:
            return
        keys, rows = self._rows
        with open(path, 'w', newline='', encoding='utf-8') as fh:
            w = csv.writer(fh)
            w.writerow(['band'] + keys)
            for i, row in enumerate(rows):
                w.writerow([i + 1] + [f'{v:.6g}' for v in row])
            w.writerow([]); w.writerow(['wavelength (nm)', 'spectrum', 'sum'] + [f'band {i + 1}' for i in range(len(rows))])
            r = self.result
            for j in range(len(r.x)):
                w.writerow([f'{r.x[j]:.3f}', f'{r.y[j]:.6g}', f'{r.total[j]:.6g}']
                           + [f'{(r.baseline[j] + c[j]):.6g}' for c in r.components])


class SVDDialog(QtWidgets.QDialog):
    """Components of the spectra of a series (the map's matrix)."""

    def __init__(self, title, values, grid, Z, var_label, unit, parent=None):
        super().__init__(parent)
        self.setWindowTitle(f'Components (SVD) of {title}')
        self.resize(1100, 720)
        self.values, self.var_label, self.unit = np.asarray(values), var_label, unit
        self.res = analysis.svd(grid, Z, max_components=10)
        v = QtWidgets.QVBoxLayout(self)
        bar = QtWidgets.QHBoxLayout()
        bar.addWidget(QtWidgets.QLabel('Components shown'))
        self.k = QtWidgets.QSpinBox(); self.k.setRange(1, len(self.res.s)); self.k.setValue(self.res.species)
        self.k.valueChanged.connect(lambda *_: self.draw())
        bar.addWidget(self.k)
        s = self.res
        note = QtWidgets.QLabel(f'Estimated: {s.species} component{"s" * (s.species > 1)} (those explaining '
                                f'{analysis.EXPLAINED:g} % of the variance). Judge by the singular values too: real '
                                f'species stand above the flat tail of noise. {len(s.grid)} wavelengths without masked points.')
        note.setWordWrap(True)
        bar.addWidget(note, 1)
        v.addLayout(bar)
        self.plot = PlotCanvas()
        v.addWidget(self.plot, 1)
        self.text = QtWidgets.QLabel(); self.text.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        v.addWidget(self.text)
        buttons = QtWidgets.QDialogButtonBox()
        b = buttons.addButton('Export CSV…', QtWidgets.QDialogButtonBox.ButtonRole.ActionRole); b.clicked.connect(self.export)
        buttons.addButton(QtWidgets.QDialogButtonBox.StandardButton.Close).clicked.connect(self.accept)
        v.addWidget(buttons)
        self.draw()

    def draw(self):
        k = self.k.value(); s = self.res
        f = self.plot.fig
        self.plot.panels = []; self.plot.twins = {}
        f.clear()
        gs = f.add_gridspec(2, 2, height_ratios=[1, 1.2])
        a0 = f.add_subplot(gs[0, 0]); a1 = f.add_subplot(gs[0, 1]); a2 = f.add_subplot(gs[1, :])
        self.plot.panels = [a2]                             # (the mouse zooms the spectral components)
        n = np.arange(1, len(s.s) + 1)
        a0.semilogy(n, s.s, 'o-', color=theme.T['fig_fg'], ms=4)
        a0.semilogy(n[:k], s.s[:k], 'o', color=theme.current_accent, ms=7)
        a0.set_xlabel('Component'); a0.set_ylabel('Singular value'); a0.set_title('Singular values', fontsize=9)
        for i in range(k):
            col = COMP_COLORS[i % len(COMP_COLORS)]
            a1.plot(self.values, s.profiles[i], 'o-', color=col, ms=3, lw=1, label=f'{i + 1}')
            a2.plot(s.grid, s.spectra[i], color=col, lw=1.3, label=f'component {i + 1} ({s.explained[i]:.2f} %)')
        a1.set_xlabel(self.var_label); a1.set_ylabel('Weight'); a1.set_title('Profiles', fontsize=9)
        a2.set_xlabel('Wavelength (nm)'); a2.set_ylabel('Spectral component'); a2.legend(fontsize=8)
        for a in (a0, a1, a2):
            a.set_facecolor(theme.T['fig_bg'])
            for sp in a.spines.values():
                sp.set_color(theme.T['fig_fg'])
            a.tick_params(colors=theme.T['fig_fg'], which='both')
            a.xaxis.label.set_color(theme.T['fig_fg']); a.yaxis.label.set_color(theme.T['fig_fg'])
            a.title.set_color(theme.T['fig_fg'])
            a.grid(True, color=theme.T['fig_grid'], lw=0.6)
        f.set_facecolor(theme.T['fig_bg'])
        self.plot.draw_idle()
        self.text.setText('Singular values: ' + ', '.join(f'{x:.4g}' for x in s.s) + '   ·   variance (%): '
                          + ', '.join(f'{x:.3g}' for x in s.explained))

    def export(self):
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'Export the components', 'components.csv', 'CSV (*.csv)')
        if not path:
            return
        s, k = self.res, self.k.value()
        with open(path, 'w', newline='', encoding='utf-8') as fh:
            w = csv.writer(fh)
            w.writerow(['component', 'singular value', 'variance (%)'])
            for i in range(len(s.s)):
                w.writerow([i + 1, f'{s.s[i]:.6g}', f'{s.explained[i]:.6g}'])
            w.writerow([]); w.writerow(['wavelength (nm)'] + [f'spectrum {i + 1}' for i in range(k)])
            for j, g in enumerate(s.grid):
                w.writerow([f'{g:.3f}'] + [f'{s.spectra[i][j]:.6g}' for i in range(k)])
            w.writerow([]); w.writerow([self.var_label] + [f'profile {i + 1}' for i in range(k)])
            for j, val in enumerate(self.values):
                w.writerow([f'{val:g}'] + [f'{s.profiles[i][j]:.6g}' for i in range(k)])
