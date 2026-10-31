"""
analysis_dialogs.py - windows for the analyses of analysis.py:

    BandsDialog     a spectrum as a sum of bands (Spectra tab > Bands…): number, shape, nm or energy, range, baseline;
                    the fit, its components and residuals, and a table of the bands
    SVDDialog       the components of a series (Map tab > Components (SVD)…): singular values, spectral components and
                    their profiles against time / pH / ...
    PkaDialog       pKa from whole spectra of a titration (Map tab > pKa (whole spectrum)…): the spectra of the forms,
                    their distribution against pH, the fit at two wavelengths and the residual of each spectrum
"""
import csv
import math

import numpy as np
from PyQt6 import QtCore, QtWidgets

import analysis
import i18n
import theme
from plotcanvas import PlotCanvas

COMP_COLORS = ['#1F77B4', '#D62728', '#2CA02C', '#FF7F0E', '#9467BD', '#8C564B', '#E377C2', '#17BECF']


def _spin(lo, hi, val, step, dec, suffix=''):
    s = QtWidgets.QDoubleSpinBox(); s.setDecimals(dec); s.setRange(lo, hi); s.setValue(val); s.setSingleStep(step)
    s.setKeyboardTracking(False)
    if suffix:
        s.setSuffix(suffix)
    return s


def _style(f, axes):
    """Theme colours for a figure laid out by hand (not by PlotCanvas.layout)."""
    for a in axes:
        a.set_facecolor(theme.T['fig_bg'])
        for sp in a.spines.values():
            sp.set_color(theme.T['fig_fg'])
        a.tick_params(colors=theme.T['fig_fg'], which='both')
        a.xaxis.label.set_color(theme.T['fig_fg']); a.yaxis.label.set_color(theme.T['fig_fg'])
        a.title.set_color(theme.T['fig_fg'])
        a.grid(True, color=theme.T['fig_grid'], lw=0.6)
    f.set_facecolor(theme.T['fig_bg'])


def _fill(tb, header, rows):
    tb.clear()
    tb.setColumnCount(len(header)); tb.setRowCount(len(rows))
    tb.setHorizontalHeaderLabels([i18n.tr(h) for h in header]); tb.verticalHeader().setVisible(False)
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
        _style(f, (a0, a1, a2))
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


class PkaDialog(QtWidgets.QDialog):
    """Whole-spectrum pKa of a titration (the map's matrix: rows at the pH in values)."""

    def __init__(self, title, values, grid, Z, var_label, unit, parent=None):
        super().__init__(parent)
        self.setWindowTitle(f'pKa of {title}')
        self.resize(1150, 760)
        self.values, self.grid, self.Z = np.asarray(values, float), np.asarray(grid, float), np.asarray(Z, float)
        self.var_label, self.unit = var_label, unit
        v = QtWidgets.QVBoxLayout(self)
        bar = QtWidgets.QHBoxLayout()
        self.n = QtWidgets.QSpinBox(); self.n.setRange(1, 4)
        self.n.setToolTip('How many protonation steps: 1 pKa = 2 forms, 2 pKa = 3 forms, ...')
        p0, p1 = float(self.values.min()), float(self.values.max())
        g0, g1 = float(self.grid.min()), float(self.grid.max())
        self.plo = _spin(p0, p1, p0, 0.1, 2); self.phi = _spin(p0, p1, p1, 0.1, 2)
        self.lo = _spin(g0, g1, g0, 5, 0, ' nm'); self.hi = _spin(g0, g1, g1, 5, 0, ' nm')
        for w in (QtWidgets.QLabel('pKa'), self.n, QtWidgets.QLabel(f'{var_label} from'), self.plo,
                  QtWidgets.QLabel('to'), self.phi, QtWidgets.QLabel('wavelengths'), self.lo, QtWidgets.QLabel('–'), self.hi):
            bar.addWidget(w)
        note = QtWidgets.QLabel("Every spectrum as a mix of the forms in the proportions the pKa give; all wavelengths "
                                "at once. Check the forms' spectra and the residuals; leave out points measured apart.")
        note.setWordWrap(True)
        bar.addWidget(note, 1)
        v.addLayout(bar)
        self.plot = PlotCanvas()
        v.addWidget(self.plot, 1)
        self.text = QtWidgets.QLabel(); self.text.setWordWrap(True)
        self.text.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        v.addWidget(self.text)
        buttons = QtWidgets.QDialogButtonBox()
        b = buttons.addButton('Export CSV…', QtWidgets.QDialogButtonBox.ButtonRole.ActionRole); b.clicked.connect(self.export)
        buttons.addButton(QtWidgets.QDialogButtonBox.StandardButton.Close).clicked.connect(self.accept)
        v.addWidget(buttons)
        for w in (self.n, self.plo, self.phi, self.lo, self.hi):
            w.valueChanged.connect(lambda *_: self.fit())
        self.res = None
        self.fit()

    def _data(self):
        a, b = sorted((self.plo.value(), self.phi.value()))
        rows = (self.values >= a - 1e-9) & (self.values <= b + 1e-9)
        c, d = sorted((self.lo.value(), self.hi.value()))
        cols = (self.grid >= c) & (self.grid <= d)
        return self.values[rows], self.grid[cols], self.Z[rows][:, cols]

    def fit(self):
        vals, grid, Z = self._data()
        n = self.n.value()
        f = self.plot.fig
        self.plot.panels = []; self.plot.twins = {}
        f.clear()
        try:
            r = analysis.spectral_pka(vals, grid, Z, n)
            fewer = analysis.spectral_pka(vals, grid, Z, n - 1) if n > 1 else None
        except (ValueError, np.linalg.LinAlgError) as e:
            self.res = None
            a = f.add_subplot(111); a.text(0.5, 0.5, str(e), ha='center', va='center', transform=a.transAxes)
            _style(f, [a]); self.plot.draw_idle(); self.text.setText(str(e))
            return
        self.res = r
        gs = f.add_gridspec(2, 2)
        a0, a1, a2, a3 = (f.add_subplot(gs[i, j]) for i in range(2) for j in range(2))
        self.plot.panels = [a0]
        fine = np.linspace(vals.min(), vals.max(), 300)
        F = r.fractions(fine)
        for k in range(n + 1):
            col = COMP_COLORS[k % len(COMP_COLORS)]
            a0.plot(r.grid, r.species[k], color=col, lw=1.4, label=_form(k, n))
            a1.plot(fine, F[:, k], color=col, lw=1.4, label=_form(k, n))
        for p, _e in r.pka:
            a1.axvline(p, color=theme.T['fig_fg'], lw=0.7, ls='--', alpha=0.7)
        a0.set_xlabel('Wavelength (nm)'); a0.set_ylabel(self.unit or 'Signal'); a0.set_title('Spectra of the forms', fontsize=9)
        a0.legend(fontsize=8)
        a1.set_xlabel(self.var_label); a1.set_ylabel('Fraction'); a1.set_title('Distribution', fontsize=9)
        js = sorted({int(np.argmax(np.abs(r.species[0] - r.species[-1]))), int(np.argmax(r.species[-1]))})
        for i, j in enumerate(js):                          # the data at the wavelengths that change most
            col = COMP_COLORS[(i + 4) % len(COMP_COLORS)]
            a2.plot(r.values, r.data[:, j], 'o', color=col, ms=4, label=f'{r.grid[j]:.0f} nm')
            a2.plot(fine, F @ r.species[:, j], '-', color=col, lw=1.2)
        a2.set_xlabel(self.var_label); a2.set_ylabel(self.unit or 'Signal'); a2.set_title('Data and fit', fontsize=9)
        a2.legend(fontsize=8)
        rms = np.sqrt(np.mean((r.data - r.fitted) ** 2, axis=1))
        width = 0.6 * float(np.min(np.diff(r.values))) if len(r.values) > 1 else 1.0
        a3.bar(r.values, rms, width=width, color=theme.current_accent)
        a3.set_xlabel(self.var_label); a3.set_ylabel('rms residual'); a3.set_title('Residual of each spectrum', fontsize=9)
        _style(f, (a0, a1, a2, a3))
        self.plot.draw_idle()
        lo, hi = float(vals.min()), float(vals.max())
        parts = [f'pKa{i + 1 if n > 1 else ""} = {p:.2f} ± {e:.2f}' for i, (p, e) in enumerate(r.pka)]
        self.warnings = []
        if any(not lo <= p <= hi for p, _e in r.pka):
            self.warnings.append(f'a pKa outside the measured range ({lo:g}–{hi:g}): not determined, use one pKa fewer')
        if any(abs(r.pka[i + 1][0] - r.pka[i][0]) < 0.3 for i in range(n - 1)):
            self.warnings.append('two pKa (nearly) the same: the data do not tell them apart, use one pKa fewer')
        if fewer is not None and r.rms > 0.8 * fewer.rms:
            self.warnings.append(f'barely better than with {n - 1} pKa (rms {r.rms:.3g} against {fewer.rms:.3g}): '
                                 f'the extra pKa may be fitting noise or drift')
        if any(e > 0.5 for _p, e in r.pka):
            self.warnings.append('a pKa with an error above 0.5: poorly determined')
        line = '   ·   '.join(parts) + f'   ·   R² = {r.r2:.5f}, rms = {r.rms:.3g}, {len(r.values)} spectra × {len(r.grid)} λ'
        if fewer is not None:
            line += f'   ·   with {n - 1} pKa: rms = {fewer.rms:.3g}'
        self.text.setText(line + ('\n⚠ ' + '; '.join(self.warnings) if self.warnings else ''))

    def export(self):
        r = self.res
        if r is None:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'Export the pKa fit', 'pka.csv', 'CSV (*.csv)')
        if not path:
            return
        n = len(r.pka)
        with open(path, 'w', newline='', encoding='utf-8') as fh:
            w = csv.writer(fh)
            w.writerow(['pKa', 'standard error'])
            for p, e in r.pka:
                w.writerow([f'{p:.4f}', f'{e:.4f}'])
            w.writerow(['R2', f'{r.r2:.6f}']); w.writerow(['rms', f'{r.rms:.6g}'])
            w.writerow([]); w.writerow(['wavelength (nm)'] + [_form(k, n) for k in range(n + 1)])
            for j, g in enumerate(r.grid):
                w.writerow([f'{g:.3f}'] + [f'{r.species[k][j]:.6g}' for k in range(n + 1)])
            w.writerow([]); w.writerow([self.var_label] + [f'fraction {_form(k, n)}' for k in range(n + 1)])
            F = r.fractions(r.values)
            for i, val in enumerate(r.values):
                w.writerow([f'{val:g}'] + [f'{F[i, k]:.6g}' for k in range(n + 1)])


class GlobalKineticsDialog(QtWidgets.QDialog):
    """A -> B (-> C (-> D)) fitted to the map's whole spectra: the rates, each species' spectrum and its share in time."""
    STEPS = ((1, 'A → B'), (2, 'A → B → C'), (3, 'A → B → C → D'))

    def __init__(self, title, times, grid, Z, unit, y_unit='', parent=None):
        super().__init__(parent)
        self.setWindowTitle(f'Global fit of {title}')
        self.resize(1150, 780)
        self.times, self.grid, self.Z = np.asarray(times, float), np.asarray(grid, float), np.asarray(Z, float)
        self.unit, self.y_unit = unit, y_unit
        v = QtWidgets.QVBoxLayout(self)
        bar = QtWidgets.QHBoxLayout()
        self.steps = QtWidgets.QComboBox()
        for n, text in self.STEPS:
            self.steps.addItem(text, n)
        self.steps.setCurrentIndex(1)
        t0, t1 = float(self.times.min()), float(self.times.max())
        g0, g1 = float(self.grid.min()), float(self.grid.max())
        self.tlo = _spin(t0, t1, t0, 0.5, 2, f' {unit}'); self.thi = _spin(t0, t1, t1, 0.5, 2, f' {unit}')
        self.lo = _spin(g0, g1, g0, 5, 0, ' nm'); self.hi = _spin(g0, g1, g1, 5, 0, ' nm')
        self.order = QtWidgets.QComboBox()
        self.order.setToolTip('The same curves fit whichever rate goes to which step: each order gives different species '
                              'spectra. Listed with the negative absorbance they would need, least first.')
        for w in (QtWidgets.QLabel('Mechanism'), self.steps, QtWidgets.QLabel('time from'), self.tlo, QtWidgets.QLabel('to'),
                  self.thi, QtWidgets.QLabel('wavelengths'), self.lo, QtWidgets.QLabel('–'), self.hi,
                  QtWidgets.QLabel('rates in order'), self.order):
            bar.addWidget(w)
        bar.addStretch(1)
        v.addLayout(bar)
        self.plot = PlotCanvas()
        v.addWidget(self.plot, 1)
        self.text = QtWidgets.QLabel(); self.text.setWordWrap(True)
        self.text.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        v.addWidget(self.text)
        buttons = QtWidgets.QDialogButtonBox()
        b = buttons.addButton('Export CSV…', QtWidgets.QDialogButtonBox.ButtonRole.ActionRole); b.clicked.connect(self.export)
        buttons.addButton(QtWidgets.QDialogButtonBox.StandardButton.Close).clicked.connect(self.accept)
        v.addWidget(buttons)
        self.steps.currentIndexChanged.connect(lambda *_: self.calculate())
        for w in (self.tlo, self.thi, self.lo, self.hi):
            w.valueChanged.connect(lambda *_: self.calculate())
        self.order.currentIndexChanged.connect(lambda *_: self.show_order())
        self.res = None
        self.calculate()

    def _data(self):
        a, b = sorted((self.tlo.value(), self.thi.value()))
        rows = (self.times >= a - 1e-9) & (self.times <= b + 1e-9)
        c, d = sorted((self.lo.value(), self.hi.value()))
        cols = (self.grid >= c) & (self.grid <= d)
        return self.times[rows], self.grid[cols], self.Z[rows][:, cols]

    def calculate(self):
        t, g, Z = self._data()
        n = self.steps.currentData()
        self.fewer = None
        try:
            self.res = analysis.global_kinetics(t, g, Z, n)
            if n > 1:
                self.fewer = analysis.global_kinetics(t, g, Z, n - 1)
        except (ValueError, np.linalg.LinAlgError) as e:
            self.res = None
            self.plot.fig.clear(); self.plot.panels = []; self.plot.twins = {}
            self.text.setText(str(e)); self.plot.draw_idle()
            return
        self.order.blockSignals(True)
        self.order.clear()
        for o in self.res.orders:
            rates = ', '.join(f'{k:.3g}' for k, _e in o['rates'])
            self.order.addItem(f'{rates} ({100 * o["negative"]:.1f} % negative)')
        self.order.setCurrentIndex(0)
        self.order.blockSignals(False)
        self.show_order()

    def show_order(self):
        r = self.res
        if r is None or self.order.currentIndex() < 0:
            return
        o = r.orders[self.order.currentIndex()]
        f = self.plot.fig
        f.clear(); self.plot.panels = []; self.plot.twins = {}
        (a1, a2), (a3, a4) = f.subplots(2, 2)
        names = 'ABCD'
        for j in range(o['spectra'].shape[0]):
            a1.plot(r.grid, o['spectra'][j], lw=1.5, label=names[j])
            a2.plot(r.times, o['populations'][:, j], lw=1.5, label=names[j])
        a1.axhline(0, color=theme.T['muted'], lw=0.6)
        a1.set_xlabel('Wavelength (nm)'); a1.set_ylabel(self.y_unit or 'Signal'); a1.set_title("The species' spectra", fontsize=10)
        a2.set_xlabel(f'Time from the first scan ({self.unit})'); a2.set_ylabel('Share'); a2.set_title('Their shares', fontsize=10)
        a1.legend(fontsize=8); a2.legend(fontsize=8)
        spread = np.ptp(r.data, axis=0)
        picks = [int(np.argmax(spread))]
        far = np.abs(r.grid - r.grid[picks[0]]) > 30
        if far.any():
            picks.append(int(np.flatnonzero(far)[np.argmax(spread[far])]))
        for j in picks:
            line, = a3.plot(r.times, r.data[:, j], 'o', ms=3, label=f'{r.grid[j]:.0f} nm')
            a3.plot(r.times, r.fit[:, j], color=line.get_color(), lw=1.3)
        a3.set_xlabel(f'Time ({self.unit})'); a3.set_ylabel(self.y_unit or 'Signal'); a3.legend(fontsize=8)
        a3.set_title('The fit at the wavelengths that change most', fontsize=10)
        res = r.data - r.fit
        a4.plot(r.times, np.sqrt(np.mean(res ** 2, axis=1)), 'o-', ms=3, lw=1)
        a4.set_xlabel(f'Time ({self.unit})'); a4.set_ylabel('rms residual'); a4.set_title('Residual of each spectrum', fontsize=10)
        _style(f, (a1, a2, a3, a4))
        f.set_layout_engine('constrained')
        self.plot.draw_idle()
        parts = [f'k{i + 1} = {fitting_num(k, e)} {self.unit}⁻¹ (t½ = {math.log(2) / k:.3g} {self.unit})'
                 for i, (k, e) in enumerate(o['rates'])]
        line = ' · '.join(parts) + f' · R² = {r.r2:.5f} · rms = {r.rmse:.3g}, {len(r.times)} spectra, {len(r.grid)} wavelengths'
        notes = []
        if r.at_limit:
            notes.append('a rate is at the slow limit: that part is a steady drift over the run, not a step this run '
                         'can time. Its rate and the spectra that depend on it mean little: measure longer, or use a '
                         'narrower time range')
        if len(r.orders) > 1:
            gap = sorted(x['negative'] for x in r.orders)
            if gap[1] - gap[0] < 0.02:
                notes.append('the orders are about equally plausible by their spectra: the chemistry must decide')
        if o['negative'] > 0.05:
            notes.append(f'these spectra need {100 * o["negative"]:.0f} % negative absorbance: not physical as they stand')
        if self.fewer is not None and r.rmse > 0.8 * self.fewer.rmse:
            notes.append(f'barely better than one step fewer (rms {r.rmse:.3g} against {self.fewer.rmse:.3g})')
        self.text.setText(line + ('\n⚠ ' + '; '.join(notes) if notes else ''))

    def export(self):
        if self.res is None:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'Export the global fit', 'global_fit.csv', 'CSV (*.csv)')
        if not path:
            return
        r, o = self.res, self.res.orders[self.order.currentIndex()]
        with open(path, 'w', newline='', encoding='utf-8') as fh:
            w = csv.writer(fh)
            w.writerow(['rate', f'value ({self.unit}-1)', 'standard error'])
            for i, (k, e) in enumerate(o['rates']):
                w.writerow([f'k{i + 1}', k, e])
            w.writerow([])
            n = o['spectra'].shape[0]
            w.writerow(['Wavelength (nm)'] + [f'spectrum {"ABCD"[j]}' for j in range(n)])
            for i, g in enumerate(r.grid):
                w.writerow([g] + [o['spectra'][j, i] for j in range(n)])
            w.writerow([])
            w.writerow([f'Time ({self.unit})'] + [f'share {"ABCD"[j]}' for j in range(n)])
            for i, t in enumerate(r.times):
                w.writerow([t] + list(o['populations'][i]))


def fitting_num(v, e):
    import fitting
    return fitting._num(v, e)


def _form(k, n):
    """The name of form k of an acid with n pKa: H₂A, HA⁻, A²⁻ ..."""
    h = n - k
    sub = {0: '', 1: '', 2: '₂', 3: '₃', 4: '₄'}[h]
    charge = {0: '', 1: '⁻', 2: '²⁻', 3: '³⁻', 4: '⁴⁻'}[k]
    return (f'H{sub}' if h else '') + 'A' + charge
