"""
map_tab.py - the Map tab: the spectra of a series as a heat map (wavelength across, the series variable - time, pH, ... -
up), laid out like LC viewer's PDA map: the map, the spectrum of the selected row under it, and the value at the selected
wavelength against the series variable beside it (with the fit controls).

    click the map            select that row and that wavelength      click the spectrum   select that wavelength
    Up / Down                previous / next row                        Left / Right         wavelength -/+ 1 step
    drag, wheel, F           zoom as on every plot
"""
import math

import matplotlib
import matplotlib.ticker
import numpy as np
from matplotlib import colors as mcolors
from PyQt6 import QtCore, QtWidgets

import spectra
import theme
from plotcanvas import PlotCanvas
from series_widgets import SeriesPlot, VariablePicker

CMAPS = ('viridis', 'magma', 'inferno', 'turbo', 'cividis', 'RdBu_r', 'coolwarm')
SCALES = (('full', 'Full range'), ('robust', 'Robust (1–99 %)'), ('sym', 'Symmetric around 0'), ('log', 'Logarithmic'))


class MapTab(QtWidgets.QWidget):
    def __init__(self, win):
        super().__init__()
        self.win = win                                      # the main window: traces, options, colours, status bar
        self.sel_wl = None                                  # the selected wavelength
        self.sel_row = 0                                    # the selected row (index into values)
        self._cache = (None, None)
        self.values = np.array([]); self.grid = np.array([]); self.Z = np.zeros((0, 0)); self.members = []
        v = QtWidgets.QVBoxLayout(self); v.setContentsMargins(8, 8, 8, 8)
        bar = QtWidgets.QWidget(); bar.setObjectName('pdaNav')
        bar.setAttribute(QtCore.Qt.WidgetAttribute.WA_StyledBackground, True)
        rows = QtWidgets.QVBoxLayout(bar); rows.setContentsMargins(8, 6, 8, 6); rows.setSpacing(4)
        h = QtWidgets.QHBoxLayout(); rows.addLayout(h)
        h.addWidget(QtWidgets.QLabel('Spectra'))
        self.choice = QtWidgets.QComboBox(); self.choice.setMinimumWidth(150)
        self.choice.setToolTip('Which ticked spectra make the map: one kind (UV-vis or fluorescence) and, in multi-cell\n'
                               'runs, one series (reacao, controle, ...)')
        h.addWidget(self.choice)
        self.picker = VariablePicker('up:')
        h.addWidget(self.picker)
        h.addWidget(QtWidgets.QLabel('Colours'))
        self.cmap = QtWidgets.QComboBox(); self.cmap.addItems(CMAPS)
        h.addWidget(self.cmap)
        self.scale = QtWidgets.QComboBox()
        for k, t in SCALES:
            self.scale.addItem(t, k)
        self.scale.setCurrentIndex(1)                       # robust: a spike at a mask edge does not wash out the bands
        self.scale.setToolTip('Over the peak range of the Spectra tab. Full range: lowest to highest value. Robust: without\n'
                              'the 1 % extremes at both ends (a spike, a mask edge). Symmetric: robust, zero in the middle\n'
                              '(for derivatives, with RdBu_r or coolwarm). Logarithmic: weak and strong bands together\n'
                              '(fluorescence, EEM; from 1/1000 of the highest value).')
        h.addWidget(self.scale)
        h.addStretch(1)
        h = QtWidgets.QHBoxLayout(); rows.addLayout(h)      # (two rows: the window must fit a laptop screen)
        h.addWidget(QtWidgets.QLabel('Between spectra'))
        self.between = QtWidgets.QComboBox(); self.between.addItems(['Steps', 'Interpolated'])
        self.between.setToolTip('Steps: each spectrum is a band of the map. Interpolated: smooth between neighbours.')
        h.addWidget(self.between)
        self.contours = QtWidgets.QCheckBox('Contours')
        self.contours.setToolTip('Contour lines over the map (as in EEM plots)')
        self.contours.toggled.connect(lambda *_: self.draw_again())
        h.addWidget(self.contours)
        self.minus_first = QtWidgets.QCheckBox('minus first')
        self.minus_first.setToolTip('Difference map: every spectrum minus the first of the series')
        self.minus_first.toggled.connect(lambda *_: self.draw_again())
        h.addWidget(self.minus_first)
        b = QtWidgets.QPushButton('Components (SVD)…')
        b.setToolTip('Singular value decomposition of the map: how many species, their spectra and their profiles')
        b.clicked.connect(self.open_svd)
        h.addWidget(b)
        g = QtWidgets.QPushButton('Global kinetics…')
        g.setToolTip('A → B → C over all the wavelengths at once: the rates and the spectrum of each species')
        g.clicked.connect(self.open_global)
        h.addWidget(g)
        b = QtWidgets.QPushButton('pKa (whole spectrum)…')
        b.setToolTip('pKa from all the wavelengths of a titration at once (the map should run up the pH)')
        b.clicked.connect(self.open_pka)
        h.addWidget(b)
        h.addStretch(1)
        v.addWidget(bar)
        note = QtWidgets.QLabel('Uses the ticked spectra and the display options of the Spectra tab (smoothing, '
                                'derivative, zero, normalise, masking). Click the map; Up / Down and Left / Right step.')
        self.note = note
        v.addWidget(note)
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal); split.setChildrenCollapsible(False)
        self.plot = PlotCanvas()
        self.plot.on_click_xy = self._clicked
        self.plot.on_hover_xy = self._hover
        self.plot.on_key = self._key
        self.plot.on_reset = self.draw_again
        split.addWidget(self.plot)
        self.side = SeriesPlot('At the selected wavelength', picker=False)
        split.addWidget(self.side)
        split.setSizes([760, 420])
        v.addWidget(split, 1)
        srow = QtWidgets.QHBoxLayout()                     # the selection as sliders, too
        self.wl_label = QtWidgets.QLabel('λ'); self.wl_label.setMinimumWidth(90)
        self.wl_slider = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal)
        self.wl_slider.setToolTip('The selected wavelength (Left / Right on the map)')
        self.row_label = QtWidgets.QLabel(''); self.row_label.setMinimumWidth(120)
        self.row_slider = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal)
        self.row_slider.setToolTip('The selected spectrum: the moment, pH, ... of the series (Up / Down on the map)')
        srow.addWidget(self.wl_label); srow.addWidget(self.wl_slider, 1)
        srow.addSpacing(16)
        srow.addWidget(self.row_label); srow.addWidget(self.row_slider, 1)
        v.addLayout(srow)
        self.wl_slider.valueChanged.connect(self._wl_slid)
        self.row_slider.valueChanged.connect(self._row_slid)
        self.info = QtWidgets.QLabel(); self.info.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        v.addWidget(self.info)
        for w in (self.choice, self.cmap, self.scale, self.between):
            w.currentIndexChanged.connect(lambda *_: self.draw_again())

    # -------------------------------------------------------------------------------------------- data
    def _choices(self, traces):
        """[(text, kind, series)] for the spectra at hand."""
        out = []
        for kind, name in (('absorbance', 'UV-vis'), ('fluorescence', 'Fluorescence'), ('cd', 'CD'), ('ir', 'IR'),
                           ('raman', 'Raman'), ('xrd', 'X-ray')):
            group = [t for t in traces if t.kind == kind]
            if not group:
                continue
            series = spectra.series_names(group)
            for s in series:
                out.append((name if s is None else f'{name}: {s}', kind, s))
            if kind == 'fluorescence':                      # excitation-emission maps: one per sample, all its Ex
                bases = {}
                for t in group:
                    if getattr(t, 'excitation', None):
                        bases.setdefault(spectra.series_key(t.name), set()).add(5 * round(t.excitation / 5))
                eem = [b for b, ex in bases.items() if len(ex) >= 2]
                for b in eem:
                    out.append(('EEM' if len(eem) == 1 else f'EEM: {b}', kind, ('eem', b)))
        return out

    def _selected(self, traces):
        choices = self._choices(traces)
        texts = [c[0] for c in choices]
        cur = self.choice.currentText()
        if texts != [self.choice.itemText(i) for i in range(self.choice.count())]:
            self.choice.blockSignals(True)
            self.choice.clear(); self.choice.addItems(texts)
            if cur in texts:
                self.choice.setCurrentIndex(texts.index(cur))
            self.choice.blockSignals(False)
        if not choices:
            return []
        _text, kind, s = choices[max(self.choice.currentIndex(), 0)]
        if isinstance(s, tuple):                            # an EEM: the sample at every excitation, up the Ex
            if self.picker.state()[0] != 'ex':
                self.picker.set_state(('ex', ''))
            return [t for t in traces if t.kind == kind and getattr(t, 'excitation', None)
                    and spectra.series_key(t.name) == s[1]]
        group = [t for t in traces if t.kind == kind]
        key_of = spectra.series_of(group)[1]
        return [t for t in group if s is None or key_of(t) == s]

    def _matrix(self, traces, opts):
        source, key = self.picker.state()
        k = (tuple(id(t) for t in traces), tuple(sorted(opts.__dict__.items())), source, key)
        if self._cache[0] != k:
            self._cache = (k, spectra.series_matrix(traces, opts, source, key))
        return self._cache[1]

    # -------------------------------------------------------------------------------------------- drawing
    def draw_again(self):
        self.draw(self.win.all_traces())

    def draw(self, traces, canvas=None):
        c = canvas or self.plot
        opts = self.win.options()
        sel = self._selected(traces)
        self.values, self.grid, self.Z, self.members = self._matrix(sel, opts) if sel else (
            np.array([]), np.array([]), np.zeros((0, 0)), [])
        if self.minus_first.isChecked() and len(self.values):
            self.Z = self.Z - self.Z[0]
        for w in (self.wl_slider, self.row_slider):
            w.setEnabled(len(self.values) > 0)
        if not len(self.values):
            self.wl_label.setText('λ'); self.row_label.setText('')
        ax, axs = c.layout(2, heights=[3, 1.4])
        T = theme.T
        source, key = self.picker.state()
        vlabel = spectra.variable_label(spectra.resolve_source(sel, source), key)
        ylab = spectra.y_label(sel[0], opts) if sel else ''
        if len(self.values) == 0:
            msg = ('Tick the spectra of a series in the list' if not traces else
                   f'None of these spectra has a value for "{vlabel}": choose what the map runs up')
            ax.text(0.5, 0.5, msg, ha='center', va='center', transform=ax.transAxes, color=T['muted'])
            for a in (ax, axs):
                a.set_xticks([]); a.set_yticks([])
            c.style(); c.draw_idle()
            self.side.draw([], vlabel, ylab, 'No map yet')
            self.info.setText('')
            return
        self.sel_row = int(np.clip(self.sel_row, 0, len(self.values) - 1))
        if self.sel_wl is None or not (self.grid[0] <= self.sel_wl <= self.grid[-1]):
            self.sel_wl = self._start_wavelength(opts)
        j = int(np.argmin(np.abs(self.grid - self.sel_wl)))
        # the map
        Z = self.Z
        vy = self.values
        if self.between.currentIndex() == 1 and len(vy) > 2:   # interpolated between the spectra, column by column
            fine = np.linspace(vy[0], vy[-1], max(200, 4 * len(vy)))
            Zi = np.full((len(fine), Z.shape[1]), np.nan)
            for col in range(Z.shape[1]):
                ok = np.isfinite(Z[:, col])
                if ok.sum() >= 2:
                    Zi[:, col] = np.interp(fine, vy[ok], Z[ok, col], left=np.nan, right=np.nan)
            Z, vy = Zi, fine
        lo, hi = sorted((self.win.peak_lo.value(), self.win.peak_hi.value()))
        band = (self.grid >= lo) & (self.grid <= hi)       # the colour scale from the peak range, not the edge spikes
        norm = self._norm(self.Z[:, band] if band.any() else self.Z)
        cmap = matplotlib.colormaps[self.cmap.currentText()].with_extremes(bad=(0, 0, 0, 0))   # masked: blank
        mesh = ax.pcolormesh(_edges(self.grid), _edges(vy), np.ma.masked_invalid(Z), cmap=cmap, norm=norm,
                             shading='flat', rasterized=True)
        if self.contours.isChecked() and Z.shape[0] >= 2 and np.isfinite(Z).sum() > 4:
            if isinstance(norm, mcolors.LogNorm):           # levels evenly spaced on the log scale
                levels, Zc = np.geomspace(norm.vmin, norm.vmax, 8), np.where(Z > 0, Z, np.nan)
            else:
                levels, Zc = np.linspace(norm.vmin, norm.vmax, 10)[1:-1], Z
            ax.contour(self.grid, vy, np.ma.masked_invalid(Zc), levels=levels, colors='white', linewidths=0.6, alpha=0.8)
        ax.axvline(self.grid[j], color='white', lw=0.8, ls='--', alpha=0.9)
        ax.axhline(self.values[self.sel_row], color='white', lw=0.8, ls='--', alpha=0.9)
        ax.set_ylabel(vlabel)
        cax = ax.inset_axes([0.62, 1.03, 0.38, 0.035])     # above the map, ticks on top, the unit on its left
        cb = c.fig.colorbar(mesh, cax=cax, orientation='horizontal')
        cax.xaxis.set_ticks_position('top')
        cb.ax.tick_params(labelsize=7, colors=T['fig_fg'], length=2, pad=1)
        cb.ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
        cb.outline.set_edgecolor(T['fig_fg'])
        cax.text(-0.02, 0.5, ylab, transform=cax.transAxes, ha='right', va='center', fontsize=8, color=T['fig_fg'])
        # the spectrum of the selected row, the others faint
        for r in range(len(self.values)):
            if r != self.sel_row:
                axs.plot(self.grid, self.Z[r], color=T['fig_grid'] if not theme.is_dark() else '0.35', lw=0.6, zorder=1)
        axs.plot(self.grid, self.Z[self.sel_row], color=theme.current_accent, lw=1.6, zorder=3,
                 label=f'{vlabel} = {self.values[self.sel_row]:g}')
        axs.axvline(self.grid[j], color=T['fig_fg'], lw=0.8, ls='--', alpha=0.7)
        axs.set_xlabel(sel[0].x_label); axs.set_ylabel(ylab)
        zb = self.Z[:, band] if band.any() else self.Z
        if opts.deriv and np.isfinite(zb).any():           # a derivative: its scale from the peak range too
            a, b = float(np.nanmin(zb)), float(np.nanmax(zb))
            pad = 0.06 * (b - a or 1.0)
            axs.set_ylim(a - pad, b + pad)
        axs.legend(fontsize=8, loc='upper right')
        c.style(); c.apply_view(); c.draw_idle()
        # the value at the selected wavelength against the series variable
        self.side.title.setText(f'At {self.grid[j]:.1f} nm')
        self.side.draw([(f'{self.grid[j]:.1f} nm', theme.current_accent, self.values, self.Z[:, j])], vlabel, ylab,
                       marker=self.values[self.sel_row])
        self._sliders(j, vlabel)
        z = self.Z[self.sel_row, j]
        names = ', '.join(t.label for t in self.members[self.sel_row][:4]) + (' …' if len(self.members[self.sel_row]) > 4 else '')
        avg = f' (mean of {len(self.members[self.sel_row])})' if len(self.members[self.sel_row]) > 1 else ''
        self.info.setText(f'{vlabel} = {self.values[self.sel_row]:g}  ·  λ = {self.grid[j]:.1f} nm  ·  '
                          f'{ylab} = {"" if not math.isfinite(z) else f"{z:.4g}"}{avg}  ·  {names}')
        self.note.setStyleSheet(f"color: {T['muted']};")

    def _start_wavelength(self, opts):
        """Where the selection starts: the λ cursor of the Spectra tab, else the main band of the first row (inside the
        peak search range), else the middle."""
        cur = self.win.cursor_wl
        if cur is not None and self.grid[0] <= cur <= self.grid[-1]:
            return float(cur)
        lo, hi = sorted((self.win.peak_lo.value(), self.win.peak_hi.value()))
        row = self.Z[0]
        y = -row if opts.deriv == 2 else row
        found = spectra.find_peaks(self.grid, y, self.win.prom_pct.value(), lo, hi,
                                   min_prominence=0 if opts.deriv else spectra.MIN_PROMINENCE)
        if found:
            return found[0][0]
        return float(self.grid[len(self.grid) // 2])

    def _sliders(self, j, vlabel):
        for sl, n, val in ((self.wl_slider, len(self.grid), j), (self.row_slider, len(self.values), self.sel_row)):
            sl.blockSignals(True); sl.setRange(0, max(n - 1, 0)); sl.setValue(val); sl.blockSignals(False)
        self.wl_label.setText(f'λ {self.grid[j]:.1f} nm')
        self.row_label.setText(f'{vlabel} {self.values[self.sel_row]:g}')

    def _wl_slid(self, i):
        if len(self.grid):
            self.sel_wl = float(self.grid[min(i, len(self.grid) - 1)])
            self.draw_again()

    def _row_slid(self, i):
        if len(self.values):
            self.sel_row = min(i, len(self.values) - 1)
            self.draw_again()

    def open_svd(self):
        if len(self.values) < 2:
            self.win.statusBar().showMessage('The map needs two spectra or more', 5000); return
        from analysis_dialogs import SVDDialog
        source, key = self.picker.state()
        try:
            dlg = SVDDialog(self.choice.currentText() or 'the map', self.values, self.grid, self.Z,
                            spectra.variable_label(source, key), '', self)
        except ValueError as e:
            self.win.statusBar().showMessage(str(e), 6000); return
        theme.register_window(dlg)
        dlg.exec()

    def open_global(self):
        if len(self.values) < 4:
            self.win.statusBar().showMessage('The map needs four spectra or more of a kinetics run', 5000); return
        source, key = self.picker.state()
        source = spectra.resolve_source(self._selected(self.win.all_traces()), source)
        if not spectra.variable_label(source, key).startswith('Time'):
            self.win.statusBar().showMessage('The map must run up the time for a kinetics fit (choose it above the map)', 7000)
            return
        from analysis_dialogs import GlobalKineticsDialog
        opts = self.win.options()
        sel = self._selected(self.win.all_traces())
        dlg = GlobalKineticsDialog(self.choice.currentText() or 'the map', self.values * self.win.time_factor_named(),
                                   self.grid, self.Z, self.win.k_tunit.currentData(),
                                   spectra.y_label(sel[0], opts) if sel else '', self)
        theme.register_window(dlg)
        dlg.exec()

    def open_pka(self):
        if len(self.values) < 3:
            self.win.statusBar().showMessage('The map needs three spectra or more (a titration up the pH)', 5000); return
        from analysis_dialogs import PkaDialog
        source, key = self.picker.state()
        opts = self.win.options()
        sel = self._selected(self.win.all_traces())
        dlg = PkaDialog(self.choice.currentText() or 'the map', self.values, self.grid, self.Z,
                        spectra.variable_label(source, key), spectra.y_label(sel[0], opts) if sel else '', self)
        theme.register_window(dlg)
        dlg.exec()

    def _norm(self, Z):
        fin = Z[np.isfinite(Z)]
        if not len(fin):
            return mcolors.Normalize(0, 1)
        mode = self.scale.currentData()
        if mode == 'log':
            top = float(np.percentile(fin, 99.5))
            if top <= 0:
                return mcolors.Normalize(float(fin.min()), float(fin.max()) or 1)
            return mcolors.LogNorm(top / 1000, top, clip=True)
        if mode == 'full':
            lo, hi = float(fin.min()), float(fin.max())
        else:                                               # robust and symmetric: without the 1 % extremes
            lo, hi = np.percentile(fin, [1, 99])
        if mode == 'sym':
            m = max(abs(lo), abs(hi)) or 1.0
            return mcolors.TwoSlopeNorm(0.0, -m, m)
        return mcolors.Normalize(lo, hi if hi > lo else lo + 1)

    # -------------------------------------------------------------------------------------------- mouse, keys
    def _clicked(self, panel, x, y):
        if not len(self.values):
            return
        self.sel_wl = float(x)
        if panel == 0 and y is not None:
            self.sel_row = int(np.argmin(np.abs(self.values - y)))
        self.draw_again()

    def _key(self, key):
        if not len(self.values):
            return
        step = float(self.grid[1] - self.grid[0]) if len(self.grid) > 1 else 1.0
        if key == 'up':
            self.sel_row = min(self.sel_row + 1, len(self.values) - 1)
        elif key == 'down':
            self.sel_row = max(self.sel_row - 1, 0)
        elif key == 'right':
            self.sel_wl = (self.sel_wl or self.grid[0]) + step
        elif key == 'left':
            self.sel_wl = (self.sel_wl or self.grid[0]) - step
        else:
            return
        self.draw_again()

    def _hover(self, panel, x, y):
        st = self.win.st_mouse
        if x is None or not len(self.values):
            st.setText(''); return
        j = int(np.argmin(np.abs(self.grid - x)))
        if panel == 0:
            r = int(np.argmin(np.abs(self.values - y)))
            z = self.Z[r, j]
            st.setText(f'{x:.1f} nm   {self.values[r]:g}   {"" if not math.isfinite(z) else f"{z:.4g}"}')
        else:
            st.setText(f'{x:.1f} nm   {y:.4g}')

    # -------------------------------------------------------------------------------------------- export
    def export_csv(self, path):
        """The map as a table: one row per series value, one column per wavelength."""
        source, key = self.picker.state()
        label = spectra.variable_label(source, key)
        rows = [[float(v)] + [float(z) for z in row] for v, row in zip(self.values, self.Z)]
        spectra.write_table_csv(path, [label] + [f'{w:.2f}' for w in self.grid], rows)
        return len(rows)


def _edges(c):
    """Cell edges around centres c (ascending): the midpoints, and half a step beyond each end."""
    c = np.asarray(c, float)
    if len(c) == 1:
        return np.array([c[0] - 0.5, c[0] + 0.5])
    mid = (c[1:] + c[:-1]) / 2
    return np.r_[c[0] - (mid[0] - c[0]), mid, c[-1] + (c[-1] - mid[-1])]
