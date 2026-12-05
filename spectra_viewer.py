"""
spectra_viewer.py - Xpectra: UV-vis (Cary 50 etc.: .DSW, .BSW) and fluorescence (Cary Eclipse: .FBSW, .FDSW)
scans, the CSV the instruments export, and kinetics tables.

    python spectra_viewer.py [file.DSW | file.FBSW | folder ...]

Left: the open files and the spectra inside them (tick to show, double-click the colour to change it) and the details
stored with the selected spectrum. Right: the Spectra tab (overlay or stack, lambda cursor, peaks) and the Analysis tab (was Kinetics)
(absorbance at chosen wavelengths against time over the ticked spectra).
"""
import math
import os
import json
import re
import sys

import numpy as np
from matplotlib import colors as matplotlib_colors
from matplotlib import ticker
from matplotlib.text import Text
from matplotlib.collections import LineCollection
from PyQt6 import QtCore, QtGui, QtWidgets

import applog
import experiments
import graph_tools
import i18n
import cary_reader
import fitting
import series_widgets
import spectra
import theme
from map_tab import MapTab
from plotcanvas import PlotCanvas
from rangeslider import AxisRange
from series_widgets import FitControls, VariablePicker
from version import __version__

APP_NAME = 'Xpectra'
FILTER = ('Cary UV-vis and fluorescence files, tables (*.dsw *.DSW *.bsw *.BSW *.bsk *.BSK *.fbsw *.FBSW '
          '*.fdsw *.FDSW *.jws *.JWS *.csv *.CSV *.xlsx *.XLSX *.txt *.TXT *.dat *.DAT);;'
          'IR and Raman (*.sp *.SP *.asc *.ASC *.spc *.SPC *.spa *.SPA *.dx *.DX *.jdx *.JDX *.dpt *.DPT *.wdf *.WDF '
          '*.0 *.1 *.2 *.3 *.4 *.5 *.6 *.7 *.8 *.9 *.0* *.1* *.csv *.txt);;'
          'X-ray diffraction (*.xrdml *.ras *.rasx *.uxd *.brml *.xy *.xye);;Sessions (*.spvs);;All files (*)')
COLORS = ['#1F77B4', '#D62728', '#2CA02C', '#FF7F0E', '#9467BD', '#8C564B', '#E377C2', '#17BECF', '#BCBD22',
          '#7F7F7F', '#393B79', '#AD494A', '#637939', '#8C6D31', '#7B4173', '#3182BD']
MAX_LEGEND = 15                                             # more spectra than this: no legend (it would cover the plot)
PEAK_HEADER = ['Spectrum', 'Type', 'λmax (nm)', 'Value at λmax', 'Value at cursor', 'Peaks (nm)']
KINDS = (('absorbance', 'UV-vis'), ('fluorescence', 'Fluorescence'), ('cd', 'CD'), ('ht', 'HT voltage'),
         ('ir', 'IR'), ('raman', 'Raman'), ('xrd', 'X-ray'))
MAX_PANELS = 8                                              # Panel per series: at most this many panels
SERIES_MAPS = ('Blues', 'Reds', 'Greens', 'Oranges', 'Purples', 'Greys', 'YlOrBr', 'PuRd')   # a kinetics run's cells
MANY_LINES = 40                                             # more spectra than this: drawn as one collection (fast)
MAX_PEAK_LABELS = 6                                         # label the peaks of at most this many spectra
ROLE_TRACE = QtCore.Qt.ItemDataRole.UserRole


TIME_UNITS = ('min', 'h', 's')
PAPER_FIRST = '#E8930C'                                     # paper style: the first spectrum of a time series
PAPER_FIT = '#E3120B'                                       # paper style: fitted curves
PAPER_ASPECT = 0.84                                         # paper style: plot height / width (the paper's Fig. 5)
# View > Plot proportions: each plot's height / width ('auto': fill the area, PAPER_ASPECT in paper style)
ORIGIN_ASPECT = 0.81                                        # an Origin graph page (the lab's figures)
ASPECTS = (('auto', 'Automatic (Origin 0.81; paper style 0.84)'), ('fill', 'Fill the plot area'),
           ('0.81', 'Like Origin (height 0.81 × width)'), ('0.84', 'Like the paper (height 0.84 × width)'), ('0.75', '4:3 (0.75)'), ('0.667', '3:2 (0.67)'),
           ('0.5625', '16:9 (0.56)'), ('1', 'Square'), ('custom', 'Custom…'))


def paper_axes(c, invert=False, aspect=None):
    """Paper style on a drawn canvas: open axes (left and bottom; a twin keeps its right), ticks out, no grid, legends
    without a frame, Arial, a fluorescence twin dotted; invert: a 2nd derivative with its bands (minima) pointing up;
    aspect: each plot box height / width, as in the paper (the rest of the window stays empty)."""
    for t in c.fig.findobj(Text):
        t.set_fontfamily(['Arial', 'DejaVu Sans'])
    for ax in c.panels:
        if aspect:
            ax.set_box_aspect(aspect)
            if ax in c.twins:
                c.twins[ax].set_box_aspect(aspect)
        ax.tick_params(length=4, width=0.8)
        ax.grid(False)
        ax.spines['top'].set_visible(False)
        twin = c.twins.get(ax)
        ax.spines['right'].set_visible(False)
        ax.tick_params(direction='out', top=False, right=False, which='both')
        if invert and not ax.yaxis_inverted() and ax.get_label() != 'residuals':
            ax.invert_yaxis()
        if twin is not None:
            twin.spines['top'].set_visible(False)
            twin.tick_params(direction='out', which='both')
            for ln in twin.lines:
                ln.set_linestyle(':')
        for a in (ax, twin):
            leg = a.get_legend() if a is not None else None
            if leg is not None:
                leg.set_frame_on(False)


COLOR_SCHEMES = (('own', 'Each its own'), ('viridis', 'Gradient · viridis'), ('plasma', 'Gradient · plasma'),
                 ('coolwarm', 'Gradient · blue → red'), ('turbo', 'Gradient · rainbow'), ('Blues', 'Shades of blue'),
                 ('Reds', 'Shades of red'), ('Purples', 'Shades of purple'), ('Greys', 'Shades of grey'),
                 ('tab10', 'Distinct colours'))


class Fold(QtWidgets.QWidget):
    """A panel in a splitter that folds away and back: side=True, the settings on the right (an arrow strip on its
    left edge stays); otherwise a table under a plot (its title bar stays). toggled(open) when it changes."""
    toggled = QtCore.pyqtSignal(bool)

    def __init__(self, inner, title, side=False):
        super().__init__()
        self.inner, self.side, self.is_open, self._size = inner, side, True, None
        self.btn = QtWidgets.QToolButton(); self.btn.setAutoRaise(True)
        self.btn.clicked.connect(lambda: self.set_open(not self.is_open))
        if side:
            lay = QtWidgets.QHBoxLayout(self); lay.setContentsMargins(0, 0, 0, 0); lay.setSpacing(0)
            self.btn.setFixedWidth(16)
            self.btn.setSizePolicy(QtWidgets.QSizePolicy.Policy.Fixed, QtWidgets.QSizePolicy.Policy.Expanding)
            self.btn.setStyleSheet('QToolButton { border: none; border-radius: 3px; background: rgba(128, 128, 128, 40);'
                                   ' font-size: 13pt; font-weight: bold; padding: 0; }'
                                   ' QToolButton:hover { background: rgba(128, 128, 128, 90); }')   # (either theme)
            lay.addWidget(self.btn); lay.addWidget(inner, 1)
        else:
            lay = QtWidgets.QVBoxLayout(self); lay.setContentsMargins(0, 0, 0, 0); lay.setSpacing(0)
            self.btn.setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
            self.btn.setText(i18n.tr(title))
            lay.addWidget(self.btn, 0, QtCore.Qt.AlignmentFlag.AlignLeft); lay.addWidget(inner, 1)
        self.title = title
        self._look()

    def _look(self):
        A = QtCore.Qt.ArrowType
        if self.side:                                       # (a drawn arrow does not show on a tall thin button)
            self.btn.setText('›' if self.is_open else '‹')
        else:
            self.btn.setArrowType(A.DownArrow if self.is_open else A.RightArrow)
        what = i18n.tr(self.title)
        self.btn.setToolTip(f'Hide the {what.lower()} (more room for the plot)' if self.is_open else f'Show the {what.lower()}')

    def _splitter(self):
        p = self.parentWidget()
        return p if isinstance(p, QtWidgets.QSplitter) else None

    def set_open(self, on):
        if on == self.is_open:
            return
        sp = self._splitter()
        if not on and sp is not None:                       # remember its size, to come back at it
            self._size = sp.sizes()[sp.indexOf(self)]
        self.is_open = on
        self.inner.setVisible(on)
        big = QtWidgets.QWIDGETSIZE_MAX
        if self.side:
            self.setMaximumWidth(big if on else self.btn.width() + 2)
        else:
            self.setMaximumHeight(big if on else self.btn.sizeHint().height() + 2)
        if sp is not None:                                  # the room it leaves (or takes back) goes to the plot
            sizes = sp.sizes(); i = sp.indexOf(self); j = 0 if i else 1
            if on:
                want = max(self._size or 0, self.minimumSizeHint().width() if self.side else 120)
            else:
                want = self.maximumWidth() if self.side else self.maximumHeight()
            sizes[j] = max(sizes[j] + sizes[i] - want, 50); sizes[i] = want
            sp.setSizes(sizes)
        for k in range(sp.count() if sp is not None else 0):  # the handle does nothing while it is folded
            if k and (sp.widget(k) is self or sp.widget(k - 1) is self):
                sp.handle(k).setEnabled(on)
        self._look()
        self.toggled.emit(on)


class Section(QtWidgets.QWidget):
    """A fold-up group of settings: a header button (▸ / ▾) over a form of (label, widget) rows."""

    def __init__(self, title, rows, open_=True, parent=None, key=None):
        super().__init__(parent)
        v = QtWidgets.QVBoxLayout(self); v.setContentsMargins(0, 0, 0, 0); v.setSpacing(2)
        self.head = QtWidgets.QToolButton(); self.head.setText(title.replace('&', '&&')); self.head.setCheckable(True)
        self.head.setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.head.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Fixed)
        self.head.setStyleSheet('QToolButton { border: none; font-weight: bold; text-align: left; padding: 3px 0; }')
        self.body = QtWidgets.QWidget()
        f = QtWidgets.QFormLayout(self.body); f.setContentsMargins(14, 0, 0, 6); f.setSpacing(5)
        for label, w in rows:
            if label:
                f.addRow(label, w)
            else:
                f.addRow(w)
        v.addWidget(self.head); v.addWidget(self.body)
        key = key or 'panel/' + title
        saved = theme.settings().value(key)
        self.head.setChecked(open_ if saved is None else str(saved).lower() == 'true')
        self.head.toggled.connect(self._toggled)
        self.head.toggled.connect(lambda on: theme.settings().setValue(key, 'true' if on else 'false'))
        self._toggled(self.head.isChecked())

    def _toggled(self, on):
        self.head.setArrowType(QtCore.Qt.ArrowType.DownArrow if on else QtCore.Qt.ArrowType.RightArrow)
        self.body.setVisible(on)


class WavelengthTable(QtWidgets.QWidget):
    """The Analysis tab's wavelengths: a table of λ (nm) and ε (M⁻¹cm⁻¹, optional, typed) with Add / Remove.
    text() / setText('450, 520') as the old one-line field; value() / setValue([[λ, ε or None], ...]) keep the ε."""
    editingFinished = QtCore.pyqtSignal()

    def __init__(self, parent=None):
        super().__init__(parent)
        v = QtWidgets.QVBoxLayout(self); v.setContentsMargins(0, 0, 0, 0); v.setSpacing(4)
        self.table = QtWidgets.QTableWidget(0, 2)
        self.table.setHorizontalHeaderLabels(['λ (nm)', 'ε (M⁻¹cm⁻¹)'])
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.table.setToolTip('One row per wavelength: type λ, and ε if you want the concentration (As concentration).\n'
                              'ε typed at one wavelength gives the others (in grey) from the first spectrum:\n'
                              'ε(λ) = ε(λ typed) · A(λ) / A(λ typed). Type over a grey one to use your own.\n'
                              'Add rows here, with "Use in analysis" under the spectra, or the buttons below.')
        self.table.setMinimumHeight(120); self.table.setMaximumHeight(210)
        self.table.itemChanged.connect(self._changed)
        v.addWidget(self.table)
        row = QtWidgets.QHBoxLayout()
        self.entry = QtWidgets.QLineEdit(); self.entry.setPlaceholderText('λ, e.g. 450 or 420, 535')
        self.entry.returnPressed.connect(self._add_typed)
        b = QtWidgets.QPushButton('Add'); b.clicked.connect(self._add_typed)
        r = QtWidgets.QPushButton('Remove'); r.setToolTip('Remove the selected rows (or the last one)')
        r.clicked.connect(self._remove)
        row.addWidget(self.entry, 1); row.addWidget(b); row.addWidget(r)
        v.addLayout(row)
        self._quiet = False

    @staticmethod
    def _num(text):
        try:
            v = float(str(text).strip().replace(',', '.'))
        except ValueError:
            return None
        return v if v > 0 else None

    def rows(self):
        """[(λ, ε or None)] in table order, without empty or repeated λ."""
        out, seen = [], set()
        for i in range(self.table.rowCount()):
            it_w, it_e = self.table.item(i, 0), self.table.item(i, 1)
            wl = self._num(it_w.text()) if it_w else None
            if wl is None or wl in seen:
                continue
            seen.add(wl)
            typed = it_e is not None and it_e.text().strip() and not it_e.data(self.DERIVED)
            out.append((wl, self._num(it_e.text()) if typed else None))
        return out

    DERIVED = QtCore.Qt.ItemDataRole.UserRole + 1           # an ε worked out from another (set_derived), not typed

    def set_derived(self, eps, note=''):
        """Show the ε worked out for the rows without a typed one (eps: {λ: ε}), in grey; the others empty."""
        self._quiet = True
        try:
            for i in range(self.table.rowCount()):
                it_w, it_e = self.table.item(i, 0), self.table.item(i, 1)
                if it_e is None:
                    it_e = QtWidgets.QTableWidgetItem(''); self.table.setItem(i, 1, it_e)
                if it_e.text().strip() and not it_e.data(self.DERIVED):
                    continue                                # typed: kept
                v = eps.get(self._num(it_w.text()) if it_w else None)
                it_e.setText('' if v is None else f'{v:.0f}' if abs(v) >= 100 else f'{v:.3g}')
                it_e.setData(self.DERIVED, v is not None)
                it_e.setForeground(QtGui.QBrush(QtGui.QColor(theme.T['muted'])) if v is not None else QtGui.QBrush())
                f = it_e.font(); f.setItalic(v is not None); it_e.setFont(f)
                it_e.setToolTip(note if v is not None else '')
        finally:
            self._quiet = False

    def derived_at(self, wl):
        for i in range(self.table.rowCount()):
            it_w, it_e = self.table.item(i, 0), self.table.item(i, 1)
            if it_w and it_e and it_e.data(self.DERIVED) and self._num(it_w.text()) == wl:
                return self._num(it_e.text())
        return None

    def wavelengths(self):
        return [wl for wl, _e in self.rows()]

    def eps_at(self, wl):
        return next((e for w, e in self.rows() if abs(w - wl) < 1e-9), None)

    def add(self, wl, eps=None, emit=True):
        if any(abs(w - wl) < 1e-9 for w in self.wavelengths()):
            return
        self._quiet = True
        i = self.table.rowCount(); self.table.insertRow(i)
        self.table.setItem(i, 0, QtWidgets.QTableWidgetItem(f'{wl:g}'))
        self.table.setItem(i, 1, QtWidgets.QTableWidgetItem('' if eps is None else f'{eps:g}'))
        self._quiet = False
        if emit:
            self.editingFinished.emit()

    def _add_typed(self):
        for part in re.split(r'[;\s]+|,\s+', self.entry.text().strip()):
            wl = self._num(part)
            if wl is not None:
                self.add(wl, emit=False)
        self.entry.clear()
        self.editingFinished.emit()

    def _remove(self):
        rows = sorted({i.row() for i in self.table.selectedIndexes()}, reverse=True) or [self.table.rowCount() - 1]
        for i in rows:
            if i >= 0:
                self.table.removeRow(i)
        self.editingFinished.emit()

    def _changed(self, item=None):
        if not self._quiet:
            if item is not None and item.column() == 1 and item.data(self.DERIVED):   # typed over a worked-out ε
                self._quiet = True
                item.setData(self.DERIVED, False); item.setForeground(QtGui.QBrush())
                f = item.font(); f.setItalic(False); item.setFont(f); item.setToolTip('')
                self._quiet = False
            self.editingFinished.emit()

    def clear(self):
        self.table.setRowCount(0)

    # the old one-line field's interface (sessions, tests, "Use in analysis")
    def text(self):
        return ', '.join(f'{w:g}' for w in self.wavelengths())

    def setText(self, text):
        eps = dict(self.rows())
        self.setValue([[wl, eps.get(wl)] for wl in
                       (self._num(p) for p in re.split(r'[;\s]+|,\s+', str(text).strip())) if wl is not None])

    def value(self):
        return [[w, e] for w, e in self.rows()]

    def setValue(self, rows):
        if isinstance(rows, str):
            self.setText(rows); return
        self._quiet = True
        self.table.setRowCount(0)
        self._quiet = False
        for r in rows or []:
            wl, eps = (r[0], r[1] if len(r) > 1 else None) if isinstance(r, (list, tuple)) else (r, None)
            wl = self._num(wl)
            if wl is not None:
                self.add(wl, self._num(eps) if eps not in (None, '') else None, emit=False)
        self.editingFinished.emit()


class FontBox(QtWidgets.QComboBox):
    """The fonts installed (the usual journal ones first); keeps the name chosen even where it is not installed."""
    FIRST = ('Arial', 'Helvetica', 'Calibri', 'Times New Roman', 'Cambria', 'Segoe UI', 'DejaVu Sans')

    def __init__(self, parent=None):
        super().__init__(parent)
        installed = QtGui.QFontDatabase.families()
        self.addItems([f for f in self.FIRST if f in installed] or ['Arial'])
        self.insertSeparator(self.count())
        self.addItems([f for f in installed if f not in self.FIRST and not f.startswith('@')])
        self.setMaxVisibleItems(20)

    def family(self):
        return self.currentText()

    def set_family(self, name):
        i = self.findText(name)
        if i < 0:
            self.insertItem(0, name); i = 0
        self.setCurrentIndex(i)


class CommaFormatter(ticker.ScalarFormatter):
    """Axis numbers with a decimal comma: 0,5 (the offset / exponent text too)."""

    def format_ticks(self, values):
        return [s.replace('.', ',') for s in super().format_ticks(values)]

    def __call__(self, x, pos=None):
        return super().__call__(x, pos).replace('.', ',')

    def get_offset(self):
        return super().get_offset().replace('.', ',')


ENERGY = {'ev': (1239.84193, 'Energy (eV)'), 'cm': (1e7, 'Wavenumber (cm⁻¹)'), 'kk': (1e4, 'Wavenumber (10³ cm⁻¹)')}


def energy_axis(c, unit):
    """A second x axis on top of the top panel(s) (each panel side by side), in energy or wavenumber: k / λ."""
    k, label = ENERGY[unit]

    def conv(v):
        v = np.asarray(v, float)
        with np.errstate(divide='ignore', invalid='ignore'):
            return np.where(np.abs(v) > 1e-9, k / np.where(np.abs(v) > 1e-9, v, 1.0), k / 1e-9)
    for ax in (c.panels if c.side else c.panels[:1]):
        if ax.get_xscale() != 'linear':
            continue
        top = ax.secondary_xaxis('top', functions=(conv, conv))
        top.set_xlabel(label)
        top.set_gid('energy')
        ax.spines['top'].set_visible(True)
        fg = theme.T['fig_fg']
        top.tick_params(colors=fg, which='both'); top.xaxis.label.set_color(fg)
        top.spines['top'].set_color(fg)


def fit_legend(c, ax, leg, size, smallest=5.0):
    """A legend larger than its graph (many spectra, long names, panels side by side): its text smaller until it fits,
    down to `smallest` pt; size (the Legend size) is the largest it gets. It never takes room from the graph: the
    layout leaves it out (else a long legend squeezes the plot to a strip)."""
    leg.set_in_layout(False)
    try:
        r = c.fig.canvas.get_renderer()
        box, lb = ax.get_window_extent(r), leg.get_window_extent(r)
    except Exception:                                       # (no renderer yet)
        return
    if lb.width <= 0 or lb.height <= 0:
        return
    f = min(1.0, 0.9 * box.width / lb.width, 0.9 * box.height / lb.height)
    if f < 1:
        for t in leg.get_texts():
            t.set_fontsize(max(smallest, size * f))


def text_axes(c, st):
    """Text & axes on a drawn canvas: font and sizes of everything, frame, tick direction, minor ticks, grid and the
    decimal comma (st: MainWindow.text_style())."""
    fam = [st['font'], 'DejaVu Sans']
    for t in c.fig.findobj(Text):
        t.set_fontfamily(fam)
    for ax in c.panels:
        twin = c.twins.get(ax)
        for a in (ax, twin):
            if a is None:
                continue
            a.tick_params(labelsize=st['tick'], direction=st['ticks'], which='both')
            for child in a.child_axes:                      # the energy axis on top
                child.tick_params(labelsize=st['tick'], direction=st['ticks'], which='both')
                child.xaxis.label.set_size(st['label'])
            a.xaxis.label.set_size(st['label']); a.yaxis.label.set_size(st['label']); a.title.set_size(st['label'] + 1)
            for t in a.texts:                               # panel names, peak labels: with the numbers
                if t.get_gid() != 'annot':
                    t.set_fontsize(st['tick'] * 0.9)
            if st['minor']:
                a.minorticks_on()
            else:
                a.minorticks_off()
            if st['comma']:
                for axis in (a.xaxis, a.yaxis):
                    if axis.get_scale() == 'linear' and isinstance(axis.get_major_formatter(), ticker.ScalarFormatter):
                        axis.set_major_formatter(CommaFormatter())
            leg = a.get_legend()
            if leg is not None:
                for t in leg.get_texts():
                    t.set_fontsize(st['legend'])
                fit_legend(c, ax, leg, st['legend'])
        open_ = st['frame'] == 'open'
        ax.spines['top'].set_visible(not open_)
        ax.spines['right'].set_visible(not open_ and twin is None)
        ax.tick_params(top=False, right=False, which='both')   # ticks left and bottom, also in a full box (as Origin)
        if twin is not None:
            twin.spines['top'].set_visible(not open_)
        if not st['grid']:
            ax.grid(False)
        elif not any(gl.get_visible() for gl in ax.get_xgridlines()):
            ax.grid(True, color=theme.T['fig_grid'], lw=0.6)


def set_aspect(c, aspect):
    """Each panel of a canvas (and its right-hand axis) at height / width = aspect; None: filling the area."""
    for ax in c.panels:
        for a in (ax, c.twins.get(ax)):
            if a is not None:
                a.set_box_aspect(aspect)
                a.set_anchor('W' if aspect else 'C')       # beside the Abs slider; the spare width on the right


def natural_key(s):
    """'t10min' after 't9min' (numbers compared as numbers)."""
    return [int(p) if p.isdigit() else p.lower() for p in re.split(r'(\d+)', s)]


def swatch(color, size=12):
    pm = QtGui.QPixmap(size, size)
    pm.fill(QtCore.Qt.GlobalColor.transparent)
    p = QtGui.QPainter(pm); p.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
    p.setBrush(QtGui.QColor(color)); p.setPen(QtCore.Qt.PenStyle.NoPen)
    p.drawRoundedRect(QtCore.QRectF(1, 1, size - 2, size - 2), 3, 3)
    p.end()
    return QtGui.QIcon(pm)


def card(title=None):
    """A themed panel (theme.py styles #pdaCard / #pdaH) with a vertical layout; returns (widget, layout)."""
    w = QtWidgets.QWidget(); w.setObjectName('pdaCard')
    w.setAttribute(QtCore.Qt.WidgetAttribute.WA_StyledBackground, True)
    lay = QtWidgets.QVBoxLayout(w); lay.setContentsMargins(10, 8, 10, 10); lay.setSpacing(6)
    if title:
        h = QtWidgets.QLabel(title); h.setObjectName('pdaH'); lay.addWidget(h)
    return w, lay


def spin(lo, hi, val, step=1.0, dec=1, suffix='', width=78):
    s = QtWidgets.QDoubleSpinBox(); s.setDecimals(dec); s.setRange(lo, hi); s.setValue(val); s.setSingleStep(step)
    if suffix:
        s.setSuffix(suffix)
    s.setKeyboardTracking(False); s.setFixedWidth(width)
    return s


class MainWindow(graph_tools.GraphTools, experiments.ExperimentTabs, QtWidgets.QMainWindow):
    _paper_override = None                                  # the figure editor's paper style

    def __init__(self, paths=()):
        super().__init__()
        theme.register_window(self)
        self.setAcceptDrops(True)
        self.setWindowTitle(f'{APP_NAME} {__version__}')       # which copy is running
        if not theme.restore_geometry(self, 'viewer'):
            self.resize(1400, 880)
        self.files = []                                     # CaryFile, in the order of the list
        self.colors = {}                                    # id(trace) -> colour
        self.cursor_wl = None                               # the lambda cursor (nm), None = not placed
        self._next_color = 0
        self._building = False
        self.init_graph()
        self.init_experiments()
        self._actions(); self._menu(); self._toolbar(); self._statusbar()
        self._build()
        self.connect_plots()
        self.name_x_axis()
        for box in self.findChildren(QtWidgets.QComboBox):  # a long entry (or file name) must not widen the window
            box.setSizeAdjustPolicy(QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
            box.setMinimumContentsLength(max(box.minimumContentsLength(), 9))
            box.view().setMinimumWidth(box.view().sizeHintForColumn(0) + 28)
        for label in (self.k_note, self.map_tab.note, self.map_tab.info):   # nor a long note
            label.setWordWrap(True)
        self._set_custom_text(); self._sync_aspect_combo()
        theme.listeners.append(self._retheme)
        self._load_settings()
        if paths:
            self.open_paths(paths)
        self.redraw()
        if i18n.language() != 'en':
            i18n.apply(self)

    # ------------------------------------------------------------------------------------------ actions, menu, toolbar
    def _actions(self):
        spec = dict(
            open=('&Open files…', 'open', QtGui.QKeySequence.StandardKey.Open, 'Add Cary .DSW / .BSW / .csv files (Ctrl+O)',
                  self.open_dialog),
            folder=('Open &folder…', 'browse', 'Ctrl+Shift+O', 'Add every .DSW file of a folder (Ctrl+Shift+O)',
                    self.open_folder_dialog),
            prev=('&Previous file in the folder', 'prev', 'Ctrl+PgUp',
                  'Replace the selected file with the previous file of its folder (Ctrl+PgUp)', lambda: self.neighbour(-1)),
            next=('&Next file in the folder', 'next', 'Ctrl+PgDown',
                  'Replace the selected file with the next file of its folder (Ctrl+PgDn)', lambda: self.neighbour(1)),
            export=('&Export CSV…', 'export', 'Ctrl+E',
                    'Export what the open tab shows: the ticked spectra, or the kinetics table (Ctrl+E)', self.export_csv),
            figure=('&Save figure…', 'figure', 'Ctrl+S', 'Save the plot of the open tab as PNG / SVG / PDF (Ctrl+S)',
                    self.save_figure),
            kinetics=('&Analysis', 'kinetics', 'Ctrl+K', 'The value at chosen wavelengths against time, pH, ... (Ctrl+K)',
                      lambda: self.tabs.setCurrentIndex(1 if self.tabs.currentIndex() != 1 else 0)),
            map=('&Map', 'figure', 'Ctrl+M', 'The spectra of a series as a heat map (Ctrl+M)',
                 lambda: self.tabs.setCurrentIndex(2 if self.tabs.currentIndex() != 2 else 0)),
            theme=('Switch light / dark', 'theme', 'Ctrl+Shift+L', 'Switch between the light and the dark theme (Ctrl+Shift+L)',
                   self.toggle_theme),
            reset=('&Reset zoom', None, 'F', 'Show the whole range again, y automatic (F)', self.reset_zoom),
            help=('&About / how to use', 'help', 'F1', 'How to use the program (F1)', self.show_help),
        )
        self.acts = {}
        for key, (text, ic, sc, tip, slot) in spec.items():
            a = QtGui.QAction(text, self)
            if sc:
                a.setShortcut(QtGui.QKeySequence(sc))
            if tip:
                a.setToolTip(tip); a.setStatusTip(tip)
            a.icon_name = ic
            a.triggered.connect(slot)
            self.acts[key] = a
        self._set_icons()

    def _set_icons(self):
        import icons
        for a in self.acts.values():
            if a.icon_name:
                a.setIcon(icons.icon(a.icon_name))

    def _menu(self):
        A = self.acts
        m = self.menuBar().addMenu('&File')
        m.addAction(A['open']); m.addAction(A['folder'])
        self.recent_menu = m.addMenu('Open &recent')
        self.recent_menu.aboutToShow.connect(self._fill_recent)
        m.addSeparator()
        a = m.addAction('Open a &session…'); a.triggered.connect(self.open_session)
        a = m.addAction('&Save the session…'); a.triggered.connect(self.save_session)
        m.addSeparator()
        a = m.addAction('&Close the selected file'); a.setShortcut('Ctrl+W'); a.triggered.connect(self.close_selected)
        a = m.addAction('Close &all'); a.triggered.connect(self.close_all)
        m.addSeparator()
        m.addAction(A['export'])
        a = m.addAction('Export the &peaks table…'); a.triggered.connect(self.export_peaks)
        a = m.addAction('Export the &analysis table…'); a.triggered.connect(self.export_kinetics)
        a = m.addAction('Export each &series to its own CSV…'); a.triggered.connect(self.export_series)
        a = m.addAction('Export the &map…'); a.triggered.connect(self.export_map)
        a = m.addAction('Export the fit &results…'); a.triggered.connect(self.export_fits)
        a = m.addAction('Send to the lab &notebook…'); a.setToolTip('Upload the open files to their samples in the lab notebook')
        a.triggered.connect(lambda: __import__('notebook_client').send_files(self, list(dict.fromkeys(f.path for f in self.files)), 'Xpectra', 'spectrum'))
        m.addAction(A['figure'])
        a = m.addAction("Save the Map's &series plot…"); a.triggered.connect(self.save_series_figure)
        a = m.addAction('Figure for &publication…'); a.setShortcut('Ctrl+Shift+S'); a.triggered.connect(self.open_figure_editor)
        jm = m.addMenu('Save for a &journal')
        jm.setToolTipsVisible(True)
        for col, text in (('single', '&Single column'), ('1.5', '&1.5 column'), ('double', '&Double column')):
            a = jm.addAction(text); a.triggered.connect(lambda _=False, col=col: self.save_for_journal(col))
            a.setToolTip('The plot of the open tab at that width, for the journal last chosen in the figure editor')
        a = m.addAction('&Report (PDF or Excel)…'); a.triggered.connect(self.save_report)
        m.addSeparator()
        a = m.addAction('E&xit'); a.setShortcut(QtGui.QKeySequence.StandardKey.Quit); a.triggered.connect(self.close)
        nm = self.menuBar().addMenu('&Navigate')
        for label, key, d in (('Move the λ cursor left', 'Ctrl+Left', -1), ('Move the λ cursor right', 'Ctrl+Right', 1)):
            a = nm.addAction(label); a.setShortcut(key); a.triggered.connect(lambda _c=False, d=d: self.step_cursor(d))
        nm.addAction(A['reset'])
        nm.addSeparator(); nm.addAction(A['prev']); nm.addAction(A['next'])
        nm.addSeparator()
        for label, key, d in (('&Previous series', 'Ctrl+PgUp', -1), ('Next &series', 'Ctrl+PgDown', 1)):
            a = nm.addAction(label); a.setShortcut(key); a.triggered.connect(lambda _c=False, d=d: self.step_series(d))
        vm = self.menuBar().addMenu('&View')
        self.theme_menu = theme.add_menu(self, vm)
        vm.addAction(A['theme'])
        self.paper_act = vm.addAction('&Paper-style plots'); self.paper_act.setCheckable(True)
        self.paper_act.setToolTip('Plots like a journal figure: open axes, ticks out, no grid; a time series grey '
                                  '(light to black) with the first spectrum orange and arrows at the bands that rise '
                                  'and fall; kinetics as markers with red fits')
        self.paper_act.setChecked(str(theme.settings().value('paper_style', 'false')).lower() == 'true')
        self.paper_act.toggled.connect(self._paper_toggled)
        self.fold_acts = {}
        for kind, text, key in (('side', 'Settings &panel on the right', 'Ctrl+Alt+P'),
                                ('bottom', '&Tables under the plots', 'Ctrl+Alt+T')):
            a = vm.addAction(text); a.setCheckable(True); a.setShortcut(key)
            a.setChecked(str(theme.settings().value(f'panels/{kind}', 'true')).lower() == 'true')
            a.setToolTip('Untick to fold it away for a bigger plot (or click the arrow at its edge)')
            a.toggled.connect(lambda on, kind=kind: self.set_folds(kind, on))
            self.fold_acts[kind] = a
        pm = vm.addMenu('Plot &proportions')
        pm.setToolTip('The shape of the Spectra plot (the Analysis tab has its own): fill the area, or a fixed height / width')
        self.aspect_group = QtGui.QActionGroup(self)
        saved = str(theme.settings().value('plot_aspect', 'auto'))
        self.aspect_acts = {}
        for key, text in ASPECTS:
            a = pm.addAction(text); a.setCheckable(True); a.setData(key)
            self.aspect_group.addAction(a); self.aspect_acts[key] = a
            a.triggered.connect(lambda _c=False, k=key: self.set_aspect(k))
        self._custom_aspect = 0.81
        try:
            v = float(saved)
            if not any(k == saved for k, _t in ASPECTS):
                self._custom_aspect = v; saved = 'custom'
        except ValueError:
            pass
        self.aspect_acts.get(saved, self.aspect_acts['auto']).setChecked(True)
        self._set_custom_text()
        vm.addAction(A['kinetics']); vm.addAction(A['map'])
        vm.addSeparator()
        i18n.add_menu(self, vm)
        self.graph_menus()
        am = self.menuBar().addMenu('&Analysis')
        a = am.addAction('&Bands of the selected spectrum…'); a.triggered.connect(lambda: self.open_bands())
        a = am.addAction('&Components (SVD) of the map…'); a.triggered.connect(lambda: self._on_map(self.map_tab.open_svd))
        a = am.addAction('&pKa of the map (whole spectrum)…'); a.triggered.connect(lambda: self._on_map(self.map_tab.open_pka))
        a = am.addAction('&Global kinetics of the map (whole spectrum)…')
        a.triggered.connect(lambda: self._on_map(self.map_tab.open_global))
        a = am.addAction('&Arrhenius / Eyring of the analysis fits…'); a.triggered.connect(self.open_arrhenius)
        a = am.addAction('Rate against c&oncentration…'); a.triggered.connect(self.open_rate)
        a = am.addAction('Compare the fit &models…'); a.triggered.connect(self.open_compare)
        am.addSeparator()
        a = am.addAction('&Integrate the ticked spectra…'); a.triggered.connect(self.open_integrate)
        a = am.addAction('Batc&h: a whole folder…'); a.triggered.connect(lambda: graph_tools.BatchDialog(self).exec())
        am.addSeparator()
        a = am.addAction('Fluorescence &quantum yield…'); a.triggered.connect(self.open_quantum_yield)
        a = am.addAction('&Stokes shift (absorption vs emission)…'); a.triggered.connect(self.open_stokes)
        a = am.addAction('&Excitation-emission map (EEM)'); a.triggered.connect(self.show_eem)
        h = self.menuBar().addMenu('&Help')
        h.addAction(A['help'])
        a = h.addAction('Open the &log folder'); a.triggered.connect(
            lambda: QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(applog.LOG_DIR)))

    def _toolbar(self):
        A = self.acts
        tb = self.addToolBar('Main')
        tb.setObjectName('main_toolbar')
        tb.setMovable(False); tb.setFloatable(False)
        tb.setIconSize(QtCore.QSize(18, 18))
        tb.setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        tb.toggleViewAction().setVisible(False)
        short = dict(open='Open', folder='Folder', export='Export CSV', figure='Save figure', kinetics='Analysis', map='Map')
        icon_only = ('prev', 'next', 'theme', 'help')
        for key in ('open', 'folder', 'prev', 'next', None, 'export', 'figure', None, 'kinetics', 'map', 'stretch', 'theme',
                    'help'):
            if key is None:
                tb.addSeparator(); continue
            if key == 'stretch':
                sp = QtWidgets.QWidget(); sp.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding,
                                                           QtWidgets.QSizePolicy.Policy.Preferred)
                tb.addWidget(sp); continue
            if key in short:
                A[key].setIconText(short[key])
            tb.addAction(A[key])
            if key in icon_only:
                tb.widgetForAction(A[key]).setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonIconOnly)

    def _statusbar(self):
        sb = self.statusBar()
        sb.setSizeGripEnabled(False)
        self.st_files = QtWidgets.QLabel(); sb.addPermanentWidget(self.st_files)
        self.st_cursor = QtWidgets.QLabel(); self.st_cursor.setToolTip('λ cursor (click the spectra plot to move it)')
        sb.addPermanentWidget(self.st_cursor)
        self.st_mouse = QtWidgets.QLabel(); self.st_mouse.setToolTip('Mouse position on the plot')
        sb.addPermanentWidget(self.st_mouse)

    # ------------------------------------------------------------------------------------------ layout
    def showEvent(self, e):
        super().showEvent(e)
        if not getattr(self, '_fitted', False):
            self._fitted = True
            self.fit_to_screen()

    def fit_to_screen(self):
        """The whole window on the screen it opens on (a saved or default size may be larger than this one)."""
        screen = self.screen() or QtWidgets.QApplication.primaryScreen()
        if screen is None or self.isMaximized():
            return
        a = screen.availableGeometry()
        frame = self.frameGeometry().size() - self.size()    # title bar and borders
        w, h = min(self.width(), a.width() - frame.width()), min(self.height(), a.height() - frame.height())
        self.resize(w, h)
        x = min(max(self.x(), a.x()), a.right() - w - frame.width())
        y = min(max(self.y(), a.y()), a.bottom() - h - frame.height())
        self.move(max(x, a.x()), max(y, a.y()))

    def _build(self):
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        split.setChildrenCollapsible(False)
        page = QtWidgets.QWidget(); outer = QtWidgets.QVBoxLayout(page); outer.setContentsMargins(10, 10, 10, 10)
        outer.addWidget(split)
        self.setCentralWidget(page)

        # left: files + details
        left = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical); left.setChildrenCollapsible(False)
        w, lay = card('Spectra')
        self.tree = QtWidgets.QTreeWidget()
        self.tree.setHeaderHidden(True)
        self.tree.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection)
        self.tree.setContextMenuPolicy(QtCore.Qt.ContextMenuPolicy.CustomContextMenu)
        self.tree.customContextMenuRequested.connect(self._tree_menu)
        self.tree.itemChanged.connect(self._item_changed)
        self.tree.currentItemChanged.connect(lambda *_: self._show_details())
        self.tree.itemDoubleClicked.connect(self._item_double_clicked)
        lay.addWidget(self.tree, 1)
        # the files that could not be opened: a note under the list, not a window to close
        self.broken = []
        self.broken_note = QtWidgets.QLabel()
        self.broken_note.setWordWrap(True); self.broken_note.setVisible(False)
        self.broken_note.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        self.broken_note.setStyleSheet('QLabel { color: #b35900; padding: 2px 4px; }')
        b_x = QtWidgets.QToolButton(); b_x.setText('×'); b_x.setAutoRaise(True); b_x.setToolTip('Hide this note')
        b_x.clicked.connect(lambda: self.show_broken([]))
        self.broken_row = QtWidgets.QWidget(); h_ = QtWidgets.QHBoxLayout(self.broken_row); h_.setContentsMargins(0, 0, 0, 0)
        h_.addWidget(self.broken_note, 1); h_.addWidget(b_x, 0, QtCore.Qt.AlignmentFlag.AlignTop)
        self.broken_row.setVisible(False)
        lay.addWidget(self.broken_row)
        row = QtWidgets.QHBoxLayout()
        for text, tip, fn in (('All', 'Tick every spectrum', lambda: self.tick_all(True)),
                              ('None', 'Untick every spectrum', lambda: self.tick_all(False)),
                              ('Only selected', 'Tick the selected spectra, untick the rest', self.tick_selected),
                              ('Close', 'Close the selected files (Ctrl+W)', self.close_selected)):
            b = QtWidgets.QPushButton(text); b.setToolTip(tip); b.clicked.connect(fn); row.addWidget(b)
        for arrow, d, tip in ((QtCore.Qt.ArrowType.UpArrow, -1, 'Move the selected files up (Alt+Up)'),
                              (QtCore.Qt.ArrowType.DownArrow, 1, 'Move the selected files down (Alt+Down)')):
            b = QtWidgets.QToolButton(); b.setArrowType(arrow); b.setToolTip(tip)   # the order of the plots and legends
            b.clicked.connect(lambda _=False, d=d: self.move_files(d)); row.addWidget(b)
        for key, d in (('Alt+Up', -1), ('Alt+Down', 1)):
            sc = QtGui.QShortcut(QtGui.QKeySequence(key), self.tree)
            sc.activated.connect(lambda d=d: self.move_files(d))
        lay.addLayout(row)
        self.hide_blanks = QtWidgets.QCheckBox('Hide the cell blanks')
        self.hide_blanks.setToolTip('Leave the cell blanks (Cell1 Blank, …) out of plots and tables')
        self.hide_blanks.setChecked(True)
        self.hide_blanks.toggled.connect(lambda *_: self.redraw())
        lay.addWidget(self.hide_blanks)
        left.addWidget(w)
        w, lay = card('Details')
        self.details = QtWidgets.QPlainTextEdit(); self.details.setReadOnly(True)
        self.details.setLineWrapMode(QtWidgets.QPlainTextEdit.LineWrapMode.NoWrap)
        self.details.setPlaceholderText('Select a spectrum to see what the instrument stored with it.')
        lay.addWidget(self.details)
        left.addWidget(w)
        left.setSizes([520, 300])
        split.addWidget(left)

        # right: tabs
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.addTab(self._spectra_tab(), 'Spectra')
        self.tabs.addTab(self._kinetics_tab(), 'Analysis')
        self.map_tab = MapTab(self)
        self.tabs.addTab(self.map_tab, 'Map')
        self.tabs.currentChanged.connect(lambda *_: (self._place_text_section(), self.redraw()))
        for kind, folds in self._folds().items():           # folded as they were left
            for f in folds:
                f.toggled.connect(lambda on, kind=kind: self.set_folds(kind, on))
            if not self.fold_acts[kind].isChecked():
                self.set_folds(kind, False)
        var_group, fit_group = series_widgets.groups()
        var_group.changed.connect(self.redraw); fit_group.changed.connect(self.redraw)
        right = QtWidgets.QWidget(); rv = QtWidgets.QVBoxLayout(right); rv.setContentsMargins(0, 0, 0, 0); rv.setSpacing(2)
        rv.addWidget(self.experiment_bar()); rv.addWidget(self.tabs, 1)
        split.addWidget(right)
        split.setStretchFactor(0, 0); split.setStretchFactor(1, 1)
        split.setSizes([360, 1040])

    def _spectra_tab(self):
        page = QtWidgets.QWidget(); v = QtWidgets.QVBoxLayout(page); v.setContentsMargins(8, 8, 8, 8)
        # display options
        bar = QtWidgets.QWidget(); bar.setObjectName('pdaNav')
        bar.setAttribute(QtCore.Qt.WidgetAttribute.WA_StyledBackground, True)
        g = QtWidgets.QGridLayout(bar); g.setContentsMargins(8, 6, 8, 6); g.setHorizontalSpacing(8)
        self.mode = QtWidgets.QComboBox(); self.mode.addItems(['Overlay', 'Normalize', 'Stack'])
        self.mode.setToolTip('Overlay: every spectrum on its own scale.\n'
                             'Normalize: each divided by its maximum in the normalise range.\n'
                             'Stack: each on its own level above the one before (as in LC viewer).')
        self.offset = spin(0.05, 5, 1.1, 0.1, 2, ' ×', 72)
        self.offset.setToolTip('Stack spacing, in heights of the tallest spectrum of its panel (1.1 = no overlap;\n'
                               'smaller values make a waterfall)')
        self.layout_mode = QtWidgets.QComboBox(); self.layout_mode.addItems(['Panels', 'One plot', 'Panel per series', 'Abs + Ex + Em'])
        self.layout_mode.setToolTip('When UV-vis and fluorescence spectra are both ticked:\n'
                                    'Panels: absorbance above, fluorescence below, on one wavelength axis.\n'
                                    'One plot: together, fluorescence on a right-hand axis (Normalize: one scale; Stack: a panel each).\n'
                                    'Panel per series: each series in its own panel - the cells of a kinetics run, or\n'
                                    'reacao / controle - on one wavelength axis.\n'
                                    'Abs + Ex + Em: all normalised on one plot: absorption black, excitation a grey\n'
                                    'fill, emission orange.')
        # corrections of IR, Raman and X-ray spectra (the section shows on those tabs)
        self.ir_y = QtWidgets.QComboBox()
        for k_, t_ in (('', 'As measured'), ('abs', 'Absorbance'), ('trans', 'Transmittance (%)')):
            self.ir_y.addItem(t_, k_)
        self.ir_y.setToolTip('IR: A = 2 − log₁₀(%T). Absorbance is proportional to concentration; %T is not')
        self.atr_on = QtWidgets.QCheckBox('ATR correction')
        self.atr_on.setToolTip('IR by ATR: A × wavenumber / 1000, because the beam goes deeper at long wavelength, which makes\n'
                               'low-wavenumber bands look too strong. A simple correction: it ignores the change of refractive index.')
        self.spikes_on = QtWidgets.QCheckBox('Remove spikes (cosmic rays)')
        self.spikes_on.setToolTip('Sudden narrow spikes (1-3 points), mostly in Raman, are replaced by a line. Check that a very\n'
                                  'sharp real band has not gone: compare with this off.')
        self.bg_mode = QtWidgets.QComboBox()
        for k_, t_ in spectra.BACKGROUNDS:
            self.bg_mode.addItem(t_, k_)
        self.bg_mode.setToolTip('Rubber band: a line stretched under the spectrum (IR).\n'
                                'Asymmetric least squares: a smooth curve under the peaks (Raman: fluorescence background).\n'
                                'SNIP: clips the peaks away (X-ray).')
        self.bg_width = QtWidgets.QSpinBox(); self.bg_width.setRange(5, 2000); self.bg_width.setValue(100); self.bg_width.setSuffix(' pts')
        self.bg_width.setToolTip('Asymmetric least squares and SNIP: wider than the broadest band, in points; too narrow eats the bands')
        self.ka2_on = QtWidgets.QCheckBox('Strip Cu Kα₂')
        self.ka2_on.setToolTip('X-ray with a copper tube: removes the Kα₂ doublet (Rachinger, Kα₂/Kα₁ = 0.5). Subtract the background\n'
                               'too. Only for Cu radiation with Kα₂ present.')
        for wdg in (self.ir_y, self.bg_mode):
            wdg.currentIndexChanged.connect(lambda *_: self.redraw())
        for wdg in (self.atr_on, self.spikes_on, self.ka2_on):
            wdg.toggled.connect(lambda *_: self.redraw())
        self.bg_width.valueChanged.connect(lambda *_: self.redraw())
        self.cd_unit = QtWidgets.QComboBox()
        for k_, t_ in spectra.CD_UNITS:
            self.cd_unit.addItem(t_, k_)
        self.cd_unit.setToolTip('CD per concentration: Δε = θ(mdeg) / (32982 · c · l); [θ] = θ(mdeg) / (10 · c · l) in\n'
                                'deg cm² dmol⁻¹; per residue: [θ] / the number of residues. Type c (and l) beside it.')
        self.cd_conc = spin(0, 1e6, 0, 1, 2, ' µM', 100)
        self.cd_conc.setSpecialValueText('c: type it'); self.cd_conc.setToolTip('The concentration of the CD sample (µM)')
        self.cd_path = spin(0.001, 10, 1.0, 0.1, 3, ' cm', 88); self.cd_path.setToolTip('The path length of the CD cell')
        self.cd_res = QtWidgets.QSpinBox(); self.cd_res.setRange(1, 100000); self.cd_res.setValue(1)
        self.cd_res.setToolTip('Residues (peptide bonds) of the protein / peptide, for [θ] per residue')
        for w_ in (self.cd_unit, self.cd_conc, self.cd_path, self.cd_res):
            sig = w_.currentIndexChanged if isinstance(w_, QtWidgets.QComboBox) else w_.valueChanged
            sig.connect(lambda *_: (self._cd_fields(), self.redraw()))
        self.ht_limit = spin(100, 1200, 800, 25, 0, ' V', 90)
        self.ht_limit.setToolTip('CD: readings where the detector voltage (HT) is above this are masked (with Mask cutoff /\n'
                                 'scatter): too little light reaches it, so the signal is noise or an artefact. Check the\n'
                                 "limit in your instrument's manual; tick the file's HT channel to see it.")
        self.ht_limit.valueChanged.connect(lambda *_: self.redraw())
        self.d2_panel = QtWidgets.QCheckBox('2nd derivative panel beside')
        self.d2_panel.setToolTip('The 2nd derivative of the same spectra beside them (Savitzky-Golay, the window and order\n'
                                 'of Smoothing & derivative), on the same wavelength axis')
        self.d2_panel.toggled.connect(lambda *_: self.redraw())
        self.sm_method = QtWidgets.QComboBox()
        for k, t in spectra.SMOOTHING:
            self.sm_method.addItem(t, k)
        self.sm_method.setToolTip('Savitzky-Golay: a polynomial fitted in a moving window (keeps band shapes).\n'
                                  'Moving average: the mean of the window. Gaussian: a weighted mean of width σ.')
        self.sm_window = QtWidgets.QSpinBox(); self.sm_window.setRange(3, 201); self.sm_window.setSingleStep(2)
        self.sm_window.setValue(11); self.sm_window.setSuffix(' pts'); self.sm_window.setFixedWidth(80)
        self.sm_window.setToolTip('Window in points (odd; about 1 nm each): Savitzky-Golay, moving average and the\n'
                                  'Savitzky-Golay derivative. Wider = smoother, but narrow bands flatten.')
        self.sm_poly = QtWidgets.QSpinBox(); self.sm_poly.setRange(1, 6); self.sm_poly.setValue(2); self.sm_poly.setFixedWidth(52)
        self.sm_poly.setToolTip('Savitzky-Golay polynomial order (2-4 usual; at least the derivative order)')
        self.sm_sigma = spin(0.2, 50, 2.0, 0.5, 1, ' nm', 80)
        self.sm_sigma.setToolTip('Gaussian smoothing width σ (nm)')
        self.deriv = QtWidgets.QComboBox(); self.deriv.addItems(['None', '1st derivative', '2nd derivative'])
        self.deriv.setToolTip('dy/dλ or d²y/dλ² of every spectrum (after the smoothing). On a 2nd derivative the bands\n'
                              'are minima: they are what the peak marks and λmax show.')
        self.deriv_method = QtWidgets.QComboBox()
        for k, t in spectra.DERIV_METHODS:
            self.deriv_method.addItem(t, k)
        self.deriv_method.setToolTip('Savitzky-Golay: the derivative of the window polynomial (smooths as it goes).\n'
                                     'Finite differences: point to point (noisy: smooth first).')
        self.base_mode = QtWidgets.QComboBox()
        for k_, t_ in spectra.BASELINES:
            self.base_mode.addItem(t_, k_)
        self.base_mode.setToolTip('Baseline / drift correction of every spectrum:\n'
                                  'At λ: subtract the value at λ₁ (a flat offset).\n'
                                  'Mean over λ₁–λ₂: subtract the mean of a flat region (e.g. 700–800 nm): less noisy.\n'
                                  'Line λ₁ → λ₂: subtract the straight line between the two (a sloping offset from\n'
                                  'scattering or lamp drift), e.g. 350 → 650 nm under a band.')
        self.zero_wl = spin(0, 10000, 800, 1, 1, ' nm', 92); self.zero_wl.setToolTip('λ₁')
        self.zero_wl2 = spin(0, 10000, 700, 1, 1, ' nm', 92); self.zero_wl2.setToolTip('λ₂ (mean over / line)')
        self.anchor_text = QtWidgets.QLineEdit(); self.anchor_text.setPlaceholderText('e.g. 300, 450, 700')
        self.anchor_text.setToolTip('Wavelengths where the spectrum should be zero: the baseline runs through its value '
                                    'at each (Baseline: Anchor points)')
        self.anchor_text.editingFinished.connect(self._anchors_edited)
        self.anchor_curve = QtWidgets.QComboBox()
        self.anchor_curve.addItem('Straight lines', 'linear'); self.anchor_curve.addItem('Smooth curve', 'pchip')
        self.anchor_curve.setToolTip('How the baseline joins the anchors; smooth needs 3 anchors or more')
        self.anchor_curve.currentIndexChanged.connect(lambda *_: self.redraw())
        self.anchor_pick = QtWidgets.QCheckBox('Click the plot to add or remove anchors')
        self.anchor_pick.setToolTip('While ticked, a click on the spectra adds an anchor there; a click near one removes it')
        self.norm_lo = spin(100, 3300, 250, 5, 0, ' nm', 88); self.norm_hi = spin(100, 3300, 900, 5, 0, ' nm', 88)
        self.norm_lo.setToolTip('Normalize mode: each spectrum is divided by its maximum inside this range')
        self.peaks_on = QtWidgets.QCheckBox('Peaks'); self.peaks_on.setChecked(True)
        self.peaks_on.setToolTip('Mark the peaks (and list them in the table) inside the search range')
        self.prom_pct = spin(0.5, 100, 5, 1, 1, ' %', 72)
        self.prom_pct.setToolTip("A peak must stand out by this share of the spectrum's height in the search range")
        self.peak_lo = spin(100, 3300, 250, 5, 0, ' nm', 88); self.peak_hi = spin(100, 3300, 900, 5, 0, ' nm', 88)
        self.peak_lo.setToolTip('Peak search range (also for λmax): below ~250 nm the solvent usually takes over')
        self.legend_on = QtWidgets.QCheckBox('Legend'); self.legend_on.setChecked(True)
        self.iso_on = QtWidgets.QCheckBox('Isosbestic')
        self.iso_on.setToolTip('Mark the isosbestic points of each series: wavelengths where (nearly) all its spectra cross\n'
                               'the first one - one form turning into another with no third. Overlay / Normalize only.')
        self.diff_mode = QtWidgets.QComboBox()
        for k_, t_ in (('none', 'nothing'), ('first', 'the first of each series'), ('ref', 'the reference spectrum')):
            self.diff_mode.addItem(t_, k_)
        self.diff_mode.setToolTip('Difference spectra: subtract the first spectrum of each series (what appears / goes\n'
                                  'away), or a reference spectrum (right-click a spectrum in the list > Use as reference)')
        self.mask_over = QtWidgets.QCheckBox('Mask cutoff / scatter'); self.mask_over.setChecked(True)
        self.mask_over.setToolTip('Leave out what is not the sample\'s spectrum, drawn faintly and not used for λmax,\n'
                                  'peaks, kinetics, the scale or the exported spectra:\n'
                                  'UV-vis: the solvent cutoff (the instrument reads 10 there, or jumps about);\n'
                                  'fluorescence: scattered excitation light at Ex and 2 × Ex (± both slits),\n'
                                  'and readings at the detector ceiling (1000 a.u.).')
        # lines and colours
        self.col_map = QtWidgets.QComboBox()
        for k_, t_ in COLOR_SCHEMES:
            self.col_map.addItem(t_, k_)
        self.col_map.setToolTip('The colours of the spectra: each its own (double-click a spectrum in the list, or\n'
                                'right-click > Colour…), or a gradient / distinct colours over the spectra of each plot\n'
                                'in series order (time, pH, …)')
        self.col_rev = QtWidgets.QCheckBox('Reverse'); self.col_rev.setToolTip('The gradient the other way round')
        self.line_w = spin(0.3, 5, 1.3, 0.1, 1, ' pt', 80); self.line_w.setToolTip('Width of the spectra lines')
        b_col = QtWidgets.QPushButton('Colour of the selected spectrum…')
        b_col.setToolTip('The colour of the spectrum selected in the list (also: double-click it)')
        b_col.clicked.connect(self.colour_selected)
        self.aspect_combo = QtWidgets.QComboBox()
        for k_, t_ in ASPECTS:
            self.aspect_combo.addItem(t_, k_)
        self.aspect_combo.setToolTip('The shape of the plot: height / width (also View > Plot proportions)')
        self.aspect_combo.activated.connect(lambda i: self.set_aspect(self.aspect_combo.itemData(i)))
        self.col_map.currentIndexChanged.connect(lambda *_: self.redraw())
        # text and axes (the Spectra and the Kinetics plots)
        self.plot_title = QtWidgets.QLineEdit(); self.plot_title.setPlaceholderText('none')
        self.plot_title.setToolTip('A title over the plot of the tab open (also in figures)')
        self.plot_title.editingFinished.connect(self.title_typed)
        b_legend = QtWidgets.QPushButton('Edit legend…')
        b_legend.setToolTip('The names in the legend, where it sits, its frame (or double-click the legend; drag it to move it)')
        b_legend.clicked.connect(self.open_legend)
        self.font_family = FontBox(); self.font_family.set_family('Arial')
        self.font_family.setToolTip('The font of the plots (axes, numbers, legend, labels)')
        self.font_tick = spin(5, 30, 10, 0.5, 1, ' pt', 80); self.font_tick.setToolTip('Size of the axis numbers')
        self.font_label = spin(5, 36, 11, 0.5, 1, ' pt', 80); self.font_label.setToolTip('Size of the axis titles')
        self.font_legend = spin(5, 30, 9, 0.5, 1, ' pt', 80); self.font_legend.setToolTip('Size of the legend text')
        self.frame = QtWidgets.QComboBox()
        for k_, t_ in (('auto', 'Automatic (open in paper style)'), ('box', 'Full box'), ('open', 'Open (left and bottom)')):
            self.frame.addItem(t_, k_)
        self.ticks_dir = QtWidgets.QComboBox()
        for k_, t_ in (('out', 'Out'), ('in', 'In'), ('inout', 'Across')):
            self.ticks_dir.addItem(t_, k_)
        self.ticks_dir.setToolTip('Which way the tick marks point')
        self.minor_on = QtWidgets.QCheckBox('Minor ticks')
        self.grid_mode = QtWidgets.QComboBox()
        for k_, t_ in (('auto', 'Automatic (none in paper style)'), ('on', 'On'), ('off', 'Off')):
            self.grid_mode.addItem(t_, k_)
        self.top_axis = QtWidgets.QComboBox()
        for k_, t_ in (('', 'none'), ('ev', 'energy (eV)'), ('cm', 'wavenumber (cm⁻¹)'), ('kk', 'wavenumber (10³ cm⁻¹)')):
            self.top_axis.addItem(t_, k_)
        self.top_axis.setToolTip('UV-vis and fluorescence: a second x axis on top, in energy (E = 1239.84 / λ) or\n'
                                 'wavenumber (ν̃ = 10⁷ / λ), as photophysics papers show it')
        self.top_axis.currentIndexChanged.connect(lambda *_: self.redraw())
        self.comma = QtWidgets.QCheckBox('Decimal comma (0,5)')
        self.comma.setToolTip('Numbers on the axes with a comma, as in Portuguese (Origin in pt-BR)')
        for wdg in (self.font_tick, self.font_label, self.font_legend):
            wdg.valueChanged.connect(lambda *_: self.redraw())
        for wdg in (self.font_family, self.frame, self.ticks_dir, self.grid_mode):
            wdg.currentIndexChanged.connect(lambda *_: self.redraw())
        for wdg in (self.minor_on, self.comma):
            wdg.toggled.connect(lambda *_: self.redraw())
        self.col_rev.toggled.connect(lambda *_: self.redraw())
        self.line_w.valueChanged.connect(lambda *_: self.redraw())

        def pair(a, b, sep='–'):
            w_ = QtWidgets.QWidget(); h_ = QtWidgets.QHBoxLayout(w_); h_.setContentsMargins(0, 0, 0, 0)
            h_.addWidget(a); h_.addWidget(QtWidgets.QLabel(sep)); h_.addWidget(b); h_.addStretch(1)
            return w_
        sections = (
            ('Display', True, [('Display', self.mode), ('Stack spacing', self.offset), ('Layout', self.layout_mode),
                               ('', self._legend_row()), ('', self.mask_over), ('CD: HT limit', self.ht_limit), ('CD units', self.cd_unit),
                               ('CD: c, l', self._cd_row()), ('', self.d2_panel)]),
            ('Lines & colours', True, [('Plot shape', self.aspect_combo), ('Colours', self.col_map), ('', self.col_rev),
                                       ('Line width', self.line_w), ('', b_col)]),
            ('Corrections', True, [('IR y', self.ir_y), ('', self.atr_on), ('', self.spikes_on),
                                   ('Background', self.bg_mode), ('Width', self.bg_width), ('', self.ka2_on)]),
            ('Text & axes', True, [('Title', self.plot_title), ('', b_legend), ('Style', self._style_row()), ('Font', self.font_family), ('Numbers', self.font_tick),
                                   ('Axis titles', self.font_label),
                                   ('Frame', self.frame), ('Ticks', self.ticks_dir), ('', self.minor_on),
                                   ('Grid', self.grid_mode), ('', self.comma),
                                   ('Axis on top', self.top_axis)]),
            ('Peaks', False, [('', self.peaks_on), ('Prominence', self.prom_pct),
                              ('Search in', pair(self.peak_lo, self.peak_hi)), ('', self.iso_on)]),
            ('Baseline & subtract', False, [('Baseline', self.base_mode), ('λ₁', self.zero_wl), ('λ₂', self.zero_wl2),
                                            ('Anchors', self.anchor_text), ('Through them', self.anchor_curve),
                                            ('', self.anchor_pick), ('Subtract', self.diff_mode)]),
            ('Normalise', False, [('Normalise in', pair(self.norm_lo, self.norm_hi))]),
            ('Smoothing & derivative', False, [('Smoothing', self.sm_method), ('Window', self.sm_window),
                                               ('Order', self.sm_poly), ('σ', self.sm_sigma),
                                               ('Derivative', self.deriv), ('By', self.deriv_method)]))
        g.setContentsMargins(6, 6, 6, 6); g.setVerticalSpacing(4)
        for r, (title, open_, rows) in enumerate(sections):
            sec = Section(title, rows, open_)
            g.addWidget(sec, r, 0)
            if title == 'Corrections':
                self.corr_section = sec
            if title == 'Text & axes':                      # shown in the tab that is open (the Analysis tab too)
                self.text_section, self._text_home = sec, (g, r)
        g.setRowStretch(len(sections), 1)
        for wdg in (self.mode, self.layout_mode, self.sm_method, self.deriv, self.deriv_method):
            wdg.currentIndexChanged.connect(lambda *_: (self._processing_fields(), self.redraw()))
        for wdg in (self.sm_window, self.sm_poly, self.sm_sigma):
            wdg.valueChanged.connect(lambda *_: self.redraw())
        self._processing_fields()
        self.base_mode.currentIndexChanged.connect(lambda *_: (self._base_fields(), self.redraw()))
        self._base_fields()
        for wdg in (self.offset, self.zero_wl, self.zero_wl2, self.norm_lo, self.norm_hi, self.prom_pct, self.peak_lo, self.peak_hi):
            wdg.valueChanged.connect(lambda *_: self.redraw())
        self.diff_mode.currentIndexChanged.connect(lambda *_: self.redraw())
        for wdg in (self.peaks_on, self.legend_on, self.mask_over, self.iso_on):
            wdg.toggled.connect(lambda *_: self.redraw())
        side = QtWidgets.QScrollArea(); side.setWidget(bar); side.setWidgetResizable(True)
        side.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        side.setFrameShape(QtWidgets.QFrame.Shape.NoFrame)
        side.setMinimumWidth(max(260, bar.minimumSizeHint().width() + 24)); side.setMaximumWidth(460)   # never clipped
        self.settings_panel = side

        vs = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical); vs.setChildrenCollapsible(False)
        self.spec_plot = PlotCanvas()
        self.spec_plot.on_click = self._plot_clicked
        self.spec_plot.on_hover = self._hover
        self.spec_plot.on_reset = self.redraw
        self.spec_plot.on_view_changed = self._axes_from_plot
        pw = QtWidgets.QWidget(); pl = QtWidgets.QVBoxLayout(pw); pl.setContentsMargins(0, 0, 0, 0); pl.setSpacing(3)
        # the axes as LC viewer's spectrum has them: a range slider (and typed limits) for x below and for y on the left
        prow = QtWidgets.QHBoxLayout(); prow.setSpacing(4)
        self.ax_y = AxisRange('Abs', 4, vertical=True)
        self.ax_y.setToolTip('The absorbance (or intensity) range shown; moving it switches Auto Y off')
        self.ax_y.changed.connect(self._y_from_slider)
        prow.addWidget(self.ax_y)
        prow.addWidget(self.spec_plot, 1)
        self.ax_y2 = AxisRange('Y', 4, vertical=True)       # on the right: the last graph, when there are several
        self.ax_y2.setToolTip('The y range of the lower graph; moving it switches Auto Y off')
        self.ax_y2.changed.connect(self._y2_from_slider)
        self.ax_y2.setVisible(False)
        prow.addWidget(self.ax_y2)
        pl.addLayout(prow, 1)
        self.ax_x = AxisRange('Wavelength', 1, ' nm')
        self.ax_x.setToolTip('The wavelength range shown: drag the ends, or the band to move it; or type the limits')
        self.ax_x.changed.connect(lambda a, b: self.spec_plot.set_limits(x=(a, b)))
        yrow = QtWidgets.QHBoxLayout(); yrow.setSpacing(6)
        yrow.addWidget(self.ax_x, 1)
        self.ax_panel = QtWidgets.QComboBox(); self.ax_panel.setToolTip('Which graph this Y slider sets')
        self.ax_panel.setFixedWidth(84)
        self.ax_panel.currentIndexChanged.connect(lambda *_: self._axes_from_plot())
        self.ax_panel.setVisible(False)
        self.ax_y.layout().insertWidget(0, self.ax_panel)   # on the Y slider it belongs to
        self.auto_y = QtWidgets.QCheckBox('Auto Y'); self.auto_y.setChecked(True)
        self.auto_y.setToolTip('Y follows the spectra shown (switched off by moving the Y slider or zooming y)')
        self.auto_y.toggled.connect(self._auto_y_toggled)
        yrow.addWidget(self.auto_y)
        b = QtWidgets.QPushButton('Reset axes'); b.setToolTip('The whole wavelength range, automatic Y (F)')
        b.clicked.connect(self.reset_zoom)
        yrow.addWidget(b)
        pl.addLayout(yrow)
        vs.addWidget(pw)                                    # (the kinetics analysis is in the Kinetics tab only)
        tw = QtWidgets.QWidget(); tl = QtWidgets.QVBoxLayout(tw); tl.setContentsMargins(0, 0, 0, 0)
        crow = QtWidgets.QHBoxLayout()
        crow.addWidget(QtWidgets.QLabel('λ cursor'))
        self.cursor_spin = spin(0, 10000, 0, 1, 1, '', 96)
        self.cursor_spin.setSpecialValueText('off')
        self.cursor_spin.setToolTip('Click the plot to place it; Ctrl+Left / Ctrl+Right move it by 1 nm; 0 = off')
        self.cursor_spin.valueChanged.connect(lambda v: self.set_cursor(v or None, from_spin=True))
        crow.addWidget(self.cursor_spin)
        self.cursor_slider = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal)
        self.cursor_slider.setMinimumWidth(220)
        self.cursor_slider.setToolTip('Move the λ cursor (0.5 nm steps); the table follows')
        self.cursor_slider.setTracking(False)               # redraw on release; the value shows while dragging
        self.cursor_slider.valueChanged.connect(lambda v: self.set_cursor(v / 2))
        self.cursor_slider.sliderMoved.connect(self._cursor_dragged)
        crow.addWidget(self.cursor_slider, 1)
        crow.addWidget(QtWidgets.QLabel('average over'))
        self.cursor_win = spin(0, 50, 0, 1, 1, ' nm', 88)
        self.cursor_win.setToolTip('0 = the value at the cursor (interpolated); otherwise the mean over this width')
        self.cursor_win.valueChanged.connect(lambda *_: self.redraw())
        crow.addWidget(self.cursor_win)
        bb = QtWidgets.QPushButton('Bands…')
        bb.setToolTip('Fit the selected spectrum (in the list) as a sum of Gaussian / Lorentzian bands')
        bb.clicked.connect(self.open_bands); crow.addWidget(bb)
        b = QtWidgets.QPushButton('Use in analysis')
        b.setToolTip('Add the cursor wavelength to the Analysis tab\'s list (plot, fit) and open it')
        b.clicked.connect(self._cursor_to_kinetics); crow.addWidget(b)
        pl.addLayout(crow)                                  # (with the plot: it stays when the table folds away)
        # spectra below zero where nothing absorbs: say so, and zero them in one click
        self.offset_row = QtWidgets.QWidget()
        oh = QtWidgets.QHBoxLayout(self.offset_row); oh.setContentsMargins(0, 0, 0, 0)
        self.offset_note = QtWidgets.QLabel(); self.offset_note.setStyleSheet('QLabel { color: #b35900; }')
        self.offset_note.setWordWrap(True)
        self.offset_btn = QtWidgets.QPushButton('Zero there')
        self.offset_btn.setToolTip('Baseline: At λ - subtract each spectrum\'s own value at that wavelength')
        self.offset_btn.clicked.connect(self.zero_offset)
        oh.addWidget(self.offset_note, 1); oh.addWidget(self.offset_btn)
        self.offset_row.setVisible(False)
        pl.addWidget(self.offset_row)
        self.peak_table = QtWidgets.QTableWidget(0, len(PEAK_HEADER))
        self.peak_table.setHorizontalHeaderLabels(PEAK_HEADER)
        self.peak_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Interactive)
        self.peak_table.horizontalHeader().setStretchLastSection(True)
        self.peak_table.verticalHeader().setVisible(False)
        self.peak_table.setAlternatingRowColors(True)
        self.peak_table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.peak_table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        tl.addWidget(self.peak_table)
        self.spec_bottom = Fold(tw, 'Peak table')
        vs.addWidget(self.spec_bottom)
        vs.setSizes([620, 200])
        hs = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal); hs.setChildrenCollapsible(False)
        self.spec_side = Fold(side, 'Settings', side=True)
        hs.addWidget(vs); hs.addWidget(self.spec_side)
        hs.setStretchFactor(0, 1); hs.setStretchFactor(1, 0)
        hs.setSizes([900, 280])
        v.addWidget(hs, 1)
        return page

    def _kinetics_tab(self):
        """The Analysis tab: the value at chosen wavelengths against time, pH, ... with fits; settings on the right."""
        page = QtWidgets.QWidget(); v = QtWidgets.QVBoxLayout(page); v.setContentsMargins(8, 8, 8, 8)
        # the wavelengths: a list, each with its own ε (typed) for the concentration
        self.k_wls = WavelengthTable()
        self.k_wls.editingFinished.connect(self.redraw)
        b_cur = QtWidgets.QPushButton('Add the λ cursor')
        b_cur.setToolTip('Add the wavelength of the λ cursor (click the spectra plot in the Spectra tab to place it)')
        b_cur.clicked.connect(lambda: self._cursor_to_kinetics(switch=False))
        b_pk = QtWidgets.QPushButton('Add the λmax of the ticked spectra')
        b_pk.setToolTip('Add the band maxima (λmax) the Spectra tab finds for the ticked spectra')
        b_pk.clicked.connect(self._lambda_max_to_kinetics)
        self.k_win = spin(0, 50, 0, 1, 1, ' nm', 88); self.k_win.valueChanged.connect(lambda *_: self.redraw())
        self.k_win.setToolTip('0 = the value at each wavelength; otherwise the mean over this width around it')
        self.k_signal = QtWidgets.QComboBox()
        for d_, t_ in ((-1, 'the spectra as shown'), (0, 'the spectra (no derivative)'), (1, 'the 1st derivative'),
                       (2, 'the 2nd derivative')):
            self.k_signal.addItem(t_, d_)
        self.k_signal.setToolTip('The values plotted and fitted: the spectra as the Spectra tab shows them, or their\n'
                                 '1st or 2nd derivative (Savitzky-Golay, with the smoothing settings of the Spectra tab)\n'
                                 'at each wavelength - a band that overlaps another is often clearer in the 2nd derivative')
        self.k_signal.currentIndexChanged.connect(lambda *_: self.redraw())
        # x
        self.k_var = VariablePicker('')
        self.k_lo = QtWidgets.QLineEdit(); self.k_hi = QtWidgets.QLineEdit()
        for w, tip in ((self.k_lo, 'Only the spectra whose x (time, pH, ...) is at least this; empty: from the first'),
                       (self.k_hi, 'Only the spectra whose x is at most this; empty: to the last')):
            w.setPlaceholderText('all'); w.setFixedWidth(64); w.setToolTip(tip)
            w.editingFinished.connect(self.redraw)
        self.k_tunit = QtWidgets.QComboBox()
        for u in TIME_UNITS:
            self.k_tunit.addItem(u, u)
        self.k_tunit.setToolTip('The unit of a time x (the fits follow: k in min⁻¹, h⁻¹ or s⁻¹; "only from … to" '
                                'in this unit too)')
        self.k_tunit.currentIndexChanged.connect(lambda *_: self.redraw())
        # y
        self.k_norm = QtWidgets.QCheckBox('A / A₀'); self.k_norm.setToolTip('Divide by the first point of each series')
        self.k_sv = QtWidgets.QCheckBox('F₀ / F (Stern–Volmer plot)')
        self.k_sv.setToolTip('The first point of each series divided by each point: against the quencher concentration it\n'
                             'is a line of slope K_SV (fit it with Linear), or fit F itself with Stern–Volmer quenching')
        self.k_sv.toggled.connect(lambda *_: self.redraw())
        self.k_c0 = spin(0, 1e7, 0, 1, 3, ' µM', 110)
        self.k_c0.setSpecialValueText('not given')
        self.k_c0.setToolTip('The concentration of the absorbing compound at the start (µM): ε = A / (c₀·l).\n'
                             'Without a typed ε, every wavelength then gets one from the reference spectrum (the first,\n'
                             'or right-click > Use for the worked-out ε); with a kinetics fit, the ε tab gives ε of what\n'
                             'is there at the start (the fit at x = 0) and at the end (the fit\'s plateau, full conversion)')
        self.k_c0.valueChanged.connect(lambda *_: self.redraw())
        self.k_norm.toggled.connect(lambda *_: self.redraw())
        self.k_conc = QtWidgets.QCheckBox('As concentration (µM)')
        self.k_conc.setToolTip('Plot (and fit) c = A / (ε·l) in µM, with the ε typed for each wavelength (Beer-Lambert)')
        self.k_conc.toggled.connect(lambda *_: self.redraw())
        self.k_path = spin(0.01, 10, 1.0, 0.1, 2, ' cm', 80); self.k_path.setToolTip('Path length l')
        self.k_path.valueChanged.connect(lambda *_: self.redraw())
        # plot
        self.k_lines = QtWidgets.QCheckBox('Lines between the points'); self.k_lines.setChecked(True)
        self.k_lines.toggled.connect(lambda *_: self.redraw())
        self.k_aspect = QtWidgets.QComboBox()
        for k_, t_ in ASPECTS:
            self.k_aspect.addItem(t_, k_)
        self.k_aspect.setToolTip('The shape of this plot: height / width (the Spectra tab has its own)')
        self._k_custom = 0.81
        self.k_aspect.activated.connect(lambda i: self._k_aspect_chosen(self.k_aspect.itemData(i)))
        self.k_aspect.currentIndexChanged.connect(lambda *_: self.redraw())
        self.k_avg = QtWidgets.QCheckBox('Average replicates (same x)')
        self.k_avg.setToolTip('Spectra at the same time / pH (e.g. …_40min1 and …_40_min2) as one point: their mean,\n'
                              'with ± its standard deviation as an error bar. The fits use the means.')
        self.k_avg.setChecked(True)
        self.k_avg.toggled.connect(lambda *_: self.redraw())
        self.k_band = QtWidgets.QCheckBox('95 % confidence band of the fit')
        self.k_band.setToolTip('The range the fitted curve lies in with 95 % confidence, from the errors of its parameters')
        self.k_band.toggled.connect(lambda *_: self.redraw())

        def pair(a, b, sep='to'):
            w_ = QtWidgets.QWidget(); h_ = QtWidgets.QHBoxLayout(w_); h_.setContentsMargins(0, 0, 0, 0)
            h_.addWidget(a); h_.addWidget(QtWidgets.QLabel(sep)); h_.addWidget(b); h_.addStretch(1)
            return w_
        b_arr = QtWidgets.QPushButton('Arrhenius / Eyring…')
        b_arr.setToolTip('The fitted rate of each series against the temperature you type: Ea, A, ΔH‡, ΔS‡, ΔG‡')
        b_arr.clicked.connect(self.open_arrhenius)
        b_rate = QtWidgets.QPushButton('k vs concentration…')
        b_rate.setToolTip('The fitted rates against the concentration of each series: k₂ and the order')
        b_rate.clicked.connect(self.open_rate)
        b_cmp = QtWidgets.QPushButton('Compare models…')
        b_cmp.setToolTip('Fit a series with every model and rank them by AICc (fit quality against number of parameters)')
        b_cmp.clicked.connect(self.open_compare)
        b_glob = QtWidgets.QPushButton('Global fit of the whole spectra…')
        b_glob.setToolTip('A → B → C over all the wavelengths at once: the rates and the spectrum of each species')
        b_glob.clicked.connect(lambda: self._on_map(self.map_tab.open_global))
        self.k_mask = QtWidgets.QCheckBox('Click a point to exclude it from the fits')
        self.k_mask.setToolTip('While ticked, a click on a point of this plot leaves it out of the fits (shown as a cross);\n'
                               'a click on a cross brings it back. Right-click a point does the same.')
        b_inc = QtWidgets.QPushButton('Include all the points')
        b_inc.clicked.connect(self.include_all_points)
        sections = (
            ('Wavelengths', True, [('', self.k_wls), ('', b_cur), ('', b_pk), ('Average over', self.k_win),
                                    ('Values from', self.k_signal),
                                    ('c₀ (for ε)', self.k_c0)]),
            ('x axis', True, [('x', self.k_var), ('Only from', pair(self.k_lo, self.k_hi)), ('Time in', self.k_tunit)]),
            ('y axis', True, [('', self.k_norm), ('', self.k_sv), ('', self.k_conc), ('Path length', self.k_path)]),
            ('Plot', True, [('Plot shape', self.k_aspect), ('', self.k_lines), ('', self.k_avg), ('', self.k_band)]),
            ('Points and fit tools', True, [('', self.k_mask), ('', b_inc), ('', b_arr), ('', b_rate), ('', b_cmp),
                                            ('', b_glob)]))
        bar = QtWidgets.QWidget(); bar.setObjectName('pdaNav')
        bar.setAttribute(QtCore.Qt.WidgetAttribute.WA_StyledBackground, True)
        g = QtWidgets.QVBoxLayout(bar); g.setContentsMargins(6, 6, 6, 6); g.setSpacing(4)
        for title, open_, rows in sections:
            g.addWidget(Section(title, rows, open_, key='analysis/' + title))
        self._text_away = g
        g.addStretch(1)
        side = QtWidgets.QScrollArea(); side.setWidget(bar); side.setWidgetResizable(True)
        side.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        side.setFrameShape(QtWidgets.QFrame.Shape.NoFrame)
        side.setMinimumWidth(max(260, bar.minimumSizeHint().width() + 24)); side.setMaximumWidth(460)   # never clipped

        left = QtWidgets.QWidget(); lv = QtWidgets.QVBoxLayout(left); lv.setContentsMargins(0, 0, 0, 0)
        note = QtWidgets.QLabel('Uses the ticked spectra and the display options of the Spectra tab (smooth, zero, normalise).')
        note.setStyleSheet(f"color: {theme.T['muted']};")
        self.k_note = note
        frow = QtWidgets.QHBoxLayout()
        self.k_fit = FitControls()
        frow.addWidget(self.k_fit); frow.addSpacing(12)
        frow.addStretch(1)
        lv.addLayout(frow)
        lv.addWidget(note)
        vs = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical); vs.setChildrenCollapsible(False)
        kw = QtWidgets.QWidget(); kl = QtWidgets.QVBoxLayout(kw); kl.setContentsMargins(0, 0, 0, 0)
        self.kin_plot = PlotCanvas()
        self.kin_plot.on_hover = self._hover
        self.kin_plot.on_reset = self.redraw
        kl.addWidget(self.kin_plot, 1)
        self.k_results = QtWidgets.QLabel(); self.k_results.setWordWrap(True)
        self.k_results.setTextFormat(QtCore.Qt.TextFormat.RichText)
        self.k_results.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        self.k_results.setAlignment(QtCore.Qt.AlignmentFlag.AlignTop | QtCore.Qt.AlignmentFlag.AlignLeft)
        box = QtWidgets.QScrollArea(); box.setWidget(self.k_results); box.setWidgetResizable(True)
        box.setFrameShape(QtWidgets.QFrame.Shape.NoFrame); box.setMaximumHeight(118)
        box.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        box.setToolTip('The fits in short (every number: the Fit results tab below the plot)')
        self.k_results_box = box
        kl.addWidget(box)
        vs.addWidget(kw)
        self.k_tabs = QtWidgets.QTabWidget()
        self.kin_table = QtWidgets.QTableWidget(0, 3)
        self.k_fit_table = QtWidgets.QTableWidget(0, 3)
        for tb in (self.kin_table, self.k_fit_table):
            tb.verticalHeader().setVisible(False)
            tb.setAlternatingRowColors(True)
            tb.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
            tb.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Interactive)
            tb.horizontalHeader().setStretchLastSection(True)
        self.k_tabs.addTab(self.kin_table, 'Data')
        self.k_tabs.addTab(self.k_fit_table, 'Fit results')
        self.k_eps_table = QtWidgets.QTableWidget(0, 3)
        self.k_eps_table.verticalHeader().setVisible(False); self.k_eps_table.setAlternatingRowColors(True)
        self.k_eps_table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.k_eps_table.horizontalHeader().setStretchLastSection(True)
        self.k_eps_table.setToolTip('ε from the fitted kinetics and c₀ (y axis in absorbance, Values from the spectra):\n'
                                    'at the start, A(x = 0) / (c₀·l) - what was put in, even when the first spectrum was '
                                    'taken later;\nat the end, the plateau A(x → ∞) / (c₀·l) - the product, when all of '
                                    'it is converted. ± from the fit\'s 95 % band.')
        self.k_tabs.addTab(self.k_eps_table, 'ε')
        self.kin_bottom = Fold(self.k_tabs, 'Data and fit results')
        vs.addWidget(self.kin_bottom)
        vs.setSizes([560, 220])
        lv.addWidget(vs, 1)
        hs = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal); hs.setChildrenCollapsible(False)
        self.kin_side = Fold(side, 'Settings', side=True)
        hs.addWidget(left); hs.addWidget(self.kin_side)
        hs.setStretchFactor(0, 1); hs.setStretchFactor(1, 0)
        hs.setSizes([900, 300])
        v.addWidget(hs, 1)
        return page

    # ------------------------------------------------------------------------------------------ files
    def open_dialog(self):
        start = theme.settings().value('last_dir', '')
        paths, _ = QtWidgets.QFileDialog.getOpenFileNames(self, 'Open Cary UV-vis files', start, FILTER)
        if paths:
            self.open_paths(paths)

    def open_folder_dialog(self):
        start = theme.settings().value('last_dir', '')
        d = QtWidgets.QFileDialog.getExistingDirectory(self, 'Open every .DSW file of a folder', start)
        if d:
            self.open_paths([d])

    def open_paths(self, paths):
        """Open files and folders (a folder: its .DSW files, or its .csv exports when it has no .DSW)."""
        todo, errors = [], []
        sessions = [p for p in paths if p.lower().endswith('.spvs')]
        if sessions:                                        # a session replaces what is open
            self.open_session(sessions[-1])
            paths = [p for p in paths if p not in sessions]
            if not paths:
                return
        for p in paths:
            if os.path.isdir(p):
                todo += folder_files(p)
                add_recent(p)
            elif os.path.isfile(p):
                todo.append(p)
                add_recent(p)
            else:                                           # e.g. on a USB drive that is not plugged in
                errors.append(f'{p}: not found')
        opened, tables = 0, 0
        known = {os.path.normcase(os.path.abspath(f.path)) for f in self.files}
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)     # big files: show it is working
        try:
            for p in todo:
                if os.path.normcase(os.path.abspath(p)) in known:
                    continue
                self.statusBar().showMessage(f'Reading {os.path.basename(p)} …')
                QtWidgets.QApplication.processEvents()
                try:
                    f = cary_reader.read(p)
                except Exception as e:                      # a damaged or foreign file: say which, keep the rest
                    applog.log.warning('Could not open %s: %s', p, e)
                    errors.append(f'{os.path.basename(p)}: {e}')
                    continue
                self._add_file(f); opened += 1
                tables += isinstance(f, cary_reader.TableFile)
                applog.log.info('Opened %s: %d spectra, %d time traces', p, len(f.entries) - len(getattr(f, 'columns', [])),
                                len(getattr(f, 'columns', [])))
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        if opened and self.files:                           # the tab of what was just opened
            self.show_experiment_of(self.files[-1])
        if tables and tables == opened:                     # only kinetics tables: that is where they show
            self.tabs.setCurrentIndex(1)
        if todo:
            theme.settings().setValue('last_dir', os.path.dirname(os.path.abspath(todo[0])))
        self.show_broken(self.broken + errors)
        self.statusBar().showMessage(f'Opened {opened} file{"s" * (opened != 1)}'
                                     + (f', {len(errors)} not opened (see under the list)' if errors else ''), 8000)
        self.redraw()
        self._show_details()

    def show_broken(self, errors):
        """The note under the file list: which files could not be opened, and why (all of them in its tooltip)."""
        self.broken = list(dict.fromkeys(errors))
        n = len(self.broken)
        if n:
            shown = self.broken[:3] + ([f'… and {n - 3} more'] if n > 3 else [])
            self.broken_note.setText(f'⚠ {n} file{"s" * (n != 1)} not opened:\n' + '\n'.join(shown))
            self.broken_note.setToolTip('\n'.join(self.broken))
        self.broken_row.setVisible(bool(n))

    def _add_file(self, f, at=None):
        """A file in the list: its spectra under it - for a kinetics run (several series, e.g. the cells of a .BSK)
        in a branch per series, and the baselines and time traces in branches of their own."""
        self._building = True
        try:
            item = QtWidgets.QTreeWidgetItem([os.path.basename(f.path)])
            item.setToolTip(0, f.path)
            item.setData(0, ROLE_TRACE, f)
            item.setFlags(item.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable | QtCore.Qt.ItemFlag.ItemIsAutoTristate)
            branches = self._branches(f)
            self._colour(f, branches)
            for title, members in branches:
                parent = item
                if title is not None:
                    parent = QtWidgets.QTreeWidgetItem([title])
                    parent.setData(0, ROLE_TRACE, Branch(title, members))
                    parent.setFlags(parent.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable
                                    | QtCore.Qt.ItemFlag.ItemIsAutoTristate)
                    parent.setToolTip(0, 'Tick / untick the whole series')
                    item.addChild(parent)
                for t in members:
                    child = QtWidgets.QTreeWidgetItem([self._trace_text(t)])
                    child.setData(0, ROLE_TRACE, t)
                    child.setFlags(child.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
                    derived = (isinstance(t, cary_reader.Column) and t.absorbance   # the run's own time traces: off
                               or getattr(t, 'channel_off', False)                  # a JASCO's HT and Abs channels too
                               or getattr(t, 'baseline', False))                    # the baselines stored in a .BSW too
                    child.setCheckState(0, QtCore.Qt.CheckState.Unchecked if derived else QtCore.Qt.CheckState.Checked)
                    child.setIcon(0, swatch(self.colors[id(t)]))
                    child.setToolTip(0, 'Double-click the colour to change it')
                    parent.addChild(child)
                if title is not None and members:
                    parent.setIcon(0, swatch(self.colors[id(members[-1])]))
            if at is None:
                self.files.append(f); self.tree.addTopLevelItem(item)
            else:
                self.files.insert(at, f); self.tree.insertTopLevelItem(at, item)
            item.setExpanded(len(f.entries) > 1)
            if len(f.entries) == 1:                         # one spectrum: the file row is enough, colour on it
                item.setIcon(0, swatch(self.colors[id(f.entries[0])]))
        finally:
            self._building = False
        self.refresh_experiments()
        return item

    @staticmethod
    def _branches(f):
        """[(title or None, members)]: None = directly under the file. A run with several series (the cells of a
        .BSK, reacao / controle) gets a branch per series - automatically separated - plus 'Baselines' and
        'Time traces'."""
        traces = getattr(f, 'traces', [])
        scans = [t for t in traces if not t.is_blank]
        blanks = [t for t in traces if t.is_blank]
        columns = getattr(f, 'columns', [])
        kinetic = any(t.elapsed is not None for t in scans)
        keys, key_of = spectra.series_of(scans) if scans else ([None], None)
        if keys == [None] and not (kinetic and (blanks or columns)):
            if any(t.baseline for t in blanks):             # a .BSW's stored baselines (the scans' names): apart
                return [(None, scans), (f'Baselines   ({len(blanks)})', blanks)]
            return [(None, list(f.entries))]
        out = []
        for k in keys:
            members = [t for t in scans if k is None or key_of(t) == k]
            times = [t.elapsed for t in members if t.elapsed is not None]
            span = f', {min(times):.0f}–{max(times):.0f} min' if times else ''
            out.append((f'{k or "Spectra"}   ({len(members)} scan{"s" * (len(members) != 1)}{span})', members))
        if blanks:
            out.append((f'Baselines   ({len(blanks)})', blanks))
        if columns:
            out.append((f'Time traces   ({len(columns)})', list(columns)))
        return out

    def _colour(self, f, branches):
        """Colours for a new file: a kinetics run gets each series in its own shade, light (early) to dark (late);
        everything else the usual sequence."""
        kinetic = any(getattr(t, 'elapsed', None) is not None for t in getattr(f, 'traces', []))
        series = [(title, m) for title, m in branches if m and isinstance(m[0], cary_reader.Trace) and not m[0].is_blank]
        if kinetic:
            import matplotlib
            for n, (_title, members) in enumerate(series):
                cmap = matplotlib.colormaps['viridis' if len(series) == 1 else SERIES_MAPS[n % len(SERIES_MAPS)]]
                order = sorted(members, key=lambda t: (t.elapsed is None, t.elapsed or 0))
                for j, t in enumerate(order):
                    pos = j / max(len(order) - 1, 1)
                    pos = 0.9 * pos if len(series) == 1 else 0.35 + 0.65 * pos
                    self.colors.setdefault(id(t), matplotlib.colors.to_hex(cmap(pos)))
        for t in f.entries:
            if id(t) not in self.colors:
                if isinstance(t, cary_reader.Trace) and t.is_blank and kinetic:
                    self.colors[id(t)] = '#9E9E9E'
                else:
                    self.colors[id(t)] = COLORS[self._next_color % len(COLORS)]; self._next_color += 1

    def _trace_text(self, t):
        if isinstance(t, cary_reader.Column):
            return f'{t.name}   (vs {t.time_header or "time"})'
        c = t.collected
        extra = f'   · {t.describe.replace("Fluor. ", "")}' if t.kind == 'fluorescence' else ''
        if t.baseline:
            extra += '   · baseline'
        return f'{t.name}' + (f'   {c:%H:%M:%S}' if c else '') + extra

    def close_selected(self):
        items = [self._file_item(i) for i in self.tree.selectedItems()] or [self._file_item(self.tree.currentItem())]
        for it in {id(i): i for i in items if i is not None}.values():     # items are not hashable
            f = it.data(0, ROLE_TRACE)
            self.files.remove(f)
            self.tree.takeTopLevelItem(self.tree.indexOfTopLevelItem(it))
        self.redraw(); self._show_details()

    def close_all(self):
        self.ref_trace = None
        self.eps_ref = None
        self.show_broken([])
        self.files.clear(); self.tree.clear(); self.exp_key = None; self.exp_states = {}; self.exp_hidden = set()
        self.refresh_experiments(); self.redraw(); self._show_details()

    def save_session(self):
        if not self.files:
            self.statusBar().showMessage('Nothing open to save', 5000); return
        path = self._ask_save('Save the session', self._default_name('session.spvs'), 'Xpectra session (*.spvs)')
        if path:
            import session
            session.save(self, path)
            add_recent(path)
            self.statusBar().showMessage(f'Saved the session to {path}', 8000)

    def open_session(self, path=None):
        if not path:
            start = theme.settings().value('last_dir', '')
            path, _ = QtWidgets.QFileDialog.getOpenFileName(self, 'Open a session', start, 'Xpectra session (*.spvs)')
        if not path:
            return
        import session
        try:
            missing = session.load(self, path)
        except (OSError, ValueError, KeyError, TypeError) as e:
            QtWidgets.QMessageBox.warning(self, 'Open a session', f'Could not open {path}:\n{e}')
            return
        add_recent(path)
        if missing:
            QtWidgets.QMessageBox.warning(self, 'Open a session', 'These files were not found (moved, or on a drive '
                                          'that is not plugged in):\n\n' + '\n'.join(missing))
        else:
            self.statusBar().showMessage(f'Opened the session {os.path.basename(path)}', 6000)

    def _place_files(self, items):
        """Put the files' list items in this order (self.files follows: plots, legends, tables, exports, sessions)."""
        cur = self.tree.currentItem()
        open_ = {id(it): it.isExpanded() for it in items}
        sel = [it for it in items if it.isSelected()]
        self.tree.blockSignals(True)
        try:
            for it in items:
                self.tree.takeTopLevelItem(self.tree.indexOfTopLevelItem(it))
            for k, it in enumerate(items):
                self.tree.insertTopLevelItem(k, it)
                it.setExpanded(open_[id(it)])
            for it in sel:
                it.setSelected(True)
            if cur is not None:
                self.tree.setCurrentItem(cur, 0, QtCore.QItemSelectionModel.SelectionFlag.NoUpdate)
        finally:
            self.tree.blockSignals(False)
        order = {id(it.data(0, ROLE_TRACE)): k for k, it in enumerate(items)}
        self.files.sort(key=lambda f: order.get(id(f), len(order)))
        self.filter_list()
        self.redraw()

    def move_files(self, step):
        """Move the selected files (or the current one) one place up (step -1) or down (+1) in the list."""
        items = [self.tree.topLevelItem(i) for i in range(self.tree.topLevelItemCount())]
        chosen = {id(self._file_item(i)) for i in self.tree.selectedItems()}
        if not chosen and self.tree.currentItem() is not None:
            chosen = {id(self._file_item(self.tree.currentItem()))}
        if not chosen:
            return
        idx = [k for k, it in enumerate(items) if id(it) in chosen]
        if (step < 0 and idx[0] == 0) or (step > 0 and idx[-1] == len(items) - 1):
            return
        for k in (idx if step < 0 else reversed(idx)):
            items[k], items[k + step] = items[k + step], items[k]
        self._place_files(items)

    def sort_files(self):
        """The files in natural name order ('Trp_5ul' before 'Trp_15ul')."""
        items = [self.tree.topLevelItem(i) for i in range(self.tree.topLevelItemCount())]
        self._place_files(sorted(items, key=lambda it: natural_key(it.text(0))))

    def _file_item(self, item):
        while item is not None and item.parent() is not None:
            item = item.parent()
        return item

    def neighbour(self, step):
        """Replace the selected file by the previous / next one of its folder (natural name order)."""
        it = self._file_item(self.tree.currentItem()) or self.tree.topLevelItem(self.tree.topLevelItemCount() - 1)
        if it is None:
            return
        f = it.data(0, ROLE_TRACE)
        names = sorted((n for n in os.listdir(os.path.dirname(f.path) or '.')
                        if n.lower().endswith(os.path.splitext(f.path)[1].lower())), key=natural_key)
        cur = os.path.basename(f.path)
        if cur not in names:
            return
        i = names.index(cur) + step
        if not 0 <= i < len(names):
            self.statusBar().showMessage('No more files in this folder', 4000); return
        path = os.path.join(os.path.dirname(f.path), names[i])
        try:
            nf = cary_reader.read(path)
        except Exception as e:
            self.statusBar().showMessage(f'{names[i]}: {e}', 6000); return
        at = self.tree.indexOfTopLevelItem(it)
        old = list(f.entries)
        self.files.remove(f); self.tree.takeTopLevelItem(at)
        for o, t in zip(old, nf.entries):                    # the replacement keeps the colours
            self.colors[id(t)] = self.colors.get(id(o), COLORS[0])
        new = self._add_file(nf, at)
        first = next(self._leaves(new), None)
        self.tree.setCurrentItem(first if first is not None and new.childCount() > 1 else new)
        add_recent(path)
        self.redraw()

    # ------------------------------------------------------------------------------------------ the list
    def _leaves(self, item=None):
        """The items of single spectra / time traces under item (every file when None), at any depth."""
        tops = [self.tree.topLevelItem(i) for i in range(self.tree.topLevelItemCount())] if item is None else [item]
        stack = list(reversed(tops))
        while stack:
            it = stack.pop()
            if isinstance(it.data(0, ROLE_TRACE), (cary_reader.Trace, cary_reader.Column)):
                yield it
            else:
                stack.extend(it.child(k) for k in range(it.childCount() - 1, -1, -1))

    def all_traces(self, ticked_only=True, for_plot=True, any_experiment=False, series=True):
        """The spectra of the list; for_plot: without hidden blanks and only those of the experiment tab open
        (any_experiment: of every tab - quantum yield and inner filter pair fluorescence with UV-vis), and of the series
        chosen in the bar (series=False: of all)."""
        out = []
        for ch in self._leaves():
            t = ch.data(0, ROLE_TRACE)
            if not isinstance(t, cary_reader.Trace):        # a kinetics table column: see table_columns()
                continue
            if for_plot and t.is_blank and self.hide_blanks.isChecked():
                continue
            if for_plot and not any_experiment and not self.in_experiment(t):
                continue
            if not ticked_only or ch.checkState(0) == QtCore.Qt.CheckState.Checked:
                out.append(t)
        pick = self.picked_series() if for_plot and series and ticked_only and not any_experiment else None
        if pick is not None:
            scans = [t for t in out if not t.is_blank]
            keys, key_of = spectra.series_of(scans)
            if pick in keys:
                out = [t for t in scans if key_of(t) == pick]
        return out

    def column_name(self, col, cols):
        """'abs_maxima' when the ticked columns all come from one file, else 'file: abs_maxima'."""
        return col.name if len({c.path for c in cols}) <= 1 else col.label

    def table_columns(self):
        """The ticked columns of the open kinetics tables (CSV files of time against values)."""
        out = []
        for ch in self._leaves():
            t = ch.data(0, ROLE_TRACE)
            if isinstance(t, cary_reader.Column) and ch.checkState(0) == QtCore.Qt.CheckState.Checked:
                out.append(t)
        return out

    def tick_all(self, on):
        self._building = True
        st = QtCore.Qt.CheckState.Checked if on else QtCore.Qt.CheckState.Unchecked
        for ch in self._leaves():
            if not ch.isHidden():                           # (the other experiments' spectra stay as they are)
                ch.setCheckState(0, st)
        self._building = False
        self.redraw()

    def tick_selected(self):
        sel = set()
        for it in self.tree.selectedItems():                # a file or a series: everything under it
            sel |= {id(ch) for ch in self._leaves(it)}
        self._building = True
        for ch in self._leaves():
            if not ch.isHidden():
                ch.setCheckState(0, QtCore.Qt.CheckState.Checked if id(ch) in sel else QtCore.Qt.CheckState.Unchecked)
        self._building = False
        self.redraw()

    def _item_changed(self, item, col):
        if not self._building:
            self.redraw()

    def _item_double_clicked(self, item, col):
        t = item.data(0, ROLE_TRACE)
        if isinstance(t, Branch):
            return
        if isinstance(t, (cary_reader.CaryFile, cary_reader.TableFile)):
            if len(t.entries) != 1:
                return
            t = t.entries[0]
        self.colour_selected(t)

    def _refresh_swatches(self):
        for ch in self._leaves():
            ch.setIcon(0, swatch(self.colors[id(ch.data(0, ROLE_TRACE))]))
        for i in range(self.tree.topLevelItemCount()):
            it = self.tree.topLevelItem(i)
            if it.childCount() == 1 and isinstance(it.child(0).data(0, ROLE_TRACE), (cary_reader.Trace, cary_reader.Column)):
                it.setIcon(0, it.child(0).icon(0))

    def _tree_menu(self, pos):
        m = QtWidgets.QMenu(self)
        m.addAction('Tick only the selected', self.tick_selected)
        it = self.tree.itemAt(pos)
        t = it.data(0, ROLE_TRACE) if it is not None else None
        if isinstance(t, cary_reader.Trace):
            m.addAction('Plot details…', lambda t=t: self.plot_details(self.selected_traces() or [t]))
            m.addAction('Colour…', lambda t=t: self.colour_selected(t))
            m.addAction('Use as the blank of the ticked spectra', lambda t=t: self.use_as_blank(t))
            m.addAction('Use as reference spectrum (Subtract)', lambda t=t: self.set_reference(t))
            m.addAction('Use for the worked-out ε (Analysis)', lambda t=t: self.set_eps_reference(t))
            if getattr(self, 'eps_ref', None) is not None:
                m.addAction('Worked-out ε from the earliest spectrum again', lambda: self.set_eps_reference(None))
            m.addAction('Bands of this spectrum…', lambda t=t: self.open_bands(t))
        m.addAction('Close the selected files', self.close_selected)
        m.addSeparator()
        m.addAction('Move up (Alt+Up)', lambda: self.move_files(-1))
        m.addAction('Move down (Alt+Down)', lambda: self.move_files(1))
        m.addAction('Sort the files by name (numbers in order: 5, 7, 15, 30)', self.sort_files)
        m.addSeparator()
        m.addAction('Show in folder', self._reveal)
        m.exec(self.tree.viewport().mapToGlobal(pos))

    def _reveal(self):
        it = self._file_item(self.tree.currentItem())
        if it is not None:
            QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(os.path.dirname(it.data(0, ROLE_TRACE).path)))

    def _show_details(self):
        it = self.tree.currentItem()
        obj = it.data(0, ROLE_TRACE) if it is not None else None
        if isinstance(obj, Branch):
            scans = [t for t in obj.members if isinstance(t, cary_reader.Trace)]
            times = [t.elapsed for t in scans if t.elapsed is not None]
            lines = [f'{obj.title.split("   ")[0]}: {len(obj.members)} in this branch', '']
            if times:
                lines.append(f'run time {min(times):g} – {max(times):g} min')
            lines += [t.name if isinstance(t, cary_reader.Column) else self._trace_text(t) for t in obj.members[:400]]
            self.details.setPlainText('\n'.join(lines))
            return
        if isinstance(obj, (cary_reader.CaryFile, cary_reader.TableFile)):
            obj = obj.entries[0]
        if obj is None:
            self.details.setPlainText(''); return
        if isinstance(obj, cary_reader.Column):
            f = next((f for f in self.files if any(e is obj for e in f.entries)), None)   # identity: arrays inside
            head = [f'{obj.file_name}  ·  kinetics table, column {obj.index + 1}: {obj.name}', obj.path,
                    f'{len(obj.x)} rows, {np.nanmin(obj.x):g} – {np.nanmax(obj.x):g} min ({obj.time_header})'
                    + ('; drawn on the nm axis' if obj.is_wavelength else ''), '']
            self.details.setPlainText('\n'.join(head + (getattr(f, 'rows', None) or obj.lines)))
            return
        x = obj.x
        head = [f'{obj.file_name}  ·  spectrum {obj.index + 1}: {obj.name}  ·  {obj.describe}', obj.path,
                f'{len(x)} points, {np.nanmin(x):g} – {np.nanmax(x):g} ({obj.x_label}), y: {obj.y_label}', '']
        self.details.setPlainText('\n'.join(head + obj.lines))

    # ------------------------------------------------------------------------------------------ options
    def _folds(self):
        return {'side': [self.spec_side, self.kin_side], 'bottom': [self.spec_bottom, self.kin_bottom]}

    def set_folds(self, kind, on):
        """Show or fold away the settings panels ('side') or the tables under the plots ('bottom') of every tab."""
        if not hasattr(self, 'kin_bottom'):                 # (the menu is made before the tabs)
            return
        for f in self._folds()[kind]:
            f.set_open(on)
        a = self.fold_acts[kind]
        if a.isChecked() != on:
            a.blockSignals(True); a.setChecked(on); a.blockSignals(False)
        theme.settings().setValue(f'panels/{kind}', 'true' if on else 'false')
        self.redraw()

    def _cd_row(self):
        w = QtWidgets.QWidget(); h = QtWidgets.QHBoxLayout(w); h.setContentsMargins(0, 0, 0, 0); h.setSpacing(4)
        self.cd_res_label = QtWidgets.QLabel(i18n.tr('residues'))
        for w_ in (self.cd_conc, self.cd_path, self.cd_res_label, self.cd_res):
            h.addWidget(w_)
        h.addStretch(1)
        self._cd_fields()
        return w

    def _cd_fields(self):
        """c and l only matter for Δε / [θ]; the residues only per residue."""
        conv = self.cd_unit.currentData() != 'mdeg'
        self.cd_conc.setEnabled(conv); self.cd_path.setEnabled(conv)
        mre = self.cd_unit.currentData() == 'mre'
        self.cd_res.setVisible(mre)
        if hasattr(self, 'cd_res_label'):
            self.cd_res_label.setVisible(mre)
        if conv and not self.cd_conc.value():
            self.statusBar().showMessage('CD units: type the concentration (µM) beside them', 6000)

    def _legend_row(self):
        """Legend on / off with the size of its text (also: right-click the plot, or the mouse wheel over the legend)."""
        w = QtWidgets.QWidget(); h = QtWidgets.QHBoxLayout(w); h.setContentsMargins(0, 0, 0, 0); h.setSpacing(6)
        self.legend_on.setToolTip('Show the legend (Spectra and Analysis). Right-click the plot to hide it too;\n'
                                  'the mouse wheel over the legend makes its text larger or smaller.')
        h.addWidget(self.legend_on); h.addWidget(QtWidgets.QLabel(i18n.tr('size'))); h.addWidget(self.font_legend)
        h.addStretch(1)
        return w

    def kin_options(self):
        """The processing for the Analysis tab: that of the Spectra tab, with the derivative chosen in Values from."""
        o = self.options()
        d = self.k_signal.currentData()
        return o if d is None or d < 0 else spectra.Options(**{**o.__dict__, 'deriv': d})

    def options(self):
        return spectra.Options(smooth_method=self.sm_method.currentData(), window=self.sm_window.value(),
                               poly=self.sm_poly.value(), sigma=self.sm_sigma.value(), deriv=self.deriv.currentIndex(),
                               deriv_method=self.deriv_method.currentData(),
                               baseline=self.base_mode.currentData(), zero_wl=self.zero_wl.value(),
                               zero_wl2=self.zero_wl2.value(), anchors=self.anchors(),
                               anchor_curve=self.anchor_curve.currentData(),
                               normalize=self.mode.currentIndex() == 1, norm_lo=self.norm_lo.value(), norm_hi=self.norm_hi.value(),
                               mask_over=self.mask_over.isChecked(), ht_limit=self.ht_limit.value(),
                               ir_y=self.ir_y.currentData(), atr=self.atr_on.isChecked(), spikes=self.spikes_on.isChecked(),
                               background=self.bg_mode.currentData(), bg_width=self.bg_width.value(),
                               ka2=self.ka2_on.isChecked(), cd_unit=self.cd_unit.currentData(),
                               cd_conc=self.cd_conc.value(), cd_path=self.cd_path.value(), cd_residues=self.cd_res.value())

    def anchors(self):
        """The anchor wavelengths typed or picked."""
        out = []
        for part in re.split(r'[;,\s]+', self.anchor_text.text().strip()):
            try:
                out.append(float(part))
            except ValueError:
                pass
        return tuple(sorted(set(out)))

    def set_anchors(self, wavelengths):
        self.anchor_text.setText(', '.join(f'{w:g}' for w in sorted(wavelengths)))
        self._anchors_edited()

    def _anchors_edited(self):
        if self.anchors():
            self.base_mode.setCurrentIndex(self.base_mode.findData('anchors'))
        self.redraw()

    def toggle_anchor(self, wl):
        """A click in anchor mode: near an anchor (3 nm) removes it, elsewhere adds one."""
        now = list(self.anchors())
        near = [a for a in now if abs(a - wl) <= 3]
        self.set_anchors([a for a in now if a not in near] if near else now + [round(float(wl), 1)])

    def _base_fields(self):
        mode = self.base_mode.currentData()
        self.zero_wl.setEnabled(mode not in ('none', 'anchors'))
        self.zero_wl2.setEnabled(mode in ('range', 'line'))

    def _processing_fields(self):
        """Only the processing fields that matter for the chosen methods are enabled."""
        m, d, dm = self.sm_method.currentData(), self.deriv.currentIndex(), self.deriv_method.currentData()
        sg_deriv = d > 0 and dm == 'sg'
        self.sm_window.setEnabled(m in ('sg', 'ma') or sg_deriv)
        self.sm_poly.setEnabled(m == 'sg' or sg_deriv)
        self.sm_sigma.setEnabled(m == 'gauss')
        self.deriv_method.setEnabled(d > 0)

    def kinetics_wavelengths(self):
        return self.k_wls.wavelengths()

    def _cursor_to_kinetics(self, switch=True):
        """Add the λ cursor's wavelength to the Analysis tab's list (and open it)."""
        if self.cursor_wl is None:
            self.statusBar().showMessage('Click the spectra plot first to place the λ cursor', 5000); return
        self.k_wls.add(round(self.cursor_wl, 1))
        if switch:
            self.tabs.setCurrentIndex(1)
        self.redraw()

    # ------------------------------------------------------------------------------------------ cursor, zoom
    def _plot_clicked(self, wl):
        self._cursor_before = self.cursor_wl                # a double-click's first click takes this back
        self.set_cursor(wl)

    def set_cursor(self, wl, from_spin=False):
        self.cursor_wl = None if wl is None else float(wl)
        if not from_spin:
            self.cursor_spin.blockSignals(True); self.cursor_spin.setValue(self.cursor_wl or 0)
            self.cursor_spin.blockSignals(False)
        if self.cursor_wl is not None:
            self.cursor_slider.blockSignals(True); self.cursor_slider.setValue(round(self.cursor_wl * 2))
            self.cursor_slider.blockSignals(False)
        self.redraw()

    # ------------------------------------------------------------------------------------------ axis sliders
    def _axes_from_plot(self):
        """The axis sliders show the plot: bounds = the data's extent, values = the limits on show."""
        c = self.spec_plot
        has = bool(c.panels and self.all_traces())
        for w in (self.ax_x, self.ax_y, self.ax_y2, self.cursor_slider, self.auto_y):   # nothing to show: nothing to slide
            w.setEnabled(has)
        if not has:
            self.ax_y2.setVisible(False)
            return
        ax = c.ax
        self.ax_x.show_range(getattr(c, 'data_x', ax.get_xlim()), sorted(ax.get_xlim()))   # bounds: the files' wavelengths
        names = [p.get_ylabel() or f'panel {i + 1}' for i, p in enumerate(c.panels)]
        if [self.ax_panel.itemText(i) for i in range(self.ax_panel.count())] != names:
            self.ax_panel.blockSignals(True)
            cur = min(self.ax_panel.currentIndex(), len(names) - 1)
            self.ax_panel.clear(); self.ax_panel.addItems(names); self.ax_panel.setCurrentIndex(max(cur, 0))
            self.ax_panel.blockSignals(False)
        self.ax_panel.setVisible(len(names) > 2)            # two graphs: a slider each, nothing to choose
        self.ax_y2.setVisible(len(names) > 1)
        self._show_y(self.ax_y, c.panels[self._left_panel()])
        if len(names) > 1:
            self._show_y(self.ax_y2, c.panels[-1])
        if c.view and c.view.get('y'):
            self.auto_y.blockSignals(True); self.auto_y.setChecked(False); self.auto_y.blockSignals(False)
        lo_x, hi_x = self.ax_x.slider.bounds()              # the λ slider spans the data too
        self.cursor_slider.blockSignals(True)
        self.cursor_slider.setRange(round(lo_x * 2), round(hi_x * 2))
        if self.cursor_wl is not None:
            self.cursor_slider.setValue(round(self.cursor_wl * 2))
        self.cursor_slider.blockSignals(False)

    def _show_y(self, slider, p):
        """A Y slider shows graph p: bounds = its data's range (kept by _draw_group), values = the limits on show."""
        lo, hi = getattr(p, 'data_y', None) or sorted(p.get_ylim())
        pad = 0.25 * ((hi - lo) or abs(hi) or 1.0)
        slider.label.setText(p.get_ylabel().split(' (')[0][:14] or 'Y')
        span = abs(hi - lo) or 1.0
        slider.set_decimals(max(0, min(8, 3 - int(np.floor(np.log10(span))))))
        slider.show_range((lo - pad, hi + pad), sorted(p.get_ylim()))

    def _left_panel(self):
        """The graph of the left Y slider: the first of two, the one chosen of more."""
        n = len(self.spec_plot.panels)
        return 0 if n <= 2 else min(max(self.ax_panel.currentIndex(), 0), n - 1)

    def _set_y(self, lo, hi, panel):
        self.auto_y.blockSignals(True); self.auto_y.setChecked(False); self.auto_y.blockSignals(False)
        p = self.spec_plot.panels[panel]
        limits = (hi, lo) if p.yaxis_inverted() else (lo, hi)  # a reversed axis (2nd derivative in paper style) stays so
        self.spec_plot.set_limits(y=limits, panel=panel)

    def _y_from_slider(self, lo, hi):
        self._set_y(lo, hi, self._left_panel())

    def _y2_from_slider(self, lo, hi):
        self._set_y(lo, hi, len(self.spec_plot.panels) - 1)

    def _auto_y_toggled(self, on):
        if on:
            self.spec_plot.auto_y()
            self.redraw()

    def _cursor_dragged(self, v):
        self.cursor_spin.blockSignals(True); self.cursor_spin.setValue(v / 2); self.cursor_spin.blockSignals(False)
        self.st_cursor.setText(f'λ {v / 2:.1f} nm')

    def step_cursor(self, d):
        if self.cursor_wl is not None:
            self.set_cursor(self.cursor_wl + d)

    def reset_zoom(self):
        plot = (self.spec_plot, self.kin_plot, self.map_tab.plot)[self.tabs.currentIndex()]
        plot.reset_view()

    def _hover(self, x, y):
        if x is None:
            self.st_mouse.setText(''); return
        if self.tabs.currentIndex() == 0:
            self.st_mouse.setText(f'{x:.1f} nm   {y:.4g}')
        else:
            self.st_mouse.setText(f'{x:.4g}   {y:.4g}')

    # ------------------------------------------------------------------------------------------ drawing
    def redraw(self):
        """Redraw the open tab once the current burst of changes is over (ticking a file changes each of its rows)."""
        if not hasattr(self, '_redraw_timer'):
            self._redraw_timer = QtCore.QTimer(self, singleShot=True, interval=0)
            self._redraw_timer.timeout.connect(self.redraw_now)
        self._redraw_timer.start()

    def redraw_now(self):
        if not hasattr(self, 'kin_plot'):
            return
        self.refresh_series()
        traces = self.all_traces()
        n_all = len(self.all_traces(ticked_only=False, for_plot=False))
        self.st_files.setText(f'{len(self.files)} files · {len(traces)} of {n_all} spectra shown' if self.files else '')
        self.st_cursor.setText(f'x {self.cursor_wl:.1f} {spectra.x_unit(traces[0]) if traces else "nm"}'
                               if self.cursor_wl is not None else '')
        i = self.tabs.currentIndex()
        if i == 0:
            self.draw_spectra(traces)
        elif i == 1:
            self.draw_kinetics(traces)
        else:
            self.map_tab.draw(traces)
        self.show_title()
        self.note_state()

    def draw_spectra(self, traces, canvas=None):
        """The ticked spectra: one panel per kind (UV-vis above, fluorescence below) on a shared wavelength axis, or
        all on one plot (fluorescence on a right-hand axis unless normalised). Returns the peak-table rows."""
        c = canvas or self.spec_plot
        opts = self.options()
        self._triple = self.layout_mode.currentIndex() == 3
        if self._triple:                                    # Abs + Ex + Em: normalised, all on one scale
            opts = spectra.Options(**{**opts.__dict__, 'normalize': True})
        groups = [(k, name, [t for t in traces if t.kind == k]) for k, name in KINDS]
        groups = [g for g in groups if g[2]]
        # each kind its own panel: asked for, or when stacking (kinds on two y scales cannot stack on one plot)
        own_panels = self.layout_mode.currentIndex() == 0 or (self.mode.currentIndex() == 2 and not self._triple)
        keys, key_of = (spectra.series_of(traces) if self.layout_mode.currentIndex() == 2 and traces
                        else ([None], None))
        if keys != [None]:                                  # a panel per series (cell), MAX_PANELS at most
            if len(keys) > MAX_PANELS:
                self.statusBar().showMessage(f'{len(keys)} series: the first {MAX_PANELS} are shown (untick the others)',
                                             6000)
                keys = keys[:MAX_PANELS]
            groups = [(None, k, [t for t in traces if key_of(t) == k]) for k in keys]
            axes = c.layout(len(groups))
            where = list(zip(axes, groups))
        elif len(groups) > 1 and own_panels:
            axes = c.layout(len(groups))
            where = [(ax, g) for ax, g in zip(axes, groups)]
        else:
            d2 = self.d2_panel.isChecked() and traces and (len(groups) == 1 or opts.normalize) and not opts.deriv
            ax = c.layout(2, side=True)[0] if d2 else c.layout(1)[0]
            where = [(ax if i == 0 or opts.normalize else c.twin(ax), g) for i, g in enumerate(groups)]
        rows = []
        lo, hi = sorted((self.peak_lo.value(), self.peak_hi.value()))
        if traces and not spectra.uses_nm(traces[0]):       # that range is in nm: IR, Raman, X-ray over the whole scan
            lo, hi = -math.inf, math.inf
        for ax, (kind, name, group) in where:
            rows += self._draw_group(ax, group, opts, lo, hi, len(traces) <= MAX_PEAK_LABELS)
        has_d2 = keys == [None] and not (len(groups) > 1 and own_panels) \
            and self.d2_panel.isChecked() and bool(traces) and (len(groups) == 1 or opts.normalize) and not opts.deriv
        if has_d2:                                          # the same spectra, 2nd derivative, beside them
            o2 = spectra.Options(**{**opts.__dict__, 'deriv': 2, 'normalize': False})
            self._draw_group(c.panels[1], groups[0][2], o2, lo, hi, False)
        order = {id(t): i for i, t in enumerate(traces)}     # list order (traces compare by value: use identity)
        rows.sort(key=lambda r: order[id(r[0])])
        if traces:                                          # x: exactly the wavelengths of the files, no margins
            xs = [spectra.processed(t, opts)[:2] for t in traces]
            if self.paper():                                # paper style: only the part with data (no cutoff region)
                xs = [x[np.isfinite(y)] for x, y in xs]
            else:
                xs = [x for x, _y in xs]
            c.data_x = (min(float(x[0]) for x in xs if len(x)), max(float(x[-1]) for x in xs if len(x)))
            c.ax.set_xlim(c.data_x)
        panels = c.panels
        if traces:
            for ax in panels:
                if self.cursor_wl is not None and not self.paper():
                    ax.axvline(self.cursor_wl, color=theme.T['fig_fg'], lw=0.8, ls='--', alpha=0.7)
            several = ('Wavelength (nm)' if spectra.uses_nm(traces[0]) else   # kinds on one axis: its common name
                       'Wavenumber (cm⁻¹)' if spectra.x_unit(traces[0]) == 'cm⁻¹' else traces[0].x_label)
            panels[-1].set_xlabel(several if len(groups) > 1 and keys == [None] else traces[0].x_label)
            if c.side:                                      # side by side: each its own x title
                for ax in panels[:-1]:
                    ax.set_xlabel(panels[-1].get_xlabel())
            if len(panels) == 1 and len(groups) > 1 and keys == [None]:   # one plot: the axes say what they hold
                if opts.normalize:
                    panels[0].set_ylabel('Normalised (each to its maximum)')
                else:
                    panels[0].set_ylabel(f'{groups[0][2][0].y_label}  ({groups[0][1]}, left)')
                    c.twins[panels[0]].set_ylabel(f'{groups[1][2][0].y_label}  ({groups[1][1]}, right)')
            if len(panels) > 1 and not has_d2:              # say which panel is which, like LC viewer's cards
                for ax, (kind, name, group) in where:
                    if ax in panels:
                        ax.text(0.005, 0.985, name, transform=ax.transAxes, ha='left', va='top', fontsize=9,
                                fontweight='bold', color=theme.T['muted'], zorder=20,
                                bbox=dict(fc=theme.T['fig_bg'], ec='none', alpha=0.85, pad=1.5))   # readable over lines
            for ax in panels[:1] if has_d2 else panels:
                hs, ls = ax.get_legend_handles_labels()
                if ax in c.twins:
                    h2, l2 = c.twins[ax].get_legend_handles_labels(); hs += h2; ls += l2
                if self.legend_on.isChecked() and hs and len(hs) <= MAX_LEGEND:
                    ax.legend(hs, ls, fontsize=8, loc='upper right')
        else:
            ax = panels[0]
            ax.text(0.5, 0.5, 'Open Cary UV-vis (.DSW, .BSW) or fluorescence (.FBSW) files (Ctrl+O),\n'
                    'a folder (Ctrl+Shift+O), or drop them here',
                    ha='center', va='center', transform=ax.transAxes, color=theme.T['muted'])
            ax.set_xticks([]); ax.set_yticks([])
        if self._triple and traces:
            panels[0].set_ylabel('Normalised signal')
        c.style()
        c.apply_view()
        if self.paper() and traces:
            paper_axes(c, invert=opts.deriv == 2)
        if self.paper() and has_d2 and panels[1].yaxis_inverted() is False:   # (bands up, as in the paper)
            panels[1].invert_yaxis()
        if traces:
            set_aspect(c, None if c.side else self.plot_aspect())   # side by side: the two fill the area together
            self.finish_plot(c, 'spectra')
            if spectra.uses_nm(traces[0]) and self.top_axis.currentData():
                energy_axis(c, self.top_axis.currentData())
            text_axes(c, self.text_style())
        c.draw_idle()
        if canvas is None:
            self._fill_peak_table(rows)
            self._axes_from_plot()
            self._check_offset(traces, opts)
        return rows

    def _check_offset(self, traces, opts):
        """The note over the peak table when spectra sit below zero at their long-wavelength end (and no baseline is
        set): how many, how far, and a button that zeroes them there."""
        low = [] if opts.baseline not in ('', 'none') or opts.deriv or opts.normalize else spectra.below_zero(traces, opts)
        if low:
            wl = min(w for _t, _v, w in low)
            worst = min(low, key=lambda r: r[1])
            self._offset_wl = round(wl - 2)
            self.offset_note.setText(
                f'⚠ {len(low)} spectr{"um sits" if len(low) == 1 else "a sit"} below zero where nothing should absorb '
                f'(down to {worst[1]:.3f} Abs near {worst[2]:.0f} nm, {worst[0].label}): a baseline or blank offset.')
            self.offset_btn.setText(f'Zero at {self._offset_wl:g} nm')
        self.offset_row.setVisible(bool(low))

    def zero_offset(self):
        """Baseline 'At λ' at the long-wavelength end found by _check_offset."""
        self.base_mode.setCurrentIndex(self.base_mode.findData('point'))
        self.zero_wl.setValue(getattr(self, '_offset_wl', self.zero_wl.value()))
        self.redraw()

    def _draw_group(self, ax, traces, opts, lo, hi, label_peaks):
        """Spectra of one kind on one axis: overlaid, normalised or stacked; masked parts faint; peaks marked.
        Returns their peak-table rows (trace, (lambda max, value), value at cursor, peaks)."""
        mode = self.mode.currentIndex()                     # 0 overlay, 1 normalize, 2 stack
        data = [(t, *spectra.processed(t, opts)) for t in traces]
        sub = self._subtractor(traces, opts)
        if sub is not None:                                 # difference spectra
            data = [(t, x, sub(t, x, y)) for t, x, y in data]
        heights = []                                        # inside the peak range: an edge spike sets no spacing
        for _t, x, y in data:
            yy = y[(x >= lo) & (x <= hi) & np.isfinite(y)]
            if len(yy):
                heights.append(float(yy.max() - yy.min()))
        tallest = max(heights, default=1.0)
        step = self.offset.value() * (tallest or 1.0) if mode == 2 else 0.0
        rows, placed, faint, spans, inside, lines, every = [], [], [], [], [], [], []
        paper = self.paper()
        look = self._paper_look(data) if paper else {}
        fills = set()
        if self._triple:                                    # absorption black, excitation a grey fill, emission orange
            fg = theme.T['fig_fg']
            for t, _x, _y in data:
                sm = (t.scan_mode or '').lower()
                if t.kind != 'fluorescence':
                    look[id(t)] = (fg, 1.3, 3)
                elif sm.startswith('exc'):
                    look[id(t)] = ('#8C8C8C', 1.0, 2); fills.add(id(t))
                else:
                    look[id(t)] = (PAPER_FIRST, 1.3, 3)
        if paper:
            label_peaks = False                             # a journal figure: the bands are named in the text
        scheme = {} if paper else self._scheme_colours(data)
        for i, (t, x, y) in enumerate(data):
            off = i * step
            col = look.get(id(t), (scheme.get(id(t), self.colors.get(id(t), COLORS[0])),))[0]
            lines.append((x, y + off, col, t.label))
            inside.append(y[(x >= lo) & (x <= hi) & np.isfinite(y)] + off)
            every.append(y[np.isfinite(y)] + off)
            gone = ~np.isfinite(y)
            if opts.mask_over and gone.any():               # the masked part, faint, on the same scale as the rest
                full = spectra.processed(t, spectra.Options(**{**opts.__dict__, 'mask_over': False}))[1]
                ok = np.isfinite(y) & np.isfinite(full)
                a, b = np.polyfit(full[ok], y[ok], 1) if ok.sum() > 2 and np.ptp(full[ok]) > 0 else (1.0, 0.0)
                show = gone | np.r_[gone[1:], False] | np.r_[False, gone[:-1]]    # with a point either side
                fy = np.where(show, full * a + b, np.nan)
                if t.kind == 'absorbance':
                    fy[np.abs(t.sorted()[1]) >= spectra.OVER_RANGE] = np.nan
                faint.append((x, fy + off, col))
                spans += _runs(x, gone)
            if opts.deriv == 2:                             # bands are the minima of a 2nd derivative
                found = [(w, -v) for w, v in spectra.find_peaks(x, -y, self.prom_pct.value(), lo, hi, min_prominence=0)]
                lm = found[0] if found else (math.nan, math.nan)
            else:
                found = spectra.find_peaks(x, y, self.prom_pct.value(), lo, hi,
                                           min_prominence=0 if opts.deriv else spectra.MIN_PROMINENCE)
                if t.kind == 'ir' and 'ransm' in spectra.y_label(t, opts):  # IR in transmittance: the bands are the dips
                    found = [(w, -v) for w, v in spectra.find_peaks(x, -y, self.prom_pct.value(), lo, hi, min_prominence=0)]
                if t.kind == 'cd':                          # CD bands go both ways: the strongest first
                    found = sorted(found + [(w, -v) for w, v in spectra.find_peaks(
                        x, -y, self.prom_pct.value(), lo, hi, min_prominence=spectra.MIN_PROMINENCE)],
                        key=lambda p: -abs(p[1]))
                lm = found[0] if found else spectra.lambda_max(x, y, lo, hi)      # the highest band
            pk = found if self.peaks_on.isChecked() else []
            at = spectra.abs_at(x, y, self.cursor_wl, self.cursor_win.value()) if self.cursor_wl is not None else math.nan
            rows.append((t, lm, at, pk))
            if label_peaks:
                for wl, a in pk[:4]:
                    ax.plot([wl], [a + off], '^' if opts.deriv == 2 else 'v', color=col, ms=6, mec='none')
                    if not any(abs(wl - w2) < 12 and abs(a + off - a2) < 0.04 * (tallest or 1) for w2, a2 in placed):
                        placed.append((wl, a + off))
                        ax.annotate(spectra.peak_text(t, wl), (wl, a + off), xytext=(0, -12 if opts.deriv == 2 else 7),
                                    textcoords='offset points',
                                    ha='center', fontsize=8, color=col)
        many = len(lines) > MANY_LINES                      # hundreds of scans (a kinetics run): one collection
        if many:
            ax.add_collection(LineCollection([np.column_stack([x, y]) for x, y, _c, _l in lines],
                                             colors=[c for *_xy, c, _l in lines],
                                             linewidths=0.7 * self.line_w.value()), autolim=False)
        else:
            for (x, y, col, label), (t, _x, _y) in zip(lines, data):
                lw, z = look.get(id(t), (None, self.line_w.value(), 2))[1:]
                d = self.curve.get(id(t), {})               # Plot details of this curve
                kw = {}
                if d.get('marker'):
                    kw.update(marker=d['marker'], ms=4, markevery=max(1, len(x) // 40))
                ax.plot(x, y, color=col, lw=d.get('lw', lw), ls=d.get('ls', '-'), label=label, zorder=z, **kw)
                if d.get('fill') or id(t) in fills:
                    ax.fill_between(x, y, 0.0, color=col, alpha=0.25, lw=0, zorder=max(z - 1, 1))
                sd = t.__dict__.get('y_sd')
                if sd is not None and len(sd) == len(y):    # an average: mean ± SD
                    ax.fill_between(x, y - sd, y + sd, color=col, alpha=0.2, lw=0, zorder=max(z - 1, 1))
        # the y scale from the data drawn (a derivative: from the peak range, not the spikes at the cutoff edge)
        vals = np.concatenate(inside if opts.deriv else every) if lines else np.array([])
        if len(vals):
            a, b = float(vals.min()), float(vals.max())
            pad = 0.06 * (b - a or abs(b) or 1.0)
            ax.set_ylim(a - pad, b + pad)
            if ax in self.spec_plot.panels:                 # the Y slider's bounds (a twin axis has none)
                ax.data_y = (a, b)
        if faint and not paper:                             # drawn after the scale is set: not part of it
            yl = ax.get_ylim()
            if many:
                ax.add_collection(LineCollection([np.column_stack([fx, fy]) for fx, fy, _c in faint],
                                                 colors=[c for *_xy, c in faint], linewidths=0.6, alpha=0.3),
                                  autolim=False)
            else:
                for fx, fy, col in faint:
                    ax.plot(fx, fy, color=col, lw=0.7, alpha=0.3, scalex=False, scaley=False)
            ax.set_ylim(yl)
            for a, b in _merge(spans):
                ax.axvspan(a, b, color=theme.T['fig_grid'], alpha=0.25, lw=0, zorder=0)
        if self.iso_on.isChecked() and mode != 2:
            self._mark_isosbestic(ax, data)
        if paper and mode != 2 and not opts.deriv and len(data) >= 3:
            self._trend_arrows(ax, data, lo, hi)
        unit = ('Δ ' if sub is not None else '') + (spectra.y_label(traces[0], opts) if traces else '')
        ax.set_ylabel(unit + {0: '', 1: ' (normalised)', 2: ' (stacked)'}[mode])
        return rows

    def set_reference(self, t):
        self.ref_trace = t
        i = self.diff_mode.findData('ref')
        self.statusBar().showMessage(f'Reference spectrum: {t.label}', 6000)
        if self.diff_mode.currentIndex() == i:
            self.redraw()
        else:
            self.diff_mode.setCurrentIndex(i)

    def _subtractor(self, traces, opts):
        """transform(trace, x, y) -> y minus its reference (the first spectrum of its series, or the reference
        spectrum), interpolated on its wavelengths; None when nothing is subtracted."""
        mode = self.diff_mode.currentData()
        if mode == 'ref':
            ref = getattr(self, 'ref_trace', None)
            if ref is None:
                self.statusBar().showMessage('Right-click a spectrum in the list > Use as reference spectrum', 6000)
                return None
            refs = {None: spectra.processed(ref, opts)}
            key = lambda t: None
        elif mode == 'first':                               # the first by time / pH / ... (else the list's first)
            key = _series_of(traces)
            refs = {}
            for t, _x, _y in self._in_series_order([(t, None, None) for t in traces]):
                refs.setdefault(key(t), spectra.processed(t, opts))
        else:
            return None

        def transform(t, x, y):
            rx, ry = refs.get(key(t), (None, None))
            if rx is None:
                return y
            ok = np.isfinite(ry)
            if ok.sum() < 2:
                return y
            r = np.interp(x, rx[ok], ry[ok], left=np.nan, right=np.nan)
            return y - r
        return transform

    def _in_series_order(self, items):
        """(trace, ...) items sorted by the series variable (the Kinetics tab's x: time, pH, ...); items without a
        value keep their place after the others."""
        source, key = self.k_var.state()
        traces = [it[0] for it in items]
        source = spectra.resolve_source(traces, source)
        if source in ('order', 'clock'):
            return list(items)
        vals = [spectra.series_x(t, source, None, key) for t in traces]
        if all(v is None for v in vals):
            return list(items)
        order = sorted(range(len(items)), key=lambda i: (vals[i] is None, vals[i] if vals[i] is not None else 0, i))
        return [items[i] for i in order]

    def paper(self):
        """Paper-style plots: the View menu's choice, or the figure editor's while it draws."""
        return self._paper_override if self._paper_override is not None else self.paper_act.isChecked()

    def plot_aspect(self):
        """Each plot's height / width, or None to fill the plot area."""
        key = self.aspect_group.checkedAction().data()
        if key == 'auto':
            return PAPER_ASPECT if self.paper() else ORIGIN_ASPECT
        if key == 'fill':
            return None
        return self._custom_aspect if key == 'custom' else float(key)

    def _set_custom_text(self):
        self.aspect_acts['custom'].setText(f'Custom… ({self._custom_aspect:g})')
        if hasattr(self, 'aspect_combo'):
            self.aspect_combo.setItemText(self.aspect_combo.findData('custom'), f'Custom… ({self._custom_aspect:g})')

    def _sync_aspect_combo(self):
        if hasattr(self, 'aspect_combo'):
            self.aspect_combo.setCurrentIndex(self.aspect_combo.findData(self.aspect_group.checkedAction().data()))

    def set_aspect(self, key, value=None):
        """View > Plot proportions; 'custom' asks for the height / width (value: given instead, e.g. by a test)."""
        if key == 'custom':
            if value is None:
                value, ok = QtWidgets.QInputDialog.getDouble(
                    self, 'Plot proportions', 'Height / width of each plot\n(0.75 = 4:3, 1 = square, 0.5 = twice as wide):',
                    self._custom_aspect, 0.2, 3.0, 2)
                if not ok:
                    self.redraw(); return
            self._custom_aspect = float(value); self._set_custom_text()
        self.aspect_acts[key].setChecked(True)
        self._sync_aspect_combo()
        theme.settings().setValue('plot_aspect', str(self._custom_aspect) if key == 'custom' else key)
        self.redraw()

    def _paper_toggled(self, on):
        theme.settings().setValue('paper_style', 'true' if on else 'false')
        self.redraw()

    def _paper_look(self, data):
        """{id(trace): (colour, line width, zorder)} for paper style: the spectra of a time series grey, light (early)
        to black (late), its first spectrum orange on top (as in J. Nat. Prod. 2025, 88, 2301, Fig. 5); a series
        along pH / Ex / ... keeps its colours; a lone spectrum is black."""
        traces = [t for t, _x, _y in data]
        source = spectra.resolve_source(traces, self.k_var.state()[0])
        timed = spectra.variable_label(source).startswith('Time') or source == 'order'
        key = _series_of(traces)
        groups = {}
        for t, _x, _y in self._in_series_order(data):
            groups.setdefault(key(t), []).append(t)
        out = {}
        fg = np.array(matplotlib_colors.to_rgb(theme.T['fig_fg']))
        bg = np.array(matplotlib_colors.to_rgb(theme.T['fig_bg']))
        for members in groups.values():
            n = len(members)
            if n == 1 and len(groups) == 1:
                out[id(members[0])] = (matplotlib_colors.to_hex(fg), 1.0, 2)
            elif timed and n > 1:
                out[id(members[0])] = (PAPER_FIRST, 1.3, 3)
                for j, t in enumerate(members[1:]):
                    g = 0.75 * (1 - j / max(n - 2, 1))  # share of the background: light (early) to full (late)
                    out[id(t)] = (matplotlib_colors.to_hex(fg + (bg - fg) * g), 0.6 if n > 8 else 0.9, 2)
        return out

    def text_style(self):
        """Text & axes, resolved: font, sizes, frame ('box' / 'open'), ticks, minor, grid (bool), comma."""
        paper = self.paper()
        frame = self.frame.currentData()
        grid = self.grid_mode.currentData()
        return dict(font=self.font_family.family(), tick=self.font_tick.value(),
                    label=self.font_label.value(), legend=self.font_legend.value(),
                    frame=('open' if paper else 'box') if frame == 'auto' else frame,
                    ticks=self.ticks_dir.currentData(), minor=self.minor_on.isChecked(),
                    grid=(not paper) if grid == 'auto' else grid == 'on', comma=self.comma.isChecked())

    def _scheme_colours(self, data):
        """{id(trace): colour} from Lines & colours > Colours: a gradient (or distinct colours) over the spectra of
        this plot in series order; {} for each its own colour."""
        key = self.col_map.currentData()
        if key == 'own' or not data:
            return {}
        import matplotlib
        order = [t for t, _x, _y in self._in_series_order(data)]
        if self.col_rev.isChecked():
            order = order[::-1]
        cmap = matplotlib.colormaps[key]
        n = len(order)
        out = {}
        for j, t in enumerate(order):
            if key in ('tab10', 'Dark2'):
                c = cmap(j % cmap.N)
            else:                                           # the pale end of a one-colour map is left out
                lo = 0.25 if key in ('Greys', 'Blues', 'Reds', 'Purples', 'Greens', 'Oranges') else 0.0
                c = cmap(lo + (1 - lo) * (j / max(n - 1, 1)) * (0.95 if lo else 1.0))
            out[id(t)] = matplotlib_colors.to_hex(c)
        return out

    def colour_selected(self, t=None):
        """A colour dialog for spectrum t, else the one selected in the list."""
        if t is None:
            it = self.tree.currentItem()
            t = it.data(0, ROLE_TRACE) if it is not None else None
            if isinstance(t, (cary_reader.CaryFile, cary_reader.TableFile)) and len(t.entries) == 1:
                t = t.entries[0]
        if t is None or isinstance(t, Branch) or id(t) not in self.colors:
            self.statusBar().showMessage('Select a spectrum in the list first', 5000)
            return
        c = QtWidgets.QColorDialog.getColor(QtGui.QColor(self.colors[id(t)]), self, f'Colour of {t.label}')
        if c.isValid():
            self.colors[id(t)] = c.name()
            if self.col_map.currentData() != 'own':         # an own colour shows only with "each its own"
                self.col_map.setCurrentIndex(0)
            self._refresh_swatches(); self.redraw()

    def _place_text_section(self):
        """Text & axes appears in the side panel of the tab that is open."""
        i = self.tabs.currentIndex()
        if i == 1:
            self._text_away.insertWidget(max(self._text_away.count() - 1, 0), self.text_section)
        elif i == 0:
            g, r = self._text_home
            g.addWidget(self.text_section, r, 0)
        self.text_section.show()

    def _style_row(self):
        """The style list with its Save and Delete."""
        w = QtWidgets.QWidget(); h = QtWidgets.QHBoxLayout(w); h.setContentsMargins(0, 0, 0, 0); h.setSpacing(4)
        self.style_box = QtWidgets.QComboBox()
        self.style_box.setToolTip('A saved look: fonts, axes, colours and plot shape, applied with one click')
        self.fill_style_box()
        self.style_box.activated.connect(lambda _i: self.apply_style(self.style_box.currentData()))
        b = QtWidgets.QPushButton('Save…'); b.setToolTip('Save the settings now as a style'); b.clicked.connect(self.save_style)
        d = QtWidgets.QPushButton('Delete'); d.setToolTip('Delete the style chosen'); d.clicked.connect(self.delete_style)
        h.addWidget(self.style_box, 1); h.addWidget(b); h.addWidget(d)
        return w

    def _trend_arrows(self, ax, data, lo, hi):
        """Paper style: per series (3 spectra or more, in series order) an arrow above the band that rises most
        (up) and the one that falls most (down) from the first spectrum to the last, with its wavelength."""
        key = _series_of([t for t, _x, _y in data])
        groups = {}
        for t, x, y in self._in_series_order(data):
            groups.setdefault(key(t), []).append((x, y))
        groups = [m for m in groups.values() if len(m) >= 3]
        if len(groups) != 1:                                # several series on one axis: arrows would mix them up
            return
        members = groups[0]
        grid = members[0][0]
        Z = np.array([np.interp(grid, x, y, left=np.nan, right=np.nan) for x, y in members])
        inr = (grid >= lo) & (grid <= hi) & np.isfinite(Z).all(axis=0)
        if inr.sum() < 5:
            return
        g, Z = grid[inr], Z[:, inr]
        d = Z[-1] - Z[0]
        span = float(np.nanmax(Z) - np.nanmin(Z)) or 1.0
        top = float(np.nanmax(Z))
        y0, y1 = ax.get_ylim()
        marks = []
        for i, up in ((int(np.argmax(d)), True), (int(np.argmin(d)), False)):
            if abs(d[i]) < 0.05 * span:
                continue
            wl = float(g[i])
            if any(abs(wl - w) < 15 for w, _u in marks):
                continue
            marks.append((wl, up))
        for wl, up in marks:
            head = float(np.nanmax(Z[:, np.argmin(np.abs(g - wl))])) + 0.04 * span
            tail = head + 0.13 * span
            a, b = (tail, head) if not up else (head, tail)
            ax.annotate('', xy=(wl, b), xytext=(wl, a), zorder=16,
                        arrowprops=dict(arrowstyle='-|>', color=theme.T['fig_fg'], lw=1.2, mutation_scale=9))
            ax.annotate(f'{wl:.0f} {spectra.x_unit(data[0][0])}', (wl, tail), xytext=(4, -2), textcoords='offset points', ha='left',
                        va='top', fontsize=9, color=theme.T['fig_fg'], zorder=16)
        if marks:
            ax.set_ylim(y0, max(y1, top + 0.22 * span))
        self._trends = [(wl, 'up' if up else 'down') for wl, up in marks]

    def _time_factor(self, traces):
        """Minutes -> the Kinetics tab's time unit (1 when x is not a time)."""
        if not self.k_var.label(traces).startswith('Time'):
            return 1
        return {'min': 1, 'h': 1 / 60, 's': 60}[self.k_tunit.currentData()]

    def k_xlabel(self, traces):
        lab = self.k_var.label(traces)
        return lab.replace('(min)', f'({self.k_tunit.currentData()})') if lab.startswith('Time') else lab

    def _k_aspect_chosen(self, key):
        if key == 'custom':
            v, ok = QtWidgets.QInputDialog.getDouble(
                self, 'Plot proportions', 'Height / width of the Analysis plot\n(0.75 = 4:3, 1 = square):',
                self._k_custom, 0.2, 3.0, 2)
            if ok:
                self.set_k_aspect(v)

    def set_k_aspect(self, value):
        """The Analysis plot's own Custom height / width."""
        self._k_custom = float(value)
        i = self.k_aspect.findData('custom')
        self.k_aspect.setItemText(i, f'Custom… ({self._k_custom:g})')
        self.k_aspect.setCurrentIndex(i)
        theme.settings().setValue('k_custom_aspect', self._k_custom)
        self.redraw()

    def kin_aspect(self):
        """The Analysis plot's height / width, or None to fill."""
        key = self.k_aspect.currentData()
        if key == 'auto':
            return PAPER_ASPECT if self.paper() else ORIGIN_ASPECT
        if key == 'fill':
            return None
        return self._k_custom if key == 'custom' else float(key)

    def _lambda_max_to_kinetics(self):
        """The λmax of the ticked spectra (as the Spectra tab finds them) into the wavelength list."""
        rows = self.draw_spectra(self.all_traces()) if self.all_traces() else []
        found = sorted({round(float(r[1][0])) for r in rows if r[1] and r[1][0] == r[1][0]})
        if not found:
            self.statusBar().showMessage('No λmax: tick spectra first', 5000); return
        for wl in found:
            self.k_wls.add(wl)
        self.redraw()

    def _mark_isosbestic(self, ax, data):
        """The isosbestic points of each series (3 spectra or more) as crosses with their wavelength."""
        import analysis
        found = []
        groups = {}
        key = _series_of([t for t, _x, _y in data])
        for t, x, y in self._in_series_order(data):
            groups.setdefault(key(t), []).append((x, y))
        for key, members in groups.items():
            if len(members) < 3:
                continue
            grid = members[0][0]
            Z = np.array([np.interp(grid, x, y, left=np.nan, right=np.nan) for x, y in members])
            for p in analysis.isosbestic_points(grid, Z):
                ax.plot([p.wavelength], [p.value], 'x', color=theme.T['fig_fg'], ms=10, mew=2, zorder=15)
                ax.annotate(f'{p.wavelength:.0f}', (p.wavelength, p.value), xytext=(6, 6), textcoords='offset points',
                            fontsize=8, color=theme.T['fig_fg'], fontweight='bold', zorder=15)
                found.append(f'{p.wavelength:.1f} nm ({p.crossings}/{p.of} cross, spread ±{p.spread:.3g})')
        self._isosbestic = found
        self.statusBar().showMessage('Isosbestic points: ' + (', '.join(found) if found else 'none found'), 8000)

    def open_bands(self, t=None):
        """Band deconvolution of a spectrum: the one given, the one selected in the list, or the first ticked."""
        if not isinstance(t, cary_reader.Trace):
            it = self.tree.currentItem()
            t = it.data(0, ROLE_TRACE) if it is not None else None
            if not isinstance(t, cary_reader.Trace):
                ticked = self.all_traces()
                t = ticked[0] if ticked else None
        if t is None:
            self.statusBar().showMessage('Open or select a spectrum first', 5000); return
        from analysis_dialogs import BandsDialog
        opts = self.options()
        x, y = spectra.processed(t, opts)
        lo, hi = sorted((self.peak_lo.value(), self.peak_hi.value()))
        dlg = BandsDialog(t.label, x, y, lo, hi, spectra.y_label(t, opts), self)
        theme.register_window(dlg)
        dlg.exec()

    def _fill_peak_table(self, rows):
        tb = self.peak_table
        with _filling(tb):
            self._peak_rows_into(tb, rows)
        self._peak_rows = rows

    def _peak_rows_into(self, tb, rows):
        tb.setRowCount(len(rows))
        swatches = {}                                       # one icon per colour, not per row
        for r, (t, (lwl, la), at, pk) in enumerate(rows):
            dec = 1 if t.kind == 'fluorescence' else 4
            vals = [t.label, t.describe, f'{lwl:.1f}' if lwl == lwl else '', f'{la:.{dec}f}' if la == la else '',
                    f'{at:.{dec}f}' if at == at else '', ', '.join(spectra.peak_text(t, w) for w, _a in sorted(pk))]
            for col, v in enumerate(vals):
                item = QtWidgets.QTableWidgetItem(v)
                if col == 0:
                    c = self.colors.get(id(t), COLORS[0])
                    item.setIcon(swatches.setdefault(c, swatch(c)))
                elif col > 1:
                    item.setTextAlignment(QtCore.Qt.AlignmentFlag.AlignRight | QtCore.Qt.AlignmentFlag.AlignVCenter)
                tb.setItem(r, col, item)
        hdr = f'Value at cursor ({self.cursor_wl:.1f} nm)' if self.cursor_wl is not None else 'Value at cursor'
        tb.setHorizontalHeaderItem(4, QtWidgets.QTableWidgetItem(i18n.tr(hdr)))

    def k_interval(self):
        """(from, to) of the Kinetics x interval; None where empty."""
        def num(w):
            try:
                return float(w.text().replace(',', '.'))
            except ValueError:
                return None
        return num(self.k_lo), num(self.k_hi)

    def kinetics_rows(self, traces):
        """The rows of the Kinetics tab: spectra with x inside the interval (without an x: kept, listed last)."""
        source, key = self.k_var.state()
        traces = [t for t in traces if not t.is_blank]
        rows = spectra.kinetics(traces, self.kinetics_wavelengths(), self.kin_options(), source, self.k_win.value(), key)
        f = self._time_factor(traces)
        if f != 1:
            rows = [(r[0], None if r[1] is None else r[1] * f, *r[2:]) for r in rows]
        lo, hi = self.k_interval()
        return [r for r in rows if r[1] is None or ((lo is None or r[1] >= lo) and (hi is None or r[1] <= hi))]

    def clock_check(self, traces, rows):
        """Spectra whose time in the file name disagrees with the instrument's clock (spectra.clock_mismatches): only when
        the x is the time from the names, in minutes."""
        source, _key = self.k_var.state()
        if not traces or spectra.resolve_source(traces, source) != 'name':
            return []
        f = self._time_factor(traces) or 1
        return spectra.clock_mismatches([(r[0], None if r[1] is None else r[1] / f, r[3]) for r in rows])

    def set_eps_reference(self, t):
        """The spectrum the worked-out ε come from (None: the earliest of the series), e.g. a pure standard."""
        self.eps_ref = t
        self.statusBar().showMessage('Worked-out ε: from ' + (t.name if t is not None else 'the earliest spectrum'), 6000)
        self.redraw()

    EPS_MODELS = ('exp1', 'exp1_0', 'exp2', 'second', 'abc')     # kinetics with a start and an end

    def eps_from_fits(self, fits, lab_wl):
        """[(series, λ, (ε start, ±), (ε end, ±))] from each fitted kinetics and c₀: A(0) / (c₀·l) and the plateau
        A(x → ∞) / (c₀·l); ± from the 95 % band of the fit (/1.96). Empty without c₀ or a kinetics fit."""
        c0, l = self.k_c0.value() * 1e-6, self.k_path.value()
        if c0 <= 0 or l <= 0 or self.kin_options().deriv:
            return []
        out = []
        for lab, r in fits:
            if not r.ok or r.model not in self.EPS_MODELS or lab not in lab_wl:
                continue
            ends = np.array([0.0, 1e9])
            ys = r.curve(ends)
            band = r.band(ends) if hasattr(r, 'band') else None
            err = band / 1.96 if band is not None else [math.nan, math.nan]
            vals = [(float(ys[i]) / (c0 * l), float(err[i]) / (c0 * l)) for i in range(2)]
            out.append((lab, lab_wl[lab], vals[0], vals[1]))
        return out

    def _fill_eps_table(self, fits, lab_wl):
        rows = self.eps_from_fits(fits, lab_wl)
        t = self.k_eps_table
        t.setColumnCount(4)
        t.setHorizontalHeaderLabels(['Series', 'λ', 'ε at the start (M⁻¹cm⁻¹)', 'ε at the end (M⁻¹cm⁻¹)'])
        t.setRowCount(len(rows))
        def fmt(v):                                         # below zero: the fit does not describe that end
            text = f'{v[0]:.0f}' + (f' ± {v[1]:.0f}' if v[1] == v[1] else '')
            return text + ('   ⚠ below zero: the fit does not hold there' if v[0] < 0 else '')
        for i, (lab, wl, s, e) in enumerate(rows):
            for j, text in enumerate((lab, f'{wl:g}', fmt(s), fmt(e))):
                t.setItem(i, j, QtWidgets.QTableWidgetItem(text))
        t.resizeColumnsToContents()
        self.k_tabs.setTabText(self.k_tabs.indexOf(t), f'ε ({len(rows)})' if rows else 'ε')
        self._kin_eps = rows

    def _derive_eps(self, wls, timed):
        """ε at the wavelengths without a typed one, from the first typed ε and one spectrum - the one chosen with
        right-click > Use for the worked-out ε, else the earliest (at the start of a reaction, only what was put in):
        ε(λ) = ε(λ₀) · A(λ) / A(λ₀). Shown in the table; {λ: ε}."""
        out, note = {}, ''
        typed = [(j, wl, self.k_wls.eps_at(wl)) for j, wl in enumerate(wls) if self.k_wls.eps_at(wl)]
        first = min(timed, key=lambda r: r[1]) if timed else None
        ref = getattr(self, 'eps_ref', None)
        if ref is not None and any(ref is t for f in self.files for t in f.entries):
            x, y = spectra.processed(ref, self.kin_options())
            first = (ref, None, [spectra.abs_at(x, y, wl, self.k_win.value()) for wl in wls], None)
        c0, l = self.k_c0.value() * 1e-6, self.k_path.value()
        if not typed and c0 > 0 and l > 0 and first is not None and self.kin_options().deriv == 0:
            for j, wl in enumerate(wls):                    # ε = A / (c₀·l) of the reference spectrum
                a = first[2][j]
                if a is not None and np.isfinite(a):
                    out[wl] = a / (c0 * l)
            which = (f'the first spectrum, {first[0].file_name} ({first[1]:g})' if first[1] is not None else
                     f'{first[0].file_name} · {first[0].name}')
            note = (f'Worked out: ε = A / (c₀·l) of {which}, c₀ = {self.k_c0.value():g} µM, l = {l:g} cm. '
                    'For a kinetics, the ε tab under the plot has it from the fit at the start and at the end.')
        elif typed and first is not None and self.kin_options().deriv == 0:
            j0, wl0, e0 = typed[0]
            a0 = first[2][j0]
            if a0 and np.isfinite(a0) and abs(a0) > 1e-6:
                for j, wl in enumerate(wls):
                    a = first[2][j]
                    if not self.k_wls.eps_at(wl) and a is not None and np.isfinite(a):
                        out[wl] = e0 * a / a0
                which = (f'the first spectrum, {first[0].file_name} ({first[1]:g})' if first[1] is not None else
                         f'{first[0].file_name} · {first[0].name} (chosen with right-click > Use for the worked-out ε)')
                note = (f'Worked out: ε({wl0:g}) = {e0:g} typed, times A(λ) / A({wl0:g}) of {which}. '
                        'Type over it to use your own.')
        self.k_wls.set_derived(out, note)
        return out

    def draw_kinetics(self, traces, canvas=None):
        c = canvas or self.kin_plot
        fitting_on = self.k_fit.settings()[0]
        ax, ax_res = (c.layout(2, heights=[3, 1]) if fitting_on else (c.layout(1)[0], None))
        if ax_res is not None:
            ax_res.set_label('residuals')
        cols = self.table_columns()
        wls = self.kinetics_wavelengths()
        rows = self.kinetics_rows(traces) if wls else []
        timed = [r for r in rows if r[1] is not None]
        units = list(dict.fromkeys(spectra.y_label(t, self.kin_options()) for t in traces)) or ['Abs']
        ylab = 'F₀ / F' if self.k_sv.isChecked() else ' / '.join(units) + (' / first point' if self.k_norm.isChecked() else '')
        if self.k_conc.isChecked() and not self.k_norm.isChecked():
            ylab = 'Concentration (µM)'
        xlab = self.k_xlabel(traces) if traces or not cols else 'Time (min)'
        groups = list(dict.fromkeys(r[3] for r in timed))
        derived = self._derive_eps(wls, timed)
        series, k = [], 0                                   # the lines on the left axis: they are what gets fitted
        no_eps, errors, n_avg = [], {}, 0
        lab_wl = {}
        for name in groups:
            sel = [r for r in timed if r[3] == name]
            for j, wl in enumerate(wls):
                t = np.array([r[1] for r in sel], float)
                a = np.array([r[2][j] for r in sel], float)
                if self.k_sv.isChecked() and len(a) and a[0] == a[0]:
                    with np.errstate(divide='ignore', invalid='ignore'):
                        a = a[0] / a
                elif self.k_norm.isChecked() and len(a) and a[0] != 0 and a[0] == a[0]:
                    a = a / a[0]
                elif self.k_conc.isChecked():               # Beer-Lambert: µM, with this wavelength's ε
                    eps = self.k_wls.eps_at(wl) or derived.get(wl)
                    if not eps:
                        no_eps.append(f'{wl:g}')
                        continue
                    a = a / (eps * self.k_path.value()) * 1e6
                x_u = spectra.x_unit(traces[0]) if traces else 'nm'
                lab = f'{wl:g} {x_u}' if name is None else f'{name}, {wl:g} {x_u}'
                if self.k_avg.isChecked() and len(np.unique(np.round(t, 6))) < len(t):
                    keep = ~self.point_mask(lab, t)          # (an excluded replicate stays out of the mean)
                    t, a, sd, n = spectra.average_replicates(t[keep], a[keep])
                    errors[lab] = sd
                    n_avg = max(n_avg, int((n > 1).sum()))
                series.append((lab, self.series_colors.get(lab, COLORS[k % len(COLORS)]), t, a))
                lab_wl[lab] = wl
                k += 1
        lo_i, hi_i = self.k_interval()
        for col in cols:                                    # columns of kinetics tables (CSV files)
            keep = np.ones(len(col.x), bool)
            if lo_i is not None:
                keep &= col.x >= lo_i
            if hi_i is not None:
                keep &= col.x <= hi_i
            col = cary_reader.Column(col.name, col.x[keep], col.y[keep], col.path, col.index, col.count, col.time_header)
            y = col.y
            if self.k_norm.isChecked() and not col.is_wavelength and len(y) and y[0] and y[0] == y[0]:
                y = y / y[0]
            if col.is_wavelength:
                c.twin(ax).plot(col.x, y, marker='o', ls='--' if self.k_lines.isChecked() else 'none', mfc='none', ms=4,
                           lw=1.0, color=self.colors.get(id(col), COLORS[0]),
                           label=self.column_name(col, cols))  # dashed: the nm axis
            else:
                series.append((self.column_name(col, cols), self.colors.get(id(col), COLORS[0]), col.x, y))
            k += 1
        unit = xlab[xlab.find('(') + 1:xlab.find(')')] if '(' in xlab else ''
        f_time = self._time_factor(traces)
        self._kin_factor = {s[0]: f_time for s in series[:len(series) - len([c_ for c_ in cols if not c_.is_wavelength])]}
        masks = {s[0]: self.point_mask(s[0], s[2]) for s in series}
        self._kin_fits = series_widgets.draw_series(ax, series, self.k_fit.settings(), unit, self.k_lines.isChecked(),
                                                    ax_res=ax_res if series else None, paper=self.paper(),
                                                    band=self.k_band.isChecked(), excluded=masks, errors=errors)
        n_out = sum(int(m.sum()) for m in masks.values())
        self._kin_series = series
        self._kin_unit = unit
        self._fill_eps_table(self._kin_fits, lab_wl if not (self.k_norm.isChecked() or self.k_sv.isChecked()
                                                            or self.k_conc.isChecked()) else {})
        if canvas is None:
            text = series_widgets.fit_text(self._kin_fits, unit)
            self.k_results.setText(f"<span style='color:{theme.T['text']}'>{text}</span>")
            self.k_results_box.setVisible(bool(text))
            lines = text.count('<br>') + 1 if text else 0
            self.k_results_box.setFixedHeight(min(118, 8 + 21 * lines) if text else 0)
            self._fill_fit_table(self._kin_fits, unit)
        if ax_res is not None and (timed or cols):
            ax_res.set_xlabel(xlab)
        nm_cols = [col for col in cols if col.is_wavelength]
        if timed or cols:
            if ax_res is None:                              # with residuals the label goes under them
                ax.set_xlabel(xlab)
            plain = [col for col in cols if not col.is_wavelength]
            if timed:
                ax.set_ylabel(ylab)
            elif plain:                                     # one column: its own name; several: 'Value'
                ax.set_ylabel((self.column_name(plain[0], cols) if len(plain) == 1 else 'Value')
                              + (' / first' if self.k_norm.isChecked() else ''))
            else:
                ax.set_yticks([])
            if c.ax2 is not None:
                ax2_cols = [col for col in cols if col.is_wavelength]
                c.ax2.set_ylabel(self.column_name(ax2_cols[0], cols) if len(ax2_cols) == 1 else 'Wavelength (nm)')
            if k > 1 or self.legend_on.isChecked():
                hs, ls = ax.get_legend_handles_labels()
                if c.ax2 is not None:
                    h2, l2 = c.ax2.get_legend_handles_labels(); hs += h2; ls += l2
                ax.legend(hs, ls, fontsize=8, loc='best')
        else:
            if not traces:
                msg = 'Tick the spectra of a series in the list, or open a kinetics table (CSV: time, values)'
            elif not wls:
                msg = ('Choose a wavelength for the plot: add one or more under Wavelengths, on the right,\n'
                       'or click the spectra in the Spectra tab and press "Use in analysis".\n'
                       'Then, if you like, limit the time / pH / condition range with "only from … to".')
            else:
                msg = (f'No spectrum has a value for "{xlab}": name the files like …_t30min / …_pH7,\n'
                       'or choose another x above')
            ax.text(0.5, 0.5, msg, ha='center', va='center', transform=ax.transAxes, color=theme.T['muted'])
            ax.set_xticks([]); ax.set_yticks([])
        c.style(); c.apply_view()
        if self.paper() and (timed or cols):
            paper_axes(c, invert=self.kin_options().deriv == 2)
        if (timed or cols) and ax_res is None:              # with residuals under it: the two fill the area together
            set_aspect(c, self.kin_aspect())
        if timed or cols:
            self.finish_plot(c, 'kinetics')
            text_axes(c, self.text_style())
        c.draw_idle()
        if canvas is None:
            self._fill_kin_table(*self.kinetics_table(rows, wls, cols))
        self.k_note.setStyleSheet(f"color: {theme.T['muted']};")
        missing = len(rows) - len(timed)
        note = ('Uses the ticked spectra and the display options of the Spectra tab (smooth, zero, normalise).'
                if traces else '')
        if cols:
            note += ('   ' if note else '') + (f'{len(cols)} table column{"s" * (len(cols) > 1)} from CSV; '
                                               'wavelength columns on the right-hand nm axis.')
        no_eps = sorted(set(no_eps), key=float)
        if n_avg:
            note += f'   {n_avg} time{"s" * (n_avg > 1)} with replicates: their mean ± SD.'
        clash = self.clock_check(traces, rows)
        if clash:
            note += '   Check the names: ' + '; '.join(
                f'{t.file_name} says {v:g} min but was collected at ≈{c:.0f} min' for t, v, c in clash[:3]) \
                + (f' (and {len(clash) - 3} more)' if len(clash) > 3 else '') + '.'
        self.k_note.setText(i18n.tr(note) + (f'   {missing} spectra have no value for x and are left out of the plot.'
                                    if missing else '')
                            + (f'   {n_out} points excluded from the fits (crosses).' if n_out else '')
                            + (f'   Type ε for {", ".join(no_eps)} nm (Wavelengths) to plot it as a concentration.'
                               if no_eps else ''))

    def fit_table(self, fits, unit):
        """(header, rows) of the fit results: one row per series, each parameter with its error, the derived values
        (t½, ...), R², the points; a global fit says which parameters were shared."""
        ok = [(lab, r) for lab, r in fits if r.ok]
        if not fits:
            return [], []
        names = list(fitting.MODELS[fits[0][1].model][3])
        derived = list(dict.fromkeys(d for _l, r in ok for d in r.derived()))
        header = ['Series', 'Model', 'Shared'] + sum(([n, f'± {n}'] for n in names + derived), []) + ['R²', 'Points']
        rows = []
        for lab, r in fits:
            row = [lab, fitting.MODELS[r.model][0], ', '.join(r.shared)]
            if not r.ok:
                rows.append(row + [r.error]); continue
            d = r.derived()
            for n in names:
                row += list(r.params.get(n, (None, None)))
            for n in derived:
                row += list(d.get(n, (None, None)))
            rows.append(row + [r.r2, r.n])
        return header, rows

    def _fill_fit_table(self, fits, unit):
        header, rows = self.fit_table(fits, unit)
        tb = self.k_fit_table
        with _filling(tb):
            tb.setColumnCount(max(len(header), 1)); tb.setHorizontalHeaderLabels([i18n.tr(h) for h in header] or ['(tick Fit above)'])
            tb.setRowCount(len(rows))
            for r, cells in enumerate(rows):
                for col, v in enumerate(cells):
                    if isinstance(v, float):
                        v = '' if v != v else f'{v:.6g}'
                    item = QtWidgets.QTableWidgetItem('' if v is None else str(v))
                    if col >= 3:
                        item.setTextAlignment(QtCore.Qt.AlignmentFlag.AlignRight | QtCore.Qt.AlignmentFlag.AlignVCenter)
                    tb.setItem(r, col, item)
        self.k_tabs.setTabText(1, f'Fit results ({len(rows)})' if rows else 'Fit results')

    def _on_map(self, fn):
        """Map-tab analyses from the menu: show the map (drawn from the ticked spectra), then run them."""
        self.tabs.setCurrentWidget(self.map_tab)
        self.redraw_now()
        fn()

    def show_eem(self):
        """The Map tab on its excitation-emission map (fluorescence of one sample at two excitations or more)."""
        self.show_experiment('fluorescence')
        self.show_kind('fluorescence')
        self.tabs.setCurrentWidget(self.map_tab)
        self.redraw_now()
        c = self.map_tab.choice
        i = next((k for k in range(c.count()) if c.itemText(k).startswith('EEM')), -1)
        if i < 0:
            self.statusBar().showMessage('No EEM: tick the emission spectra of one sample at two excitations or more', 8000)
            return
        c.setCurrentIndex(i)
        self.map_tab.scale.setCurrentIndex(self.map_tab.scale.findData('log'))

    def open_quantum_yield(self):
        """The relative quantum yield of the fluorescence spectra open (the ticked ones first)."""
        ticked = [t for t in self.all_traces(any_experiment=True) if t.kind == 'fluorescence']
        every = [t for t in self.all_traces(ticked_only=False, any_experiment=True) if t.kind == 'fluorescence']
        fluor = ticked + [t for t in every if all(t is not u for u in ticked)]
        if not fluor:
            self.statusBar().showMessage('Open the emission spectra of the sample and of the standard first', 6000)
            return
        uv = [t for t in self.all_traces(ticked_only=False, any_experiment=True) if t.kind == 'absorbance']
        from qy_dialog import QuantumYieldDialog
        dlg = QuantumYieldDialog(fluor, uv, self.options(), self, rows=ticked or fluor[:1])
        theme.register_window(dlg)
        dlg.exec()

    def open_arrhenius(self):
        fits = [f for f in getattr(self, '_kin_fits', []) if f[1].ok]
        if not any(r.params.get('k') or r.params.get('k1') for _l, r in fits):
            QtWidgets.QMessageBox.information(self, APP_NAME, 'Fit the series first (Fit, with a first-order, second-order or '
                                              'two-exponential model): the dialog uses their rate constants.')
            return
        from arrhenius_dialog import ArrheniusDialog
        dlg = ArrheniusDialog(fits, getattr(self, '_kin_unit', 'min') or 'min', self)
        theme.register_window(dlg)
        dlg.exec()

    def kinetics_table(self, rows, wls, cols):
        """(header, rows) of the kinetics table: the series from spectra, then the ticked columns of kinetics tables,
        each value under its own heading."""
        wls = wls if rows else []                           # no spectra: no empty absorbance columns
        header = ['Series', 'File', 'Spectrum', 'Collected', self.k_xlabel(self.all_traces())] + [
            f'{("A", "dA", "d²A")[self.kin_options().deriv]} {w:g} '
            f'{spectra.x_unit(self.all_traces()[0]) if self.all_traces() else "nm"}' for w in wls] + [
            self.column_name(c, cols) for c in cols]
        out = [[ser or '', t.file_name, t.name, '' if t.collected is None else f'{t.collected:%Y-%m-%d %H:%M:%S}', tm,
                *vals, *[None] * len(cols)] for t, tm, vals, ser in rows]
        for j, c in enumerate(cols):
            for tm, v in zip(c.x, c.y):
                out.append([c.name, c.file_name, '', '', float(tm), *[None] * len(wls),
                            *[float(v) if i == j else None for i in range(len(cols))]])
        return header, out

    def _fill_kin_table(self, header, rows):
        tb = self.kin_table
        with _filling(tb):
            tb.setColumnCount(len(header))
            tb.setHorizontalHeaderLabels([i18n.tr(h) for h in header])
            tb.setRowCount(len(rows))
            for r, cells in enumerate(rows):
                for col, v in enumerate(cells):
                    if isinstance(v, float):
                        v = '' if v != v else f'{v:.2f}' if col == 4 else f'{v:.4f}'
                    item = QtWidgets.QTableWidgetItem('' if v is None else str(v))
                    if col >= 4:
                        item.setTextAlignment(QtCore.Qt.AlignmentFlag.AlignRight | QtCore.Qt.AlignmentFlag.AlignVCenter)
                    tb.setItem(r, col, item)

    # ------------------------------------------------------------------------------------------ export
    def _ask_save(self, title, name, filt):
        d = theme.settings().value('export_dir', '') or theme.settings().value('last_dir', '')
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, title, os.path.join(d, name), filt)
        if path:
            theme.settings().setValue('export_dir', os.path.dirname(path))
        return path

    def _default_name(self, suffix):
        tr = self.all_traces() or self.table_columns()
        one_file = len({t.path for t in tr}) == 1           # e.g. all the scans of one kinetics run
        base = os.path.splitext(tr[0].file_name)[0] if one_file else (
            os.path.basename(os.path.dirname(tr[0].path)) if tr else 'spectra')
        return f'{base}_{suffix}'

    def export_csv(self):
        i = self.tabs.currentIndex()
        if i == 1:
            self.export_kinetics()
        elif i == 2:
            self.export_map()
        else:
            self.export_spectra()

    def export_series(self):
        """The ticked spectra of each series (the cells of a kinetics run, reacao / controle, ...) into a CSV each."""
        tr = [t for t in self.all_traces() if not t.is_blank]
        keys, key_of = spectra.series_of(tr) if tr else ([None], None)
        if keys == [None]:
            self.statusBar().showMessage('The ticked spectra are one series: use Export CSV (Ctrl+E)', 6000); return
        d = theme.settings().value('export_dir', '') or theme.settings().value('last_dir', '')
        folder = QtWidgets.QFileDialog.getExistingDirectory(self, 'Export each series into this folder', d)
        if not folder:
            return
        theme.settings().setValue('export_dir', folder)
        base = self._default_name('').rstrip('_')
        for k in keys:
            members = [t for t in tr if key_of(t) == k]
            spectra.write_spectra_csv(os.path.join(folder, f'{base}_{_safe(k)}.csv'), members, self.options())
        self.statusBar().showMessage(f'Saved {len(keys)} series ({", ".join(keys)}) to {folder}', 8000)

    def export_map(self):
        if self.tabs.currentIndex() != 2:
            self.map_tab.draw(self.all_traces())
        if not len(self.map_tab.values):
            self.statusBar().showMessage('No map to export: tick the spectra of a series (Map tab)', 6000); return
        path = self._ask_save('Export the map', self._default_name('map.csv'), 'CSV (*.csv)')
        if path:
            n = self.map_tab.export_csv(path)
            self.statusBar().showMessage(f'Saved the map ({n} rows) to {path}', 8000)

    def current_fits(self):
        """[(where, series label, FitResult)] of the fits on show."""
        out = [('Analysis', lab, r) for lab, r in getattr(self, '_kin_fits', [])]
        out += [('Map tab', lab, r) for lab, r in self.map_tab.side.fit_results]
        return out

    def fits_table(self):
        """(header, rows) of the fits on show: one row per parameter."""
        rows = []
        for where, lab, r in self.current_fits():
            if not r.ok:
                continue
            for name, (v, e) in list(r.params.items()) + list(r.derived().items()):
                rows.append([where, lab, fitting.MODELS[r.model][0], fitting.MODELS[r.model][1], name, v, e, r.r2, r.n])
        return ['Plot', 'Series', 'Model', 'Formula', 'Parameter', 'Value', 'Error', 'R2', 'Points'], rows

    def export_fits(self):
        fits = [f for f in self.current_fits() if f[2].ok]
        if not fits:
            self.statusBar().showMessage('No fit results: tick Fit above a series plot first', 6000); return
        path = self._ask_save('Export the fit results', self._default_name('fits.csv'), 'CSV (*.csv)')
        if path:
            spectra.write_table_csv(path, *self.fits_table())
            self.statusBar().showMessage(f'Saved {len(fits)} fits to {path}', 8000)

    def export_spectra(self):
        tr = self.all_traces()
        if not tr:
            self.statusBar().showMessage('Nothing to export: tick some spectra', 5000); return
        path = self._ask_save('Export the ticked spectra', self._default_name('spectra.csv'), 'CSV (*.csv)')
        if path:
            spectra.write_spectra_csv(path, tr, self.options(), self._subtractor(tr, self.options()))
            self.statusBar().showMessage(f'Saved {len(tr)} spectra to {path}', 8000)

    def peaks_table(self):
        """(header, rows) of the peak table of the ticked spectra."""
        rows = self.draw_spectra(self.all_traces()) if self.tabs.currentIndex() != 0 else getattr(self, '_peak_rows', [])
        cur = f'Value at {self.cursor_wl:.1f} nm' if self.cursor_wl is not None else 'Value at cursor'
        out = [[t.file_name, t.name, t.describe, t.y_label, lwl, la, at, '; '.join(f'{w:.1f}' for w, _a in sorted(pk))]
               for t, (lwl, la), at, pk in rows]
        return ['File', 'Spectrum', 'Type', 'Unit', 'lambda max (nm)', 'Value at lambda max', cur, 'Peaks (nm)'], out

    def export_peaks(self):
        header, out = self.peaks_table()
        if not out:
            self.statusBar().showMessage('Nothing to export: tick some spectra', 5000); return
        path = self._ask_save('Export the peaks table', self._default_name('peaks.csv'), 'CSV (*.csv)')
        if path:
            spectra.write_table_csv(path, header, out)
            self.statusBar().showMessage(f'Saved the peaks table to {path}', 8000)

    def open_stokes(self):
        d = graph_tools.StokesDialog(self)
        theme.register_window(d)
        d.exec()

    def save_for_journal(self, column):
        """One step: the plot of the open tab at a journal column width (figure_dialog.quick_save)."""
        if not self.all_traces() and not self.table_columns():
            self.statusBar().showMessage('Tick some spectra first', 5000); return
        import figure_dialog
        journal = str(theme.settings().value('figure/journal', 'ACS'))
        if figure_dialog.journal_size(journal, column) is None:
            self.statusBar().showMessage(f'{journal} has no {column} column size: ACS used', 6000)
        key = ('spectra', 'analysis', 'map')[self.tabs.currentIndex()]
        path = self._ask_save('Save for a journal', self._default_name(f'{key}_{column}col.pdf'), figure_dialog.FORMATS)
        if not path:
            return
        w, h = figure_dialog.quick_save(self, column, path)
        self.statusBar().showMessage(f'Saved {path} ({w:g} × {h:.0f} mm, {journal})', 8000)

    def open_figure_editor(self):
        if not self.all_traces() and not self.table_columns():
            self.statusBar().showMessage('Tick some spectra first', 5000); return
        from figure_dialog import FigureDialog
        dlg = FigureDialog(self)
        theme.register_window(dlg)
        dlg.exec()

    def save_report(self):
        if not self.files:
            self.statusBar().showMessage('Open some files first', 5000); return
        path = self._ask_save('Save a report', self._default_name('report.pdf'), 'PDF report (*.pdf);;Excel workbook (*.xlsx)')
        if not path:
            return
        import report
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            report.write(self, path)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, 'Report', f'Could not write {path}:\n{e}'); return
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self.statusBar().showMessage(f'Saved the report to {path}', 8000)

    def export_kinetics(self):
        wls = self.kinetics_wavelengths()
        rows = self.kinetics_rows(self.all_traces()) if wls else []
        cols = self.table_columns()
        if not rows and not cols:
            self.statusBar().showMessage('Nothing to export: tick spectra and add a wavelength in the Analysis tab', 6000)
            return
        path = self._ask_save('Export the analysis table', self._default_name('analysis.csv'), 'CSV (*.csv)')
        if path:
            spectra.write_table_csv(path, *self.kinetics_table(rows, wls, cols))
            self.statusBar().showMessage(f'Saved the analysis table to {path}', 8000)

    def save_figure(self):
        i = self.tabs.currentIndex()
        path = self._ask_save('Save figure', self._default_name(('spectra', 'kinetics', 'map')[i] + '.png'),
                              'PNG image (*.png);;SVG drawing (*.svg);;PDF (*.pdf)')
        if not path:
            return
        canvas = (self.spec_plot, self.kin_plot, self.map_tab.plot)[i]
        draw = (self.draw_spectra, self.draw_kinetics, self.map_tab.draw)[i]
        self._save_light(canvas, lambda: draw(self.all_traces(), canvas), path)

    def save_series_figure(self):
        """The series plot beside the map (Map tab): the value at the selected wavelength against time, pH, ..."""
        if self.tabs.currentIndex() != 2:
            self.tabs.setCurrentIndex(2); self.redraw_now()
        sp = self.map_tab.side
        path = self._ask_save('Save the series plot', self._default_name('series.png'),
                              'PNG image (*.png);;SVG drawing (*.svg);;PDF (*.pdf)')
        if path:
            self._save_light(sp.plot, self.redraw_now, path)

    def _save_light(self, canvas, draw, path):
        saved = dict(theme.T)
        try:                                                # figures are saved in the light theme (for papers)
            theme.set('light')
            draw()
            canvas.fig.savefig(path, dpi=300)
        finally:
            theme.T.clear(); theme.T.update(saved)
            self.redraw_now()
        self.statusBar().showMessage(f'Saved {path}', 8000)

    # ------------------------------------------------------------------------------------------ theme, help, window
    def _retheme(self):
        self._set_icons()
        self.redraw()

    def toggle_theme(self):
        k = 'light' if theme.is_dark() else 'dark'
        theme.save_pref(k); theme.apply(QtWidgets.QApplication.instance(), k)
        for key, a in getattr(self.theme_menu, 'theme_actions', {}).items():
            a.setChecked(key == k)

    def show_help(self):
        QtWidgets.QMessageBox.about(self, f'{APP_NAME} {__version__}', HELP)

    def _fill_recent(self):
        self.recent_menu.clear()
        for i, p in enumerate(recent_files()):
            a = self.recent_menu.addAction(f'&{i + 1}  {os.path.basename(p.rstrip("/" + os.sep))}')
            a.setToolTip(p); a.setStatusTip(p)
            a.triggered.connect(lambda _c=False, p=p: self.open_paths([p]))
        if not recent_files():
            self.recent_menu.addAction('(none yet)').setEnabled(False)
        else:
            self.recent_menu.addSeparator()
            self.recent_menu.addAction('Clear the list').triggered.connect(lambda: theme.settings().remove('recent'))

    SETTINGS = ('mode', 'offset', 'layout_mode', 'sm_method', 'sm_window', 'sm_poly', 'sm_sigma', 'deriv', 'deriv_method',
                'base_mode', 'zero_wl', 'zero_wl2', 'norm_lo', 'norm_hi', 'peaks_on', 'prom_pct', 'peak_lo', 'peak_hi', 'legend_on',
                'k_win', 'k_signal', 'k_avg', 'k_c0', 'k_sv', 'k_norm', 'k_lines', 'k_conc', 'k_path', 'hide_blanks', 'mask_over', 'k_tunit', 'k_aspect',
                'col_map', 'col_rev', 'line_w', 'top_axis', 'ht_limit', 'cd_unit', 'cd_conc', 'cd_path', 'cd_res', 'ir_y', 'atr_on', 'spikes_on', 'bg_mode', 'bg_width', 'ka2_on', 'anchor_text', 'anchor_curve', 'd2_panel', 'k_band', 'font_family', 'font_tick', 'font_label', 'font_legend', 'frame',
                'ticks_dir', 'minor_on', 'grid_mode', 'comma')

    def _load_settings(self):
        s = theme.settings()
        try:
            self._k_custom = float(s.value('k_custom_aspect', 0.81))
        except (TypeError, ValueError):
            pass
        self.k_aspect.setItemText(self.k_aspect.findData('custom'), f'Custom… ({self._k_custom:g})')
        try:                                                # the wavelengths and their ε, as last time
            self.k_wls.setValue(json.loads(s.value('options/k_wl_rows', '[]')))
        except (TypeError, ValueError):
            pass
        for name, w in (('variable', self.k_var), ('fit', self.k_fit)):   # their groups keep the others in step
            v = s.value(f'options/{name}')
            if isinstance(v, (list, tuple)) and 2 <= len(v) <= len(w.state()):
                w.set_state([str(x).lower() == 'true' if x in ('true', 'false') else x for x in v])
                w.group.push(w)
        for name in self.SETTINGS:
            v = s.value(f'options/{name}')
            if v is None:
                continue
            w = getattr(self, name)
            try:
                if isinstance(w, FontBox):
                    w.set_family(str(v))
                elif isinstance(w, QtWidgets.QComboBox):
                    w.setCurrentIndex(int(v))
                elif isinstance(w, QtWidgets.QCheckBox):
                    w.setChecked(str(v).lower() in ('true', '1'))
                elif isinstance(w, QtWidgets.QLineEdit):
                    w.setText(str(v))
                elif isinstance(w, QtWidgets.QSpinBox):
                    w.setValue(int(float(v)))
                else:
                    w.setValue(float(v))
            except (TypeError, ValueError):
                pass

    def _save_settings(self):
        s = theme.settings()
        s.setValue('options/k_wl_rows', json.dumps(self.k_wls.value()))
        s.setValue('options/variable', list(self.k_var.state())); s.setValue('options/fit', list(self.k_fit.state()))
        for name in self.SETTINGS:
            w = getattr(self, name)
            v = (w.family() if isinstance(w, FontBox)
                 else w.currentIndex() if isinstance(w, QtWidgets.QComboBox) else w.isChecked() if isinstance(w, QtWidgets.QCheckBox)
                 else w.text() if isinstance(w, QtWidgets.QLineEdit) else w.value())
            s.setValue(f'options/{name}', v)

    def closeEvent(self, e):
        theme.save_geometry(self, 'viewer')
        self._save_settings()
        super().closeEvent(e)

    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls():
            e.acceptProposedAction()

    def dropEvent(self, e):
        paths = [u.toLocalFile() for u in e.mimeData().urls() if u.isLocalFile()]
        if paths:
            self.open_paths(paths)


HELP = f"""<b>{APP_NAME} {__version__}</b> - Varian / Agilent Cary spectra: UV-vis (Cary 50: .DSW, baselines .BSW, scanning
kinetics .BSK), fluorescence (Cary Eclipse: .FBSW, .FDSW), the CSV the instruments export, and kinetics tables (CSV:
time, values).<br><br>
<b>Scanning kinetics (.BSK)</b>: the cells are separated automatically - in the list each cell is a branch (Sample1
(97 scans, 0–480 min), …) that ticks / unticks as a whole, and each cell's scans are drawn in their own colour, light
(early) to dark (late). Layout "Panel per series" puts each cell in its own panel; File &gt; Export each series writes a
CSV per cell. Each cell is its own series against the run time stored with each scan (x: "Time - automatic" or
"kinetics run"). The run's baselines are a branch of their own, hidden like cell blanks; time traces made in the Cary
software (absorbance against time) are a branch too and appear in the Analysis tab.
<br><br>
<b>Open</b>: Ctrl+O (files), Ctrl+Shift+O (every .DSW of a folder), File &gt; Open recent, or drop files / folders on the
window. Ctrl+PgUp / Ctrl+PgDn replace the selected file by the previous / next one of its folder.<br><br>
<b>List</b>: tick the spectra to show; a file with several scans lists each one. Double-click the colour to change it.
The cell blanks of multi-cell scans (Cell1 Blank, …) are hidden unless you untick that option. Details shows what the instrument stored (time, method, parameters).<br><br>
<b>Plot</b>: drag a box to zoom, wheel zooms the wavelengths (Ctrl+wheel the absorbance), right-drag pans,
double-click or F shows everything. Click to place the λ cursor (Ctrl+Left / Right move it); the table gives each
spectrum's λmax (its highest band in the search range; the highest point when it has no band), its peaks and
the absorbance at the cursor.<br><br>
<b>Display</b> (as in LC viewer): Overlay, Normalize (each to its maximum in a range) or Stack (each on its own level;
spacing in heights of the tallest). UV-vis and fluorescence together: Layout Panels (absorbance above, fluorescence
below, one wavelength axis; x zoom moves both) or One plot (fluorescence on a right-hand axis, or one scale when
normalised). Zero at a wavelength. Mask cutoff / scatter leaves out the UV-vis solvent cutoff (the instrument reads 10
there, or jumps about) and, in fluorescence, scattered excitation light at Ex and 2 × Ex and readings at the detector
ceiling.<br><br>
<b>Sliders</b> (as in LC viewer): under the spectra, a range slider for the wavelengths and one for the absorbance /
intensity (drag an end, or the band to move it; or type the limits; moving Y switches Auto Y off; Reset axes = F);
with UV-vis and fluorescence in two panels, choose which panel the Y slider sets. The λ cursor has a slider too, and
the Map one for the wavelength and one for the moment / pH.<br><br>
<b>Smoothing and derivatives</b> (third row): Savitzky-Golay (window, polynomial order), moving average (window) or
Gaussian (σ in nm); 1st or 2nd derivative by Savitzky-Golay (window, order) or finite differences. Each unmasked stretch
is processed on its own. On a 2nd derivative the bands are minima: those are marked and listed. Everything else -
Kinetics, Map, export - uses the processed spectra.<br><br>
<b>Kinetics and other analysis</b> is in the Analysis tab (and beside the Map), not on the Spectra tab: place the λ cursor on
the spectra and press "Use in analysis" to plot the value there against time, pH, the excitation wavelength, a number
after a text in the names, or the list order.<br><br>
<b>Fit</b> (Kinetics, Map): first order (A·e^(−kx)+C, decay or rise), first order without offset, two
exponentials, second order, linear, or a titration curve (pKa). Optional x range. Results: each parameter ± its
standard error, t½, R²; a ⚠ marks parameters the data do not determine. File &gt; Export the fit results.<br><br>
<b>Analysis</b> (Ctrl+K): empty until you choose a wavelength (type one or more, or "Use in analysis" under the
spectra); "only from … to" keeps the spectra whose time / pH / … lies in that interval. Then the value at those
wavelengths against the series variable over the ticked spectra,
and the columns of kinetics tables you open (a CSV whose first column is time: tempo_min, time (h)…; wavelength
columns such as lambda_maximo_nm go on a right-hand nm axis). When the same spectrum name comes back in every file
(multi-cell runs: reacao, controle), each name is its own series.<br><br>
<b>Map</b> (Ctrl+M): the spectra of one series as a heat map - wavelength across, time / pH / … up (replicates averaged)
- with the spectrum of the selected row under it and the value at the selected wavelength beside it (with a fit).
Click the map to pick a moment and a wavelength; Up / Down and Left / Right step. Colour scale over the peak range:
full, robust (1–99 %), or symmetric around 0 for derivatives.<br><br>
<b>Export</b>: Ctrl+E saves what the open tab shows as CSV (spectra, kinetics table, or the map); File menu: the
peaks table, the kinetics table, the map, the fit results. Ctrl+S saves the plot of the open tab, File &gt; Save the
Map's series plot the one beside the map (PNG 300 dpi, SVG, PDF; always in the light theme).<br><br>
<b>Baseline</b> (Spectra tab): subtract the value at λ₁, the mean over λ₁–λ₂, or the straight line from λ₁ to λ₂ (a
sloping offset from scattering or lamp drift). <b>Subtract</b>: difference spectra - each minus the first of its series,
or minus a reference (right-click a spectrum &gt; Use as reference). <b>Isosbestic</b>: crosses where nearly all the
spectra of a series cross the first one; the status bar gives each with how many cross and their spread (a wide
spread: not a clean two-form change). <b>Bands…</b>: a spectrum as a sum of Gaussian / Lorentzian bands, fitted in
energy (cm⁻¹) by default, with residuals and a table (centre, FWHM, area, share).<br><br>
<b>Analysis</b> extras: "As concentration" plots c = A / (ε·l) in µM; the fit's "shared" fits every series at once with
that parameter in common (one k for all the cells, one pKa for all the wavelengths); residuals under the fit; the
"Fit results" tab lists every series. <b>Arrhenius / Eyring…</b>: type the temperature of each fitted series - Ea, A,
ΔH‡, ΔS‡, ΔG‡.<br><br>
<b>Map</b> extras: "minus first" (difference map), contours, logarithmic colours; <b>Components (SVD)…</b> - how many
species (the components explaining 99.9 % of the variance), their spectra and profiles; <b>pKa (whole spectrum)…</b> -
with the map up the pH, every spectrum as a mix of the forms (1-3 pKa) over all wavelengths at once: the forms' spectra,
the distribution, the fit at two wavelengths and each spectrum's residual (it warns when a pKa is outside the range,
doubled, or barely improves the fit). <b>EEM</b> (Analysis menu): the emission spectra of one sample at two
excitations or more as a map up the excitation wavelength.<br><br>
<b>Quantum yield</b> (Analysis menu): one row per solution - sample or standard, its emission, its absorbance at Ex
(typed or read from an open UV-vis spectrum). One of each: single point; several: the gradient method with its error.
Standards (quinine sulfate, fluorescein, rhodamines, …) and solvents' refractive indices are offered; check the Φ
against the value your lab uses.<br><br>
<b>Sessions</b> (File menu): save the files, ticks, colours, options, wavelengths, fits, reference and map as a .spvs
file; open it (or drop it on the window) to come back to the same state.<br><br>
<b>Figure for publication</b> (Ctrl+Shift+S): one plot or several side by side with (a), (b), … at a journal's column
width (ACS, RSC, Elsevier, Nature, Springer, slide), font size, line width; PNG / TIFF at 300-1200 dpi or SVG / PDF /
EPS. <b>Report</b>: a PDF (summary, plots, tables) or an Excel workbook (files, spectra, peaks, kinetics, fits, map).
<br><br><b>Paper-style plots</b> (View menu, and "Paper style" in
the figure editor): open axes, ticks out, no grid, Arial in figures; a time series grey from light (early) to black
(late) with its first spectrum orange and arrows at the bands that rise and fall; kinetics as grey markers (square,
circle, …) with red fitted curves; a 2nd derivative with its bands pointing up. Kinetics "time in" min / h / s (k in
the same unit). Each spectra plot keeps the paper's proportions (height = 0.84 × width), and shows only the
wavelengths with data (no masked cutoff region).
<br><br><b>Graph menu</b> (and a right click on a plot; double-click outside the plot box for the axes): axis titles,
limits, tick spacing, log and reversed scales; legend names, place and frame (on Analysis also each series' colour);
vertical and horizontal lines, text, arrows and pictures - drag them with the mouse, double-click to edit, right-click to
remove; copy the graph (Ctrl+Shift+C); the worksheet of the tab (copy it into Origin or Excel); export for Origin (.dat:
long name, units, comments rows). <b>Plot details</b> (right-click a spectrum in the list): colour, line, width, symbols,
fill, legend name. <b>Styles</b> (Text &amp; axes): a saved look, applied with one click; "Origin" is built in.
<b>Edit</b>: Undo / Redo (Ctrl+Z / Ctrl+Y); Simple math (average with SD, sum, difference, ratio, scale: a new
"Calculated" entry - export it to keep it, sessions do not save it); Dilution correction (A × (V₀ + v) / V₀).
<b>Blank</b>: right-click a spectrum &gt; Use as the blank of the ticked spectra: subtracted everywhere (plots, Analysis,
map, exports). <b>Layout</b> "Abs + Ex + Em": normalised on one plot, excitation (Scan mode of the Eclipse) a grey fill;
"2nd derivative panel beside" next to the spectra.
<br><br><b>Baseline: Anchor points</b> (Baseline &amp; subtract): type wavelengths, or tick "Click the plot" and click
them; the baseline runs through the spectrum's value at each, by straight lines or a smooth curve (triangles on the axis
mark them). <b>Legend</b>: drag it with the mouse (Graph &gt; Legend… to put it back); Display &gt; Legend and its size,
right-click the plot to hide it, or the mouse wheel over it for larger / smaller text (a legend too big for its graph
shrinks to fit). <b>Analysis</b>: Values from takes the spectra or their 1st / 2nd derivative; an ε typed at one
wavelength gives the others (grey) from the first spectrum, ε(λ) = ε(λ₀)·A(λ)/A(λ₀) - type over one to use your own;
right-click a spectrum &gt; Use for the worked-out ε to take them from it instead (a pure standard).
<b>Replicates</b> (Analysis &gt; Plot): spectra at the same time / pH are averaged, with ± their standard deviation;
the note under the plot also flags a file whose time in the name disagrees with the instrument's clock.
<br><br><b>CD units</b> (Display): Δε = θ(mdeg) / (32982·c·l), [θ] = θ / (10·c·l), or [θ] per residue, with the c (µM) and
l (cm) typed beside them. <b>Axis on top</b> (Text &amp; axes): energy (eV) or wavenumber over a UV-vis plot.
<b>Stokes shift</b> (Analysis menu): each emission spectrum against an absorption spectrum - Δλ, Δν̃ (cm⁻¹), ΔE (eV).
<b>File &gt; Save for a journal</b>: the plot at a single / 1.5 / double column width of the journal last chosen in
Figure for publication. <b>Folding panels</b>: the arrow at the edge of the settings, the title over a table, or
View &gt; Settings panel / Tables under the plots (Ctrl+Alt+P, Ctrl+Alt+T). <b>Series</b> (above the tabs): all the series, or
one at a time - the arrows, or Ctrl+PgUp / Ctrl+PgDown, cycle through them (NaOH, KOH, …). Files that cannot be opened are listed
under the file list.
<br><br><b>The y axis of each graph</b>: with two graphs, the Y slider on the left moves the top one and the one on the right the
bottom one (with more, the right one the last, and a list chooses for the left one); double-click to the left of a graph (its numbers or title) for its y title, limits, ticks and scale.
<br><br><b>Title and legend</b> (Text &amp; axes): type a title; Edit legend…, or double-click the legend, renames its entries;
drag it to move it.
<br><br><b>Radiation tabs</b> (above Spectra, Analysis and Map): one per kind of radiation of the files open - <b>UV-vis</b>
(absorbance, fluorescence, CD), <b>Infrared</b> (IR, Raman), <b>X-ray</b>. The tab decides what the list, the plots, the fits
and the exports work on, and keeps its own titles, annotations, zoom and wavelengths. The kinds of a tab share its x axis
(nm; cm⁻¹; 2θ) and are drawn as panels (Layout) or on one plot; the <b>Show</b> boxes beside the tabs leave a kind out
(e.g. only absorbance and CD). <b>IR, Raman, X-ray files</b>: .spc, .spa, .dx, .jdx, .dpt, .xrdml, .ras,
.rasx, .uxd, .brml, .xy, .xye, and text tables whose header names wavenumber, Raman shift or 2-theta. IR is drawn from high
to low wavenumber (Graph &gt; Axes to change it), with the dips marked when it is in transmittance.
<br><b>Corrections</b> (on IR, Raman and X-ray tabs): IR as absorbance or %T, a simple ATR correction; removing cosmic-ray
spikes; background by rubber band, asymmetric least squares or SNIP; stripping Cu Kα₂. They reach Analysis, Map and exports.
 PerkinElmer: .sp (Spectrum) and its .asc export. Shimadzu UVProbe .spc (UV-1800, UV-2600, ...). Bruker OPUS (.0, .1, ...: the absorbance, else the single channel)
and Renishaw WiRE .wdf (Raman; a series or map as one spectrum each, the first 500).
<br><br><b>Circular dichroism</b>: JASCO .jws files (J-715, J-720, J-815) and their text exports open with a trace per
channel: CD ticked, HT and absorbance ready to tick. CD readings above the HT limit (Display section) are masked. Peaks are
marked both ways. Right-click a solvent's spectrum &gt; Use as the blank to subtract it.
<br><br><b>Excluding points</b> (Analysis tab, Points and fit tools, or right-click a point): an excluded point stays
visible as a cross but leaves the fits and Compare models. <b>Global fit of the whole spectra</b> (same section, or the Map
tab): A → B (→ C (→ D)) over every wavelength at once on the map's series, giving the rates, each species' spectrum and
its concentration. The same curves fit whichever rate goes to which step, so every order is listed with how much negative
absorbance its spectra would need: choose by that and by the chemistry. <b>Inner-filter correction</b> (Edit menu):
F × 10^((A_ex + A_em) / 2) from the matching UV-vis spectrum, for a centre-read 1 cm cell; unreliable above about A = 0.3.
<br><br><b>Fits</b>: "fixed" holds parameters at a value (C=0, k=0.1), shown as (fixed) in the results. Consecutive (A → B → C) - mathematically the same curve as two exponentials, so the numbers fit
equally; it is the chemistry that says which applies, and the rates may be either way round. Custom equation: any
function of x, with starting values after ";" (a*exp(-k*x)+c ; k=0.1). 95 % confidence band (Plot section).
<b>Compare models…</b>: every model on one series, ranked by AICc. <b>k vs concentration…</b>: the fitted rates
against equivalents or µM: k₂ and the order. <b>Integrate</b> and <b>Batch</b> (Analysis menu): areas between two
wavelengths; a whole folder through the same options into one table (Excel or CSV). Files: .xlsx, .txt and .dat tables
open too (x in the first column; Origin's three header rows are understood).
<br><br><b>pKa</b> fit (Analysis and the Map's side plot): choose "pKa" and the number of pKa (1-4); with
several, "shared" can hold all the pKa in common over the wavelengths. A pKa the data do not pin down is flagged.
The Map's "pKa (whole spectrum)…" also takes 1-4.
<br><br><b>Analysis tab</b> (was Kinetics): the settings on the right - Wavelengths (a list: type λ and Add, "Add the
λ cursor", "Add the λmax of the ticked spectra", or "Use in analysis" under the spectra; type each one's ε for "As
concentration"), x axis, y axis, Plot (its own Plot shape). Font and axes come from the Spectra tab's Text &amp; axes.
<br><br><b>Spectra tab layout</b>: the plot with the Abs range slider on its left and
the wavelength slider below; the settings on the right in fold-up sections (Display, Lines &amp; colours, Peaks,
Baseline &amp; subtract, Normalise, Smoothing &amp; derivative - click a title to open or close it; drag the bar
between plot and settings to resize). <b>Lines &amp; colours</b>: each spectrum its own colour (double-click it in
the list, right-click &gt; Colour…, or the button), or a gradient / distinct colours over each plot's spectra in
series order; Reverse; line width. <b>Text &amp; axes</b> (Spectra and Kinetics plots): font, size of the numbers,
the axis titles and the legend, frame (full box / open), ticks out / in / across, minor ticks, grid, decimal comma.
<br><br><b>Plot proportions</b> (View menu, or Plot shape): the Spectra and Kinetics plots fill
their area, or keep a shape - like the paper (0.84), 4:3, 3:2, 16:9, square, or a height / width you type (Custom…);
the figure editor and the report use it too.
<br><br><b>Language</b>: View &gt; Language &gt; Português for the interface in Portuguese (plots, messages and this help
stay in English).<br><br>
Log file: {applog.LOG_FILE}"""


def folder_files(d):
    """The scans of a folder in natural name order: the Cary files (.DSW, .BSW, .FBSW, .FDSW) and the .csv files that
    are not just the export of one of them (same name)."""
    names = os.listdir(d)
    import other_formats
    binary = [n for n in names if n.lower().endswith(cary_reader.BINARY) or other_formats.is_opus(os.path.join(d, n))]
    stems = {os.path.splitext(n)[0].lower() for n in binary}
    csvs = [n for n in names if n.lower().endswith(cary_reader.TEXT_EXPORTS) and os.path.splitext(n)[0].lower() not in stems]
    return [os.path.join(d, n) for n in sorted(binary + csvs, key=natural_key)]


def recent_files():
    v = theme.settings().value('recent', [])
    if isinstance(v, str):
        v = [v]
    return [p for p in (v or []) if os.path.exists(p)]


def add_recent(path):
    path = os.path.abspath(path)
    lst = [p for p in recent_files() if os.path.normcase(p) != os.path.normcase(path)]
    theme.settings().setValue('recent', [path] + lst[:7])


def _series_of(traces):
    """trace -> its series, as series_names groups them (one series when no name repeats, e.g. scans named by pH)."""
    return spectra.series_of(traces)[1]


class Branch:
    """A series branch in the file list (the cells of a kinetics run): its title and the spectra under it."""

    def __init__(self, title, members):
        self.title, self.members = title, members


def _safe(name):
    """A file-name part from a series name."""
    return re.sub(r'[^\w.-]+', '_', name).strip('_') or 'series'


class _filling:
    """Fill a QTableWidget fast: with "resize to contents" columns Qt measures every column at each setItem (a .BSK
    with 485 scans took 28 s); here the columns are sized once, at the end."""

    def __init__(self, tb):
        self.tb, self.head = tb, tb.horizontalHeader()

    def __enter__(self):
        self.tb.setUpdatesEnabled(False)
        self.head.setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Interactive)

    def __exit__(self, *exc):
        self.tb.resizeColumnsToContents()
        self.head.setStretchLastSection(True)
        self.tb.setUpdatesEnabled(True)
        return False


def _runs(x, m):
    """(x first, x last) of each run of True in m."""
    out, start = [], None
    for i, v in enumerate(m):
        if v and start is None:
            start = i
        if start is not None and (not v or i == len(m) - 1):
            end = i if v else i - 1
            out.append((float(x[start]), float(x[end])))
            start = None
    return out


def _merge(spans):
    """Overlapping (lo, hi) intervals joined."""
    out = []
    for a, b in sorted(spans):
        if out and a <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a, b))
    return out


def main(argv=None):
    argv = sys.argv if argv is None else argv
    applog.setup()
    app = theme.make_app(argv, APP_NAME)
    import notebook_client                                   # "Open in Xpectra" on the lab notebook: xpectra://open?…
    paths = []
    for a in argv[1:]:
        if notebook_client.is_link(a):
            p = notebook_client.open_link(a)
            if p:
                paths.append(p)
        elif not a.startswith('-'):
            paths.append(a)
    w = MainWindow(paths)
    w.show()
    return app.exec()


if __name__ == '__main__':
    sys.exit(main())
