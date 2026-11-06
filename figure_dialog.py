"""
figure_dialog.py - figures for papers (File > Figure for publication…): one plot or several side by side (Spectra,
Kinetics, Map) at a journal's column width, with the font size, line width, grid and panel letters chosen, previewed
as they will be saved (PNG / TIFF at 300-1200 dpi, or SVG / PDF / EPS, vector).

render() draws the tabs again into the panels of a new figure (matplotlib sub-figures), in the light theme, with the
zoom each plot has on screen; the report (report.py) uses it too.
"""
import io
import math
import string

from matplotlib.figure import Figure
from matplotlib.text import Text
from PyQt6 import QtCore, QtGui, QtWidgets

import theme
from plotcanvas import PlotCanvas

MM = 1 / 25.4                                               # inches per mm
PRESETS = (('Custom', None, None), ('ACS · single column', 82.5, 8), ('ACS · double column', 177.8, 8),
           ('RSC · single column', 83.0, 8), ('RSC · double column', 171.0, 8),
           ('Elsevier · single column', 90.0, 8), ('Elsevier · 1.5 column', 140.0, 8),
           ('Elsevier · double column', 190.0, 8), ('Nature · single column', 89.0, 7),
           ('Nature · double column', 183.0, 7), ('Springer · single column', 84.0, 8),
           ('Springer · double column', 174.0, 8), ('Slide 16:9', 254.0, 14))
PANELS = (('spectra', 'Spectra'), ('kinetics', 'Analysis'), ('map', 'Map'))
LETTERS = (('none', 'none'), ('a', 'a'), ('(a)', '(a)'), ('A', 'A'), ('(A)', '(A)'))
FORMATS = 'PNG image (*.png);;TIFF image (*.tif);;SVG drawing (*.svg);;PDF (*.pdf);;EPS (*.eps)'


class SubCanvas:
    """What the draw functions of the viewer use of a PlotCanvas, on a sub-figure of a bigger figure."""
    layout = PlotCanvas.layout
    twin = PlotCanvas.twin
    style = PlotCanvas.style
    apply_view = PlotCanvas.apply_view
    ax = PlotCanvas.ax
    ax2 = PlotCanvas.ax2

    def __init__(self, subfig, view=None):
        self.fig = subfig
        self.panels, self.twins = [], {}
        self.view = view

    def draw_idle(self):
        pass


def _drawers(win):
    return {'spectra': (win.spec_plot, win.draw_spectra), 'kinetics': (win.kin_plot, win.draw_kinetics),
            'map': (win.map_tab.plot, win.map_tab.draw)}


def render(win, panels, width_mm, height_mm, columns=1, font=8.0, line=1.0, grid=True, letters='(a)', paper=None):
    """A new Figure with the plots named in panels ('spectra', 'kinetics', 'map'), columns side by side.
    paper: True / False draws in paper style or not (Arial, open axes, ...); None: as the viewer does."""
    n = max(len(panels), 1)
    columns = max(1, min(columns, n))
    rows = math.ceil(n / columns)
    fig = Figure(figsize=(width_mm * MM, height_mm * MM), layout='constrained')
    subs = fig.subfigures(rows, columns, squeeze=False)
    saved = dict(theme.T)
    traces = win.all_traces()
    win._paper_override = paper
    try:
        theme.set('light')
        for k, name in enumerate(panels):
            source, draw = _drawers(win)[name]
            sub = subs[k // columns][k % columns]
            c = SubCanvas(sub, source.view)
            draw(traces, c)
            sub.set_facecolor('white')
            if letters != 'none' and n > 1:
                ch = string.ascii_lowercase[k]
                label = letters.replace('a', ch).replace('A', ch.upper())
                sub.suptitle(label, x=0.005, ha='left', fontsize=font + 1, fontweight='bold')   # room kept for it
        for sub in subs.flat[n:]:                           # an empty cell of the grid
            sub.set_facecolor('white')
        _finish(fig, font, line, grid, win.paper())
    finally:
        theme.T.clear(); theme.T.update(saved)
        win._paper_override = None
    fig.set_facecolor('white')
    return fig


def _finish(fig, font, line, grid, paper=False):
    """The chosen font size and line width over everything the draw functions made; paper: Arial, as journals ask."""
    small = max(font - 1, 4)
    if paper:
        for t in fig.findobj(Text):
            t.set_fontfamily(['Arial', 'DejaVu Sans'])
    for ax in fig.get_axes():
        ax.tick_params(labelsize=small, width=0.6 * line, length=3)
        ax.xaxis.label.set_size(font); ax.yaxis.label.set_size(font); ax.title.set_size(font)
        ax.xaxis.get_offset_text().set_size(small); ax.yaxis.get_offset_text().set_size(small)   # the "1e-5"
        for sp in ax.spines.values():
            sp.set_linewidth(0.7 * line)
        if not grid and ax.get_label() != '<colorbar>':
            ax.grid(False)
        for ln in ax.lines:
            ln.set_linewidth(ln.get_linewidth() * line)
            ln.set_markersize(min(ln.get_markersize(), 3.0) * math.sqrt(line))   # screen-sized dots are blobs on paper
        for coll in ax.collections:
            try:
                lw = coll.get_linewidth()
                coll.set_linewidth([w * line for w in lw] if len(lw) else lw)
            except (TypeError, AttributeError):
                pass
        for t in ax.texts:
            if t.get_gid() != 'annot':                      # an annotation keeps the size given to it
                t.set_fontsize(small)
        leg = ax.get_legend()
        if leg is not None:
            for t in leg.get_texts():
                t.set_fontsize(small)
            if leg.get_title():
                leg.get_title().set_fontsize(small)
    for t in fig.findobj(Text):
        if t.get_fontsize() > 3 * font and not t.get_fontweight() == 'bold':                     # nothing huge left over
            t.set_fontsize(font)


def journal_size(journal, column):
    """(width mm, font pt) of a journal's single / 1.5 / double column ('single', '1.5', 'double'); None if it has none."""
    for name, w, f in PRESETS:
        if w is not None and name.split(' · ')[0] == journal and name.endswith(f'{column} column'):
            return w, f
    return None


def quick_save(win, column, path):
    """The plot of the open tab at a journal's column width in one step: the journal last used in the figure editor
    (ACS at first), its font size, the editor's line width, grid and dpi; the height keeps the editor's proportions.
    Returns the size used (width mm, height mm)."""
    s = theme.settings()
    journal = str(s.value('figure/journal', 'ACS'))
    size = journal_size(journal, column) or journal_size('ACS', column) or (82.5, 8)
    width, font = size
    ratio = float(s.value('figure/height', 65)) / max(float(s.value('figure/width', 82.5)), 1)
    height = width * min(max(ratio, 0.3), 1.2)
    if column == 'double':                                  # a full-width figure of one plot: not as tall as it is wide
        height = min(height, width * 0.55)
    key = ('spectra', 'kinetics', 'map')[win.tabs.currentIndex()]
    fig = render(win, [key], width, height, 1, font, float(s.value('figure/line', 1.0)),
                 str(s.value('figure/grid', 'false')) == 'true', 'none', win.paper())
    save(fig, path, int(s.value('figure/dpi', 600)))
    win.redraw_now()
    return width, height


def save(fig, path, dpi=600):
    kw = {}
    if path.lower().endswith(('.tif', '.tiff')):
        kw['pil_kwargs'] = {'compression': 'tiff_lzw'}
    fig.savefig(path, dpi=dpi, facecolor='white', **kw)


class FigureDialog(QtWidgets.QDialog):
    def __init__(self, win):
        super().__init__(win)
        self.win = win
        self.setWindowTitle('Figure for publication')
        self.resize(1250, 760)
        s = theme.settings()
        h = QtWidgets.QHBoxLayout(self)
        left = QtWidgets.QWidget(); left.setFixedWidth(330)
        form = QtWidgets.QFormLayout(left)
        self.checks = {}
        box = QtWidgets.QVBoxLayout()
        current = ('spectra', 'kinetics', 'map')[win.tabs.currentIndex()]
        for key, text in PANELS:
            cb = QtWidgets.QCheckBox(text); cb.setChecked(key == current)
            cb.toggled.connect(self._later)
            self.checks[key] = cb; box.addWidget(cb)
        form.addRow('Plots', box)
        self.columns = QtWidgets.QSpinBox(); self.columns.setRange(1, 3); self.columns.setValue(1)
        self.columns.setToolTip('Plots side by side (the rest go below)')
        form.addRow('Columns', self.columns)
        self.preset = QtWidgets.QComboBox()
        for name, w, _f in PRESETS:
            self.preset.addItem(name if w is None else f'{name} ({w:g} mm)', name)
        form.addRow('Journal', self.preset)
        self.width = self._mm(float(s.value('figure/width', 82.5))); form.addRow('Width', self.width)
        self.height = self._mm(float(s.value('figure/height', 65))); form.addRow('Height', self.height)
        self.font = QtWidgets.QDoubleSpinBox(); self.font.setRange(4, 24); self.font.setSingleStep(0.5)
        self.font.setValue(float(s.value('figure/font', 8))); self.font.setSuffix(' pt')
        form.addRow('Font', self.font)
        self.line = QtWidgets.QDoubleSpinBox(); self.line.setRange(0.3, 4); self.line.setSingleStep(0.1)
        self.line.setValue(float(s.value('figure/line', 1.0))); self.line.setPrefix('× ')
        form.addRow('Line width', self.line)
        self.grid = QtWidgets.QCheckBox('Grid lines'); self.grid.setChecked(str(s.value('figure/grid', 'false')) == 'true')
        form.addRow('', self.grid)
        self.paper = QtWidgets.QCheckBox('Paper style')
        self.paper.setChecked(win.paper())
        self.paper.setToolTip('Like a journal figure: Arial, open axes with ticks out, a time series grey with its '
                              'first spectrum orange and arrows at the bands that change, kinetics as markers with '
                              'red fits (View > Paper-style plots shows it on screen)')
        self.paper.toggled.connect(self._later)
        form.addRow('', self.paper)
        self.letters = QtWidgets.QComboBox()
        for k, t in LETTERS:
            self.letters.addItem(t, k)
        self.letters.setCurrentIndex(2)
        self.letters.setToolTip('Letters on the panels of a figure with several plots')
        form.addRow('Panel letters', self.letters)
        self.dpi = QtWidgets.QComboBox(); self.dpi.addItems(['300', '600', '1200']); self.dpi.setCurrentText(str(s.value('figure/dpi', '600')))
        self.dpi.setToolTip('For PNG / TIFF (and the map inside SVG / PDF, which stays an image)')
        form.addRow('Resolution (dpi)', self.dpi)
        note = QtWidgets.QLabel('Each plot is drawn as on screen (zoom, options, ticked spectra), in the light theme. '
                                'Journals ask for 7-9 pt text at the printed size; SVG / PDF / EPS stay sharp at any size.')
        note.setWordWrap(True); note.setStyleSheet(f"color: {theme.T['muted']};")
        form.addRow(note)
        bs = QtWidgets.QHBoxLayout()
        b = QtWidgets.QPushButton('Save…'); b.setDefault(True); b.clicked.connect(self.save_as); bs.addWidget(b)
        b = QtWidgets.QPushButton('Close'); b.clicked.connect(self.accept); bs.addWidget(b)
        form.addRow(bs)
        h.addWidget(left)
        self.preview = QtWidgets.QLabel(); self.preview.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
        self.preview.setMinimumSize(500, 400)
        self.preview.setStyleSheet('background: #9a9a9a;')
        self.size_note = QtWidgets.QLabel()
        pv = QtWidgets.QVBoxLayout(); pv.addWidget(self.preview, 1); pv.addWidget(self.size_note)
        h.addLayout(pv, 1)
        self.timer = QtCore.QTimer(self); self.timer.setSingleShot(True); self.timer.setInterval(250)
        self.timer.timeout.connect(self.update_preview)
        self.preset.currentIndexChanged.connect(self._preset)
        for w in (self.columns, self.width, self.height, self.font, self.line):
            w.valueChanged.connect(self._later)
        for w in (self.letters, self.dpi):
            w.currentIndexChanged.connect(self._later)
        self.grid.toggled.connect(self._later)
        self.update_preview()

    @staticmethod
    def _mm(v):
        s = QtWidgets.QDoubleSpinBox(); s.setDecimals(1); s.setRange(20, 600); s.setSingleStep(1); s.setValue(v)
        s.setSuffix(' mm'); s.setKeyboardTracking(False)
        return s

    def _preset(self):
        name = self.preset.currentData()
        for n, w, f in PRESETS:
            if n == name and w is not None:
                self.width.setValue(w)
                self.font.setValue(f)
                if n.startswith('Slide'):
                    self.height.setValue(w * 9 / 16)

    def _later(self, *_):
        self.timer.start()

    def panels(self):
        return [k for k, _t in PANELS if self.checks[k].isChecked()]

    def figure(self):
        return render(self.win, self.panels(), self.width.value(), self.height.value(), self.columns.value(),
                      self.font.value(), self.line.value(), self.grid.isChecked(), self.letters.currentData(),
                      self.paper.isChecked())

    def update_preview(self):
        if not self.panels():
            self.preview.setText('Tick a plot'); return
        fig = self.figure()
        w_in = self.width.value() * MM
        box = self.preview.size()
        dpi = min(box.width() / w_in, box.height() / (self.height.value() * MM)) * 0.97
        buf = io.BytesIO()
        fig.savefig(buf, format='png', dpi=max(dpi, 20), facecolor='white')
        pm = QtGui.QPixmap(); pm.loadFromData(buf.getvalue())
        self.preview.setPixmap(pm)
        self.size_note.setText(f'{self.width.value():g} × {self.height.value():g} mm '
                               f'({self.width.value() / 25.4:.2f} × {self.height.value() / 25.4:.2f} in), '
                               f'shown at the printed proportions; text {self.font.value():g} pt')
        self.win.redraw_now()                               # the tabs back as they were (the drawing reused them)

    def save_as(self):
        if not self.panels():
            return
        name = '_'.join(self.panels())
        path = self.win._ask_save('Save the figure', self.win._default_name(f'{name}.png'), FORMATS)
        if not path:
            return
        fig = self.figure()
        save(fig, path, int(self.dpi.currentText()))
        self.win.redraw_now()
        s = theme.settings()
        if self.preset.currentData() != 'Custom':
            s.setValue('figure/journal', self.preset.currentData().split(' · ')[0])
        for k, v in (('width', self.width.value()), ('height', self.height.value()), ('font', self.font.value()),
                     ('line', self.line.value()), ('grid', 'true' if self.grid.isChecked() else 'false'),
                     ('dpi', self.dpi.currentText())):
            s.setValue(f'figure/{k}', v)
        self.win.statusBar().showMessage(f'Saved {path}', 8000)
