"""
graph_tools.py - the graph-editing and data tools, in the manner of an Origin workbook:

    GraphTools          the MainWindow part: Plot details of a curve, axis titles and scales (double-click an axis),
                        legend names, annotations and pictures (right-click the plot; drag them), copy the graph,
                        graph styles (Text & axes), undo / redo
    AxisDialog, LegendDialog, PlotDetailsDialog, AnnotationDialog
    CompareDialog       the same series fitted with several models, ranked by AICc
    RateDialog          the fitted k against a concentration: k2 and the order
    IntegrateDialog     the area under each ticked spectrum between two wavelengths
    MathDialog          average (with SD), sum, difference, ratio, scale: a new spectrum in the list
    DilutionDialog      a volume added for each spectrum -> A x (V0 + v) / V0
    BatchDialog         a whole folder with the options of the window, into one table
    WorksheetDialog     the numbers of the open tab as a table: copy (paste into Origin / Excel), or write_origin()
"""
import csv
import io
import json
import math
import os
import re

import numpy as np
from matplotlib import image as mpl_image
from matplotlib import ticker
from PyQt6 import QtCore, QtGui, QtWidgets

import cary_reader
import fitting
import session
import spectra
import theme
from plotcanvas import PlotCanvas

LINE_STYLES = (('-', 'Solid'), ('--', 'Dash'), (':', 'Dot'), ('-.', 'Dash-dot'))
MARKERS = (('', 'None'), ('o', 'Circle'), ('s', 'Square'), ('^', 'Triangle'), ('D', 'Diamond'), ('x', 'Cross'))
LEGEND_PLACES = (('auto', 'Automatic'), ('upper right', 'Upper right'), ('upper left', 'Upper left'),
                 ('lower right', 'Lower right'), ('lower left', 'Lower left'), ('center right', 'Centre right'),
                 ('none', 'No legend'))
# what a graph style holds: the Lines & colours and Text & axes widgets (the plot shape apart: it is a menu too)
STYLE_KEYS = ('col_map', 'col_rev', 'line_w', 'font_family', 'font_tick', 'font_label', 'font_legend', 'frame', 'ticks_dir',
              'minor_on', 'grid_mode', 'comma', 'legend_on')
BUILT_IN = {'Origin': {'col_map': 0, 'col_rev': False, 'line_w': 1.5, 'font_family': 'Arial', 'font_tick': 12.0,
                       'font_label': 13.0, 'font_legend': 12.0, 'frame': 1, 'ticks_dir': 0, 'minor_on': True,
                       'grid_mode': 2, 'comma': False, 'legend_on': True, 'aspect': '0.81'}}
_RATE_C = re.compile(r'(\d+(?:[.,]\d+)?)\s*(eq|equiv|µM|uM|mM|nM|M)\b', re.I)
MAX_UNDO = 50


# ------------------------------------------------------------------------------------------------ annotations
def draw_annotations(c, items):
    """The annotations of a plot on a drawn canvas. An item is a plain dict (kept in sessions):
    {'kind': 'vline' | 'hline' | 'text' | 'arrow' | 'image', 'panel', 'x', 'y', 'x2', 'y2', 'text', 'color', 'size',
    'ls', 'lw', 'path', 'w'} - data units, except an image: x, y, w as shares of the plot box."""
    for it in items:
        if not 0 <= it.get('panel', 0) < len(c.panels):
            continue
        ax = c.panels[it.get('panel', 0)]
        kind = it['kind']
        col = it.get('color') or theme.T['fig_fg']
        size = it.get('size', 11)
        if kind == 'vline':
            ax.axvline(it['x'], color=col, ls=it.get('ls', ':'), lw=it.get('lw', 1.2), zorder=14)
            if it.get('text'):
                t = ax.annotate(it['text'], (it['x'], it.get('height', 0.94)), xycoords=ax.get_xaxis_transform(), xytext=(6, 0),
                                textcoords='offset points', color=col, fontsize=size, zorder=16)
                t.set_gid('annot')
        elif kind == 'hline':
            ax.axhline(it['y'], color=col, ls=it.get('ls', ':'), lw=it.get('lw', 1.2), zorder=14)
            if it.get('text'):
                t = ax.annotate(it['text'], (0.02, it['y']), xycoords=ax.get_yaxis_transform(), xytext=(0, 4),
                                textcoords='offset points', color=col, fontsize=size, zorder=16)
                t.set_gid('annot')
        elif kind == 'text':
            t = ax.text(it['x'], it['y'], it.get('text', ''), color=col, fontsize=size, zorder=16, clip_on=True)
            t.set_gid('annot')
        elif kind == 'arrow':
            ax.annotate('', xy=(it['x2'], it['y2']), xytext=(it['x'], it['y']), zorder=16,
                        arrowprops=dict(arrowstyle='-|>', color=col, lw=it.get('lw', 1.2), mutation_scale=11))
        elif kind == 'image' and os.path.isfile(it.get('path', '')):
            try:
                pic = mpl_image.imread(it['path'])
            except (OSError, ValueError, SyntaxError):
                continue
            w = it.get('w', 0.25)
            inset = ax.inset_axes([it['x'], it['y'], w, w], zorder=15)
            inset.imshow(pic); inset.set_axis_off()
            inset.set_anchor('SW')
            inset.set_gid('annot_image')
            inset._parent_panel = ax                        # for the mouse: PlotCanvas._in


def _place_legend(ax, leg, x, y):
    """The legend's lower left corner at (x, y), shares of the plot box."""
    leg.set_bbox_to_anchor((x, y), transform=ax.transAxes)
    leg.set_loc('lower left')
    leg.borderaxespad = 0


def hit_annotation(c, items, panel, px, py, near=8):
    """The topmost annotation of `panel` within `near` pixels of (px, py), or None."""
    ax = c.panels[panel]
    tr = ax.transData.transform
    for it in reversed(items):
        if it.get('panel', 0) != panel:
            continue
        kind = it['kind']
        if kind == 'vline':
            if abs(tr((it['x'], ax.get_ylim()[0]))[0] - px) <= near:
                return it
        elif kind == 'hline':
            if abs(tr((ax.get_xlim()[0], it['y']))[1] - py) <= near:
                return it
        elif kind == 'text':
            x0, y0 = tr((it['x'], it['y']))
            width = 0.6 * it.get('size', 11) * len(it.get('text', '') or ' ') * c.fig.dpi / 72
            height = it.get('size', 11) * c.fig.dpi / 72
            if x0 - near <= px <= x0 + width + near and y0 - near <= py <= y0 + height + near:
                return it
        elif kind == 'arrow':
            a, b = np.array(tr((it['x'], it['y']))), np.array(tr((it['x2'], it['y2'])))
            d = b - a
            f = min(max(np.dot(np.array((px, py)) - a, d) / (np.dot(d, d) or 1), 0), 1)
            if np.linalg.norm(a + f * d - (px, py)) <= near:
                return it
        elif kind == 'image':
            bb = ax.get_window_extent()
            x0, y0 = bb.x0 + it['x'] * bb.width, bb.y0 + it['y'] * bb.height
            w = it.get('w', 0.25)
            if x0 <= px <= x0 + w * bb.width and y0 <= py <= y0 + w * bb.height:
                return it
    return None


# ------------------------------------------------------------------------------------------------ small helpers
def _table(parent=None, editable=False):
    t = QtWidgets.QTableWidget(0, 0, parent)
    t.verticalHeader().setVisible(False)
    t.setAlternatingRowColors(True)
    t.horizontalHeader().setStretchLastSection(True)
    if not editable:
        t.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
    return t


def fill_table(t, header, rows, limit=None):
    t.setColumnCount(len(header)); t.setHorizontalHeaderLabels([str(h) for h in header])
    rows = rows if limit is None else rows[:limit]
    t.setRowCount(len(rows))
    for i, r in enumerate(rows):
        for j, v in enumerate(r):
            t.setItem(i, j, QtWidgets.QTableWidgetItem(_cell(v)))
    t.resizeColumnsToContents()


def _cell(v):
    if isinstance(v, (float, np.floating)):
        return '' if not math.isfinite(v) else f'{v:.6g}'
    return '' if v is None else str(v)


def table_text(header, rows):
    """Tab-separated text: pastes into Origin, Excel, ..."""
    out = io.StringIO()
    w = csv.writer(out, delimiter='\t', lineterminator='\n')
    w.writerow(header)
    w.writerows([[_cell(v) for v in r] for r in rows])
    return out.getvalue()


def write_table(path, header, rows):
    """A table as .csv, tab-separated .txt / .dat, or .xlsx, by the file's extension."""
    if path.lower().endswith('.xlsx'):
        import openpyxl
        wb = openpyxl.Workbook(); ws = wb.active
        ws.append([str(h) for h in header])
        for r in rows:
            ws.append([None if isinstance(v, float) and not math.isfinite(v) else
                       (float(v) if isinstance(v, np.floating) else v) for v in r])
        wb.save(path)
        return
    delimiter = ',' if path.lower().endswith('.csv') else '\t'
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter=delimiter)
        w.writerow(header)
        w.writerows([[_cell(v) for v in r] for r in rows])


def write_origin(path, names, units, comments, rows):
    """A tab-separated ASCII file with the three header rows Origin reads into a worksheet's labels: Long Name, Units,
    Comments; the numbers below."""
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(names); w.writerow(units); w.writerow(comments)
        w.writerows([[_cell(v) for v in r] for r in rows])


def spectra_matrix(traces, opts, transform=None):
    """(x, [y of each trace on x]): x of the first spectrum, the others interpolated when theirs differ."""
    data = [spectra.processed(t, opts) for t in traces]
    if transform is not None:
        data = [(x, transform(t, x, y)) for t, (x, y) in zip(traces, data)]
    x = data[0][0]
    ys = []
    for xi, yi in data:
        if len(xi) == len(x) and np.allclose(xi, x):
            ys.append(np.asarray(yi))
        else:
            ok = np.isfinite(yi)
            ys.append(np.interp(x, xi[ok], yi[ok], left=np.nan, right=np.nan) if ok.sum() > 1 else np.full(len(x), np.nan))
    return x, ys


def _buttons(dialog, *extra):
    """A row with the extra (text, function) buttons and Close."""
    box = QtWidgets.QDialogButtonBox()
    for text, fn in extra:
        box.addButton(text, QtWidgets.QDialogButtonBox.ButtonRole.ActionRole).clicked.connect(fn)
    box.addButton(QtWidgets.QDialogButtonBox.StandardButton.Close).clicked.connect(dialog.accept)
    return box


class ColourButton(QtWidgets.QPushButton):
    """A button showing a colour; a click asks for another."""

    def __init__(self, colour='#000000', parent=None):
        super().__init__(parent)
        self.colour = colour or ''
        self.setFixedWidth(70)
        self.clicked.connect(self._pick)
        self._paint()

    def _paint(self):
        self.setStyleSheet(f'background: {self.colour};' if self.colour else '')
        self.setText('' if self.colour else 'auto')

    def _pick(self):
        c = QtWidgets.QColorDialog.getColor(QtGui.QColor(self.colour or '#000000'), self, 'Colour')
        if c.isValid():
            self.colour = c.name()
            self._paint()


# ------------------------------------------------------------------------------------------------ graph dialogs
def panel_opts(o, i):
    """The y settings of graph i of a plot: the first's are in o itself, the others' in o['panels'] (a plain dict for sessions)."""
    return o if i == 0 else o.setdefault('panels', {}).setdefault(str(i), {})


class AxisDialog(QtWidgets.QDialog):
    """Titles, limits, tick spacing, log and reversed scale of a plot (double-click an axis); y for each of its graphs."""

    def __init__(self, win, key, canvas, parent=None, panel=0):
        super().__init__(parent or win)
        self.win, self.key, self.c = win, key, canvas
        self.setWindowTitle('Axes of the plot')
        o = win.axis_opts[key]
        ax = canvas.panels[0]
        f = QtWidgets.QFormLayout(self)
        self.title = QtWidgets.QLineEdit(o.get('title', '')); self.title.setPlaceholderText('none')
        self.xt = QtWidgets.QLineEdit(o.get('x', '')); self.xt.setPlaceholderText(canvas.panels[-1].get_xlabel() or 'automatic')
        f.addRow('Plot title', self.title); f.addRow('x title', self.xt)
        self.x0, self.x1 = self._num(min(ax.get_xlim())), self._num(max(ax.get_xlim()))
        row = QtWidgets.QHBoxLayout(); row.addWidget(self.x0); row.addWidget(self.x1); f.addRow('x from / to', row)
        self.xs = QtWidgets.QLineEdit(_cell(o.get('xstep'))); self.xs.setPlaceholderText('automatic')
        f.addRow('x tick every', self.xs)
        self.logx = QtWidgets.QCheckBox('Logarithmic x'); self.logx.setChecked(bool(o.get('logx')))
        self.revx = QtWidgets.QCheckBox('Reverse x'); self.revx.setChecked(bool(o.get('revx', win.default_reverse_x(key))))
        f.addRow('', self.logx); f.addRow('', self.revx)
        # the y axis of one graph
        self.panel = QtWidgets.QComboBox()
        for i, p in enumerate(canvas.panels):
            self.panel.addItem(f'{i + 1}: {p.get_ylabel().split(" (")[0] or "graph"}', i)
        self.panel.setToolTip('Which graph of this plot the y settings below are for')
        if len(canvas.panels) > 1:
            f.addRow('y axis of graph', self.panel)
        self.yt = QtWidgets.QLineEdit()
        self.y0, self.y1 = self._num(0), self._num(1)
        self.ys = QtWidgets.QLineEdit(); self.ys.setPlaceholderText('automatic')
        self.logy = QtWidgets.QCheckBox('Logarithmic y')
        self.revy = QtWidgets.QCheckBox('Reverse y')
        f.addRow('y title', self.yt)
        row = QtWidgets.QHBoxLayout(); row.addWidget(self.y0); row.addWidget(self.y1); f.addRow('y from / to', row)
        f.addRow('y tick every', self.ys); f.addRow('', self.logy); f.addRow('', self.revy)
        box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok |
                                         QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        box.addButton('Automatic', QtWidgets.QDialogButtonBox.ButtonRole.ResetRole).clicked.connect(self.automatic)
        box.accepted.connect(self.apply); box.rejected.connect(self.reject)
        f.addRow(box)
        self._shown = None
        self.panel.setCurrentIndex(min(panel, self.panel.count() - 1))
        self._load(self.panel.currentIndex())
        self.panel.currentIndexChanged.connect(self._panel_changed)

    def _load(self, i):
        """The fields show graph i."""
        d = panel_opts(self.win.axis_opts[self.key], i)
        ax = self.c.panels[i]
        self.yt.setText(d.get('y', '')); self.yt.setPlaceholderText(ax.get_ylabel() or 'automatic')
        self.y0.setText(f'{min(ax.get_ylim()):.6g}'); self.y1.setText(f'{max(ax.get_ylim()):.6g}')
        self.ys.setText(_cell(d.get('ystep')))
        self.logy.setChecked(bool(d.get('logy'))); self.revy.setChecked(bool(d.get('revy')))
        self._shown = i
        self._limits = (self.y0.text(), self.y1.text())

    def _store(self):
        """What the fields say, into the settings of the graph they show."""
        i = self._shown
        d = panel_opts(self.win.axis_opts[self.key], i)
        if self.yt.text().strip():
            d['y'] = self.yt.text().strip()
        else:
            d.pop('y', None)
        v = self._float(self.ys)
        if v and v > 0:
            d['ystep'] = v
        else:
            d.pop('ystep', None)
        for k, w in (('logy', self.logy), ('revy', self.revy)):
            if w.isChecked():
                d[k] = True
            else:
                d.pop(k, None)
        y0, y1 = self._float(self.y0), self._float(self.y1)
        if (self.y0.text(), self.y1.text()) != self._limits and None not in (y0, y1) and y1 > y0:
            self.c.set_limits(y=(y0, y1), panel=i)          # (only when changed: else y stays automatic)

    def _panel_changed(self, i):
        self._store()
        self._load(self.panel.itemData(i))

    @staticmethod
    def _num(v):
        s = QtWidgets.QLineEdit(f'{v:.6g}'); s.setFixedWidth(90)
        return s

    @staticmethod
    def _float(w):
        try:
            return float(w.text().replace(',', '.'))
        except ValueError:
            return None

    def automatic(self):
        """Back to what the program chooses, keeping the titles."""
        o = self.win.axis_opts[self.key]
        for d in [o] + list(o.get('panels', {}).values()):
            for k in ('xstep', 'ystep', 'logy', 'logx', 'revx', 'revy'):
                d.pop(k, None)
        self.c.view = None
        self.accept()
        self.win.redraw()

    def apply(self):
        o = self.win.axis_opts[self.key]
        self._store()
        for k, w in (('title', self.title), ('x', self.xt)):
            if w.text().strip():
                o[k] = w.text().strip()
            else:
                o.pop(k, None)
        v = self._float(self.xs)
        if v and v > 0:
            o['xstep'] = v
        else:
            o.pop('xstep', None)
        o['revx'] = self.revx.isChecked()
        if self.logx.isChecked():
            o['logx'] = True
        else:
            o.pop('logx', None)
        x0, x1 = self._float(self.x0), self._float(self.x1)
        if None not in (x0, x1) and x1 > x0:
            self.c.set_limits(x=(x0, x1))
        self.accept()
        self.win.redraw()


class LegendDialog(QtWidgets.QDialog):
    """Rename the entries of a plot's legend, where it sits and its frame (on the Analysis plot also each series' colour)."""

    def __init__(self, win, key, labels, parent=None):
        super().__init__(parent or win)
        self.win, self.key, self.labels = win, key, labels
        self.setWindowTitle('Legend')
        self.resize(560, 420)
        v = QtWidgets.QVBoxLayout(self)
        self.table = _table(editable=True)
        self.table.setColumnCount(3 if key == 'kinetics' else 2)
        self.table.setHorizontalHeaderLabels(['Series', 'Name in the legend', 'Colour'][:self.table.columnCount()])
        self.table.setRowCount(len(labels))
        names = win.legend_names[key]
        self.colours = []
        for i, lab in enumerate(labels):
            it = QtWidgets.QTableWidgetItem(lab); it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
            self.table.setItem(i, 0, it)
            self.table.setItem(i, 1, QtWidgets.QTableWidgetItem(names.get(lab, lab)))
            if key == 'kinetics':
                b = ColourButton(win.series_colors.get(lab, ''))
                self.table.setCellWidget(i, 2, b); self.colours.append(b)
        self.table.resizeColumnsToContents()
        v.addWidget(self.table, 1)
        f = QtWidgets.QFormLayout()
        o = win.axis_opts[key]
        self.place = QtWidgets.QComboBox()
        for k, t in LEGEND_PLACES:
            self.place.addItem(t, k)
        self.place.setCurrentIndex(max(self.place.findData(o.get('legend', 'auto')), 0))
        f.addRow('Place', self.place)
        self.frame = QtWidgets.QCheckBox('Frame around it'); self.frame.setChecked(o.get('legend_frame', True))
        f.addRow('', self.frame)
        self.dragged = QtWidgets.QCheckBox('Keep it where I dragged it')
        self.dragged.setChecked(bool(o.get('legend_xy')))
        self.dragged.setEnabled(bool(o.get('legend_xy')))
        f.addRow('', self.dragged)
        v.addLayout(f)
        box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok |
                                         QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        box.accepted.connect(self.apply); box.rejected.connect(self.reject)
        v.addWidget(box)

    def apply(self):
        names = self.win.legend_names[self.key]
        for i, lab in enumerate(self.labels):
            text = self.table.item(i, 1).text().strip()
            if text and text != lab:
                names[lab] = text
            else:
                names.pop(lab, None)
            if self.colours:
                if self.colours[i].colour:
                    self.win.series_colors[lab] = self.colours[i].colour
                else:
                    self.win.series_colors.pop(lab, None)
        o = self.win.axis_opts[self.key]
        o['legend'] = self.place.currentData(); o['legend_frame'] = self.frame.isChecked()
        if not self.dragged.isChecked():
            o.pop('legend_xy', None)
        self.accept()
        self.win.redraw()


class PlotDetailsDialog(QtWidgets.QDialog):
    """A curve's colour, line, symbols, fill and legend name; several selected spectra take them together."""

    def __init__(self, win, traces, parent=None):
        super().__init__(parent or win)
        self.win, self.traces = win, traces
        self.setWindowTitle('Plot details' + (f' of {traces[0].label}' if len(traces) == 1 else f' of {len(traces)} spectra'))
        d = win.curve.get(id(traces[0]), {})
        f = QtWidgets.QFormLayout(self)
        self.colour = ColourButton(win.colors.get(id(traces[0]), '#1F77B4'))
        f.addRow('Colour', self.colour)
        self.ls = QtWidgets.QComboBox()
        for k, t in LINE_STYLES + (('None', 'No line'),):
            self.ls.addItem(t, k)
        self.ls.setCurrentIndex(max(self.ls.findData(d.get('ls', '-')), 0))
        f.addRow('Line', self.ls)
        self.lw = QtWidgets.QDoubleSpinBox(); self.lw.setRange(0, 8); self.lw.setSingleStep(0.1); self.lw.setSuffix(' pt')
        self.lw.setSpecialValueText('as in Lines & colours'); self.lw.setValue(d.get('lw', 0))
        f.addRow('Width', self.lw)
        self.marker = QtWidgets.QComboBox()
        for k, t in MARKERS:
            self.marker.addItem(t, k)
        self.marker.setCurrentIndex(max(self.marker.findData(d.get('marker', '')), 0))
        f.addRow('Symbols', self.marker)
        self.fill = QtWidgets.QCheckBox('Fill under the curve'); self.fill.setChecked(bool(d.get('fill')))
        f.addRow('', self.fill)
        self.name = None
        if len(traces) == 1:
            lab = traces[0].label
            self.name = QtWidgets.QLineEdit(win.legend_names['spectra'].get(lab, lab))
            f.addRow('Name in the legend', self.name)
        box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok |
                                         QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        box.accepted.connect(self.apply); box.rejected.connect(self.reject)
        f.addRow(box)

    def apply(self):
        d = {}
        if self.ls.currentData() != '-':
            d['ls'] = self.ls.currentData()
        if self.lw.value():
            d['lw'] = self.lw.value()
        if self.marker.currentData():
            d['marker'] = self.marker.currentData()
        if self.fill.isChecked():
            d['fill'] = True
        changed = any(self.win.colors.get(id(t)) != self.colour.colour for t in self.traces)
        for t in self.traces:
            self.win.colors[id(t)] = self.colour.colour
            if d:
                self.win.curve[id(t)] = dict(d)
            else:
                self.win.curve.pop(id(t), None)
        if changed and self.win.col_map.currentData() != 'own':    # a chosen colour shows only with "each its own"
            self.win.col_map.setCurrentIndex(0)
        if self.name is not None:
            lab = self.traces[0].label
            text = self.name.text().strip()
            if text and text != lab:
                self.win.legend_names['spectra'][lab] = text
            else:
                self.win.legend_names['spectra'].pop(lab, None)
        self.win._refresh_swatches()
        self.accept()
        self.win.redraw()


class AnnotationDialog(QtWidgets.QDialog):
    """The text, colour, size and line of an annotation."""

    def __init__(self, item, parent=None):
        super().__init__(parent)
        self.item = item
        self.setWindowTitle('Annotation')
        f = QtWidgets.QFormLayout(self)
        kind = item['kind']
        self.text = QtWidgets.QLineEdit(item.get('text', ''))
        if kind in ('text', 'vline', 'hline'):
            f.addRow('Text', self.text)
        self.colour = ColourButton(item.get('color', ''))
        if kind != 'image':
            f.addRow('Colour', self.colour)
        self.size = QtWidgets.QDoubleSpinBox(); self.size.setRange(4, 48); self.size.setValue(item.get('size', 11))
        self.size.setSuffix(' pt')
        if kind in ('text', 'vline', 'hline'):
            f.addRow('Size', self.size)
        self.ls = QtWidgets.QComboBox()
        for k, t in LINE_STYLES:
            self.ls.addItem(t, k)
        self.ls.setCurrentIndex(max(self.ls.findData(item.get('ls', ':')), 0))
        self.lw = QtWidgets.QDoubleSpinBox(); self.lw.setRange(0.2, 8); self.lw.setSingleStep(0.1)
        self.lw.setValue(item.get('lw', 1.2)); self.lw.setSuffix(' pt')
        if kind in ('vline', 'hline'):
            f.addRow('Line', self.ls)
        if kind in ('vline', 'hline', 'arrow'):
            f.addRow('Width', self.lw)
        self.pos = QtWidgets.QLineEdit(f'{item["x"]:g}' if kind == 'vline' else f'{item["y"]:g}' if kind == 'hline' else '')
        if kind in ('vline', 'hline'):
            f.addRow('At', self.pos)
        self.height = QtWidgets.QDoubleSpinBox(); self.height.setRange(0, 100); self.height.setSuffix(' % of the plot')
        self.height.setValue(100 * item.get('height', 0.94))
        if kind == 'vline':
            f.addRow('Label height', self.height)
        self.w = QtWidgets.QDoubleSpinBox(); self.w.setRange(5, 100); self.w.setValue(100 * item.get('w', 0.25))
        self.w.setSuffix(' % of the plot')
        if kind == 'image':
            f.addRow('Size', self.w)
        box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok |
                                         QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        box.accepted.connect(self.accept); box.rejected.connect(self.reject)
        f.addRow(box)

    def apply(self):
        it, kind = self.item, self.item['kind']
        if kind in ('text', 'vline', 'hline'):
            it['text'] = self.text.text(); it['size'] = self.size.value()
        if kind != 'image':
            it['color'] = self.colour.colour
        if kind in ('vline', 'hline'):
            it['ls'] = self.ls.currentData()
            try:
                it['x' if kind == 'vline' else 'y'] = float(self.pos.text().replace(',', '.'))
            except ValueError:
                pass
        if kind == 'vline':
            it['height'] = self.height.value() / 100
        if kind in ('vline', 'hline', 'arrow'):
            it['lw'] = self.lw.value()
        if kind == 'image':
            it['w'] = self.w.value() / 100


# ------------------------------------------------------------------------------------------------ analysis dialogs
class CompareDialog(QtWidgets.QDialog):
    """One series fitted with several models, ranked by AICc: the lower, the better supported; a difference under 2 is
    no real difference, over 10 is decisive. More parameters always fit closer - AICc charges for them."""

    def __init__(self, series, x_label, x_unit, x_lo=None, x_hi=None, extra=(), parent=None):
        super().__init__(parent)
        self.setWindowTitle('Compare the fit models')
        self.resize(1000, 640)
        self.series, self.unit, self.lo, self.hi = series, x_unit, x_lo, x_hi
        base = fitting.PH_MODELS if x_label.startswith('pH') else fitting.TIME_MODELS
        self.models = tuple(base) + tuple(extra)
        v = QtWidgets.QVBoxLayout(self)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(QtWidgets.QLabel('Series'))
        self.pick = QtWidgets.QComboBox(); self.pick.addItems([s[0] for s in series])
        self.pick.currentIndexChanged.connect(self.calculate)
        row.addWidget(self.pick, 1)
        v.addLayout(row)
        self.table = _table()
        self.table.itemSelectionChanged.connect(self._plot)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        split.addWidget(self.table)
        self.plot = PlotCanvas(); split.addWidget(self.plot)
        split.setSizes([240, 380])
        v.addWidget(split, 1)
        note = QtWidgets.QLabel('AICc weighs the fit against the number of parameters. ΔAICc under 2: no real difference; '
                                'over 10: the worse model is not supported. Weight: its share of the evidence.')
        note.setWordWrap(True)
        v.addWidget(note)
        v.addWidget(_buttons(self, ('Copy', self.copy)))
        self.rows = []
        self.calculate()

    def calculate(self, *_):
        _lab, _col, x, y = self.series[self.pick.currentIndex()]
        self.rows = fitting.compare(self.models, x, y, self.lo, self.hi, self.unit)
        self.header = ['Model', 'AICc', 'ΔAICc', 'Weight', 'R²', 'RMSE', 'Parameters']
        out = []
        for m, r, a, da, w in self.rows:
            if r.ok:
                out.append([fitting.MODELS[m][0], a, da, w, r.r2, r.rmse, r.summary(self.unit).rsplit(' · R²', 1)[0]])
            else:
                out.append([fitting.MODELS[m][0], None, None, None, None, None, r.error])
        self.table_rows = out
        fill_table(self.table, self.header, out)
        self.table.selectRow(0)
        self._plot()

    def _plot(self):
        _lab, col, x, y = self.series[self.pick.currentIndex()]
        ax = self.plot.layout(1)[0]
        ax.plot(x, y, 'o', color=theme.T['fig_fg'], ms=4, label='data')
        sel = {i.row() for i in self.table.selectedIndexes()} or {0}
        xs = np.linspace(np.nanmin(x), np.nanmax(x), 300)
        for i in sorted(sel):
            if i < len(self.rows) and self.rows[i][1].ok:
                ax.plot(xs, self.rows[i][1].curve(xs), lw=1.8, label=fitting.MODELS[self.rows[i][0]][0])
        ax.legend(fontsize=8)
        self.plot.style(); self.plot.draw_idle()

    def copy(self):
        QtWidgets.QApplication.clipboard().setText(table_text(self.header, self.table_rows))


def concentration_in(name):
    """The number before Eq, µM, mM, ... in a series name ('100 Eq' -> 100), or None."""
    m = _RATE_C.search(name)
    return float(m.group(1).replace(',', '.')) if m else None


class RateDialog(QtWidgets.QDialog):
    """Each fitted rate against a concentration (equivalents, µM, ...): a straight line gives the second-order constant,
    the slope of log k against log c the order."""

    def __init__(self, fits, x_unit, parent=None):
        super().__init__(parent)
        from arrhenius_dialog import rate_of
        self.setWindowTitle('Rate against concentration')
        self.resize(980, 620)
        self.unit = x_unit or 'min'
        rows = [(lab, *rate_of(r)) for lab, r in fits if r.ok]
        rows = [r for r in rows if r[1]]
        self.rates = [k for _l, _p, (k, _e) in rows]
        v = QtWidgets.QVBoxLayout(self)
        note = QtWidgets.QLabel(f'The rate of each fitted series (per {self.unit}). Type its concentration, in any unit '
                                f'(equivalents, µM, ...); the name is read when it says one. Untick to leave it out.')
        note.setWordWrap(True)
        v.addWidget(note)
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        self.table = _table(editable=True)
        self.table.setColumnCount(4)
        self.table.setHorizontalHeaderLabels(['Use', 'Series', 'Rate', 'Concentration'])
        self.table.setRowCount(len(rows))
        for i, (lab, name, (k, _e)) in enumerate(rows):
            use = QtWidgets.QTableWidgetItem(); use.setCheckState(QtCore.Qt.CheckState.Checked)
            self.table.setItem(i, 0, use)
            for col, text in ((1, lab), (2, f'{name} = {k:.5g}')):
                it = QtWidgets.QTableWidgetItem(text); it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
                self.table.setItem(i, col, it)
            c = concentration_in(lab)
            self.table.setItem(i, 3, QtWidgets.QTableWidgetItem('' if c is None else f'{c:g}'))
        self.table.resizeColumnsToContents()
        self.table.itemChanged.connect(lambda *_: self.calculate())
        split.addWidget(self.table)
        right = QtWidgets.QWidget(); rv = QtWidgets.QVBoxLayout(right); rv.setContentsMargins(0, 0, 0, 0)
        self.plot = PlotCanvas(); rv.addWidget(self.plot, 1)
        self.results = QtWidgets.QLabel(); self.results.setWordWrap(True)
        self.results.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        rv.addWidget(self.results)
        split.addWidget(right); split.setSizes([380, 600])
        v.addWidget(split, 1)
        v.addWidget(_buttons(self, ('Copy results', lambda: QtWidgets.QApplication.clipboard().setText(self.results.text()))))
        self.calculate()

    def points(self):
        c, k = [], []
        for i, rate in enumerate(self.rates):
            if self.table.item(i, 0).checkState() != QtCore.Qt.CheckState.Checked:
                continue
            try:
                c.append(float(self.table.item(i, 3).text().replace(',', '.'))); k.append(rate)
            except (ValueError, AttributeError):
                continue
        return np.array(c), np.array(k)

    def calculate(self):
        c, k = self.points()
        a1, a2 = self.plot.layout(2)
        a2.tick_params(labelbottom=True)
        if len(c) < 2:
            a1.text(0.5, 0.5, 'Type the concentrations of two series or more', ha='center', va='center',
                    transform=a1.transAxes, color=theme.T['muted'])
            self.results.setText(''); self.plot.style(); self.plot.draw_idle()
            return
        r = fitting.rate_order(c, k)
        col = theme.current_accent
        xs = np.linspace(c.min(), c.max(), 50)
        a1.plot(c, k, 'o', color=col)
        a1.plot(xs, r['k0'][0] + r['k2'][0] * xs, '--', color=col)
        a1.set_ylabel(f'k ({self.unit}⁻¹)')
        lines = [f'{len(c)} series',
                 f'k = k₀ + k₂·c: k₂ = {fitting._num(*r["k2"])} per concentration unit per {self.unit}; '
                 f'k₀ = {fitting._num(*r["k0"])} {self.unit}⁻¹; R² = {r["R²"]:.4f}']
        if 'order' in r:
            lines.append(f'Order in the concentration (slope of log k against log c): {fitting._num(*r["order"])}')
            ok = (c > 0) & (k > 0)
            # the same axes: log-log shown as a second panel, on its own x
            a2.remove()
            gs = a1.get_subplotspec().get_gridspec()
            a2 = self.plot.fig.add_subplot(gs[1, 0])
            self.plot.panels[1] = a2
            lc = np.log10(c[ok])
            a2.plot(lc, np.log10(k[ok]), 's', color=col)
            t = np.linspace(lc.min(), lc.max(), 20)
            a2.plot(t, r["log k'"] + r['order'][0] * t, '--', color=col)
            a2.set_xlabel('log c'); a2.set_ylabel('log k')
        a1.set_xlabel('c')
        a1.tick_params(labelbottom=True)
        self.plot.style(); self.plot.draw_idle()
        self.results.setText('\n'.join(lines))


class IntegrateDialog(QtWidgets.QDialog):
    """The area under each ticked spectrum between two wavelengths (trapezoids), over a straight baseline or zero;
    also the centroid and the highest point of the band."""

    def __init__(self, traces, opts, lo, hi, parent=None):
        super().__init__(parent)
        self.setWindowTitle('Integrate')
        self.resize(900, 640)
        self.traces, self.opts = traces, opts
        v = QtWidgets.QVBoxLayout(self)
        row = QtWidgets.QHBoxLayout()
        self.lo = QtWidgets.QDoubleSpinBox(); self.hi = QtWidgets.QDoubleSpinBox()
        for s, val in ((self.lo, lo), (self.hi, hi)):
            s.setRange(100, 3300); s.setDecimals(1); s.setSuffix(' nm'); s.setValue(val); s.setKeyboardTracking(False)
            s.valueChanged.connect(self.calculate)
        self.base = QtWidgets.QComboBox()
        self.base.addItem('Zero', 'zero'); self.base.addItem('Straight line between the limits', 'line')
        self.base.currentIndexChanged.connect(self.calculate)
        for w in (QtWidgets.QLabel('From'), self.lo, QtWidgets.QLabel('to'), self.hi, QtWidgets.QLabel('Baseline'), self.base):
            row.addWidget(w)
        row.addStretch(1)
        v.addLayout(row)
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        self.plot = PlotCanvas(); split.addWidget(self.plot)
        self.table = _table(); split.addWidget(self.table)
        split.setSizes([360, 240])
        v.addWidget(split, 1)
        v.addWidget(_buttons(self, ('Copy', self.copy)))
        self.calculate()

    def results(self):
        """[[label, area, centroid, wavelength of the maximum, height]] over the chosen range."""
        lo, hi = sorted((self.lo.value(), self.hi.value()))
        out = []
        for t in self.traces:
            x, y = spectra.processed(t, self.opts)
            m = (x >= lo) & (x <= hi) & np.isfinite(y)
            if m.sum() < 2:
                out.append([t.label, math.nan, math.nan, math.nan, math.nan]); continue
            xs, ys = x[m], y[m].astype(float)
            b = np.interp(xs, (xs[0], xs[-1]), (ys[0], ys[-1])) if self.base.currentData() == 'line' else 0.0
            net = ys - b
            area = float(np.trapezoid(net, xs))
            cen = float(np.trapezoid(net * xs, xs) / area) if area else math.nan
            i = int(np.argmax(net))
            out.append([t.label, area, cen, float(xs[i]), float(net[i])])
        return out

    def calculate(self, *_):
        lo, hi = sorted((self.lo.value(), self.hi.value()))
        rows = self.results()
        self.header = ['Spectrum', 'Area', 'Centroid (nm)', 'λ of the maximum (nm)', 'Height']
        self.rows = rows
        fill_table(self.table, self.header, rows)
        ax = self.plot.layout(1)[0]
        first = True
        for t in self.traces[:40]:
            x, y = spectra.processed(t, self.opts)
            line, = ax.plot(x, y, lw=1)
            m = (x >= lo) & (x <= hi) & np.isfinite(y)
            if m.sum() > 1 and first:
                b = np.interp(x[m], (x[m][0], x[m][-1]), (y[m][0], y[m][-1])) if self.base.currentData() == 'line' \
                    else np.zeros(m.sum())
                ax.fill_between(x[m], b, y[m], color=line.get_color(), alpha=0.25, lw=0)
                first = False
        ax.axvline(lo, color=theme.T['muted'], ls=':'); ax.axvline(hi, color=theme.T['muted'], ls=':')
        ax.set_xlabel('Wavelength (nm)')
        self.plot.style(); self.plot.draw_idle()

    def copy(self):
        QtWidgets.QApplication.clipboard().setText(table_text(self.header, self.rows))


MATH_OPS = (('mean', 'Average of the ticked spectra (with the SD)'), ('sum', 'Sum of the ticked spectra'),
            ('sub', 'First ticked − second ticked'), ('div', 'First ticked / second ticked'),
            ('scale', 'Each ticked × a number'), ('shift', 'Each ticked + a number'))


def calculate_spectra(op, traces, opts, k=1.0):
    """New Traces (not in any file) from ticked spectra: [Trace], each with .y_sd for an average."""
    if not traces:
        raise ValueError('Tick some spectra first')
    x, ys = spectra_matrix(traces, opts)
    meta = dict(traces[0].info); meta.pop('[Time]', None)
    base = traces[0]

    def make(name, y, sd=None):
        t = cary_reader.Trace(name, np.array(x, float), np.asarray(y, float), [], meta, path=f'Calculated: {name}')
        if sd is not None:
            t.y_sd = np.asarray(sd, float)
        return t
    if op in ('mean', 'sum') and len(traces) < 2:
        raise ValueError('Tick two spectra or more')
    if op == 'mean':
        Z = np.array(ys, float)
        return [make(f'Average of {len(ys)} ({base.name} …)', np.nanmean(Z, axis=0), np.nanstd(Z, axis=0, ddof=1))]
    if op == 'sum':
        return [make(f'Sum of {len(ys)} ({base.name} …)', np.nansum(np.array(ys, float), axis=0))]
    if op in ('sub', 'div'):
        if len(traces) != 2:
            raise ValueError('Tick exactly two spectra')
        with np.errstate(divide='ignore', invalid='ignore'):
            y = ys[0] - ys[1] if op == 'sub' else ys[0] / ys[1]
        sign = '−' if op == 'sub' else '/'
        return [make(f'{traces[0].name} {sign} {traces[1].name}', y)]
    if op == 'scale':
        return [make(f'{t.name} × {k:g}', y * k) for t, y in zip(traces, ys)]
    return [make(f'{t.name} + {k:g}', y + k) for t, y in zip(traces, ys)]


class MathDialog(QtWidgets.QDialog):
    def __init__(self, win, parent=None):
        super().__init__(parent or win)
        self.win = win
        self.setWindowTitle('Simple math on spectra')
        f = QtWidgets.QFormLayout(self)
        self.op = QtWidgets.QComboBox()
        for k, t in MATH_OPS:
            self.op.addItem(t, k)
        f.addRow('Calculate', self.op)
        self.k = QtWidgets.QDoubleSpinBox(); self.k.setRange(-1e9, 1e9); self.k.setDecimals(4); self.k.setValue(1)
        f.addRow('Number', self.k)
        note = QtWidgets.QLabel('From the ticked spectra as shown (smoothing, baseline, ...). The result is a new entry in '
                                'the list ("Calculated"): export it to keep it; a session does not save it.')
        note.setWordWrap(True); f.addRow(note)
        box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok |
                                         QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        box.accepted.connect(self.apply); box.rejected.connect(self.reject)
        f.addRow(box)

    def apply(self):
        try:
            new = calculate_spectra(self.op.currentData(), self.win.all_traces(), self.win.options(), self.k.value())
        except ValueError as e:
            self.win.statusBar().showMessage(str(e), 6000)
            return
        self.win.add_calculated(new)
        self.accept()


class StokesDialog(QtWidgets.QDialog):
    """Stokes shift: each emission spectrum with an absorption spectrum (the most alike name, or chosen), their maxima
    (found, or typed over) and the shift in nm, cm⁻¹ and eV."""
    COLS = ['Emission spectrum', 'λem (nm)', 'Absorption spectrum', 'λabs (nm)', 'Δλ (nm)', 'Δν̃ (cm⁻¹)', 'ΔE (eV)']

    def __init__(self, win, parent=None):
        super().__init__(parent or win)
        self.win = win
        self.setWindowTitle('Stokes shift')
        self.resize(980, 460)
        everything = win.all_traces(ticked_only=False, any_experiment=True)
        ticked = {id(t) for t in win.all_traces(any_experiment=True)}
        fl = [t for t in everything if t.kind == 'fluorescence' and not (t.scan_mode or '').lower().startswith('ex')]
        self.emissions = sorted(fl, key=lambda t: id(t) not in ticked)
        self.absorptions = [t for t in everything if t.kind == 'absorbance' and not t.is_blank] + \
            [t for t in everything if t.kind == 'fluorescence' and (t.scan_mode or '').lower().startswith('ex')]
        self.opts = win.options()
        lo, hi = sorted((win.peak_lo.value(), win.peak_hi.value()))
        self.lo, self.hi = lo, hi
        v = QtWidgets.QVBoxLayout(self)
        note = QtWidgets.QLabel('Each emission spectrum with the absorption spectrum whose name is most alike (change it '
                                'in the list). The maxima are found in the peak search range (emission: above Ex + 15 nm); '
                                'type over them to use your own. Δν̃ = 10⁷/λabs − 10⁷/λem; ΔE = 1239.84/λabs − 1239.84/λem.')
        note.setWordWrap(True)
        v.addWidget(note)
        self.table = _table(editable=True)
        self.table.setColumnCount(len(self.COLS)); self.table.setHorizontalHeaderLabels(self.COLS)
        self._busy = True
        for t in self.emissions:
            self._add_row(t)
        if not self.emissions:                              # nothing open: a row to type both maxima in
            self._add_row(None)
        self._busy = False
        self.table.itemChanged.connect(self._typed)
        v.addWidget(self.table, 1)
        v.addWidget(_buttons(self, ('Add a row to type in', lambda: self._add_row(None)), ('Copy the table', self.copy)))
        for i in range(self.table.rowCount()):
            self._compute(i)
        hh = self.table.horizontalHeader()                  # the names wide, the numbers as wide as their titles
        hh.setStretchLastSection(False)
        for j in range(len(self.COLS)):
            hh.setSectionResizeMode(j, QtWidgets.QHeaderView.ResizeMode.Stretch if j in (0, 2) else
                                    QtWidgets.QHeaderView.ResizeMode.ResizeToContents)

    def _add_row(self, em):
        busy, self._busy = self._busy, True
        i = self.table.rowCount(); self.table.insertRow(i)
        it = QtWidgets.QTableWidgetItem(em.label if em is not None else '(typed)')
        it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable); it.setData(QtCore.Qt.ItemDataRole.UserRole, em)
        self.table.setItem(i, 0, it)
        lem = spectra.emission_max(em, self.opts, self.lo, self.hi) if em is not None else None
        self.table.setItem(i, 1, QtWidgets.QTableWidgetItem('' if lem is None else f'{lem:.1f}'))
        combo = QtWidgets.QComboBox()
        combo.addItem('(typed)', None)
        for t in self.absorptions:
            combo.addItem(t.label, t)
        if em is not None and self.absorptions:
            best = max(range(len(self.absorptions)), key=lambda k: spectra.name_match(self.absorptions[k].file_name,
                                                                                      em.file_name))
            combo.setCurrentIndex(best + 1)
        combo.currentIndexChanged.connect(lambda _k, combo=combo: self._abs_chosen(combo))
        self.table.setCellWidget(i, 2, combo)
        self.table.setItem(i, 3, QtWidgets.QTableWidgetItem(''))
        for j in (4, 5, 6):
            it = QtWidgets.QTableWidgetItem(''); it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
            self.table.setItem(i, j, it)
        self._busy = busy
        self._abs_chosen(combo)

    def _abs_chosen(self, combo):
        i = next((r for r in range(self.table.rowCount()) if self.table.cellWidget(r, 2) is combo), None)
        if i is None:
            return
        t = combo.currentData()
        busy, self._busy = self._busy, True
        if t is not None:
            x, y = spectra.processed(t, self.opts)
            if t.kind == 'fluorescence':                    # an excitation scan: its maximum below Em - 15 nm
                em = getattr(t, 'emission', None)
                l, _v = spectra.lambda_max(x, y, self.lo, min(self.hi, em - 15) if em else self.hi)
            else:
                l, _v = spectra.lambda_max(x, y, self.lo, self.hi)
            self.table.item(i, 3).setText('' if l is None or l != l else f'{l:.1f}')
        self._busy = busy
        self._compute(i)

    def _typed(self, item):
        if not self._busy and item.column() in (1, 3):
            self._compute(item.row())

    @staticmethod
    def _num(item):
        try:
            v = float(item.text().replace(',', '.'))
        except (AttributeError, ValueError):
            return None
        return v if v > 0 else None

    def _compute(self, i):
        lem, labs = self._num(self.table.item(i, 1)), self._num(self.table.item(i, 3))
        busy, self._busy = self._busy, True
        vals = spectra.stokes_shift(labs, lem) if lem and labs else (None, None, None)
        for j, (v, fmt) in zip((4, 5, 6), zip(vals, ('{:.1f}', '{:.0f}', '{:.3f}'))):
            self.table.item(i, j).setText('' if v is None else fmt.format(v))
        self._busy = busy

    def rows(self):
        out = []
        for i in range(self.table.rowCount()):
            combo = self.table.cellWidget(i, 2)
            out.append([self.table.item(i, 0).text(), self.table.item(i, 1).text(),
                        combo.currentText() if combo else '', *[self.table.item(i, j).text() for j in (3, 4, 5, 6)]])
        return out

    def copy(self):
        QtWidgets.QApplication.clipboard().setText(table_text(self.COLS, self.rows()))


class DilutionDialog(QtWidgets.QDialog):
    """The volume added before each spectrum (a titration): the values shown become A × (V₀ + v) / V₀ everywhere -
    plots, Analysis, map, exports."""

    def __init__(self, win, parent=None):
        super().__init__(parent or win)
        self.win = win
        self.traces = [t for t in win.all_traces() if isinstance(t, cary_reader.Trace)]
        self.setWindowTitle('Dilution correction')
        self.resize(640, 560)
        v = QtWidgets.QVBoxLayout(self)
        row = QtWidgets.QHBoxLayout()
        self.v0 = QtWidgets.QDoubleSpinBox(); self.v0.setRange(0.001, 1e6); self.v0.setDecimals(3); self.v0.setValue(2000)
        self.key = QtWidgets.QLineEdit(); self.key.setPlaceholderText('text before the volume, e.g. V or uL')
        b = QtWidgets.QPushButton('Read from the names'); b.clicked.connect(self.read_names)
        for w in (QtWidgets.QLabel('Starting volume V₀'), self.v0, QtWidgets.QLabel('(same unit as below)'), self.key, b):
            row.addWidget(w)
        v.addLayout(row)
        self.table = _table(editable=True)
        self.table.setColumnCount(3)
        self.table.setHorizontalHeaderLabels(['Spectrum', 'Volume added', 'Factor now'])
        self.table.setRowCount(len(self.traces))
        for i, t in enumerate(self.traces):
            it = QtWidgets.QTableWidgetItem(t.label); it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
            self.table.setItem(i, 0, it)
            f = t.__dict__.get('factor', 1.0)
            self.table.setItem(i, 1, QtWidgets.QTableWidgetItem(f'{(f - 1) * self.v0.value():g}' if f != 1 else ''))
            it = QtWidgets.QTableWidgetItem(f'{f:.4g}'); it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
            self.table.setItem(i, 2, it)
        self.table.resizeColumnsToContents()
        v.addWidget(self.table, 1)
        box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok |
                                         QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        box.addButton('Clear all', QtWidgets.QDialogButtonBox.ButtonRole.ResetRole).clicked.connect(self.clear)
        box.accepted.connect(self.apply); box.rejected.connect(self.reject)
        v.addWidget(box)

    def read_names(self):
        key = self.key.text().strip()
        if not key:
            return
        for i, t in enumerate(self.traces):
            n = spectra.number_after(os.path.basename(t.path or '') + ' ' + t.name, key)
            if n is not None:
                self.table.item(i, 1).setText(f'{n:g}')

    def clear(self):
        for t in self.traces:
            t.__dict__.pop('factor', None)
        self.accept()
        self.win.redraw()

    def apply(self):
        v0 = self.v0.value()
        for i, t in enumerate(self.traces):
            try:
                v = float(self.table.item(i, 1).text().replace(',', '.'))
            except (ValueError, AttributeError):
                t.__dict__.pop('factor', None)
                continue
            t.factor = (v0 + v) / v0
        self.accept()
        self.win.redraw()


def run_batch(paths, opts, wavelengths, source, key, window, peak_range, fit_settings, unit_factor=1.0, x_unit='min',
              progress=None):
    """Every file through the same options. Returns (spectra header, rows, fits header, rows, errors):
    one row per spectrum (λmax, its height, the value at each wavelength); one row per fitted series and wavelength."""
    on, model, x_lo, x_hi = fit_settings[:4]
    fixed = fit_settings[5] if len(fit_settings) > 5 else {}
    head = ['File', 'Spectrum', 'x', 'λmax (nm)', 'At λmax'] + [f'At {w:g} nm' for w in wavelengths]
    rows, fit_rows, errors = [], [], []
    names = list(fitting.MODELS[model][3]) if on else []
    fit_head = ['File', 'Series', 'Wavelength (nm)', 'Points'] + [h for n in names for h in (n, f'± {n}')] + ['R²', 'Note']
    lo, hi = peak_range
    for n, path in enumerate(paths):
        if progress and not progress(n, path):
            break
        name = os.path.basename(path)
        try:
            f = cary_reader.read(path)
        except (ValueError, OSError) as e:
            errors.append(f'{name}: {e}')
            continue
        traces = [t for t in getattr(f, 'traces', []) if not t.is_blank]
        if not traces:
            errors.append(f'{name}: no spectra')
            continue
        at = spectra.kinetics(traces, wavelengths, opts, source, window, key) if wavelengths else []
        x_of = {id(r[0]): r[1] for r in at}
        val_of = {id(r[0]): r[2] for r in at}
        for t in traces:
            x, y = spectra.processed(t, opts)
            lm = spectra.lambda_max(x, y, lo, hi)
            xv = x_of.get(id(t))
            rows.append([name, t.name, None if xv is None else xv * unit_factor, lm[0], lm[1]] +
                        list(val_of.get(id(t), [None] * len(wavelengths))))
        if on and wavelengths:
            for group in dict.fromkeys(r[3] for r in at if r[1] is not None):
                sel = [r for r in at if r[3] == group and r[1] is not None]
                for j, w in enumerate(wavelengths):
                    xs = np.array([r[1] * unit_factor for r in sel], float)
                    ys = np.array([r[2][j] for r in sel], float)
                    r = fitting.fit(model, xs, ys, x_lo, x_hi, x_unit, fixed)
                    vals = [v for p in names for v in (r.params.get(p, (None, None)) if r.ok else (None, None))]
                    fit_rows.append([name, group or '', w, r.n] + vals + [r.r2 if r.ok else None, r.error])
    return head, rows, fit_head, fit_rows, errors


class InnerFilterDialog(QtWidgets.QDialog):
    """Each ticked fluorescence spectrum with the UV-vis spectrum of the same solution: F × 10^((A_ex + A_em) / 2)
    everywhere (plots, Analysis, map, exports). The UV-vis is paired by its pH, or its scan name, when these are known."""

    def __init__(self, win, parent=None):
        super().__init__(parent or win)
        self.win = win
        all_t = [t for t in win.all_traces(ticked_only=False, for_plot=False) if isinstance(t, cary_reader.Trace)]
        self.fl = [t for t in win.all_traces(any_experiment=True) if isinstance(t, cary_reader.Trace) and t.kind == 'fluorescence']
        self.uv = [t for t in all_t if t.kind == 'absorbance' and not t.is_blank]
        self.setWindowTitle('Inner-filter correction')
        self.resize(960, 560)
        v = QtWidgets.QVBoxLayout(self)
        note = QtWidgets.QLabel('For a 1 cm cell read at its centre. Above about A = 0.3 (in red) the correction grows '
                                'unreliable: dilute instead. Absorbance above 3 is treated as no signal.')
        note.setWordWrap(True)
        v.addWidget(note)
        row = QtWidgets.QHBoxLayout()
        self.path = QtWidgets.QDoubleSpinBox(); self.path.setRange(0.01, 10); self.path.setValue(1); self.path.setSuffix(' cm')
        self.path.setToolTip('The path length of the UV-vis measurement: A is scaled to the 1 cm of the fluorescence cell')
        self.path.valueChanged.connect(self.refresh)
        row.addWidget(QtWidgets.QLabel('UV-vis path length')); row.addWidget(self.path); row.addStretch(1)
        v.addLayout(row)
        self.table = _table()
        self.table.setColumnCount(5)
        self.table.setHorizontalHeaderLabels(['Fluorescence spectrum', 'Ex (nm)', 'UV-vis spectrum', 'A at Ex', 'Factor at Em max'])
        self.table.setRowCount(len(self.fl))
        self.combos = []
        for i, t in enumerate(self.fl):
            self.table.setItem(i, 0, QtWidgets.QTableWidgetItem(t.label))
            self.table.setItem(i, 1, QtWidgets.QTableWidgetItem(_cell(t.excitation)))
            c = QtWidgets.QComboBox(); c.addItem('none', None)
            for u in self.uv:
                c.addItem(u.label, u)
            cur = t.__dict__.get('ife')
            pick = cur if cur is not None else self.match(t)
            c.setCurrentIndex(next((k + 1 for k, u in enumerate(self.uv) if u is pick), 0))
            c.currentIndexChanged.connect(self.refresh)
            self.table.setCellWidget(i, 2, c); self.combos.append(c)
        self.table.resizeColumnsToContents()
        v.addWidget(self.table, 1)
        box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok |
                                         QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        box.addButton('Clear all', QtWidgets.QDialogButtonBox.ButtonRole.ResetRole).clicked.connect(self.clear)
        box.accepted.connect(self.apply); box.rejected.connect(self.reject)
        v.addWidget(box)
        self.refresh()

    def match(self, t):
        """The open UV-vis spectrum at the same pH (to 0.05), else with the same scan name; None when there is doubt."""
        ph = spectra.series_x(t, 'ph')
        if ph is not None:
            same = [u for u in self.uv if (lambda p: p is not None and abs(p - ph) < 0.05)(spectra.series_x(u, 'ph'))]
            if len(same) == 1:
                return same[0]
        same = [u for u in self.uv if u.name == t.name]
        return same[0] if len(same) == 1 else None

    def refresh(self, *_):
        for i, (t, c) in enumerate(zip(self.fl, self.combos)):
            u = c.currentData()
            a_ex, factor = None, None
            if u is not None and t.excitation is not None:
                ux, uy = u.sorted()
                a_ex = float(np.interp(t.excitation, ux, uy)) / self.path.value()
                x, y = t.sorted()
                ok = np.isfinite(y)
                m = spectra.lambda_max(x[ok], y[ok], t.excitation + 15, None)
                a_em = float(np.interp(m[0], ux, uy)) / self.path.value()
                factor = 10 ** ((max(a_ex, 0) + max(a_em, 0)) / 2)
            it = QtWidgets.QTableWidgetItem(_cell(a_ex))
            if a_ex is not None and a_ex > 0.3:
                it.setForeground(QtGui.QColor('#C62828'))
            self.table.setItem(i, 3, it)
            self.table.setItem(i, 4, QtWidgets.QTableWidgetItem(_cell(factor)))

    def clear(self):
        for t in self.fl:
            t.__dict__.pop('ife', None); t.__dict__.pop('ife_path', None)
        self.accept()
        self.win.redraw()

    def apply(self):
        for t, c in zip(self.fl, self.combos):
            u = c.currentData()
            if u is None:
                t.__dict__.pop('ife', None); t.__dict__.pop('ife_path', None)
            else:
                t.ife, t.ife_path = u, self.path.value()
        self.accept()
        self.win.redraw()


class BatchDialog(QtWidgets.QDialog):
    """A folder through the window's options (smoothing, baseline, wavelengths, x, fit) into one table."""

    def __init__(self, win, parent=None):
        super().__init__(parent or win)
        self.win = win
        self.setWindowTitle('Batch: a whole folder')
        self.resize(1000, 640)
        v = QtWidgets.QVBoxLayout(self)
        row = QtWidgets.QHBoxLayout()
        self.folder = QtWidgets.QLineEdit(theme.settings().value('last_dir', ''))
        b = QtWidgets.QPushButton('Folder…'); b.clicked.connect(self.choose)
        self.sub = QtWidgets.QCheckBox('and its subfolders')
        run = QtWidgets.QPushButton('Run'); run.setDefault(True); run.clicked.connect(self.run)
        for w in (self.folder, b, self.sub, run):
            row.addWidget(w, 1 if w is self.folder else 0)
        v.addLayout(row)
        wls = win.kinetics_wavelengths()
        fit_on, model, *_ = win.k_fit.settings()
        info = QtWidgets.QLabel(
            f'Uses the options now in the window: the processing of the Spectra tab, wavelengths '
            f'{", ".join(f"{w:g}" for w in wls) or "(none: add them in the Analysis tab)"}, '
            f'{"fit: " + fitting.MODELS[model][0] if fit_on else "no fit (tick Fit in the Analysis tab)"}.')
        info.setWordWrap(True)
        v.addWidget(info)
        self.bar = QtWidgets.QProgressBar(); v.addWidget(self.bar)
        self.tabs = QtWidgets.QTabWidget()
        self.t_spec, self.t_fit = _table(), _table()
        self.tabs.addTab(self.t_spec, 'Spectra'); self.tabs.addTab(self.t_fit, 'Fits')
        v.addWidget(self.tabs, 1)
        self.errors = QtWidgets.QLabel(); self.errors.setWordWrap(True); v.addWidget(self.errors)
        v.addWidget(_buttons(self, ('Save the table…', self.save)))
        self.result = None

    def choose(self):
        d = QtWidgets.QFileDialog.getExistingDirectory(self, 'A folder of spectra', self.folder.text())
        if d:
            self.folder.setText(d)

    def paths(self):
        from spectra_viewer import folder_files
        top = self.folder.text().strip()
        if not os.path.isdir(top):
            return []
        if not self.sub.isChecked():
            return folder_files(top)
        out = []
        for d, _sub, _f in os.walk(top):
            out += folder_files(d)
        return out

    def run(self):
        paths = self.paths()
        if not paths:
            self.errors.setText('No spectra in that folder')
            return
        w = self.win
        self.bar.setRange(0, len(paths))

        def progress(n, path):
            self.bar.setValue(n)
            self.errors.setText(f'Reading {os.path.basename(path)} …')
            QtWidgets.QApplication.processEvents()
            return True
        source, key = w.k_var.state()
        peak = sorted((w.peak_lo.value(), w.peak_hi.value()))
        self.result = run_batch(paths, w.options(), w.kinetics_wavelengths(), source, key, w.k_win.value(), peak,
                                w.k_fit.settings(), w.time_factor_named(), w.k_tunit.currentData(), progress)
        head, rows, fh, fr, errors = self.result
        self.bar.setValue(len(paths))
        fill_table(self.t_spec, head, rows, 5000); fill_table(self.t_fit, fh, fr, 5000)
        self.errors.setText(f'{len(paths)} files, {len(rows)} spectra, {len(fr)} fits.' +
                            (' Not read: ' + '; '.join(errors[:8]) if errors else ''))

    def save(self):
        if not self.result:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'Save the batch table', 'batch.xlsx',
                                                        'Excel (*.xlsx);;CSV (*.csv)')
        if not path:
            return
        head, rows, fh, fr, _e = self.result
        if path.lower().endswith('.xlsx'):
            import openpyxl
            wb = openpyxl.Workbook(); wb.active.title = 'Spectra'
            for ws, h, r in ((wb.active, head, rows), (wb.create_sheet('Fits'), fh, fr)):
                ws.append([str(x) for x in h])
                for row in r:
                    ws.append([None if isinstance(x, float) and not math.isfinite(x) else
                               (float(x) if isinstance(x, np.floating) else x) for x in row])
            wb.save(path)
        else:
            write_table(path, head, rows)
            if fr:
                write_table(os.path.splitext(path)[0] + '_fits.csv', fh, fr)
        self.errors.setText(f'Saved {path}')


class WorksheetDialog(QtWidgets.QDialog):
    """The numbers of the open tab as a table, Origin's worksheet: select and copy, or save for Origin."""

    def __init__(self, win, header, rows, units=None, parent=None):
        super().__init__(parent or win)
        self.header, self.rows, self.units = header, rows, units or [''] * len(header)
        self.setWindowTitle('Worksheet')
        self.resize(1000, 640)
        v = QtWidgets.QVBoxLayout(self)
        self.table = _table()
        fill_table(self.table, header, rows, 20000)
        v.addWidget(self.table, 1)
        if len(rows) > 20000:
            v.addWidget(QtWidgets.QLabel(f'The first 20000 of {len(rows)} rows are shown; copy and save take all.'))
        v.addWidget(_buttons(self, ('Copy all', self.copy), ('Save for Origin…', self.save)))

    def copy(self):
        QtWidgets.QApplication.clipboard().setText(table_text(self.header, self.rows))

    def save(self):
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'Save for Origin', 'worksheet.dat', 'Origin ASCII (*.dat *.txt)')
        if path:
            write_origin(path, self.header, self.units, [''] * len(self.header), self.rows)


# ------------------------------------------------------------------------------------------------ the window's part
class GraphTools:
    """Mixed into MainWindow."""

    def init_graph(self):
        self.axis_opts = {'spectra': {}, 'kinetics': {}}    # titles, tick steps, scales, legend place
        self.legend_names = {'spectra': {}, 'kinetics': {}}  # the label in the data -> the name wanted
        self.annots = {'spectra': [], 'kinetics': []}
        self.curve = {}                                     # id(trace) -> {ls, lw, marker, fill}
        self.series_colors = {}                             # Analysis: series label -> colour
        self._arrow_from = None
        self._grabbed = None
        self._legend_grab = None
        self.k_excluded = {}                                # Analysis: series label -> x (time unit-free) left out of fits
        self._kin_factor = {}
        self._undo, self._redo = [], []
        self._last_state = None
        self._restoring = False

    # ---------------------------------------------------------------------------------------- menus and the mouse
    def graph_menus(self):
        em = self.menuBar().addMenu('&Edit')
        a = em.addAction('&Undo'); a.setShortcut(QtGui.QKeySequence.StandardKey.Undo); a.triggered.connect(self.undo)
        a = em.addAction('&Redo'); a.setShortcut(QtGui.QKeySequence.StandardKey.Redo); a.triggered.connect(self.redo)
        em.addSeparator()
        a = em.addAction('&Simple math on spectra…'); a.triggered.connect(lambda: MathDialog(self).exec())
        a = em.addAction('&Dilution correction…'); a.triggered.connect(lambda: DilutionDialog(self).exec())
        a = em.addAction('Clear the &blanks of the ticked spectra'); a.triggered.connect(self.clear_blanks)
        a = em.addAction('&Inner-filter correction (fluorescence)…'); a.triggered.connect(lambda: InnerFilterDialog(self).exec())
        gm = self.menuBar().addMenu('&Graph')
        a = gm.addAction('&Plot details of the selected spectra…'); a.triggered.connect(self.plot_details)
        a = gm.addAction('&Axes and titles…'); a.triggered.connect(self.open_axes)
        a = gm.addAction('&Legend…'); a.triggered.connect(self.open_legend)
        gm.addSeparator()
        for text, kind in (('Add a &vertical line…', 'vline'), ('Add a &horizontal line…', 'hline'), ('Add &text…', 'text'),
                           ('Add an a&rrow', 'arrow'), ('Insert a p&icture…', 'image')):
            a = gm.addAction(text)
            a.triggered.connect(lambda _c=False, k=kind: self.add_annotation(k))
        a = gm.addAction('Remove all the annotations of this plot'); a.triggered.connect(self.clear_annotations)
        gm.addSeparator()
        a = gm.addAction('&Copy the graph'); a.setShortcut('Ctrl+Shift+C'); a.triggered.connect(self.copy_graph)
        a = gm.addAction('&Worksheet of this tab…'); a.triggered.connect(self.open_worksheet)
        a = gm.addAction('Export for &Origin (.dat)…'); a.triggered.connect(self.export_origin)
        gm.addSeparator()
        a = gm.addAction('Save this look as a &style…'); a.triggered.connect(self.save_style)
        return gm

    def connect_plots(self):
        for key, c in (('spectra', self.spec_plot), ('kinetics', self.kin_plot)):
            c.on_context = lambda i, x, y, c=c, key=key: self._plot_menu(key, c, i, x, y)
            c.on_grab = lambda i, e, c=c, key=key: self._grab(key, c, i, e)
            c.on_release = lambda i, e, c=c, key=key: self._release(key, c, i, e)
            c.on_pre_click = lambda i, x, y, key=key: (self._arrow_end(key, i, x, y) or self._anchor_click(key, x)
                                                       or self._point_click(key, i, x, y))
            c.on_drag = lambda e, c=c: self._drag_legend(c, e)
            c.on_dblclick = lambda i, e, c=c, key=key: self._edit_at(key, c, i, e)
            c.on_wheel = lambda i, e, c=c: self._legend_wheel(c, e)
            c.on_outer_dblclick = lambda e, c=c, key=key: self.open_axes(key, c, self.panel_at(c, e))

    def _current(self):
        i = self.tabs.currentIndex()
        if i == 1:
            return 'kinetics', self.kin_plot
        return 'spectra', self.spec_plot

    def _legend_wheel(self, c, e):
        """The mouse wheel over a legend: its text larger or smaller (elsewhere the wheel zooms)."""
        for ax in c.panels + list(c.twins.values()):
            leg = ax.get_legend()
            if leg is not None and leg.get_visible() and leg.get_window_extent().contains(e.x, e.y):
                self.font_legend.setValue(self.font_legend.value() + (0.5 if e.button == 'up' else -0.5))
                return True
        return False

    def _plot_menu(self, key, c, panel, x, y):
        m = QtWidgets.QMenu(self)
        px, py = c.panels[panel].transData.transform((x, y))
        hit = hit_annotation(c, self.annots[key], panel, px, py)
        if hit is not None:
            m.addAction('Edit this annotation…', lambda: self._edit_item(key, hit))
            m.addAction('Remove this annotation', lambda: self._remove_item(key, hit))
            m.addSeparator()
        m.addAction(f'Vertical line at {x:.4g}…', lambda: self.add_annotation('vline', key, panel, x, y))
        m.addAction('Horizontal line here…', lambda: self.add_annotation('hline', key, panel, x, y))
        m.addAction('Text here…', lambda: self.add_annotation('text', key, panel, x, y))
        m.addAction('Arrow from here (then click its end)', lambda: self.add_annotation('arrow', key, panel, x, y))
        m.addAction('Picture here…', lambda: self.add_annotation('image', key, panel, x, y))
        if key == 'spectra':
            m.addAction(f'Baseline anchor at {x:.4g}', lambda: self.toggle_anchor(x))
        if key == 'kinetics':
            near = self.nearest_point(panel, x, y)
            if near is not None:
                m.addSeparator()
                m.addAction('Exclude / include this point in the fits', lambda: self.toggle_point(*near))
        m.addSeparator()
        m.addAction('Axes and titles…', lambda: self.open_axes(key, c, panel))
        m.addAction('Legend…', lambda: self.open_legend(key, c))
        on = self.legend_on.isChecked()
        m.addAction('Hide the legend' if on else 'Show the legend', lambda: self.legend_on.setChecked(not on))
        if on:
            m.addAction('Legend text larger', lambda: self.font_legend.setValue(self.font_legend.value() + 1))
            m.addAction('Legend text smaller', lambda: self.font_legend.setValue(self.font_legend.value() - 1))
        m.addAction('Copy the graph', lambda: self.copy_graph(c))
        m.exec(QtGui.QCursor.pos())

    # ---------------------------------------------------------------------------------------- annotations
    def add_annotation(self, kind, key=None, panel=0, x=None, y=None):
        if key is None:
            key, c = self._current()
        else:
            c = self.spec_plot if key == 'spectra' else self.kin_plot
        ax = c.panels[panel]
        if x is None:
            x, y = np.mean(ax.get_xlim()), np.mean(ax.get_ylim())
        x, y = float(x), float(y)
        it = {'kind': kind, 'panel': panel, 'x': x, 'y': y}
        if kind == 'arrow':
            self._arrow_from = (key, panel, x, y)
            self.statusBar().showMessage('Click where the arrow should point', 8000)
            return None
        if kind == 'image':
            path, _ = QtWidgets.QFileDialog.getOpenFileName(self, 'A picture', theme.settings().value('last_dir', ''),
                                                            'Pictures (*.png *.jpg *.jpeg *.tif *.tiff *.bmp)')
            if not path:
                return None
            fx, fy = ax.transAxes.inverted().transform(ax.transData.transform((x, y)))
            it.update(path=path, x=float(min(max(fx, 0), 0.9)), y=float(min(max(fy, 0), 0.9)), w=0.25)
        else:
            if kind == 'vline':
                it['text'] = f'{x:.0f} nm' if key == 'spectra' else f'{x:.4g}'
            if kind == 'hline':
                it['text'] = ''
            d = AnnotationDialog(it, self)
            if not d.exec():
                return None
            d.apply()
            if kind == 'text' and not it.get('text'):
                return None
        self.annots[key].append(it)
        self.redraw()
        return it

    def _arrow_end(self, key, panel, x, y):
        """The second click of an arrow; True: this click is used up."""
        if not self._arrow_from:
            return False
        k, p, x0, y0 = self._arrow_from
        self._arrow_from = None
        if k == key and p == panel:
            self.annots[key].append({'kind': 'arrow', 'panel': panel, 'x': x0, 'y': y0, 'x2': float(x), 'y2': float(y)})
            self.redraw()
        return True

    def _anchor_click(self, key, x):
        if key != 'spectra' or not self.anchor_pick.isChecked():
            return False
        self.toggle_anchor(x)
        return True

    def _drag_legend(self, c, e):
        """The legend follows the mouse, its lower left corner kept as a share of the plot box."""
        if not self._legend_grab:
            return
        ax, leg, fx, fy, px, py = self._legend_grab[:6]
        bb = ax.get_window_extent()
        x, y = fx + (e.x - px) / bb.width, fy + (e.y - py) / bb.height
        self._legend_grab[6:] = [x, y]
        _place_legend(ax, leg, x, y)
        c.draw_idle()

    def _grab(self, key, c, panel, e):
        """A press on an annotation or the legend starts moving it (instead of a zoom box)."""
        it = hit_annotation(c, self.annots[key], panel, e.x, e.y) if e.button == 1 else None
        if it is None and e.button == 1:
            for ax in c.panels + list(c.twins.values()):
                leg = ax.get_legend()
                if leg is not None and leg.get_window_extent().contains(e.x, e.y):
                    box = leg.get_window_extent().transformed(ax.transAxes.inverted())
                    self._legend_grab = [ax, leg, box.x0, box.y0, e.x, e.y]
                    return True
        if it is None or e.button != 1:
            return False
        self._grabbed = (it, e.xdata, e.ydata, e.x, e.y)
        return True

    def _release(self, key, c, panel, e):
        if self._legend_grab:
            grab, self._legend_grab = self._legend_grab, None
            if len(grab) > 6:
                self.axis_opts[key]['legend_xy'] = [float(grab[6]), float(grab[7])]
                self.redraw()
            return
        if not self._grabbed:
            return
        it, x0, y0, px, py = self._grabbed
        self._grabbed = None
        if abs(e.x - px) < 3 and abs(e.y - py) < 3:
            return
        if panel is None or e.xdata is None:
            return
        dx, dy = e.xdata - x0, e.ydata - y0
        kind = it['kind']
        if kind == 'image':
            bb = c.panels[it.get('panel', 0)].get_window_extent()
            it['x'] = float(it['x'] + (e.x - px) / bb.width); it['y'] = float(it['y'] + (e.y - py) / bb.height)
        else:
            if kind in ('vline', 'text', 'arrow'):
                it['x'] = float(it['x'] + dx)
            if kind in ('hline', 'text', 'arrow'):
                it['y'] = float(it['y'] + dy)
            if kind == 'arrow':
                it['x2'] = float(it['x2'] + dx); it['y2'] = float(it['y2'] + dy)
        self.redraw()

    def title_typed(self):
        key, _c = self._current()
        text = self.plot_title.text().strip()
        if text != self.axis_opts[key].get('title', ''):
            if text:
                self.axis_opts[key]['title'] = text
            else:
                self.axis_opts[key].pop('title', None)
            self.redraw()

    def show_title(self):
        """The Title box says the title of the plot on show (not while it is being typed)."""
        if not self.plot_title.hasFocus():
            key, _c = self._current()
            self.plot_title.setText(self.axis_opts[key].get('title', ''))

    def _edit_at(self, key, c, panel, e):
        """Double-click: edit the legend or the annotation there; False: nothing there (the plot resets its zoom)."""
        for ax in c.panels + list(c.twins.values()):
            leg = ax.get_legend()
            if leg is not None and leg.get_window_extent().contains(e.x, e.y):
                self._grabbed = self._legend_grab = None
                self.open_legend(key, c)
                return True
        it = hit_annotation(c, self.annots[key], panel, e.x, e.y)
        if it is None:
            if key == 'spectra' and hasattr(self, '_cursor_before'):   # the first click of this double-click
                self.set_cursor(self._cursor_before)
            return False
        self._edit_item(key, it)
        return True

    def _edit_item(self, key, it):
        d = AnnotationDialog(it, self)
        if d.exec():
            d.apply()
            self.redraw()

    def _remove_item(self, key, it):
        self.annots[key] = [a for a in self.annots[key] if a is not it]
        self.redraw()

    def clear_annotations(self):
        key, _c = self._current()
        self.annots[key] = []
        self.redraw()

    # ---------------------------------------------------------------------------------------- applied to each drawing
    def finish_plot(self, c, key):
        """Axis titles, scales, tick spacing, legend, annotations: after a plot is drawn (also into the figure editor)."""
        o = self.axis_opts[key]
        last, first = c.panels[-1], c.panels[0]
        if o.get('x'):
            for ax in c.panels if getattr(c, 'side', False) else [last]:
                ax.set_xlabel(o['x'])
        if o.get('title'):
            first.set_title(o['title'])
        for i, ax in enumerate(c.panels):
            d = panel_opts(o, i)                            # each graph its own y
            if d.get('y'):
                ax.set_ylabel(d['y'])
            if d.get('logy'):
                lo, hi = ax.get_ylim()
                ax.set_yscale('log')
                if lo <= 0:
                    vals = [float(v) for ln in ax.lines for v in np.asarray(ln.get_ydata(), float).ravel()
                            if np.isfinite(v) and v > 0]
                    ax.set_ylim(min(vals) if vals else 1e-3 * max(hi, 1e-9), hi if hi > 0 else 1)
            if d.get('ystep') and not d.get('logy'):
                ax.yaxis.set_major_locator(ticker.MultipleLocator(d['ystep']))
            if d.get('revy') and not ax.yaxis_inverted():
                ax.invert_yaxis()
        if o.get('logx'):
            first.set_xscale('log')
        if o.get('xstep') and not o.get('logx'):
            for ax in c.panels:
                ax.xaxis.set_major_locator(ticker.MultipleLocator(o['xstep']))
        if o.get('revx', self.default_reverse_x(key)) and not first.xaxis_inverted():
            first.invert_xaxis()
        names = self.legend_names[key]
        for ax in c.panels + list(c.twins.values()):
            leg = ax.get_legend()
            if leg is None:
                continue
            if o.get('legend') == 'none':
                leg.remove()
                continue
            for t in leg.get_texts():
                if t.get_text() in names:
                    t.set_text(names[t.get_text()])
            if o.get('legend', 'auto') != 'auto':
                leg.set_loc(o['legend'])
            if o.get('legend_xy') and ax in c.panels:
                _place_legend(ax, leg, *o['legend_xy'])
            if not o.get('legend_frame', True):
                leg.set_frame_on(False)
        if self.base_mode.currentData() == 'anchors':
            self.check_anchors()
        if key == 'spectra' and self.base_mode.currentData() == 'anchors':   # where the baseline was taken
            for ax in c.panels:
                ax.plot(self.anchors(), [0] * len(self.anchors()), '^', color=theme.T['muted'], ms=7, mec='none',
                        transform=ax.get_xaxis_transform(), clip_on=False, zorder=20, label='_nolegend_',
                        scalex=False, scaley=False)
        draw_annotations(c, self.annots[key])

    def check_anchors(self):
        """An anchor in the masked region of only some spectra gives those a different baseline (jumps in a series):
        say so. Returns [(anchor, spectra without a value there)]."""
        traces = [t for t in self.all_traces() if isinstance(t, cary_reader.Trace)]
        plain = spectra.Options(mask_over=self.mask_over.isChecked())
        out = []
        for a in self.anchors():
            n = 0
            for t in traces:
                x, y = spectra.processed(t, plain)
                m = (x >= a - spectra.BASE_HALF) & (x <= a + spectra.BASE_HALF) & np.isfinite(y)
                n += not m.any()
            if n:
                out.append((a, n))
        if out:
            what = ', '.join(f'{a:g} nm ({n} of {len(traces)} spectra)' for a, n in out)
            self.statusBar().showMessage(f'Anchor with no data, left out there: {what}. Move it to a region all the '
                                         f'spectra have, or their baselines differ.', 15000)
        return out

    def default_reverse_x(self, key):
        """IR is drawn from high to low wavenumber, as usual."""
        return key == 'spectra' and any(t.kind == 'ir' for t in self.all_traces())

    # ---------------------------------------------------------------------------------------- dialogs from the menus
    @staticmethod
    def panel_at(c, e):
        """The graph level with a click outside the plot boxes (on a y axis's numbers or title)."""
        side = getattr(c, 'side', False)
        for i, ax in enumerate(c.panels):
            bb = ax.get_window_extent()
            if (bb.x0 <= e.x <= bb.x1) if side else (bb.y0 <= e.y <= bb.y1):
                return i
        if side:                                            # left of the first box, or between two: the next one
            return next((i for i, ax in enumerate(c.panels) if e.x < ax.get_window_extent().x0), len(c.panels) - 1)
        return 0

    def open_axes(self, key=None, c=None, panel=0):
        if not isinstance(key, str):
            key, c = self._current()
        AxisDialog(self, key, c, panel=panel).exec()

    def open_legend(self, key=None, c=None):
        if not isinstance(key, str):
            key, c = self._current()
        labels = []
        for ax in c.panels + list(c.twins.values()):
            labels += [lab for lab in ax.get_legend_handles_labels()[1] if lab not in labels and not lab.endswith(': fit')]
        if not labels:
            self.statusBar().showMessage('This plot has no series to name', 5000)
            return
        LegendDialog(self, key, labels).exec()

    def selected_traces(self):
        """The spectra selected in the list (a file: its spectra); the ticked ones when none is selected."""
        from spectra_viewer import ROLE_TRACE
        out = []
        for it in self.tree.selectedItems():
            obj = it.data(0, ROLE_TRACE)
            if isinstance(obj, cary_reader.Trace):
                out.append(obj)
            elif isinstance(obj, cary_reader.CaryFile):
                out += obj.traces
        return out

    def plot_details(self, traces=None):
        traces = traces if isinstance(traces, list) else self.selected_traces()
        if not traces:
            self.statusBar().showMessage('Select a spectrum in the list first', 5000)
            return
        PlotDetailsDialog(self, traces).exec()

    def use_as_blank(self, blank):
        """This spectrum is subtracted from the ticked ones, everywhere (plots, Analysis, map, exports)."""
        n = 0
        for t in self.all_traces(ticked_only=True, for_plot=False):
            if isinstance(t, cary_reader.Trace) and t is not blank and self.in_experiment(t):
                t.blank = blank
                n += 1
        self.statusBar().showMessage(f'{blank.label} is now the blank of {n} spectra (Edit > Clear the blanks to undo)', 8000)
        self.redraw()

    def clear_blanks(self):
        for t in self.all_traces(ticked_only=False, for_plot=False):
            t.__dict__.pop('blank', None)
        self.redraw()

    def add_calculated(self, traces):
        """Spectra from Simple math into the list."""
        f = cary_reader.CaryFile(traces[0].path, traces)
        f.derived = True
        for i, t in enumerate(traces):
            t.index, t.count = i, len(traces)
        self._add_file(f)
        self.redraw()

    def copy_graph(self, c=None):
        """The plot as a picture on the clipboard (300 dpi, white background), to paste into Word or PowerPoint."""
        if not isinstance(c, PlotCanvas):
            c = {0: self.spec_plot, 1: self.kin_plot}.get(self.tabs.currentIndex(), self.map_tab.plot)
        buf = io.BytesIO()
        c.fig.savefig(buf, format='png', dpi=300)
        img = QtGui.QImage(); img.loadFromData(buf.getvalue())
        QtWidgets.QApplication.clipboard().setImage(img)
        self.statusBar().showMessage('The graph is on the clipboard', 5000)

    def worksheet_table(self):
        """(header, rows, units) of the open tab."""
        if self.tabs.currentIndex() == 1:
            wls = self.kinetics_wavelengths()
            rows = self.kinetics_rows(self.all_traces()) if wls else []
            header, table = self.kinetics_table(rows, wls, self.table_columns())
            return list(header), [list(r) for r in table], [''] * len(header)
        traces = self.all_traces()
        if not traces:
            return [], [], []
        x, ys = spectra_matrix(traces, self.options(), self._subtractor(traces, self.options()))
        names = self.legend_names['spectra']
        header = [traces[0].x_label] + [names.get(t.label, t.label) for t in traces]
        unit = traces[0].y_label
        rows = [[float(x[i])] + [float(y[i]) for y in ys] for i in range(len(x))]
        return header, rows, ['nm'] + [unit] * len(traces)

    def open_worksheet(self):
        header, rows, units = self.worksheet_table()
        if not header:
            self.statusBar().showMessage('Nothing to show: tick some spectra', 5000)
            return
        WorksheetDialog(self, header, rows, units).exec()

    def export_origin(self):
        header, rows, units = self.worksheet_table()
        if not header:
            self.statusBar().showMessage('Nothing to export: tick some spectra', 5000)
            return
        path = self._ask_save('Export for Origin', self._default_name('origin.dat'), 'Origin ASCII (*.dat *.txt)')
        if path:
            write_origin(path, header, units, [''] * len(header), rows)
            self.statusBar().showMessage(f'Saved {path}: Import > ASCII in Origin', 8000)

    def open_compare(self):
        series = []
        for lab, col, x, y in getattr(self, '_kin_series', []):       # without the points excluded
            y = np.array(y, float)
            y[self.point_mask(lab, x)] = np.nan
            if np.isfinite(y).sum() >= 3:
                series.append((lab, col, x, y))
        if not series:
            self.statusBar().showMessage('Add a wavelength in the Analysis tab first', 5000)
            return
        _on, model, lo, hi, *_ = self.k_fit.settings()
        extra = (model,) if model.startswith(fitting.CUSTOM) else ()
        CompareDialog(series, self.k_xlabel(self.all_traces()), self._kin_unit, lo, hi, extra, self).exec()

    # ---------------------------------------------------------------------------------------- points left out of fits
    def _point_key(self, label, x):
        return round(float(x) / self._kin_factor.get(label, 1), 6)

    def point_mask(self, label, x):
        """True where a point of this Analysis series is excluded."""
        out = np.zeros(len(x), bool)
        kept = self.k_excluded.get(label)
        if kept:
            have = set(kept)
            out[:] = [self._point_key(label, v) in have for v in np.asarray(x, float)]
        return out

    def nearest_point(self, panel, x, y, near=10):
        """(label, x of the point) within `near` pixels of data position (x, y) on the Analysis plot, or None."""
        if panel != 0:
            return None
        ax = self.kin_plot.panels[0]
        px = ax.transData.transform((x, y))
        best = None
        for lab, _c, xs, ys in getattr(self, '_kin_series', []):
            xs, ys = np.asarray(xs, float), np.asarray(ys, float)
            ok = np.isfinite(xs) & np.isfinite(ys)
            if not ok.any():
                continue
            pts = ax.transData.transform(np.column_stack([xs[ok], ys[ok]]))
            d = np.hypot(*(pts - px).T)
            i = int(np.argmin(d))
            if d[i] <= near and (best is None or d[i] < best[0]):
                best = (d[i], lab, float(xs[ok][i]))
        return None if best is None else best[1:]

    def toggle_point(self, label, x):
        kept = self.k_excluded.setdefault(label, [])
        key = self._point_key(label, x)
        if key in kept:
            kept.remove(key)
        else:
            kept.append(key)
        if not kept:
            del self.k_excluded[label]
        self.redraw()

    def _point_click(self, key, panel, x, y):
        if key != 'kinetics' or not self.k_mask.isChecked():
            return False
        near = self.nearest_point(panel, x, y)
        if near is None:
            return False
        self.toggle_point(*near)
        return True

    def include_all_points(self):
        self.k_excluded = {}
        self.redraw()

    def open_rate(self):
        fits = [(lab, r) for lab, r in getattr(self, '_kin_fits', []) if r.ok]
        if len(fits) < 2:
            self.statusBar().showMessage('Fit two series or more first (tick Fit in the Analysis tab)', 6000)
            return
        RateDialog(fits, self._kin_unit, self).exec()

    def open_integrate(self):
        traces = self.all_traces()
        if not traces:
            self.statusBar().showMessage('Tick some spectra first', 5000)
            return
        lo, hi = self.spec_plot.ax.get_xlim()
        IntegrateDialog(traces, self.options(), min(lo, hi), max(lo, hi), self).exec()

    def time_factor_named(self):
        """Minutes -> the Analysis time unit."""
        return {'min': 1, 'h': 1 / 60, 's': 60}[self.k_tunit.currentData()]

    # ---------------------------------------------------------------------------------------- graph styles
    def styles(self):
        """{name: settings}: the built-in ones and the saved."""
        out = dict(BUILT_IN)
        try:
            out.update(json.loads(theme.settings().value('styles', '{}')))
        except (TypeError, ValueError):
            pass
        return out

    def fill_style_box(self, keep=None):
        box = self.style_box
        box.blockSignals(True)
        box.clear(); box.addItem('(as set below)', '')
        for name in self.styles():
            box.addItem(name, name)
        i = box.findData(keep) if keep else 0
        box.setCurrentIndex(max(i, 0))
        box.blockSignals(False)

    def apply_style(self, name):
        d = self.styles().get(name)
        if not d:
            return
        for k in STYLE_KEYS:
            if k in d:
                session.set_value(getattr(self, k), d[k])
        if 'aspect' in d:
            key = d['aspect']
            if key in self.aspect_acts:
                self.set_aspect(key)
            else:
                self.set_aspect('custom', float(key))
        self.redraw()

    def save_style(self):
        name, ok = QtWidgets.QInputDialog.getText(self, 'Save the style', 'A name for this look (fonts, axes, colours, shape):')
        name = name.strip()
        if ok and name:
            self.store_style(name)

    def store_style(self, name):
        d = {k: session.value_of(getattr(self, k)) for k in STYLE_KEYS}
        key = self.aspect_group.checkedAction().data()
        d['aspect'] = str(self._custom_aspect) if key == 'custom' else key
        saved = {}
        try:
            saved = json.loads(theme.settings().value('styles', '{}'))
        except (TypeError, ValueError):
            pass
        saved[name] = d
        theme.settings().setValue('styles', json.dumps(saved))
        self.fill_style_box(name)
        self.statusBar().showMessage(f'Style "{name}" saved', 5000)

    def delete_style(self):
        name = self.style_box.currentData()
        if not name or name in BUILT_IN:
            self.statusBar().showMessage('Choose a style of your own to delete', 5000)
            return
        saved = json.loads(theme.settings().value('styles', '{}'))
        saved.pop(name, None)
        theme.settings().setValue('styles', json.dumps(saved))
        self.fill_style_box()

    # ---------------------------------------------------------------------------------------- undo
    UNDO_WIDGETS = ('k_lo', 'k_hi', 'iso_on', 'diff_mode', 'k_wls')

    def _state(self):
        from spectra_viewer import ROLE_TRACE
        from PyQt6.QtCore import Qt
        ticks = [id(ch.data(0, ROLE_TRACE)) for ch in self._leaves() if ch.checkState(0) == Qt.CheckState.Checked]
        return {
            'w': {n: session.value_of(getattr(self, n)) for n in tuple(self.SETTINGS) + self.UNDO_WIDGETS},
            'var': list(self.k_var.state()), 'fit': list(self.k_fit.state()),
            'colors': {str(k): v for k, v in self.colors.items()},
            'curve': {str(k): v for k, v in self.curve.items()},
            'axis': self.axis_opts, 'names': self.legend_names, 'annots': self.annots,
            'series': self.series_colors, 'ticks': ticks, 'excluded': self.k_excluded,
        }

    def note_state(self):
        """After a drawing: what changed since the last one is a step to undo."""
        if self._restoring:
            return
        now = json.dumps(self._state(), sort_keys=True, default=str)
        if self._last_state is not None and now != self._last_state:
            self._undo.append(self._last_state)
            del self._undo[:-MAX_UNDO]
            self._redo.clear()
        self._last_state = now

    def _restore(self, text):
        from spectra_viewer import ROLE_TRACE
        from PyQt6.QtCore import Qt
        d = json.loads(text)
        self._restoring = True
        try:
            for n, v in d['w'].items():
                session.set_value(getattr(self, n), v)
            self.k_var.set_state(tuple(d['var'])); self.k_var.group.push(self.k_var)
            self.k_fit.set_state(tuple(d['fit'])); self.k_fit.group.push(self.k_fit)
            alive = {id(t): t for t in self.all_traces(ticked_only=False, for_plot=False)}
            self.colors.update({int(k): v for k, v in d['colors'].items()})
            self.curve = {int(k): v for k, v in d['curve'].items() if int(k) in alive}
            self.axis_opts, self.legend_names = d['axis'], d['names']
            self.annots, self.series_colors = d['annots'], d['series']
            self.k_excluded = d.get('excluded', {})
            ticks = set(d['ticks'])
            self.tree.blockSignals(True)
            try:
                for ch in self._leaves():
                    ch.setCheckState(0, Qt.CheckState.Checked if id(ch.data(0, ROLE_TRACE)) in ticks
                                     else Qt.CheckState.Unchecked)
            finally:
                self.tree.blockSignals(False)
            self._refresh_swatches()
            self.redraw_now()
            QtWidgets.QApplication.processEvents()          # (the widgets' own redraw requests)
        finally:
            self._restoring = False
        self._last_state = json.dumps(self._state(), sort_keys=True, default=str)

    def undo(self):
        self.note_state()
        if not self._undo:
            self.statusBar().showMessage('Nothing to undo', 3000)
            return
        self._redo.append(self._last_state)
        self._restore(self._undo.pop())

    def redo(self):
        if not self._redo:
            self.statusBar().showMessage('Nothing to redo', 3000)
            return
        self._undo.append(self._last_state)
        self._restore(self._redo.pop())
