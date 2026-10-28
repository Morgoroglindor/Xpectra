"""
uv_viewer.py - UV-vis viewer for Varian / Agilent Cary WinUV scans (.DSW, .BSW and their CSV export).

    python uv_viewer.py [file.DSW | folder ...]

Left: the open files and the spectra inside them (tick to show, double-click the colour to change it) and the details
stored with the selected spectrum. Right: the Spectra tab (overlay or stack, lambda cursor, peaks) and the Kinetics tab
(absorbance at chosen wavelengths against time over the ticked spectra).
"""
import math
import os
import re
import sys

import numpy as np
from PyQt6 import QtCore, QtGui, QtWidgets

import applog
import cary_reader
import spectra
import theme
from plotcanvas import PlotCanvas
from version import __version__

APP_NAME = 'UV viewer'
FILTER = 'Cary UV-vis files and CSV tables (*.dsw *.DSW *.bsw *.BSW *.csv *.CSV);;All files (*)'
COLORS = ['#1F77B4', '#D62728', '#2CA02C', '#FF7F0E', '#9467BD', '#8C564B', '#E377C2', '#17BECF', '#BCBD22',
          '#7F7F7F', '#393B79', '#AD494A', '#637939', '#8C6D31', '#7B4173', '#3182BD']
MAX_LEGEND = 15                                             # more spectra than this: no legend (it would cover the plot)
MAX_PEAK_LABELS = 6                                         # label the peaks of at most this many spectra
ROLE_TRACE = QtCore.Qt.ItemDataRole.UserRole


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
    s = QtWidgets.QDoubleSpinBox(); s.setRange(lo, hi); s.setValue(val); s.setSingleStep(step); s.setDecimals(dec)
    if suffix:
        s.setSuffix(suffix)
    s.setKeyboardTracking(False); s.setFixedWidth(width)
    return s


class MainWindow(QtWidgets.QMainWindow):
    def __init__(self, paths=()):
        super().__init__()
        theme.register_window(self)
        self.setAcceptDrops(True)
        self.setWindowTitle(APP_NAME)
        if not theme.restore_geometry(self, 'viewer'):
            self.resize(1400, 880)
        self.files = []                                     # CaryFile, in the order of the list
        self.colors = {}                                    # id(trace) -> colour
        self.cursor_wl = None                               # the lambda cursor (nm), None = not placed
        self._next_color = 0
        self._building = False
        self._actions(); self._menu(); self._toolbar(); self._statusbar()
        self._build()
        theme.listeners.append(self._retheme)
        self._load_settings()
        if paths:
            self.open_paths(paths)
        self.redraw()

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
            kinetics=('&Kinetics', 'kinetics', 'Ctrl+K', 'Absorbance against time over the ticked spectra (Ctrl+K)',
                      lambda: self.tabs.setCurrentIndex(1 if self.tabs.currentIndex() == 0 else 0)),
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
        a = m.addAction('&Close the selected file'); a.setShortcut('Ctrl+W'); a.triggered.connect(self.close_selected)
        a = m.addAction('Close &all'); a.triggered.connect(self.close_all)
        m.addSeparator()
        m.addAction(A['export'])
        a = m.addAction('Export the &peaks table…'); a.triggered.connect(self.export_peaks)
        a = m.addAction('Export the &kinetics table…'); a.triggered.connect(self.export_kinetics)
        m.addAction(A['figure'])
        m.addSeparator()
        a = m.addAction('E&xit'); a.setShortcut(QtGui.QKeySequence.StandardKey.Quit); a.triggered.connect(self.close)
        nm = self.menuBar().addMenu('&Navigate')
        for label, key, d in (('Move the λ cursor left', 'Ctrl+Left', -1), ('Move the λ cursor right', 'Ctrl+Right', 1)):
            a = nm.addAction(label); a.setShortcut(key); a.triggered.connect(lambda _c=False, d=d: self.step_cursor(d))
        nm.addAction(A['reset'])
        nm.addSeparator(); nm.addAction(A['prev']); nm.addAction(A['next'])
        vm = self.menuBar().addMenu('&View')
        self.theme_menu = theme.add_menu(self, vm)
        vm.addAction(A['theme'])
        vm.addAction(A['kinetics'])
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
        short = dict(open='Open', folder='Folder', export='Export CSV', figure='Save figure', kinetics='Kinetics')
        icon_only = ('prev', 'next', 'theme', 'help')
        for key in ('open', 'folder', 'prev', 'next', None, 'export', 'figure', None, 'kinetics', 'stretch', 'theme', 'help'):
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
        row = QtWidgets.QHBoxLayout()
        for text, tip, fn in (('All', 'Tick every spectrum', lambda: self.tick_all(True)),
                              ('None', 'Untick every spectrum', lambda: self.tick_all(False)),
                              ('Only selected', 'Tick the selected spectra, untick the rest', self.tick_selected),
                              ('Close', 'Close the selected files (Ctrl+W)', self.close_selected)):
            b = QtWidgets.QPushButton(text); b.setToolTip(tip); b.clicked.connect(fn); row.addWidget(b)
        lay.addLayout(row)
        self.hide_blanks = QtWidgets.QCheckBox('Hide the cell blanks (Cell1 Blank, …) from plots and tables')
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
        self.tabs.addTab(self._kinetics_tab(), 'Kinetics')
        self.tabs.currentChanged.connect(lambda *_: self.redraw())
        split.addWidget(self.tabs)
        split.setStretchFactor(0, 0); split.setStretchFactor(1, 1)
        split.setSizes([360, 1040])

    def _spectra_tab(self):
        page = QtWidgets.QWidget(); v = QtWidgets.QVBoxLayout(page); v.setContentsMargins(8, 8, 8, 8)
        # display options
        bar = QtWidgets.QWidget(); bar.setObjectName('pdaNav')
        bar.setAttribute(QtCore.Qt.WidgetAttribute.WA_StyledBackground, True)
        g = QtWidgets.QGridLayout(bar); g.setContentsMargins(8, 6, 8, 6); g.setHorizontalSpacing(8)
        self.mode = QtWidgets.QComboBox(); self.mode.addItems(['Overlay', 'Stack'])
        self.mode.setToolTip('Overlay: all spectra on one scale. Stack: each one shifted up by the offset.')
        self.offset = spin(0, 100, 0.1, 0.05, 3); self.offset.setToolTip('Stack offset (absorbance units)')
        self.smooth = QtWidgets.QSpinBox(); self.smooth.setRange(0, 101); self.smooth.setSingleStep(2)
        self.smooth.setSpecialValueText('off'); self.smooth.setSuffix(' pts'); self.smooth.setFixedWidth(78)
        self.smooth.setToolTip('Savitzky-Golay smoothing window (points; 5 or more, off = raw data)')
        self.zero_on = QtWidgets.QCheckBox('Zero at'); self.zero_wl = spin(100, 3300, 800, 1, 1, ' nm', 92)
        self.zero_on.setToolTip('Subtract each spectrum\'s absorbance at this wavelength (removes a flat offset)')
        self.norm_on = QtWidgets.QCheckBox('Normalise in')
        self.norm_on.setToolTip('Divide each spectrum by its maximum inside this range')
        self.norm_lo = spin(100, 3300, 250, 5, 0, ' nm', 88); self.norm_hi = spin(100, 3300, 800, 5, 0, ' nm', 88)
        self.peaks_on = QtWidgets.QCheckBox('Peaks'); self.peaks_on.setChecked(True)
        self.peaks_on.setToolTip('Mark the peaks (and list them in the table) inside the search range')
        self.prom_pct = spin(0.5, 100, 5, 1, 1, ' %', 72)
        self.prom_pct.setToolTip("A peak must stand out by this share of the spectrum's height in the search range")
        self.peak_lo = spin(100, 3300, 250, 5, 0, ' nm', 88); self.peak_hi = spin(100, 3300, 800, 5, 0, ' nm', 88)
        self.peak_lo.setToolTip('Peak search range (also for λmax): below ~250 nm the solvent usually takes over')
        self.legend_on = QtWidgets.QCheckBox('Legend'); self.legend_on.setChecked(True)
        self.mask_over = QtWidgets.QCheckBox('Mask solvent cutoff'); self.mask_over.setChecked(True)
        self.mask_over.setToolTip('Leave out the short-wavelength end where the solvent takes all the light: the instrument\n'
                                  'reads 10 there, or jumps about. Drawn faintly; not used for λmax, peaks, kinetics,\n'
                                  'the scale or the exported spectra.')
        widgets = [[QtWidgets.QLabel('Display'), self.mode, QtWidgets.QLabel('offset'), self.offset,
                    QtWidgets.QLabel('Smooth'), self.smooth, self.zero_on, self.zero_wl, self.legend_on, self.mask_over],
                   [self.peaks_on, QtWidgets.QLabel('prominence'), self.prom_pct, QtWidgets.QLabel('in'), self.peak_lo,
                    QtWidgets.QLabel('–'), self.peak_hi, self.norm_on, self.norm_lo, QtWidgets.QLabel('–'), self.norm_hi]]
        for r, ws in enumerate(widgets):
            for c, wdg in enumerate(ws):
                g.addWidget(wdg, r, c)
        g.setColumnStretch(len(widgets[1]), 1)
        for wdg in (self.mode,):
            wdg.currentIndexChanged.connect(lambda *_: self.redraw())
        for wdg in (self.offset, self.smooth, self.zero_wl, self.norm_lo, self.norm_hi, self.prom_pct, self.peak_lo, self.peak_hi):
            wdg.valueChanged.connect(lambda *_: self.redraw())
        for wdg in (self.zero_on, self.norm_on, self.peaks_on, self.legend_on, self.mask_over):
            wdg.toggled.connect(lambda *_: self.redraw())
        v.addWidget(bar)

        vs = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical); vs.setChildrenCollapsible(False)
        self.spec_plot = PlotCanvas()
        self.spec_plot.on_click = self.set_cursor
        self.spec_plot.on_hover = self._hover
        self.spec_plot.on_reset = self.redraw
        vs.addWidget(self.spec_plot)
        tw = QtWidgets.QWidget(); tl = QtWidgets.QVBoxLayout(tw); tl.setContentsMargins(0, 0, 0, 0)
        crow = QtWidgets.QHBoxLayout()
        crow.addWidget(QtWidgets.QLabel('λ cursor'))
        self.cursor_spin = spin(0, 3300, 0, 1, 1, ' nm', 96)
        self.cursor_spin.setSpecialValueText('off')
        self.cursor_spin.setToolTip('Click the plot to place it; Ctrl+Left / Ctrl+Right move it by 1 nm; 0 = off')
        self.cursor_spin.valueChanged.connect(lambda v: self.set_cursor(v or None, from_spin=True))
        crow.addWidget(self.cursor_spin)
        crow.addWidget(QtWidgets.QLabel('average over'))
        self.cursor_win = spin(0, 50, 0, 1, 1, ' nm', 88)
        self.cursor_win.setToolTip('0 = the value at the cursor (interpolated); otherwise the mean over this width')
        self.cursor_win.valueChanged.connect(lambda *_: self.redraw())
        crow.addWidget(self.cursor_win)
        b = QtWidgets.QPushButton('Use in kinetics')
        b.setToolTip('Add the cursor wavelength to the kinetics wavelengths')
        b.clicked.connect(self._cursor_to_kinetics); crow.addWidget(b)
        crow.addStretch(1)
        tl.addLayout(crow)
        self.peak_table = QtWidgets.QTableWidget(0, 5)
        self.peak_table.setHorizontalHeaderLabels(['Spectrum', 'λmax (nm)', 'A at λmax', 'A at cursor', 'Peaks (nm)'])
        self.peak_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        self.peak_table.horizontalHeader().setStretchLastSection(True)
        self.peak_table.verticalHeader().setVisible(False)
        self.peak_table.setAlternatingRowColors(True)
        self.peak_table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.peak_table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        tl.addWidget(self.peak_table)
        vs.addWidget(tw)
        vs.setSizes([560, 220])
        v.addWidget(vs, 1)
        return page

    def _kinetics_tab(self):
        page = QtWidgets.QWidget(); v = QtWidgets.QVBoxLayout(page); v.setContentsMargins(8, 8, 8, 8)
        bar = QtWidgets.QWidget(); bar.setObjectName('pdaNav')
        bar.setAttribute(QtCore.Qt.WidgetAttribute.WA_StyledBackground, True)
        h = QtWidgets.QHBoxLayout(bar); h.setContentsMargins(8, 6, 8, 6)
        h.addWidget(QtWidgets.QLabel('Wavelengths (nm)'))
        self.k_wls = QtWidgets.QLineEdit('450'); self.k_wls.setFixedWidth(160)
        self.k_wls.setToolTip('One or more, separated by commas or spaces, e.g. "420, 535"')
        self.k_wls.editingFinished.connect(self.redraw)
        h.addWidget(self.k_wls)
        h.addWidget(QtWidgets.QLabel('average over'))
        self.k_win = spin(0, 50, 0, 1, 1, ' nm', 88); self.k_win.valueChanged.connect(lambda *_: self.redraw())
        h.addWidget(self.k_win)
        h.addWidget(QtWidgets.QLabel('Time from'))
        self.k_source = QtWidgets.QComboBox()
        self.k_source.addItem('automatic', 'auto')
        self.k_source.addItem('file name (…_t30min)', 'name')
        self.k_source.addItem('scan name (controle_50), else file name', 'scan')
        self.k_source.addItem('collection time', 'clock')
        self.k_source.setToolTip('File name: a time written like _t30min, _t2h or _t0_ in the name.\n'
                                 'Scan name: a number ending the scan name (controle_50 = 50 min), for a control\n'
                                 'that runs on its own clock; scans without one use the file name.\n'
                                 'Collection time: minutes after the first scan of each series was recorded.\n'
                                 'Automatic: the file names when any of them holds a time, else the collection time.')
        self.k_source.currentIndexChanged.connect(lambda *_: self.redraw())
        h.addWidget(self.k_source)
        self.k_norm = QtWidgets.QCheckBox('A / A₀'); self.k_norm.setToolTip('Divide by the first point of each series')
        self.k_norm.toggled.connect(lambda *_: self.redraw())
        h.addWidget(self.k_norm)
        self.k_lines = QtWidgets.QCheckBox('Lines'); self.k_lines.setChecked(True)
        self.k_lines.toggled.connect(lambda *_: self.redraw())
        h.addWidget(self.k_lines)
        h.addStretch(1)
        note = QtWidgets.QLabel('Uses the ticked spectra and the display options of the Spectra tab (smooth, zero, normalise).')
        note.setStyleSheet(f"color: {theme.T['muted']};")
        self.k_note = note
        v.addWidget(bar)
        v.addWidget(note)
        vs = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical); vs.setChildrenCollapsible(False)
        self.kin_plot = PlotCanvas()
        self.kin_plot.on_hover = self._hover
        self.kin_plot.on_reset = self.redraw
        vs.addWidget(self.kin_plot)
        self.kin_table = QtWidgets.QTableWidget(0, 3)
        self.kin_table.verticalHeader().setVisible(False)
        self.kin_table.setAlternatingRowColors(True)
        self.kin_table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.kin_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        self.kin_table.horizontalHeader().setStretchLastSection(True)
        vs.addWidget(self.kin_table)
        vs.setSizes([520, 260])
        v.addWidget(vs, 1)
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
        for p in todo:
            if os.path.normcase(os.path.abspath(p)) in known:
                continue
            try:
                f = cary_reader.read(p)
            except Exception as e:                          # a damaged or foreign file: say which, keep the rest
                applog.log.warning('Could not open %s: %s', p, e)
                errors.append(f'{os.path.basename(p)}: {e}')
                continue
            self._add_file(f); opened += 1
            tables += isinstance(f, cary_reader.TableFile)
        if tables and tables == opened:                     # only kinetics tables: that is where they show
            self.tabs.setCurrentIndex(1)
        if todo:
            theme.settings().setValue('last_dir', os.path.dirname(os.path.abspath(todo[0])))
        if errors:
            QtWidgets.QMessageBox.warning(self, APP_NAME, 'Some files could not be opened:\n\n' + '\n'.join(errors[:20]))
        self.statusBar().showMessage(f'Opened {opened} file{"s" * (opened != 1)}', 5000)
        self.redraw()
        self._show_details()

    def _add_file(self, f, at=None):
        self._building = True
        try:
            item = QtWidgets.QTreeWidgetItem([os.path.basename(f.path)])
            item.setToolTip(0, f.path)
            item.setData(0, ROLE_TRACE, f)
            item.setFlags(item.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable | QtCore.Qt.ItemFlag.ItemIsAutoTristate)
            for t in f.entries:
                if id(t) not in self.colors:
                    self.colors[id(t)] = COLORS[self._next_color % len(COLORS)]; self._next_color += 1
                child = QtWidgets.QTreeWidgetItem([self._trace_text(t)])
                child.setData(0, ROLE_TRACE, t)
                child.setFlags(child.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
                child.setCheckState(0, QtCore.Qt.CheckState.Checked)
                child.setIcon(0, swatch(self.colors[id(t)]))
                child.setToolTip(0, 'Double-click the colour to change it')
                item.addChild(child)
            if at is None:
                self.files.append(f); self.tree.addTopLevelItem(item)
            else:
                self.files.insert(at, f); self.tree.insertTopLevelItem(at, item)
            item.setExpanded(len(f.entries) > 1)
            if len(f.entries) == 1:                         # one spectrum: the file row is enough, colour on it
                item.setIcon(0, swatch(self.colors[id(f.entries[0])]))
        finally:
            self._building = False
        return item

    def _trace_text(self, t):
        if isinstance(t, cary_reader.Column):
            return f'{t.name}   (vs {t.time_header or "time"})'
        c = t.collected
        return f'{t.name}' + (f'   {c:%H:%M:%S}' if c else '')

    def close_selected(self):
        items = [self._file_item(i) for i in self.tree.selectedItems()] or [self._file_item(self.tree.currentItem())]
        for it in {id(i): i for i in items if i is not None}.values():     # items are not hashable
            f = it.data(0, ROLE_TRACE)
            self.files.remove(f)
            self.tree.takeTopLevelItem(self.tree.indexOfTopLevelItem(it))
        self.redraw(); self._show_details()

    def close_all(self):
        self.files.clear(); self.tree.clear(); self.redraw(); self._show_details()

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
        self.tree.setCurrentItem(new.child(0) if new.childCount() > 1 else new)
        add_recent(path)
        self.redraw()

    # ------------------------------------------------------------------------------------------ the list
    def all_traces(self, ticked_only=True, for_plot=True):
        out = []
        for i in range(self.tree.topLevelItemCount()):
            it = self.tree.topLevelItem(i)
            f = it.data(0, ROLE_TRACE)
            for k in range(it.childCount()):
                ch = it.child(k)
                t = ch.data(0, ROLE_TRACE)
                if not isinstance(t, cary_reader.Trace):    # a kinetics table column: see table_columns()
                    continue
                if for_plot and t.is_blank and self.hide_blanks.isChecked():
                    continue
                if not ticked_only or ch.checkState(0) == QtCore.Qt.CheckState.Checked:
                    out.append(t)
        return out

    def column_name(self, col, cols):
        """'abs_maxima' when the ticked columns all come from one file, else 'file: abs_maxima'."""
        return col.name if len({c.path for c in cols}) <= 1 else col.label

    def table_columns(self):
        """The ticked columns of the open kinetics tables (CSV files of time against values)."""
        out = []
        for i in range(self.tree.topLevelItemCount()):
            it = self.tree.topLevelItem(i)
            for k in range(it.childCount()):
                ch = it.child(k)
                t = ch.data(0, ROLE_TRACE)
                if isinstance(t, cary_reader.Column) and ch.checkState(0) == QtCore.Qt.CheckState.Checked:
                    out.append(t)
        return out

    def tick_all(self, on):
        self._building = True
        st = QtCore.Qt.CheckState.Checked if on else QtCore.Qt.CheckState.Unchecked
        for i in range(self.tree.topLevelItemCount()):
            it = self.tree.topLevelItem(i)
            for k in range(it.childCount()):
                it.child(k).setCheckState(0, st)
        self._building = False
        self.redraw()

    def tick_selected(self):
        sel = set()
        for it in self.tree.selectedItems():
            if it.parent() is None:
                sel |= {id(it.child(k)) for k in range(it.childCount())}
            else:
                sel.add(id(it))
        self._building = True
        for i in range(self.tree.topLevelItemCount()):
            it = self.tree.topLevelItem(i)
            for k in range(it.childCount()):
                ch = it.child(k)
                ch.setCheckState(0, QtCore.Qt.CheckState.Checked if id(ch) in sel else QtCore.Qt.CheckState.Unchecked)
        self._building = False
        self.redraw()

    def _item_changed(self, item, col):
        if not self._building:
            self.redraw()

    def _item_double_clicked(self, item, col):
        t = item.data(0, ROLE_TRACE)
        if isinstance(t, (cary_reader.CaryFile, cary_reader.TableFile)):
            if len(t.entries) != 1:
                return
            t = t.entries[0]
        c = QtWidgets.QColorDialog.getColor(QtGui.QColor(self.colors[id(t)]), self, f'Colour of {t.label}')
        if c.isValid():
            self.colors[id(t)] = c.name()
            self._refresh_swatches(); self.redraw()

    def _refresh_swatches(self):
        for i in range(self.tree.topLevelItemCount()):
            it = self.tree.topLevelItem(i)
            for k in range(it.childCount()):
                it.child(k).setIcon(0, swatch(self.colors[id(it.child(k).data(0, ROLE_TRACE))]))
            if it.childCount() == 1:
                it.setIcon(0, it.child(0).icon(0))

    def _tree_menu(self, pos):
        m = QtWidgets.QMenu(self)
        m.addAction('Tick only the selected', self.tick_selected)
        m.addAction('Close the selected files', self.close_selected)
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
        if isinstance(obj, (cary_reader.CaryFile, cary_reader.TableFile)):
            obj = obj.entries[0]
        if obj is None:
            self.details.setPlainText(''); return
        if isinstance(obj, cary_reader.Column):
            f = next((f for f in self.files if obj in f.entries), None)
            head = [f'{obj.file_name}  ·  kinetics table, column {obj.index + 1}: {obj.name}', obj.path,
                    f'{len(obj.x)} rows, {np.nanmin(obj.x):g} – {np.nanmax(obj.x):g} min ({obj.time_header})'
                    + ('; drawn on the nm axis' if obj.is_wavelength else ''), '']
            self.details.setPlainText('\n'.join(head + (f.rows if f else [])))
            return
        x = obj.x
        head = [f'{obj.file_name}  ·  spectrum {obj.index + 1}: {obj.name}', obj.path,
                f'{len(x)} points, {np.nanmin(x):g} – {np.nanmax(x):g} ({obj.x_label}), y: {obj.y_label}', '']
        self.details.setPlainText('\n'.join(head + obj.lines))

    # ------------------------------------------------------------------------------------------ options
    def options(self):
        return spectra.Options(smooth=self.smooth.value(), zero_on=self.zero_on.isChecked(), zero_wl=self.zero_wl.value(),
                               normalize=self.norm_on.isChecked(), norm_lo=self.norm_lo.value(), norm_hi=self.norm_hi.value(),
                               mask_over=self.mask_over.isChecked())

    def kinetics_wavelengths(self):
        out = []
        for part in re.split(r'[,;\s]+', self.k_wls.text().strip()):
            try:
                v = float(part.replace(',', '.'))
            except ValueError:
                continue
            if v > 0 and v not in out:
                out.append(v)
        return out

    def _cursor_to_kinetics(self):
        if self.cursor_wl is None:
            self.statusBar().showMessage('Click the spectra plot first to place the λ cursor', 5000); return
        wls = self.kinetics_wavelengths()
        wl = round(self.cursor_wl, 1)
        if wl not in wls:
            wls.append(wl)
        self.k_wls.setText(', '.join(f'{w:g}' for w in wls))
        self.tabs.setCurrentIndex(1)

    # ------------------------------------------------------------------------------------------ cursor, zoom
    def set_cursor(self, wl, from_spin=False):
        self.cursor_wl = None if wl is None else float(wl)
        if not from_spin:
            self.cursor_spin.blockSignals(True); self.cursor_spin.setValue(self.cursor_wl or 0)
            self.cursor_spin.blockSignals(False)
        self.redraw()

    def step_cursor(self, d):
        if self.cursor_wl is not None:
            self.set_cursor(self.cursor_wl + d)

    def reset_zoom(self):
        plot = self.spec_plot if self.tabs.currentIndex() == 0 else self.kin_plot
        plot.reset_view()

    def _hover(self, x, y):
        if x is None:
            self.st_mouse.setText(''); return
        if self.tabs.currentIndex() == 0:
            self.st_mouse.setText(f'{x:.1f} nm   {y:.4f}')
        else:
            self.st_mouse.setText(f'{x:.1f} min   {y:.4f}')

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
        traces = self.all_traces()
        n_all = len(self.all_traces(ticked_only=False, for_plot=False))
        self.st_files.setText(f'{len(self.files)} files · {len(traces)} of {n_all} spectra shown' if self.files else '')
        self.st_cursor.setText(f'λ {self.cursor_wl:.1f} nm' if self.cursor_wl is not None else '')
        if self.tabs.currentIndex() == 0:
            self.draw_spectra(traces)
        else:
            self.draw_kinetics(traces)

    def draw_spectra(self, traces, canvas=None):
        c = canvas or self.spec_plot
        ax = c.ax; ax.clear()
        opts = self.options()
        stack = self.mode.currentIndex() == 1
        rows = []
        label_peaks = self.peaks_on.isChecked() and len(traces) <= MAX_PEAK_LABELS
        placed = []                                         # labels drawn so far: overlapping ones are left out
        masked_to = -np.inf
        faint = []                                          # masked parts: drawn after the scale is set, so not part of it
        yspan = max((float(np.ptp(t.y)) for t in traces), default=1.0) or 1.0
        for i, t in enumerate(traces):
            x, y = spectra.processed(t, opts)
            off = i * self.offset.value() if stack else 0.0
            col = self.colors.get(id(t), COLORS[0])
            ax.plot(x, y + off, color=col, lw=1.3, label=t.label)
            if opts.mask_over and not np.isfinite(y).all():  # the masked part, faint and not part of the scale
                rx, ry = t.sorted()
                cut = x[~np.isfinite(y)].max()
                keep = (rx <= cut + 1.5) & (np.abs(ry) < spectra.OVER_RANGE)
                faint.append((rx[keep], ry[keep] + off, col))
                masked_to = max(masked_to, cut)
            lo, hi = self.peak_lo.value(), self.peak_hi.value()
            found = spectra.find_peaks(x, y, self.prom_pct.value(), min(lo, hi), max(lo, hi))
            lm = found[0] if found else spectra.lambda_max(x, y, min(lo, hi), max(lo, hi))   # the highest band
            pk = found if self.peaks_on.isChecked() else []
            at = spectra.abs_at(x, y, self.cursor_wl, self.cursor_win.value()) if self.cursor_wl is not None else math.nan
            rows.append((t, lm, at, pk))
            if label_peaks:
                for wl, a in pk[:4]:
                    ax.plot([wl], [a + off], 'v', color=col, ms=6, mec='none')
                    if not any(abs(wl - w2) < 12 and abs(a + off - a2) < 0.04 * yspan for w2, a2 in placed):
                        placed.append((wl, a + off))
                        ax.annotate(f'{wl:.0f}', (wl, a + off), xytext=(0, 7), textcoords='offset points',
                                    ha='center', fontsize=8, color=col)
        if faint:
            ax.relim(); ax.autoscale_view()
            (x0, x1), yl = ax.get_xlim(), ax.get_ylim()
            for fx, fy, col in faint:
                ax.plot(fx, fy, color=col, lw=0.7, alpha=0.3)
            ax.set_xlim(min(x0, min(fx.min() for fx, _y, _c in faint if len(fx))), x1); ax.set_ylim(yl)
        if np.isfinite(masked_to):
            ax.axvspan(ax.get_xlim()[0], masked_to, color=theme.T['fig_grid'], alpha=0.25, lw=0, zorder=0)
            ax.text(masked_to, 0.98, f' masked ≤ {masked_to:.0f} nm (solvent cutoff) ', transform=ax.get_xaxis_transform(), ha='right',
                    va='top', fontsize=8, color=theme.T['muted'])
        if self.cursor_wl is not None and traces:
            ax.axvline(self.cursor_wl, color=theme.T['fig_fg'], lw=0.8, ls='--', alpha=0.7)
        if traces:
            ax.set_xlabel(traces[0].x_label)
            ylab = traces[0].y_label + (' (normalised)' if opts.normalize else '') + (' + offset' if stack else '')
            ax.set_ylabel(ylab)
            if self.legend_on.isChecked() and len(traces) <= MAX_LEGEND:
                ax.legend(fontsize=8, loc='best')
        else:
            ax.text(0.5, 0.5, 'Open Cary .DSW files (Ctrl+O), a folder (Ctrl+Shift+O),\nor drop them here',
                    ha='center', va='center', transform=ax.transAxes, color=theme.T['muted'])
            ax.set_xticks([]); ax.set_yticks([])
        c.style()
        c.apply_view()
        c.draw_idle()
        if canvas is None:
            self._fill_peak_table(rows)
        return rows

    def _fill_peak_table(self, rows):
        tb = self.peak_table
        tb.setRowCount(len(rows))
        for r, (t, (lwl, la), at, pk) in enumerate(rows):
            vals = [t.label, f'{lwl:.1f}' if lwl == lwl else '', f'{la:.4f}' if la == la else '',
                    f'{at:.4f}' if at == at else '', ', '.join(f'{w:.0f}' for w, _a in sorted(pk))]
            for col, v in enumerate(vals):
                item = QtWidgets.QTableWidgetItem(v)
                if col == 0:
                    item.setIcon(swatch(self.colors.get(id(t), COLORS[0])))
                else:
                    item.setTextAlignment(QtCore.Qt.AlignmentFlag.AlignRight | QtCore.Qt.AlignmentFlag.AlignVCenter)
                tb.setItem(r, col, item)
        hdr = f'A at cursor ({self.cursor_wl:.1f} nm)' if self.cursor_wl is not None else 'A at cursor'
        tb.setHorizontalHeaderItem(3, QtWidgets.QTableWidgetItem(hdr))
        self._peak_rows = rows

    def kinetics_rows(self, traces):
        return spectra.kinetics(traces, self.kinetics_wavelengths(), self.options(), self.k_source.currentData(),
                                self.k_win.value())

    def draw_kinetics(self, traces, canvas=None):
        c = canvas or self.kin_plot
        ax = c.ax; ax.clear()
        if c.ax2 is not None:
            c.ax2.remove(); c.ax2 = None
        cols = self.table_columns()
        wls = self.kinetics_wavelengths()
        rows = self.kinetics_rows(traces) if wls else []
        timed = [r for r in rows if r[1] is not None]
        ylab = (traces[0].y_label if traces else 'Abs') + (' / A₀' if self.k_norm.isChecked() else '')
        groups = list(dict.fromkeys(r[3] for r in timed))
        k = 0
        for name in groups:
            sel = [r for r in timed if r[3] == name]
            for j, wl in enumerate(wls):
                t = np.array([r[1] for r in sel], float)
                a = np.array([r[2][j] for r in sel], float)
                if self.k_norm.isChecked() and len(a) and a[0] != 0 and a[0] == a[0]:
                    a = a / a[0]
                col = COLORS[k % len(COLORS)]; k += 1
                ax.plot(t, a, 'o-' if self.k_lines.isChecked() else 'o', color=col, ms=5, lw=1.2,
                        label=f'{wl:g} nm' if name is None else f'{name}, {wl:g} nm')
        style = 'o-' if self.k_lines.isChecked() else 'o'
        nm_cols = [col for col in cols if col.is_wavelength]
        for col in cols:                                    # columns of kinetics tables (CSV files)
            y = col.y
            if self.k_norm.isChecked() and not col.is_wavelength and len(y) and y[0] and y[0] == y[0]:
                y = y / y[0]
            if col.is_wavelength:
                if c.ax2 is None:
                    c.ax2 = ax.twinx()
                c.ax2.plot(col.x, y, marker='o', ls='--' if self.k_lines.isChecked() else 'none', mfc='none', ms=4,
                           lw=1.0, color=self.colors.get(id(col), COLORS[0]),
                           label=self.column_name(col, cols))  # dashed: the nm axis
            else:
                ax.plot(col.x, y, style, color=self.colors.get(id(col), COLORS[0]), ms=5, lw=1.2,
                        label=self.column_name(col, cols))
            k += 1
        if timed or cols:
            ax.set_xlabel('Time (min)')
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
                msg = 'Type one or more wavelengths above'
            else:
                msg = ('No times found: name the files like …_t30min, or choose\n"collection time" under Time from')
            ax.text(0.5, 0.5, msg, ha='center', va='center', transform=ax.transAxes, color=theme.T['muted'])
            ax.set_xticks([]); ax.set_yticks([])
        c.style(); c.apply_view(); c.draw_idle()
        if canvas is None:
            self._fill_kin_table(*self.kinetics_table(rows, wls, cols))
        self.k_note.setStyleSheet(f"color: {theme.T['muted']};")
        missing = len(rows) - len(timed)
        note = ('Uses the ticked spectra and the display options of the Spectra tab (smooth, zero, normalise).'
                if traces else '')
        if cols:
            note += ('   ' if note else '') + (f'{len(cols)} table column{"s" * (len(cols) > 1)} from CSV; '
                                               'wavelength columns on the right-hand nm axis.')
        self.k_note.setText(note + (f'   {missing} spectra have no time and are left out of the plot.' if missing else ''))

    def kinetics_table(self, rows, wls, cols):
        """(header, rows) of the kinetics table: the series from spectra, then the ticked columns of kinetics tables,
        each value under its own heading."""
        wls = wls if rows else []                           # no spectra: no empty absorbance columns
        header = ['Series', 'File', 'Spectrum', 'Collected', 'Time (min)'] + [f'A {w:g} nm' for w in wls] + [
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
        tb.setColumnCount(len(header))
        tb.setHorizontalHeaderLabels(header)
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
        base = os.path.splitext(tr[0].file_name)[0] if len(tr) == 1 else (
            os.path.basename(os.path.dirname(tr[0].path)) if tr else 'spectra')
        return f'{base}_{suffix}'

    def export_csv(self):
        if self.tabs.currentIndex() == 1:
            self.export_kinetics()
        else:
            self.export_spectra()

    def export_spectra(self):
        tr = self.all_traces()
        if not tr:
            self.statusBar().showMessage('Nothing to export: tick some spectra', 5000); return
        path = self._ask_save('Export the ticked spectra', self._default_name('spectra.csv'), 'CSV (*.csv)')
        if path:
            spectra.write_spectra_csv(path, tr, self.options())
            self.statusBar().showMessage(f'Saved {len(tr)} spectra to {path}', 8000)

    def export_peaks(self):
        rows = self.draw_spectra(self.all_traces()) if self.tabs.currentIndex() != 0 else getattr(self, '_peak_rows', [])
        if not rows:
            self.statusBar().showMessage('Nothing to export: tick some spectra', 5000); return
        path = self._ask_save('Export the peaks table', self._default_name('peaks.csv'), 'CSV (*.csv)')
        if path:
            cur = f'A at {self.cursor_wl:.1f} nm' if self.cursor_wl is not None else 'A at cursor'
            out = [(t.file_name, t.name, lwl, la, at, '; '.join(f'{w:.1f}' for w, _a in sorted(pk)))
                   for t, (lwl, la), at, pk in rows]
            spectra.write_table_csv(path, ['File', 'Spectrum', 'lambda max (nm)', 'A at lambda max', cur, 'Peaks (nm)'], out)
            self.statusBar().showMessage(f'Saved the peaks table to {path}', 8000)

    def export_kinetics(self):
        wls = self.kinetics_wavelengths()
        rows = self.kinetics_rows(self.all_traces()) if wls else []
        cols = self.table_columns()
        if not rows and not cols:
            self.statusBar().showMessage('Nothing to export: tick spectra and type a wavelength in the Kinetics tab', 6000)
            return
        path = self._ask_save('Export the kinetics table', self._default_name('kinetics.csv'), 'CSV (*.csv)')
        if path:
            spectra.write_table_csv(path, *self.kinetics_table(rows, wls, cols))
            self.statusBar().showMessage(f'Saved the kinetics table to {path}', 8000)

    def save_figure(self):
        kin = self.tabs.currentIndex() == 1
        path = self._ask_save('Save figure', self._default_name('kinetics.png' if kin else 'spectra.png'),
                              'PNG image (*.png);;SVG drawing (*.svg);;PDF (*.pdf)')
        if not path:
            return
        canvas = self.kin_plot if kin else self.spec_plot
        saved = dict(theme.T)
        try:                                                # figures are saved in the light theme (for papers)
            theme.set('light')
            (self.draw_kinetics if kin else self.draw_spectra)(self.all_traces(), canvas)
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

    SETTINGS = ('mode', 'offset', 'smooth', 'zero_on', 'zero_wl', 'norm_on', 'norm_lo', 'norm_hi', 'peaks_on', 'prom_pct',
                'peak_lo', 'peak_hi', 'legend_on', 'k_wls', 'k_win', 'k_source', 'k_norm', 'k_lines', 'hide_blanks', 'mask_over')

    def _load_settings(self):
        s = theme.settings()
        for name in self.SETTINGS:
            v = s.value(f'options/{name}')
            if v is None:
                continue
            w = getattr(self, name)
            try:
                if isinstance(w, QtWidgets.QComboBox):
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
        for name in self.SETTINGS:
            w = getattr(self, name)
            v = (w.currentIndex() if isinstance(w, QtWidgets.QComboBox) else w.isChecked() if isinstance(w, QtWidgets.QCheckBox)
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


HELP = f"""<b>{APP_NAME} {__version__}</b> - Varian / Agilent Cary WinUV scans (.DSW, baselines .BSW, and the CSV the
instrument exports).<br><br>
<b>Open</b>: Ctrl+O (files), Ctrl+Shift+O (every .DSW of a folder), File &gt; Open recent, or drop files / folders on the
window. Ctrl+PgUp / Ctrl+PgDn replace the selected file by the previous / next one of its folder.<br><br>
<b>List</b>: tick the spectra to show; a file with several scans lists each one. Double-click the colour to change it.
The cell blanks of multi-cell scans (Cell1 Blank, …) are hidden unless you untick that option. Details shows what the instrument stored (time, method, parameters).<br><br>
<b>Plot</b>: drag a box to zoom, wheel zooms the wavelengths (Ctrl+wheel the absorbance), right-drag pans,
double-click or F shows everything. Click to place the λ cursor (Ctrl+Left / Right move it); the table gives each
spectrum's λmax (its highest band in the search range; the highest point when it has no band), its peaks and
the absorbance at the cursor.<br><br>
<b>Display</b>: overlay or stack, Savitzky-Golay smoothing, zero at a wavelength (removes a flat offset), normalise to
the maximum of a range. Mask solvent cutoff leaves out the short-wavelength end where the solvent takes all
the light (the instrument reads 10 there, or jumps about).<br><br>
<b>Kinetics</b> (Ctrl+K): absorbance at one or more wavelengths against time over the ticked spectra, and the
columns of kinetics tables you open (a CSV whose first column is time: tempo_min, time (h)…; wavelength columns such as
lambda_maximo_nm go on a right-hand nm axis). The time comes
from the file name (…_t30min, …_t2h, …_t0_…) or from the collection time stored in the file.
When the same spectrum name comes back in every file (multi-cell runs: reacao, controle), each name is its own series.<br><br>
<b>Export</b>: Ctrl+E saves what the open tab shows as CSV; File menu: the peaks table and the kinetics table.
Ctrl+S saves the plot (PNG 300 dpi, SVG, PDF; always in the light theme).<br><br>
Log file: {applog.LOG_FILE}"""


def folder_files(d):
    """The scans of a folder in natural name order: the .DSW / .BSW files, or the .csv exports when there are none
    (the instrument writes a .csv next to each scan: opening both would show every spectrum twice)."""
    names = os.listdir(d)
    pick = [n for n in names if n.lower().endswith(('.dsw', '.bsw'))] or [n for n in names if n.lower().endswith('.csv')]
    return [os.path.join(d, n) for n in sorted(pick, key=natural_key)]


def recent_files():
    v = theme.settings().value('recent', [])
    if isinstance(v, str):
        v = [v]
    return [p for p in (v or []) if os.path.exists(p)]


def add_recent(path):
    path = os.path.abspath(path)
    lst = [p for p in recent_files() if os.path.normcase(p) != os.path.normcase(path)]
    theme.settings().setValue('recent', [path] + lst[:7])


def main(argv=None):
    argv = sys.argv if argv is None else argv
    applog.setup()
    app = theme.make_app(argv, APP_NAME)
    w = MainWindow([a for a in argv[1:] if not a.startswith('-')])
    w.show()
    return app.exec()


if __name__ == '__main__':
    sys.exit(main())
