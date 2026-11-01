"""
experiments.py - a tab per kind of experiment above Spectra / Analysis / Map, and tabs that combine kinds (UV-vis + CD).

The tab open decides which spectra the whole window works on: the file list shows them, and Spectra, Analysis, Map,
figures, reports and exports all use them. Each tab keeps its own axis titles, annotations, zoom, chosen wavelengths and
cursor. Kinds can only be combined when they share an x axis (nm; cm⁻¹; 2-theta).
"""
import json

from PyQt6 import QtCore, QtWidgets

import cary_reader
import i18n
import theme

BASE = (('absorbance', 'UV-vis'), ('fluorescence', 'Fluorescence'), ('cd', 'CD'), ('ir', 'IR'), ('raman', 'Raman'),
        ('xrd', 'X-ray'))
NAMES = dict(BASE)
AXIS = {'absorbance': 'nm', 'fluorescence': 'nm', 'cd': 'nm', 'ir': 'cm⁻¹', 'raman': 'cm⁻¹', 'xrd': '2θ'}


def experiment_of(t):
    """The kind whose tab a spectrum belongs to: a JASCO's HT and Abs channels go with its CD."""
    return getattr(t, 'experiment', None) or ('cd' if t.kind == 'ht' else t.kind)


def tab_title(key):
    return ' + '.join(i18n.tr(NAMES.get(k, k)) for k in key)


class CombineDialog(QtWidgets.QDialog):
    """Choose the kinds of a combined tab; those on another x axis than the first chosen are switched off."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle('Combine experiments in a tab')
        v = QtWidgets.QVBoxLayout(self)
        note = QtWidgets.QLabel('They are drawn as panels on one x axis, so they must share it: nm (UV-vis, fluorescence, '
                                'CD), cm⁻¹ (IR, Raman) or 2θ (X-ray).')
        note.setWordWrap(True)
        v.addWidget(note)
        self.boxes = {}
        for k, name in BASE:
            b = QtWidgets.QCheckBox(f'{name}  ({AXIS[k]})')
            b.toggled.connect(self._toggled)
            self.boxes[k] = b
            v.addWidget(b)
        box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok |
                                         QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        box.accepted.connect(self.accept); box.rejected.connect(self.reject)
        self.ok = box.button(QtWidgets.QDialogButtonBox.StandardButton.Ok)
        v.addWidget(box)
        self._toggled()

    def chosen(self):
        return tuple(k for k, _n in BASE if self.boxes[k].isChecked())

    def _toggled(self, *_):
        now = self.chosen()
        axis = AXIS[now[0]] if now else None
        for k, b in self.boxes.items():
            b.setEnabled(axis is None or AXIS[k] == axis)
        self.ok.setEnabled(len(now) >= 2)


class ExperimentTabs:
    """Mixed into MainWindow."""

    def init_experiments(self):
        self.exp_key = None                                 # the kinds of the tab open; None: no spectra open
        self.exp_states = {}                                # key -> what that tab keeps while another is open
        try:
            self.exp_combos = [tuple(c) for c in json.loads(theme.settings().value('experiment_combos', '[]'))]
        except (TypeError, ValueError):
            self.exp_combos = []

    def experiment_bar(self):
        """The row above the tabs."""
        w = QtWidgets.QWidget()
        h = QtWidgets.QHBoxLayout(w); h.setContentsMargins(0, 0, 0, 2); h.setSpacing(6)
        self.exp_tabs = QtWidgets.QTabBar()
        self.exp_tabs.setExpanding(False); self.exp_tabs.setDrawBase(False); self.exp_tabs.setTabsClosable(True)
        self.exp_tabs.setToolTip('The kind of experiment the window works on: the list, Spectra, Analysis and Map follow it')
        self.exp_tabs.currentChanged.connect(self._exp_changed)
        self.exp_tabs.tabCloseRequested.connect(self._exp_close)
        b = QtWidgets.QPushButton('+ Combine…')
        b.setToolTip('A tab with several kinds together, e.g. UV-vis + CD')
        b.clicked.connect(self.combine_dialog)
        h.addWidget(self.exp_tabs); h.addWidget(b); h.addStretch(1)
        return w

    # ---------------------------------------------------------------------------------------- which tabs
    def experiments_present(self):
        have = set()
        for f in self.files:
            for t in f.entries:
                if isinstance(t, cary_reader.Trace):
                    have.add(experiment_of(t))
        return have

    def refresh_experiments(self):
        """The tabs: one per kind of the open files, then the combined ones."""
        have = self.experiments_present()
        keys = [(k,) for k, _n in BASE if k in have] + list(self.exp_combos)
        bar = self.exp_tabs
        bar.blockSignals(True)
        try:
            while bar.count():
                bar.removeTab(0)
            for key in keys:
                i = bar.addTab(tab_title(key))
                bar.setTabData(i, key)
                if len(key) < 2:                            # only a combined tab has a close button
                    for side in (QtWidgets.QTabBar.ButtonPosition.RightSide, QtWidgets.QTabBar.ButtonPosition.LeftSide):
                        bar.setTabButton(i, side, None)
            want = self.exp_key if self.exp_key in keys else (keys[0] if keys and have else None)
            if want is not None and want in keys:
                bar.setCurrentIndex(keys.index(want))
        finally:
            bar.blockSignals(False)
        self._switch_to(want)

    def show_experiment(self, key):
        """Open the tab with these kinds, if there is one."""
        key = tuple(key)
        for i in range(self.exp_tabs.count()):
            if self.exp_tabs.tabData(i) == key:
                self.exp_tabs.setCurrentIndex(i)
                return True
        return False

    def show_experiment_of(self, f):
        """After opening file f: its tab, unless the tab open already shows it."""
        kinds = [experiment_of(t) for t in f.entries if isinstance(t, cary_reader.Trace)]
        if kinds and (self.exp_key is None or kinds[0] not in self.exp_key):
            self.show_experiment((kinds[0],))

    def add_combo(self, key):
        key = tuple(key)
        if key not in self.exp_combos:
            self.exp_combos.append(key)
            self._save_combos()
        self.refresh_experiments()
        self.show_experiment(key)

    def combine_dialog(self):
        d = CombineDialog(self)
        theme.register_window(d)
        if d.exec():
            self.add_combo(d.chosen())

    def _exp_close(self, i):
        key = self.exp_tabs.tabData(i)
        if key in self.exp_combos:
            self.exp_combos.remove(key)
            self._save_combos()
            self.exp_states.pop(key, None)
            if self.exp_key == key:
                self.exp_key = None
            self.refresh_experiments()

    def _save_combos(self):
        theme.settings().setValue('experiment_combos', json.dumps(self.exp_combos))

    # ---------------------------------------------------------------------------------------- switching
    def _exp_changed(self, i):
        self._switch_to(self.exp_tabs.tabData(i) if i >= 0 else None)

    def _keep_state(self, key):
        if key is not None:
            self.exp_states[key] = {'axis': self.axis_opts['spectra'], 'annots': self.annots['spectra'],
                                    'view': self.spec_plot.view, 'wavelengths': self.k_wls.value(),
                                    'cursor': self.cursor_wl}

    def _switch_to(self, key):
        if key != self.exp_key:
            self._keep_state(self.exp_key)
            first_ever = self.exp_key is None and not self.exp_states
            d = self.exp_states.get(key, {})
            if not first_ever:                              # (the first tab takes what is already there)
                self.axis_opts['spectra'] = d.get('axis', {})
                self.annots['spectra'] = d.get('annots', [])
                self.spec_plot.view = d.get('view')
                self.kin_plot.view = None
                self.k_wls.setValue(d.get('wavelengths', []))
                self.cursor_wl = d.get('cursor')
                self.auto_y.setChecked(True)
            self.exp_key = key
            self.name_x_axis()
            self._show_details()
        self.filter_list()
        self.redraw()

    def name_x_axis(self):
        """The controls say the x axis of the tab: wavelength in nm, wavenumber in cm⁻¹, 2θ in degrees."""
        axis = AXIS.get(self.exp_key[0], 'nm') if self.exp_key else 'nm'
        kinds = self.exp_key or ()
        self.corr_section.setVisible(axis != 'nm')
        self.ir_y.setEnabled('ir' in kinds); self.atr_on.setEnabled('ir' in kinds); self.ka2_on.setEnabled('xrd' in kinds)
        name, unit = {'cm⁻¹': ('Wavenumber', ' cm⁻¹'), '2θ': ('2θ', ' °')}.get(axis, ('Wavelength', ' nm'))
        self.ax_x.label.setText(i18n.tr(name))
        for s in (self.ax_x.lo, self.ax_x.hi, self.cursor_spin):
            s.setSuffix(unit)
        at_max = {'cm⁻¹': 'Band (cm⁻¹)', '2θ': 'Peak (°)'}.get(axis, 'λmax (nm)')
        self.peak_table.setHorizontalHeaderItem(3, QtWidgets.QTableWidgetItem(i18n.tr('Value at λmax' if axis == 'nm' else 'Value at peak')))
        peaks = {'cm⁻¹': 'Peaks (cm⁻¹)', '2θ': 'Peaks (°)'}.get(axis, 'Peaks (nm)')
        for col, text in ((2, at_max), (5, peaks)):
            self.peak_table.setHorizontalHeaderItem(col, QtWidgets.QTableWidgetItem(i18n.tr(text)))

    def in_experiment(self, t):
        return self.exp_key is None or experiment_of(t) in self.exp_key

    def filter_list(self):
        """The file list shows what belongs to the tab open (kinetics tables always)."""
        from spectra_viewer import ROLE_TRACE

        def walk(item):
            n = item.childCount()
            if not n:
                t = item.data(0, ROLE_TRACE)
                if isinstance(t, cary_reader.Trace):
                    hide = not self.in_experiment(t)
                elif isinstance(t, cary_reader.CaryFile):
                    hide = not any(self.in_experiment(x) for x in t.traces) if t.traces else False
                else:
                    hide = False
            else:
                hide = not any([walk(item.child(i)) for i in range(n)])
            item.setHidden(hide)
            return not hide
        for i in range(self.tree.topLevelItemCount()):
            walk(self.tree.topLevelItem(i))
        cur = self.tree.currentItem()                       # Details shows something of this tab
        if cur is None or cur.isHidden() or (cur.parent() is not None and cur.parent().isHidden()):
            visible = [self.tree.topLevelItem(i) for i in range(self.tree.topLevelItemCount())
                       if not self.tree.topLevelItem(i).isHidden()]
            if visible:
                self.tree.setCurrentItem(visible[0])

    # ---------------------------------------------------------------------------------------- sessions
    def experiments_saved(self):
        self._keep_state(self.exp_key)
        return {'combos': self.exp_combos, 'current': self.exp_key,
                'states': [{'key': k, 'axis': v['axis'], 'annots': v['annots'], 'wavelengths': v['wavelengths'],
                            'cursor': v['cursor']} for k, v in self.exp_states.items() if k is not None]}

    def experiments_restore(self, d):
        for c in d.get('combos', []):
            if tuple(c) not in self.exp_combos:
                self.exp_combos.append(tuple(c))
        current = tuple(d['current']) if d.get('current') else None
        self.exp_states = {tuple(s['key']): {'axis': s.get('axis', {}), 'annots': s.get('annots', []), 'view': None,
                                             'wavelengths': s.get('wavelengths', []), 'cursor': s.get('cursor')}
                           for s in d.get('states', [])}
        self.exp_states.pop(current, None)                  # the open tab comes from the session's own fields
        keep = (self.axis_opts['spectra'], self.annots['spectra'], self.k_wls.value())
        self.exp_key = None
        self.refresh_experiments()
        if current is not None:
            self.show_experiment(current)
        self.axis_opts['spectra'], self.annots['spectra'] = keep[0], keep[1]
        self.k_wls.setValue(keep[2])
