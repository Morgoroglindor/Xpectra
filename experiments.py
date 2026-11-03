"""
experiments.py - a tab per kind of radiation above Spectra / Analysis / Map: UV-vis (absorbance, fluorescence, CD),
Infrared (IR, Raman) and X-ray.

The tab open decides which spectra the whole window works on: the file list shows them, and Spectra, Analysis, Map,
figures, reports and exports all use them. Each tab keeps its own axis titles, annotations, zoom, chosen wavelengths and
cursor. The kinds of a tab share its x axis (nm; cm⁻¹; 2θ) and are drawn as panels; the Show boxes beside the tabs leave
some of them out.
"""
from PyQt6 import QtWidgets

import cary_reader
import i18n

GROUPS = (('UV-vis', ('absorbance', 'fluorescence', 'cd')), ('Infrared', ('ir', 'raman')), ('X-ray', ('xrd',)))
KIND_NAMES = {'absorbance': 'Absorbance', 'fluorescence': 'Fluorescence', 'cd': 'CD', 'ir': 'IR', 'raman': 'Raman',
              'xrd': 'X-ray'}
AXIS = {'absorbance': 'nm', 'fluorescence': 'nm', 'cd': 'nm', 'ir': 'cm⁻¹', 'raman': 'cm⁻¹', 'xrd': '2θ'}


def experiment_of(t):
    """The kind a spectrum is shown as: a JASCO's HT and Abs channels go with its CD."""
    return getattr(t, 'experiment', None) or ('cd' if t.kind == 'ht' else t.kind)


def group_of(kind):
    """The tab key (the kinds of one radiation) that holds this kind."""
    return next((kinds for _n, kinds in GROUPS if kind in kinds), (kind,))


def tab_title(key):
    return i18n.tr(next((n for n, kinds in GROUPS if kinds == tuple(key)), ' + '.join(KIND_NAMES.get(k, k) for k in key)))


class ExperimentTabs:
    """Mixed into MainWindow."""

    def init_experiments(self):
        self.exp_key = None                                 # the kinds of the tab open; None: no spectra open
        self.exp_states = {}                                # key -> what that tab keeps while another is open
        self.exp_hidden = set()                             # kinds left out with the Show boxes

    def experiment_bar(self):
        """The row above the tabs: the radiation tabs, then a box per kind of the tab open."""
        w = QtWidgets.QWidget()
        h = QtWidgets.QHBoxLayout(w); h.setContentsMargins(0, 0, 0, 2); h.setSpacing(6)
        self.exp_tabs = QtWidgets.QTabBar()
        self.exp_tabs.setExpanding(False); self.exp_tabs.setDrawBase(False)
        self.exp_tabs.setToolTip('The kind of radiation the window works on: the list, Spectra, Analysis and Map follow it')
        self.exp_tabs.currentChanged.connect(self._exp_changed)
        self.kind_row = QtWidgets.QWidget()
        kh = QtWidgets.QHBoxLayout(self.kind_row); kh.setContentsMargins(8, 0, 0, 0); kh.setSpacing(8)
        kh.addWidget(QtWidgets.QLabel(i18n.tr('Show:')))
        self.kind_boxes = {}
        for k, name in KIND_NAMES.items():
            b = QtWidgets.QCheckBox(i18n.tr(name))
            b.setChecked(True)
            b.setToolTip('Untick to leave these spectra out of the list, the plots and the analyses')
            b.toggled.connect(lambda on, k=k: self.show_kind(k, on))
            self.kind_boxes[k] = b
            kh.addWidget(b)
        self.kind_row.setVisible(False)
        h.addWidget(self.exp_tabs); h.addWidget(self.kind_row); h.addStretch(1)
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
        """The tabs: one per radiation of the open files."""
        have = self.experiments_present()
        keys = [kinds for _n, kinds in GROUPS if have & set(kinds)]
        keys += [(k,) for k in sorted(have) if not any(k in kinds for _n, kinds in GROUPS)]
        bar = self.exp_tabs
        bar.blockSignals(True)
        try:
            while bar.count():
                bar.removeTab(0)
            for key in keys:
                bar.setTabData(bar.addTab(tab_title(key)), key)
            want = self.exp_key if self.exp_key in keys else (keys[0] if keys else None)
            if want is not None:
                bar.setCurrentIndex(keys.index(want))
        finally:
            bar.blockSignals(False)
        self._switch_to(want)

    def show_experiment(self, key):
        """Open the tab holding a kind (or the first of a tuple of kinds), if there is one."""
        key = group_of(key if isinstance(key, str) else tuple(key)[0])
        for i in range(self.exp_tabs.count()):
            if self.exp_tabs.tabData(i) == key:
                self.exp_tabs.setCurrentIndex(i)
                return True
        return False

    def show_experiment_of(self, f):
        """After opening file f: its tab, unless the tab open already holds it; and its kind shown."""
        kinds = [experiment_of(t) for t in f.entries if isinstance(t, cary_reader.Trace)]
        if kinds and (self.exp_key is None or kinds[0] not in self.exp_key):
            self.show_experiment(kinds[0])
        if kinds and kinds[0] in self.exp_hidden:
            self.show_kind(kinds[0])

    def show_kind(self, kind, on=True):
        """Show or leave out one kind (the Show boxes)."""
        if on == (kind in self.exp_hidden):
            (self.exp_hidden.discard if on else self.exp_hidden.add)(kind)
            box = self.kind_boxes[kind]
            box.blockSignals(True); box.setChecked(on); box.blockSignals(False)
            self.filter_list()
            self.redraw()

    def show_kinds(self, kinds):
        """The tab of these kinds, showing only them (e.g. UV-vis and CD without the fluorescence)."""
        self.show_experiment(kinds)
        for k in self.exp_key or ():
            self.show_kind(k, k in kinds)

    def _show_kind_boxes(self):
        have = self.experiments_present()
        here = [k for k in (self.exp_key or ()) if k in have]
        for k, b in self.kind_boxes.items():
            b.setVisible(k in here)
            b.blockSignals(True); b.setChecked(k not in self.exp_hidden); b.blockSignals(False)
        self.kind_row.setVisible(len(here) > 1)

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
        self._show_kind_boxes()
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
        k = experiment_of(t)
        return self.exp_key is None or (k in self.exp_key and k not in self.exp_hidden)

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
        return {'current': self.exp_key, 'hidden': sorted(self.exp_hidden),
                'states': [{'key': k, 'axis': v['axis'], 'annots': v['annots'], 'wavelengths': v['wavelengths'],
                            'cursor': v['cursor']} for k, v in self.exp_states.items() if k is not None]}

    def experiments_restore(self, d):
        """(A session of 0.12, with a tab per kind and combined tabs, opens in the tab of its radiation.)"""
        current = group_of(d['current'][0]) if d.get('current') else None
        self.exp_states = {}
        for s in d.get('states', []):
            key = group_of(s['key'][0])
            if key not in self.exp_states:
                self.exp_states[key] = {'axis': s.get('axis', {}), 'annots': s.get('annots', []), 'view': None,
                                        'wavelengths': s.get('wavelengths', []), 'cursor': s.get('cursor')}
        self.exp_states.pop(current, None)                  # the open tab comes from the session's own fields
        self.exp_hidden = set(d.get('hidden', []))
        keep = (self.axis_opts['spectra'], self.annots['spectra'], self.k_wls.value())
        self.exp_key = None
        self.refresh_experiments()
        if current is not None:
            self.show_experiment(current)
        self.axis_opts['spectra'], self.annots['spectra'] = keep[0], keep[1]
        self.k_wls.setValue(keep[2])
