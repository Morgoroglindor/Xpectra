"""
series_widgets.py - the pieces that show a series (the value at a wavelength against time, pH, ...), shared by the
side plot of the Spectra tab, the Kinetics tab and the Map tab:

    VariablePicker      what the scans are plotted against (spectra.VARIABLES; a text field for "number after a text")
    FitControls         fit on / off, the model (fitting.MODELS) and an optional x range
    SeriesPlot          a plot of series with their fits and a line of results under it

Pickers of the same kind stay in step: changing one changes the others (a SyncGroup), so the three tabs always agree.
"""
import math

import numpy as np
from PyQt6 import QtCore, QtWidgets

import fitting
import spectra
import theme
from plotcanvas import PlotCanvas


class SyncGroup(QtCore.QObject):
    """Widgets that show one shared value: set() updates all of them and emits changed once."""
    changed = QtCore.pyqtSignal()

    def __init__(self):
        super().__init__()
        self.members = []
        self._busy = False

    def add(self, w):
        self.members.append(w)

    def push(self, source):
        if self._busy:
            return
        self._busy = True
        try:
            state = source.state()
            for w in self.members:
                if w is not source:
                    w.set_state(state)
        finally:
            self._busy = False
        self.changed.emit()


VARIABLE_GROUP = None
FIT_GROUP = None


def groups():
    global VARIABLE_GROUP, FIT_GROUP
    if VARIABLE_GROUP is None:
        VARIABLE_GROUP, FIT_GROUP = SyncGroup(), SyncGroup()
    return VARIABLE_GROUP, FIT_GROUP


class VariablePicker(QtWidgets.QWidget):
    """'x from' [combo] [text after which the number is read]."""

    def __init__(self, label='x', parent=None):
        super().__init__(parent)
        h = QtWidgets.QHBoxLayout(self); h.setContentsMargins(0, 0, 0, 0); h.setSpacing(6)
        if label:
            h.addWidget(QtWidgets.QLabel(label))
        self.combo = QtWidgets.QComboBox()
        for key, text in spectra.VARIABLES:
            self.combo.addItem(text, key)
        self.combo.setToolTip('What the spectra of a series are plotted against:\n'
                              'time from the file name (…_t30min), the scan name (controle_50) or the collection time;\n'
                              'pH from the file name (…_pH7); the excitation / emission wavelength of fluorescence scans;\n'
                              'the number after a text you type (e.g. "Ex" in …_Ex445_…, "c" in …_c50); or the list order.')
        self.key = QtWidgets.QLineEdit(); self.key.setPlaceholderText('text, e.g. Ex'); self.key.setFixedWidth(90)
        self.key.setToolTip('The number right after this text in the file name (else the scan name) is the value')
        h.addWidget(self.combo); h.addWidget(self.key)
        self.key.setVisible(False)
        self.group = groups()[0]
        self.group.add(self)
        self.combo.currentIndexChanged.connect(self._changed)
        self.key.editingFinished.connect(self._changed)

    def _changed(self, *_):
        self.key.setVisible(self.combo.currentData() == 'custom')
        self.group.push(self)

    def state(self):
        return self.combo.currentData(), self.key.text().strip()

    def set_state(self, state):
        source, key = state
        self.combo.blockSignals(True); self.key.blockSignals(True)
        i = self.combo.findData(source)
        self.combo.setCurrentIndex(i if i >= 0 else 0)
        self.key.setText(key)
        self.key.setVisible(source == 'custom')
        self.combo.blockSignals(False); self.key.blockSignals(False)

    def label(self, traces=()):
        source, key = self.state()
        return spectra.variable_label(spectra.resolve_source(list(traces), source), key)


class FitControls(QtWidgets.QWidget):
    """[x] Fit [model]  from [ ] to [ ]."""

    def __init__(self, parent=None):
        super().__init__(parent)
        rows = QtWidgets.QVBoxLayout(self); rows.setContentsMargins(0, 0, 0, 0); rows.setSpacing(4)
        h = QtWidgets.QHBoxLayout(); h.setSpacing(6); rows.addLayout(h)
        self.on = QtWidgets.QCheckBox('Fit')
        self.on.setToolTip('Fit each series to the model and draw the fitted curve (dashed)')
        self.model = QtWidgets.QComboBox(); self.model.setMinimumContentsLength(22)
        for key, (label, formula, _f, _p) in fitting.MODELS.items():
            if fitting.pka_count(key) > 1:                  # one "pKa" entry; how many is the box beside it
                continue
            self.model.addItem(label, key)
            self.model.setItemData(self.model.count() - 1, formula, QtCore.Qt.ItemDataRole.ToolTipRole)
        self.model.addItem('Custom equation', 'custom')
        self.custom = QtWidgets.QLineEdit(); self.custom.setPlaceholderText('a*exp(-k*x)+c')
        self.custom.setMinimumWidth(190)
        self.custom.setToolTip('Any equation of x, as in Origin\'s NLFit: + - * / ^ and exp, ln, log10, sqrt, sin, cos, '
                               'tan, tanh, abs.\nThe other names are the parameters. Starting values after a semicolon: '
                               'a*exp(-k*x)+c ; k=0.1')
        self.npka_label = QtWidgets.QLabel('number of pKa')
        self.npka = QtWidgets.QSpinBox(); self.npka.setRange(1, len(fitting.PKA_MODELS)); self.npka.setValue(1)
        self.npka.setToolTip('How many protonation steps the titration has: 1 pKa = 2 forms, 2 pKa = 3 forms, ...')
        self.lo = QtWidgets.QLineEdit(); self.hi = QtWidgets.QLineEdit()
        for w, tip in ((self.lo, 'Fit from this x (empty: from the first point)'),
                       (self.hi, 'Fit up to this x (empty: to the last point)')):
            w.setPlaceholderText('all'); w.setFixedWidth(56); w.setToolTip(tip)
        self.share = QtWidgets.QComboBox()
        self.share.setToolTip('Global fit: fit all the series at once with this parameter common to them - one rate for\n'
                              'every cell, one pKa for every wavelength. "each its own" fits every series alone.')
        h.addWidget(self.on); h.addWidget(self.model); h.addWidget(self.npka_label); h.addWidget(self.npka)
        h.addWidget(self.custom)
        h.addStretch(1)
        h = QtWidgets.QHBoxLayout(); h.setSpacing(6); rows.addLayout(h)
        h.addWidget(QtWidgets.QLabel('x from')); h.addWidget(self.lo); h.addWidget(QtWidgets.QLabel('to')); h.addWidget(self.hi)
        h.addWidget(QtWidgets.QLabel('shared')); h.addWidget(self.share)
        self.fix = QtWidgets.QLineEdit(); self.fix.setPlaceholderText('none, e.g. C=0'); self.fix.setFixedWidth(110)
        self.fix.setToolTip('Parameters held at a value instead of fitted, e.g. C=0 or C=0, k=0.1\n'
                            '(the names shown in the results; with a decimal comma separate them by ;)')
        h.addWidget(QtWidgets.QLabel('fixed')); h.addWidget(self.fix)
        h.addStretch(1)
        self.group = groups()[1]
        self.group.add(self)
        self._fill_share()
        self.on.toggled.connect(self._changed)
        self.model.currentIndexChanged.connect(self._model_changed)
        self.npka.valueChanged.connect(self._model_changed)
        self.custom.editingFinished.connect(self._model_changed)
        self.share.currentIndexChanged.connect(self._changed)
        self.lo.editingFinished.connect(self._changed); self.hi.editingFinished.connect(self._changed)
        self.fix.editingFinished.connect(self._changed)
        self._formula()

    def _fill_share(self, keep=''):
        """'each its own', the model's parameters one by one, and the usual pairs (pKa and n; k and C)."""
        names = fitting.MODELS[self.model_key()][3]
        opts = [('', 'each its own')] + [(p, p) for p in names]
        pkas = tuple(p for p in names if p.startswith('pKa') and p != 'pKa')
        for pair in (('pKa', 'n'), ('k', 'C')) + ((pkas,) if len(pkas) > 1 else ()):
            if all(p in names for p in pair):
                opts.append((','.join(pair), 'all the pKa' if pair == pkas else ' and '.join(pair)))
        self.share.blockSignals(True)
        self.share.clear()
        for key, text in opts:
            self.share.addItem(text, key)
        i = self.share.findData(keep)
        self.share.setCurrentIndex(i if i >= 0 else 0)
        self.share.blockSignals(False)

    def _model_changed(self, *_):
        self._fill_share()
        self._changed()

    def model_key(self):
        """The model fitted: the combo's, with the number of pKa for a titration ('pka', 'pka2', ...)."""
        key = self.model.currentData()
        if key == 'custom':
            try:
                self.custom_error = ''
                return fitting.register_custom(self.custom.text())
            except ValueError as e:
                self.custom_error = str(e)
                return 'linear'                             # until the equation can be read (settings(): no fit)
        self.custom_error = ''
        return fitting.PKA_MODELS[self.npka.value()] if key == 'pka' else key

    def fixed(self):
        """{parameter: value} typed in "fixed"; {} (and shown in red) when it cannot be read."""
        try:
            self.fix.setStyleSheet('')
            return fitting.parse_fixed(self.fix.text())
        except ValueError as e:
            self.fix.setStyleSheet('color: #C62828;')
            self.fix.setToolTip(str(e))
            return {}

    def _formula(self):
        self.model.setToolTip(fitting.MODELS[self.model_key()][1])
        on = self.model.currentData() == 'pka'
        self.npka.setVisible(on); self.npka_label.setVisible(on)
        self.custom.setVisible(self.model.currentData() == 'custom')
        self.custom.setStyleSheet('color: #C62828;' if self.custom_error and self.custom.text().strip() else '')
        if self.custom_error and self.custom.text().strip():
            self.model.setToolTip(self.custom_error)

    def _changed(self, *_):
        self._formula()
        self.group.push(self)

    def state(self):
        return (self.on.isChecked(), self.model_key(), self.lo.text(), self.hi.text(),
                self.share.currentData() or '', self.fix.text())

    def set_state(self, state):
        on, model, lo, hi = state[:4]
        share = state[4] if len(state) > 4 else ''
        self.fix.setText(str(state[5]) if len(state) > 5 else '')
        for w in (self.on, self.model, self.lo, self.hi, self.npka, self.custom):
            w.blockSignals(True)
        self.on.setChecked(bool(on))
        n = fitting.pka_count(model)
        if n:
            self.npka.setValue(n); model = 'pka'
        if str(model).startswith(fitting.CUSTOM):
            self.custom.setText(model[len(fitting.CUSTOM):]); model = 'custom'
        i = self.model.findData(model)
        self.model.setCurrentIndex(i if i >= 0 else 0)
        self.lo.setText(lo); self.hi.setText(hi)
        for w in (self.on, self.model, self.lo, self.hi, self.npka, self.custom):
            w.blockSignals(False)
        self._fill_share(share)
        self._formula()

    def settings(self):
        """(on, model, x_lo or None, x_hi or None, shared parameter names)."""
        def num(t):
            try:
                return float(t.replace(',', '.'))
            except ValueError:
                return None
        on, model, lo, hi, share, _fix = self.state()
        if self.custom_error:
            on = False
        return on, model, num(lo), num(hi), tuple(p for p in share.split(',') if p), self.fixed()


PAPER_MARKS = (('s', True), ('o', False), ('^', True), ('D', False), ('v', True), ('o', True))


def draw_series(ax, series, fit_settings, x_unit, lines=True, ax_res=None, paper=False, band=False, excluded=None,
                errors=None):
    """Plot [(label, colour, x, y), ...] on ax with their fits (one at a time, or a global fit sharing parameters);
    with ax_res the residuals (data - fit) under it. Returns [(label, FitResult)] (fits only).
    paper: journal style - dark grey markers (filled square, open circle, ...) without lines, fits solid red."""
    on, model, lo, hi = fit_settings[:4]
    shared = fit_settings[4] if len(fit_settings) > 4 else ()
    fixed = fit_settings[5] if len(fit_settings) > 5 else {}
    arrays = []
    for label, col, x, y in series:                         # points excluded: a cross, and out of the fit
        x, y = np.asarray(x, float), np.array(y, float)
        m = (excluded or {}).get(label)
        if m is not None and m.any():
            ax.plot(x[m], y[m], 'x', color='#E3120B' if not paper else theme.T['fig_fg'], ms=7, mew=1.5, zorder=5,
                    label='_nolegend_')
            y[m] = np.nan
        arrays.append((label, col, x, y))
    marks = {}
    for k, (label, col, x, y) in enumerate(arrays):         # replicates averaged: ± their standard deviation
        sd = (errors or {}).get(label)
        if sd is not None and np.any(sd > 0):
            ax.errorbar(x, y, yerr=sd, fmt='none', ecolor=theme.T['fig_fg'] if paper else col, elinewidth=0.9,
                        capsize=2.5, zorder=2, label='_nolegend_')
        if paper:
            m, filled = PAPER_MARKS[k % len(PAPER_MARKS)]
            grey = theme.T['fig_fg']
            marks[k] = (m, filled)
            ax.plot(x, y, m, color=grey, mfc=grey if filled else theme.T['fig_bg'], mec=grey, ms=5, mew=0.9, label=label,
                    zorder=3)
            continue
        keep = np.isfinite(y)                               # (the line runs across an excluded point)
        ax.plot(x[keep], y[keep], 'o-' if lines else 'o', color=col, ms=5, lw=1.0 if on else 1.2,
                alpha=0.55 if on else 1.0, label=label)
    if not on or not arrays:
        return []
    if shared and len(arrays) > 1:
        fits = fitting.fit_global(model, [(x, y) for _l, _c, x, y in arrays], shared, lo, hi, x_unit, fixed)
    else:
        fits = [fitting.fit(model, x, y, lo, hi, x_unit, fixed) for _l, _c, x, y in arrays]
    out = []
    for k, ((label, col, x, y), r) in enumerate(zip(arrays, fits)):
        out.append((label, r))
        if not r.ok:
            continue
        fin = np.isfinite(x)
        a = lo if lo is not None else float(np.min(x[fin]))
        b = hi if hi is not None else float(np.max(x[fin]))
        xs = np.linspace(a, b, 300)
        if band and not r.undetermined():                   # the 95 % confidence band of the fitted curve (not of a
            w = r.band(xs)                                  # fit whose parameters the data do not fix: it is boundless)
            if w is not None:
                ax.fill_between(xs, r.curve(xs) - w, r.curve(xs) + w, color='#E3120B' if paper else col, alpha=0.2, lw=0,
                                zorder=2)
        if paper:
            ax.plot(xs, r.curve(xs), '-', color='#E3120B', lw=1.3, label='_nolegend_', zorder=4)
        else:
            ax.plot(xs, r.curve(xs), '--', color=col, lw=1.6,     # (in the legend only for a few series)
                    label=f'{label}: fit' if len(arrays) <= 3 else '_nolegend_')
        if ax_res is not None:
            m = fin & np.isfinite(y) & (x >= a) & (x <= b)
            if paper:
                mk, filled = marks[k]
                ax_res.plot(x[m], y[m] - r.curve(x[m]), mk, color=theme.T['fig_fg'],
                            mfc=theme.T['fig_fg'] if filled else theme.T['fig_bg'],
                            ms=3.5)
            else:
                ax_res.plot(x[m], y[m] - r.curve(x[m]), 'o', color=col, ms=3.5)
    if ax_res is not None:
        ax_res.axhline(0, color=theme.T['fig_fg'], lw=0.8, alpha=0.6)
        ax_res.set_ylabel('Residual')
    return out


def fit_text(results, x_unit):
    """The results under a plot: one line per series."""
    if not results:
        return ''
    lines = []
    shared = next((r.shared for _l, r in results if r.ok and r.shared), ())
    if shared:
        lines.append(f"<i>Global fit: {', '.join(shared)} shared by the {len(results)} series</i>")
    failed = {}
    for label, r in results:
        if not r.ok:                                        # the series that could not be fitted: one line per reason
            failed.setdefault(r.summary(x_unit), []).append(label)
            continue
        head = f'<b>{label}</b>' if label else ''
        text = r.summary(x_unit).replace('⚠', "<span style='color:#C05600'>⚠")
        if '⚠' in r.summary(x_unit):
            text += '</span>'
        lines.append(f'{head}{": " if head else ""}{text}')
    for why, labels in failed.items():
        names = ', '.join(l_ for l_ in labels[:4] if l_) + (f' and {len(labels) - 4} more' if len(labels) > 4 else '')
        lines.append(f"<span style='color:#888'>Not fitted{' - ' + names if names else ''}: {why}</span>")
    return '<br>'.join(lines)


class SeriesPlot(QtWidgets.QWidget):
    """A plot of series against the series variable, the fit controls above it and the results under it."""

    def __init__(self, title='', parent=None, picker=True):
        super().__init__(parent)
        v = QtWidgets.QVBoxLayout(self); v.setContentsMargins(0, 0, 0, 0); v.setSpacing(4)
        top = QtWidgets.QHBoxLayout()
        self.title = QtWidgets.QLabel(title); self.title.setObjectName('pdaH')
        top.addWidget(self.title); top.addStretch(1)
        v.addLayout(top)
        row = QtWidgets.QHBoxLayout()
        self.picker = VariablePicker('x') if picker else None
        if self.picker:
            row.addWidget(self.picker)
        row.addStretch(1)
        v.addLayout(row)
        self.fit = FitControls()
        v.addWidget(self.fit)
        self.plot = PlotCanvas()
        v.addWidget(self.plot, 1)
        self.results = QtWidgets.QLabel()
        self.results.setWordWrap(True)
        self.results.setTextFormat(QtCore.Qt.TextFormat.RichText)
        self.results.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        self.results.setMinimumHeight(18)
        v.addWidget(self.results)
        self.fit_results = []

    def draw(self, series, x_label, y_label, message='', marker=None, lines=True):
        """series: [(label, colour, x, y)]; marker: an x to draw a vertical line at (the map's selected row)."""
        c = self.plot
        ax = c.layout(1)[0]
        unit = x_label[x_label.find('(') + 1:x_label.find(')')] if '(' in x_label else ''
        if series and any(np.isfinite(np.asarray(y, float)).any() for _l, _c, _x, y in series):
            self.fit_results = draw_series(ax, series, self.fit.settings(), unit, lines)
            ax.set_xlabel(x_label); ax.set_ylabel(y_label)
            if marker is not None and math.isfinite(marker):
                ax.axvline(marker, color=theme.T['fig_fg'], lw=0.8, ls='--', alpha=0.7)
            if len(series) > 1 or self.fit_results:
                ax.legend(fontsize=7, loc='best')
        else:
            self.fit_results = []
            ax.text(0.5, 0.5, message or 'Nothing to show', ha='center', va='center', transform=ax.transAxes,
                    color=theme.T['muted'], wrap=True)
            ax.set_xticks([]); ax.set_yticks([])
        c.style(); c.apply_view(); c.draw_idle()
        self.results.setText(f"<span style='color:{theme.T['text']}'>{fit_text(self.fit_results, unit)}</span>")
        return self.fit_results
