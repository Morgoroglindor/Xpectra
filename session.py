"""
session.py - save and restore a session (File > Save session… / Open session…): a small JSON file (.spvs) with the files
open, which spectra are ticked, their colours, every display / kinetics / map option, the reference spectrum, the λ
cursor and the tab shown. The data stay in the instrument files: the session points to them (by their full path, and
relative to the session file, so a folder moved together with its session still opens).
"""
import json
import os

from PyQt6 import QtWidgets

import cary_reader

SUFFIX = '.spvs'
FORMAT = 1
EXTRA = ('iso_on', 'diff_mode', 'k_wls')                    # besides MainWindow.SETTINGS
MAP = ('cmap', 'scale', 'between', 'minus_first', 'contours')


def value_of(w):
    if hasattr(w, 'eps_at'):                                # the Analysis wavelengths: [[λ, ε], ...]
        return w.value()
    if hasattr(w, 'set_family'):                           # the font list: by name
        return w.family()
    if isinstance(w, QtWidgets.QComboBox):
        return w.currentIndex()
    if isinstance(w, QtWidgets.QCheckBox):
        return w.isChecked()
    if isinstance(w, QtWidgets.QLineEdit):
        return w.text()
    return w.value()


def set_value(w, v):
    try:
        if hasattr(w, 'eps_at'):
            w.setValue(v)
        elif hasattr(w, 'set_family'):
            w.set_family(str(v))
        elif isinstance(w, QtWidgets.QComboBox):
            w.setCurrentIndex(int(v))
        elif isinstance(w, QtWidgets.QCheckBox):
            w.setChecked(bool(v))
        elif isinstance(w, QtWidgets.QLineEdit):
            w.setText(str(v))
        elif isinstance(w, QtWidgets.QSpinBox):
            w.setValue(int(v))
        else:
            w.setValue(float(v))
    except (TypeError, ValueError):
        pass


def _where(win, obj):
    """[file index, entry index] of a spectrum / column, or None."""
    for fi, f in enumerate(win.files):
        for ei, e in enumerate(f.entries):
            if e is obj:
                return [fi, ei]
    return None


def state(win, path):
    """The session as a dict (path: where it is going to be saved, for the relative file paths)."""
    from spectra_viewer import ROLE_TRACE
    from PyQt6 import QtCore
    here = os.path.dirname(os.path.abspath(path))
    files = []
    for f in win.files:
        if getattr(f, 'derived', False):                    # from Simple math: not in a file, not kept
            files.append({'path': '', 'derived': True})
            continue
        p = os.path.abspath(f.path)
        try:
            rel = os.path.relpath(p, here)
        except ValueError:                                  # another drive
            rel = None
        files.append({'path': p, 'relative': rel})
    ticked, colours, curves, factors, blanks, inner = [], {}, {}, {}, {}, {}
    for ch in win._leaves():
        obj = ch.data(0, ROLE_TRACE)
        w = _where(win, obj)
        if w is None or getattr(win.files[w[0]], 'derived', False):
            continue
        if ch.checkState(0) == QtCore.Qt.CheckState.Checked:
            ticked.append(w)
        if id(obj) in win.colors:
            colours[f'{w[0]}/{w[1]}'] = win.colors[id(obj)]
        name = f'{w[0]}/{w[1]}'
        if id(obj) in win.curve:
            curves[name] = win.curve[id(obj)]
        if obj.__dict__.get('factor', 1.0) != 1.0:
            factors[name] = obj.factor
        if obj.__dict__.get('blank') is not None:
            where = _where(win, obj.blank)
            if where is not None:
                blanks[name] = where
        if obj.__dict__.get('ife') is not None:
            where = _where(win, obj.ife)
            if where is not None:
                inner[name] = [where, obj.__dict__.get('ife_path', 1.0)]
    mt = win.map_tab
    ref = getattr(win, 'ref_trace', None)
    return {
        'format': FORMAT, 'app': 'Xpectra',
        'files': files, 'ticked': ticked, 'colours': colours, 'curves': curves, 'factors': factors, 'blanks': blanks,
        'axis_opts': win.axis_opts, 'legend_names': win.legend_names, 'annotations': win.annots,
        'series_colors': win.series_colors, 'excluded': win.k_excluded, 'inner_filter': inner,
        'experiments': win.experiments_saved(),
        'options': {n: value_of(getattr(win, n)) for n in tuple(win.SETTINGS) + EXTRA},
        'variable': list(win.k_var.state()), 'fit': list(win.k_fit.state()),
        'reference': _where(win, ref) if ref is not None else None,
        'cursor': win.cursor_wl, 'tab': win.tabs.currentIndex(),
        'map': {**{n: value_of(getattr(mt, n)) for n in MAP}, 'choice': mt.choice.currentText(),
                'picker': list(mt.picker.state()), 'wavelength': mt.sel_wl, 'row': mt.sel_row},
    }


def save(win, path):
    with open(path, 'w', encoding='utf-8') as fh:
        json.dump(state(win, path), fh, indent=1, ensure_ascii=False)


def load(win, path):
    """Restore the session in path into win (the files open now are closed). Returns the files that were not found."""
    from spectra_viewer import ROLE_TRACE
    from PyQt6 import QtCore
    with open(path, encoding='utf-8') as fh:
        d = json.load(fh)
    if not isinstance(d, dict) or 'files' not in d:
        raise ValueError('not an Xpectra session')
    here = os.path.dirname(os.path.abspath(path))
    win.close_all()
    for n, v in d.get('options', {}).items():
        if hasattr(win, n):
            set_value(getattr(win, n), v)
    for name, w in (('variable', win.k_var), ('fit', win.k_fit)):
        v = d.get(name)
        if isinstance(v, list) and 2 <= len(v) <= len(w.state()):   # (older sessions: no "fixed")
            w.set_state(v); w.group.push(w)
    found, missing, index = [], [], {}                      # index: session file index -> the window's
    for k, f in enumerate(d['files']):
        if f.get('derived'):
            continue
        p = f.get('path', '')
        if not os.path.isfile(p) and f.get('relative'):
            p = os.path.normpath(os.path.join(here, f['relative']))
        if os.path.isfile(p):
            found.append((k, p))
        else:
            missing.append(f.get('path', ''))
    win.open_paths([p for _k, p in found])
    if 'k_wls' in d.get('options', {}):                     # (opening the files switched tabs, which clears them)
        set_value(win.k_wls, d['options']['k_wls'])
    by_path = {os.path.normcase(os.path.abspath(f.path)): i for i, f in enumerate(win.files)}
    for k, p in found:
        i = by_path.get(os.path.normcase(os.path.abspath(p)))
        if i is not None:
            index[k] = i

    def entry(w):
        if not w or w[0] not in index:
            return None
        f = win.files[index[w[0]]]
        return f.entries[w[1]] if 0 <= w[1] < len(f.entries) else None
    ticked = {id(e) for e in map(entry, d.get('ticked', [])) if e is not None}
    for key, c in d.get('colours', {}).items():
        e = entry([int(x) for x in key.split('/')])
        if e is not None:
            win.colors[id(e)] = c
    for key, v in d.get('curves', {}).items():
        e = entry([int(x) for x in key.split('/')])
        if e is not None:
            win.curve[id(e)] = v
    for key, v in d.get('factors', {}).items():
        e = entry([int(x) for x in key.split('/')])
        if e is not None:
            e.factor = float(v)
    for key, v in d.get('blanks', {}).items():
        e, b = entry([int(x) for x in key.split('/')]), entry(v)
        if e is not None and b is not None:
            e.blank = b
    for name, target in (('axis_opts', win.axis_opts), ('legend_names', win.legend_names), ('annotations', win.annots)):
        for k, v in d.get(name, {}).items():
            if k in target:
                target[k] = v
    win.series_colors = d.get('series_colors', {})
    win.k_excluded = d.get('excluded', {})
    for key, (v, path_cm) in d.get('inner_filter', {}).items():
        e, b = entry([int(x) for x in key.split('/')]), entry(v)
        if e is not None and b is not None:
            e.ife, e.ife_path = b, float(path_cm)
    if d.get('experiments'):
        win.experiments_restore(d['experiments'])
    win.tree.blockSignals(True)
    try:
        for ch in win._leaves():
            obj = ch.data(0, ROLE_TRACE)
            if isinstance(obj, (cary_reader.Trace, cary_reader.Column)):
                ch.setCheckState(0, QtCore.Qt.CheckState.Checked if id(obj) in ticked else QtCore.Qt.CheckState.Unchecked)
    finally:
        win.tree.blockSignals(False)
    win._refresh_swatches()
    ref = entry(d.get('reference'))
    if ref is not None:
        win.ref_trace = ref
    if d.get('cursor') is not None:
        win.set_cursor(d['cursor'])
    m = d.get('map', {})
    mt = win.map_tab
    for n in MAP:
        if n in m:
            set_value(getattr(mt, n), m[n])
    if isinstance(m.get('picker'), list) and len(m['picker']) == 2:
        mt.picker.set_state(tuple(m['picker']))
    mt.sel_wl, mt.sel_row = m.get('wavelength'), int(m.get('row') or 0)
    win.tabs.setCurrentIndex(int(d.get('tab', 0)))
    win.redraw_now()
    if m.get('choice'):                                     # the map's choices exist once it has been drawn
        i = mt.choice.findText(m['choice'])
        if i >= 0:
            mt.choice.setCurrentIndex(i)
            win.redraw_now()
    return missing
