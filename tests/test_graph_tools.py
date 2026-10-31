"""The Origin-style tools: plot details, axes, legend, annotations, Abs + Ex + Em, derivative panel, blanks, dilution,
math, integrate, batch, worksheet, styles, undo, comparison and rate dialogs, sessions of all of it."""
import json
from types import SimpleNamespace

import numpy as np
import pytest

from conftest import spectrum


@pytest.fixture(scope='module')
def app():
    from PyQt6 import QtWidgets
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def _run(dsw_file, n=9):
    import spectra_viewer
    x = np.linspace(800.07, 199.95, 601)
    paths = [dsw_file(f'hyd_t{m}min.DSW', [('s', x, 0.6 * np.exp(-m / 60) * np.exp(-((x - 450) / 25) ** 2) + 0.05,
                                            '9/21/2026 10:00:00 AM')]) for m in range(0, 30 * n, 30)]
    return spectra_viewer.MainWindow(paths)


def _lines(ax):
    return [ln for ln in ax.lines if not ln.get_label().startswith('_')]


def _event(c, panel, x, y, button=1):
    px, py = c.panels[panel].transData.transform((x, y))
    return SimpleNamespace(x=px, y=py, xdata=x, ydata=y, button=button)


def test_axes_legend_details_and_fill(app, dsw_file):
    import graph_tools
    w = _run(dsw_file)
    w.redraw_now()
    c = w.spec_plot
    d = graph_tools.AxisDialog(w, 'spectra', c)
    d.title.setText('My title'); d.xt.setText('λ / nm'); d.yt.setText('A'); d.xs.setText('100'); d.logy.setChecked(False)
    d.x0.setText('300'); d.x1.setText('600'); d.revx.setChecked(True); d.apply(); w.redraw_now()
    ax = c.ax
    assert ax.get_xlabel() == 'λ / nm' and ax.get_ylabel() == 'A' and ax.get_title() == 'My title'
    assert ax.xaxis_inverted() and abs(ax.get_xticks()[1] - ax.get_xticks()[0]) == 100
    w.axis_opts['spectra'].pop('revx'); w.redraw_now()
    t = w.all_traces()[0]
    d = graph_tools.PlotDetailsDialog(w, [t])
    d.ls.setCurrentIndex(d.ls.findData('--')); d.lw.setValue(3); d.marker.setCurrentIndex(d.marker.findData('o'))
    d.fill.setChecked(True); d.name.setText('pH 7.4'); d.colour.colour = '#AA00CC'; d.apply(); w.redraw_now()
    ln = _lines(c.ax)[0]
    assert ln.get_linestyle() == '--' and ln.get_linewidth() == 3 and ln.get_marker() == 'o' and ln.get_color().lower() == '#aa00cc'
    assert len(c.ax.collections) >= 1
    assert 'pH 7.4' in [x.get_text() for x in c.ax.get_legend().get_texts()]
    labels = [x.get_label() for x in _lines(c.ax)]
    d = graph_tools.LegendDialog(w, 'spectra', labels)
    d.place.setCurrentIndex(d.place.findData('lower left')); d.frame.setChecked(False); d.apply(); w.redraw_now()
    assert not c.ax.get_legend().get_frame_on()
    w.close()


def test_annotations_add_move_edit_and_in_figure(app, dsw_file, tmp_path):
    import figure_dialog
    import matplotlib.pyplot as plt
    w = _run(dsw_file)
    w.redraw_now()
    c = w.spec_plot
    a = {'kind': 'vline', 'panel': 0, 'x': 450.0, 'y': 0.3, 'text': '450 nm', 'size': 11}
    txt = {'kind': 'text', 'panel': 0, 'x': 600.0, 'y': 0.3, 'text': 'hello', 'size': 14, 'color': '#112233'}
    w.annots['spectra'] += [a, txt]
    w._arrow_from = ('spectra', 0, 300.0, 0.2)
    assert w._arrow_end('spectra', 0, 400.0, 0.4) is True and w._arrow_end('spectra', 0, 1, 1) is False
    pic = tmp_path / 'vial.png'
    plt.imsave(pic, np.random.default_rng(0).random((20, 10, 3)))
    w.annots['spectra'].append({'kind': 'image', 'panel': 0, 'x': 0.1, 'y': 0.5, 'w': 0.2, 'path': str(pic)})
    w.redraw_now()
    ax = c.ax
    t = [x for x in ax.texts if x.get_text() == 'hello'][0]
    assert t.get_color() == '#112233' and t.get_fontsize() == 14                 # keeps its own size
    assert any(i.get_gid() == 'annot_image' for i in ax.child_axes)
    assert any(x.get_text() == '450 nm' for x in ax.texts)
    # drag the text: moves; a press elsewhere is not taken
    assert w._grab('spectra', c, 0, _event(c, 0, 600, 0.3)) is True
    e = _event(c, 0, 620, 0.35); w._release('spectra', c, 0, e)
    assert txt['x'] == pytest.approx(620) and txt['y'] == pytest.approx(0.35)
    w.redraw_now()
    assert w._grab('spectra', c, 0, _event(c, 0, 250, 0.01)) is False
    fig = figure_dialog.render(w, ['spectra'], 90, 70)
    assert any(x.get_text() == 'hello' and x.get_fontsize() == 14 for a_ in fig.get_axes() for x in a_.texts)
    w.close()


def test_abs_ex_em_overlay_and_derivative_panel(app, dsw_file, fbsw_file):
    import spectra_viewer
    x, y = spectrum(peak=450, height=0.9)
    w = spectra_viewer.MainWindow([dsw_file('a.DSW', [('abs', x, y, '9/21/2026 10:00:00 AM')]), fbsw_file()])
    w.layout_mode.setCurrentIndex(3); w.redraw_now()
    ax = w.spec_plot.ax
    assert len(w.spec_plot.panels) == 1 and ax.get_ylabel() == 'Normalised signal'
    assert max(np.nanmax(ln.get_ydata()) for ln in _lines(ax)) == pytest.approx(1, abs=0.01)
    w.close()
    w = spectra_viewer.MainWindow([dsw_file('b.DSW', [('abs', x, y, '9/21/2026 10:00:00 AM')])])
    w.d2_panel.setChecked(True); w.redraw_now()
    c = w.spec_plot
    assert len(c.panels) == 2 and 'd²' in c.panels[1].get_ylabel() and c.panels[1].get_legend() is None
    assert c.panels[1].get_box_aspect() == pytest.approx(0.81 * 2 / 3)
    w.close()


def test_blank_dilution_math_integrate_worksheet(app, dsw_file, tmp_path):
    import graph_tools
    import spectra_viewer
    w = _run(dsw_file, 4)
    traces = w.all_traces()
    h0 = np.nanmax(w.spec_plot.ax.lines[0].get_ydata()) if w.spec_plot.ax.lines else None
    w.redraw_now()
    h0 = np.nanmax(_lines(w.spec_plot.ax)[0].get_ydata())
    w.use_as_blank(traces[-1]); w.redraw_now()
    assert traces[-1].__dict__.get('blank') is None and traces[0].blank is traces[-1]
    assert np.nanmax(_lines(w.spec_plot.ax)[0].get_ydata()) < h0
    w.clear_blanks()
    d = graph_tools.DilutionDialog(w)
    d.v0.setValue(1000); d.table.item(0, 1).setText('1000'); d.apply(); w.redraw_now()
    assert traces[0].factor == 2 and np.nanmax(_lines(w.spec_plot.ax)[0].get_ydata()) == pytest.approx(2 * h0, rel=0.01)
    d = graph_tools.DilutionDialog(w); d.clear()
    new = graph_tools.calculate_spectra('mean', traces[:3], w.options())
    assert len(new) == 1 and new[0].y_sd.shape == new[0].y.shape
    with pytest.raises(ValueError):
        graph_tools.calculate_spectra('sub', traces[:3], w.options())
    w.add_calculated(new); w.redraw_now()
    assert new[0] in w.all_traces()
    assert len(w.spec_plot.ax.collections) >= 1                                 # the SD band
    d = graph_tools.IntegrateDialog(traces, w.options(), 350, 550)
    rows = d.results()
    assert rows[0][1] == pytest.approx(0.6 * 25 * np.sqrt(np.pi) + 0.052 * 200, rel=0.03) and rows[0][3] == pytest.approx(450, abs=1)
    d.base.setCurrentIndex(1); assert d.results()[0][1] == pytest.approx(0.6 * 25 * np.sqrt(np.pi), rel=0.03)
    header, table, units = w.worksheet_table()
    assert header[0].startswith('Wavelength') and len(table[0]) == len(header) and units[0] == 'nm'
    p = tmp_path / 'o.dat'
    graph_tools.write_origin(str(p), header, units, [''] * len(header), table[:5])
    lines = p.read_text(encoding='utf-8').splitlines()
    assert lines[1].startswith('nm') and len(lines) == 8
    w.copy_graph()
    assert not spectra_viewer.QtWidgets.QApplication.clipboard().image().isNull()
    w.close()


def test_batch_and_new_formats_open(app, dsw_file, tmp_path):
    import graph_tools
    import spectra
    w = _run(dsw_file, 6)
    w.k_wls.setValue([[450, None]])
    w.k_fit.set_state((True, 'exp1', '', '', '')); w.k_fit.group.push(w.k_fit)
    paths = [f.path for f in w.files]
    head, rows, fh, fr, errors = graph_tools.run_batch(paths, w.options(), [450.0], 'name', '', 0, (300, 700),
                                                       (True, 'exp1', None, None))
    assert len(rows) == 6 and rows[0][3] == pytest.approx(450, abs=1) and errors == []
    d = graph_tools.BatchDialog(w)
    d.folder.setText(str(tmp_path)); d.run()
    assert d.t_spec.rowCount() == 6
    p = tmp_path / 'out.xlsx'
    from PyQt6 import QtWidgets
    orig = QtWidgets.QFileDialog.getSaveFileName
    QtWidgets.QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(p), ''))
    try:
        d.save()
    finally:
        QtWidgets.QFileDialog.getSaveFileName = orig
    assert p.stat().st_size > 1000
    txt = tmp_path / 'spec.txt'
    txt.write_text('wavelength_nm\tmine\n' + ''.join(f'{v}\t{v / 1000}\n' for v in range(400, 430)), encoding='utf-8')
    w.open_paths([str(txt)]); w.redraw_now()
    assert any(t.name == 'mine' for t in w.all_traces())
    assert spectra.series_names(w.all_traces())
    w.close()


def test_styles_undo_and_text_section_moves(app, dsw_file):
    w = _run(dsw_file, 4)
    w.redraw_now()
    w.apply_style('Origin'); w.redraw_now()
    assert w.font_tick.value() == 12 and w.minor_on.isChecked() and w.frame.currentData() == 'box'
    w.font_tick.setValue(17); w.store_style('mine'); w.font_tick.setValue(9)
    w.style_box.setCurrentIndex(w.style_box.findData('mine')); w.apply_style('mine')
    assert w.font_tick.value() == 17
    w.style_box.setCurrentIndex(w.style_box.findData('mine')); w.delete_style()
    assert w.style_box.findData('mine') < 0
    # undo: a colour, a setting and an annotation, then redo
    w.redraw_now()
    t = w.all_traces()[0]
    before = w.colors[id(t)]
    w.colors[id(t)] = '#010203'; w.redraw_now()
    w.line_w.setValue(3.3); w.redraw_now()
    w.annots['spectra'].append({'kind': 'text', 'panel': 0, 'x': 400.0, 'y': 0.2, 'text': 'x'}); w.redraw_now()
    w.undo(); assert w.annots['spectra'] == []
    w.undo(); assert w.line_w.value() != 3.3
    w.undo(); assert w.colors[id(t)] == before
    w.redo(); assert w.colors[id(t)] == '#010203'
    w.redo(); assert w.line_w.value() == 3.3
    # Text & axes follows the tab
    w.tabs.setCurrentIndex(1); w.redraw_now()
    assert w.text_section.parent() is w._text_away.parentWidget()
    w.tabs.setCurrentIndex(0)
    assert w.text_section.parent() is w._text_home[0].parentWidget()
    w.close()


def test_compare_rate_band_custom_in_the_window(app, dsw_file):
    import graph_tools
    w = _run(dsw_file, 12)
    w.k_wls.setValue([[450, None]]); w.tabs.setCurrentIndex(1)
    w.k_band.setChecked(True)
    w.k_fit.set_state((True, 'exp1', '', '', '')); w.k_fit.group.push(w.k_fit); w.redraw_now()
    assert len(w.kin_plot.ax.collections) >= 1                                   # the band
    d = graph_tools.CompareDialog(w._kin_series, 'Time (min)', 'min')
    assert d.table.rowCount() == 6 and d.rows[0][1].ok
    assert graph_tools.concentration_in('100 Eq, 450 nm') == 100
    fits = [('25 Eq', w._kin_fits[0][1]), ('50 Eq', w._kin_fits[0][1])]
    d = graph_tools.RateDialog(fits, 'min')
    assert 'k₂' in d.results.text()
    w.k_fit.model.setCurrentIndex(w.k_fit.model.findData('custom'))
    w.k_fit.custom.setText('a*exp(-k*x)+c ; k=0.01'); w.k_fit._model_changed(); w.redraw_now()
    assert w.k_fit.state()[1].startswith('custom:') and w._kin_fits[0][1].ok
    assert w._kin_fits[0][1].params['k'][0] == pytest.approx(1 / 60, rel=0.02)
    w.k_fit.custom.setText('oops('); w.k_fit._model_changed(); w.redraw_now()
    assert w.k_fit.settings()[0] is False
    w.close()


def test_session_keeps_the_new_settings(app, dsw_file, tmp_path):
    import session
    import spectra_viewer
    w = _run(dsw_file, 4)
    w.redraw_now()
    tr = w.all_traces()
    w.curve[id(tr[0])] = {'ls': '--', 'fill': True}
    tr[1].factor = 1.5
    tr[2].blank = tr[3]
    w.axis_opts['spectra']['x'] = 'nm!'
    w.legend_names['spectra'][tr[0].label] = 'first'
    w.annots['spectra'].append({'kind': 'text', 'panel': 0, 'x': 400.0, 'y': 0.2, 'text': 'kept'})
    p = str(tmp_path / 's.spvs'); session.save(w, p)
    json.loads(open(p, encoding='utf-8').read())
    w2 = spectra_viewer.MainWindow(); assert session.load(w2, p) == []
    t2 = w2.all_traces()
    assert w2.curve[id(t2[0])]['ls'] == '--' and t2[1].factor == 1.5 and t2[2].blank is t2[3]
    assert w2.spec_plot.ax.get_xlabel() == 'nm!' and any(x.get_text() == 'kept' for x in w2.spec_plot.ax.texts)
    w.close(); w2.close()


def test_fixed_parameters(app, dsw_file):
    import fitting
    t = np.linspace(0, 30, 60)
    y = 0.8 * np.exp(-0.2 * t) + 0.1 + np.random.default_rng(3).normal(0, 0.002, len(t))
    r = fitting.fit('exp1', t, y, fixed={'C': 0.1, 'nope': 3})
    assert r.fixed == ('C',) and r.params['C'] == (0.1, 0.0) and r.n_params == 2
    assert abs(r.params['k'][0] - 0.2) < 0.005 and 'C = 0.1 (fixed)' in r.summary()
    assert 'C' not in r.undetermined() and r.band(t) is not None
    z = fitting.fit('exp1', t, y, fixed={'C': 0})
    assert z.params['C'][0] == 0 and 'C' not in z.undetermined() and z.r2 < r.r2
    assert fitting.fit('exp1_0', t, y, fixed={'A': 1, 'k': 2}).error
    assert fitting.parse_fixed('C=0, k=0.1') == {'C': 0.0, 'k': 0.1} and fitting.parse_fixed('C=0,5; k=1') == {'C': 0.5, 'k': 1.0}
    with pytest.raises(ValueError):
        fitting.parse_fixed('C 0')
    y2 = 0.5 * np.exp(-0.2 * t) + 0.1
    g = fitting.fit_global('exp1', [(t, y), (t, y2)], ('k',), fixed={'C': 0.1})
    assert all(q.params['C'] == (0.1, 0.0) and abs(q.params['k'][0] - 0.2) < 0.01 for q in g) and g[0].fixed == ('C',)
    w = _run(dsw_file, 12)
    w.k_wls.setValue([[450, None]]); w.tabs.setCurrentIndex(1)
    w.k_fit.set_state((True, 'exp1', '', '', '', 'C=0.05')); w.k_fit.group.push(w.k_fit); w.redraw_now()
    assert w._kin_fits[0][1].params['C'] == (0.05, 0.0) and w.k_fit.state()[5] == 'C=0.05'
    w.k_fit.fix.setText('C 0'); w.redraw_now()
    assert w.k_fit.fixed() == {} and 'C62828' in w.k_fit.fix.styleSheet()
    w.close()


def test_anchor_baseline(app, dsw_file):
    import spectra
    x = np.linspace(300, 700, 401)
    slope = 0.3 - 0.0004 * (x - 300)
    y = slope + 0.8 * np.exp(-((x - 500) / 25) ** 2)
    b = spectra.anchor_baseline(x, y, (320, 680))
    assert np.allclose(b, slope, atol=0.01) or abs(b[200] - slope[200]) < 0.01
    assert spectra.anchor_baseline(x, y, ()) == 0.0
    assert spectra.anchor_baseline(x, y, (100,)) == 0.0                       # outside the scan
    s = spectra.anchor_baseline(x, y, (320, 400, 600, 680), 'pchip')
    assert s.shape == x.shape and abs(s[0] - s[20]) < 1e-9                     # level beyond the first anchor
    w = _run(dsw_file, 2)
    w.redraw_now()
    w.set_anchors([100, 300]); assert w.check_anchors() == [(100.0, 2)]          # outside the scan: said
    w.set_anchors([])
    w.anchor_pick.setChecked(True)
    assert w._anchor_click('spectra', 300.0) and w._anchor_click('spectra', 700.0)
    assert w.anchors() == (300.0, 700.0) and w.base_mode.currentData() == 'anchors'
    w.redraw_now()
    t = w.all_traces()[0]
    xs, ys = spectra.processed(t, w.options())
    assert abs(ys[np.argmin(np.abs(xs - 300))]) < 1e-6
    assert any(ln.get_marker() == '^' and ln.get_label() == '_nolegend_' for ln in w.spec_plot.ax.lines)
    assert w._anchor_click('spectra', 301.0) and w.anchors() == (700.0,)        # near one: removed
    w.anchor_pick.setChecked(False)
    assert w._anchor_click('spectra', 500.0) is False
    w.close()


def test_legend_drag(app, dsw_file, tmp_path):
    import figure_dialog
    import graph_tools
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    w = _run(dsw_file, 3)
    w.redraw_now()
    c = w.spec_plot
    c.draw()
    ax = c.ax
    bb = ax.get_legend().get_window_extent()
    press = SimpleNamespace(x=bb.x0 + 3, y=bb.y0 + 3, button=1, xdata=None, ydata=None)
    assert w._grab('spectra', c, 0, press) is True
    w._drag_legend(c, SimpleNamespace(x=press.x - 100, y=press.y - 80))
    w._release('spectra', c, 0, SimpleNamespace(x=press.x - 100, y=press.y - 80, xdata=None, ydata=None))
    xy = w.axis_opts['spectra']['legend_xy']
    w.redraw_now(); c.draw()
    box = c.ax.get_legend().get_window_extent().transformed(c.ax.transAxes.inverted())
    assert box.x0 == pytest.approx(xy[0], abs=0.03) and box.y0 == pytest.approx(xy[1], abs=0.03)
    fig = figure_dialog.render(w, ['spectra'], 90, 70)
    FigureCanvasAgg(fig).draw()
    a = fig.get_axes()[0]
    box = a.get_legend().get_window_extent().transformed(a.transAxes.inverted())
    assert box.x0 == pytest.approx(xy[0], abs=0.05)
    d = graph_tools.LegendDialog(w, 'spectra', ['x'])
    d.dragged.setChecked(False); d.apply()
    assert 'legend_xy' not in w.axis_opts['spectra']
    w.close()


def test_window_stays_on_the_screen(app, dsw_file):
    import spectra_viewer
    w = _run(dsw_file, 2)
    from PyQt6 import QtWidgets
    for box in w.findChildren(QtWidgets.QComboBox):                               # a long entry cannot widen the window
        assert box.sizeAdjustPolicy() == QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
    w.resize(5000, 3000); w.move(900, 400); w.show(); app.processEvents()
    w.fit_to_screen()
    a = w.screen().availableGeometry()
    assert w.x() >= a.x() and w.y() >= a.y()
    assert w.width() <= max(a.width(), w.minimumSizeHint().width() + 1)
    w.close()


def test_exclude_points_from_fits(app, dsw_file):
    import graph_tools
    w = _run(dsw_file, 12)
    w.k_wls.setValue([[450, None]]); w.tabs.setCurrentIndex(1)
    w.k_tunit.setCurrentIndex(w.k_tunit.findData('h'))
    w.k_fit.set_state((True, 'exp1', '', '', '')); w.k_fit.group.push(w.k_fit); w.redraw_now()
    lab, r0 = w._kin_fits[0]
    # spoil a point on the data as drawn: excluded it must not count
    x = w._kin_series[0][2]; y = w._kin_series[0][3]
    w.kin_plot.draw()
    near = w.nearest_point(0, float(x[4]), float(y[4]))
    assert near == (lab, pytest.approx(x[4]))
    w.k_mask.setChecked(True)
    assert w._point_click('kinetics', 0, float(x[4]), float(y[4])) is True
    w.redraw_now()
    assert w._kin_fits[0][1].n == r0.n - 1 and 'excluded' in w.k_note.text()
    assert any(ln.get_marker() == 'x' for ln in w.kin_plot.ax.lines)
    # the same point stays out in another time unit
    w.k_tunit.setCurrentIndex(w.k_tunit.findData('min')); w.redraw_now()
    assert w._kin_fits[0][1].n == r0.n - 1
    w.k_tunit.setCurrentIndex(w.k_tunit.findData('h')); w.redraw_now()
    w.undo(); w.undo() if w._kin_fits[0][1].n == r0.n - 1 else None
    w.include_all_points(); w.redraw_now()
    assert w._kin_fits[0][1].n == r0.n
    assert w._point_click('spectra', 0, 1.0, 1.0) is False
    w.close()


def test_outlier_changes_the_fit_only_when_kept():
    import series_widgets
    import matplotlib.figure as mf
    t = np.linspace(0, 10, 30)
    y = np.exp(-0.5 * t)
    y[10] += 0.5
    ax = mf.Figure().add_subplot()
    bad = series_widgets.draw_series(ax, [('s', '#000000', t, y)], (True, 'exp1', None, None), 'min')[0][1]
    m = np.zeros(30, bool); m[10] = True
    ax = mf.Figure().add_subplot()
    good = series_widgets.draw_series(ax, [('s', '#000000', t, y)], (True, 'exp1', None, None), 'min', excluded={'s': m})[0][1]
    assert good.r2 > 0.999 > bad.r2 and good.n == 29 and y[10] > 0.5          # the data themselves are not changed


def _mix(k1, k2, noise=0.0005):
    import analysis
    g = np.arange(350.0, 700.0, 5)
    t = np.linspace(0, 20, 41)
    spec = np.array([0.5 * np.exp(-((g - 420) / 30) ** 2), 0.8 * np.exp(-((g - 490) / 30) ** 2),
                     0.6 * np.exp(-((g - 560) / 40) ** 2)])
    Z = analysis.sequential_populations(t, (k1, k2)) @ spec
    return t, g, Z + np.random.default_rng(1).normal(0, noise, Z.shape), spec


def test_global_kinetics_recovers_rates_and_spectra(app):
    import analysis
    from analysis_dialogs import GlobalKineticsDialog
    p = analysis.sequential_populations(np.array([0.0, 1.0, 5.0]), (0.5, 0.5))
    assert np.allclose(p.sum(axis=1), 1) and p[0, 0] == pytest.approx(1)
    assert p[1, 1] == pytest.approx(0.5 * np.exp(-0.5), abs=1e-3)              # equal rates: k t e^(-k t)
    t, g, Z, spec = _mix(0.8, 0.1)
    r = analysis.global_kinetics(t + 3, g, Z, 2)
    assert sorted(round(k, 2) for k, _e in r.rates) == [0.1, 0.8] and r.r2 > 0.999
    assert len(r.orders) == 2 and r.orders[0]['negative'] <= r.orders[1]['negative']
    true = next(o for o in r.orders if o['rates'][0][0] > 0.5)
    assert np.allclose(true['spectra'], spec, atol=0.02)                        # the species' true spectra
    other = next(o for o in r.orders if o is not true)
    assert np.allclose(true['populations'] @ true['spectra'], other['populations'] @ other['spectra'], atol=1e-6)
    assert analysis.global_kinetics(t, g, Z, 1).rmse > 3 * r.rmse               # one step is not enough
    assert not r.at_limit
    drift = np.outer(0.9 * np.exp(-0.8 * t) + 0.01 * t, spec[0]) + np.outer(0.5 * (1 - np.exp(-0.8 * t)), spec[1])
    assert analysis.global_kinetics(t, g, drift, 2).at_limit                    # a steady drift is said to be one
    Z2 = Z.copy(); Z2[3, 5] = np.nan                                            # a masked wavelength is left out
    assert len(analysis.global_kinetics(t, g, Z2, 2).grid) == len(g) - 1
    with pytest.raises(ValueError):
        analysis.global_kinetics(t[:3], g, Z[:3], 2)
    d = GlobalKineticsDialog('x', t, g, Z, 'h', 'Abs')
    assert d.order.count() == 2 and 'k1' in d.text.text()
    d.steps.setCurrentIndex(0); assert d.order.count() == 1
    d.steps.setCurrentIndex(2); assert d.order.count() == 6
    d.close()


def test_inner_filter(app, dsw_file, fbsw_file):
    import graph_tools
    import spectra
    import spectra_viewer
    x = np.linspace(800.07, 199.95, 601)
    y = 0.2 * np.exp(-((x - 445) / 40) ** 2) + 0.1 * np.exp(-((x - 570) / 40) ** 2)
    w = spectra_viewer.MainWindow([dsw_file('uv.DSW', [('sample', x, y, '9/21/2026 10:00:00 AM')]), fbsw_file()])
    w.redraw_now()
    fl = [t for t in w.all_traces() if t.kind == 'fluorescence'][0]
    uv = [t for t in w.all_traces() if t.kind == 'absorbance'][0]
    raw = np.array(spectra.processed(fl, w.options())[1])
    xs = spectra.processed(fl, w.options())[0]
    fl.ife, fl.ife_path = uv, 1.0
    y2 = spectra.processed(fl, w.options())[1]
    i = int(np.argmin(np.abs(xs - 570)))
    a_ex = float(np.interp(fl.excitation, *uv.sorted()))
    a_em = float(np.interp(570, *uv.sorted()))
    assert y2[i] / raw[i] == pytest.approx(10 ** ((a_ex + a_em) / 2), rel=1e-6)
    fl.ife_path = 2.0
    assert spectra.processed(fl, w.options())[1][i] / raw[i] == pytest.approx(10 ** ((a_ex + a_em) / 4), rel=1e-6)
    del fl.__dict__['ife'], fl.__dict__['ife_path']
    d = graph_tools.InnerFilterDialog(w)
    assert d.table.rowCount() == 1
    d.combos[0].setCurrentIndex(1); d.apply()
    assert fl.ife is uv
    assert float(d.table.item(0, 3).text()) == pytest.approx(a_ex, rel=0.01)
    d = graph_tools.InnerFilterDialog(w); assert d.combos[0].currentData() is uv; d.clear()
    assert 'ife' not in fl.__dict__
    # a solution that absorbs everything: no number at all
    uv2 = type(uv)('dark', x, np.full_like(x, 5.0))
    assert np.isnan(spectra.inner_filter(fl, xs, uv2)).all()
    w.close()


def _jws_old_bytes(x0, x1, channels):
    import struct
    n = len(channels[0])
    head = bytearray(1784)
    head[:4] = b'L~S '
    struct.pack_into('<ii', head, 128, len(channels), n)
    struct.pack_into('<ddd', head, 136, x0, x1, (x1 - x0) / (n - 1))
    return bytes(head) + b''.join(np.asarray(c, '<f4').tobytes() for c in channels)


def test_jasco_old_jws_and_text(app, tmp_path):
    import cary_reader
    import spectra
    import spectra_viewer
    x = np.arange(700.0, 199.0, -1)
    cd = 10 * np.exp(-((x - 400) / 30) ** 2) - 6 * np.exp(-((x - 300) / 20) ** 2)
    ht = 300 + 700 * (x < 220)
    p = tmp_path / 'pH_7.jws'
    p.write_bytes(_jws_old_bytes(700, 200, [cd, ht]))
    f = cary_reader.read(str(p))
    assert [t.kind for t in f.traces] == ['cd', 'ht'] and f.traces[0].name == 'pH_7'
    assert f.traces[0].y_label == 'CD (mdeg)' and f.traces[1].y_label == 'HT (V)'
    assert f.traces[0].x[0] == 700 and np.allclose(f.traces[0].y, cd, atol=1e-4)
    x2, y2 = spectra.processed(f.traces[0], spectra.Options())
    assert np.isnan(y2[x2 < 220]).all() and np.isfinite(y2[x2 >= 220]).all()    # masked by HT, not by a solvent cutoff
    assert np.isfinite(spectra.processed(f.traces[0], spectra.Options(ht_limit=1100))[1]).all()
    for sep, dec, ext in (('\t', '.', 'txt'), (';', ',', 'csv')):
        rows = ''.join(f'{a:.4f}{sep}{b:.5f}{sep}{c:.3f}\n'.replace('.', dec) for a, b, c in zip(x, cd, ht))
        q = tmp_path / f'exp.{ext}'
        q.write_text(sep.join(['TITLE', 'pH_5']) + f'\nORIGIN{sep}JASCO\nDATE{sep}26/10/05\nTIME{sep}19:45:45\n'
                     f'XUNITS{sep}NANOMETERS\nYUNITS{sep}CD [mdeg]\nY2UNITS{sep}HT [V]\nXYDATA\n' + rows + 'trailing text\n',
                     encoding='latin-1')
        g = cary_reader.read(str(q))
        assert g.traces[0].name == 'pH_5' and g.traces[0].kind == 'cd' and len(g.traces[0].x) == len(x)
        assert g.traces[0].collected.year == 2026 and g.traces[0].collected.day == 5
    w = spectra_viewer.MainWindow([str(p)])
    w.redraw_now()
    assert [t.kind for t in w.all_traces()] == ['cd']                           # HT there, not ticked
    assert w.spec_plot.ax.get_ylabel() == 'CD (mdeg)'
    wls = [r[1] for r in [w.peaks_table()[1][0]]]
    assert wls
    rows = [r for r in w.peaks_table()[1]]
    assert '300' in str(rows[0]) and '400' in str(rows[0])                       # the negative band is marked too
    w.close()
    with pytest.raises(ValueError):
        (tmp_path / 'bad.jws').write_bytes(b'nothing here')
        cary_reader.read(str(tmp_path / 'bad.jws'))


REAL = 'E:/B4Beet/pH_7.jws'


@pytest.mark.skipif(not __import__('os').path.isfile(REAL), reason='drive E: not plugged in')
def test_real_jasco_files_match_their_exports():
    import io
    import tempfile
    import zipfile
    import cary_reader
    a = cary_reader.read(REAL).traces
    b = cary_reader.read('E:/B4Beet/pH7.txt').traces
    assert np.allclose(a[0].y, b[0].y, atol=1e-3) and np.allclose(a[1].y, b[1].y, atol=1e-2) and np.allclose(a[0].x, b[0].x)
    z = zipfile.ZipFile('E:/Dicroismo_fabio_J815.zip')
    stem = 'Fabio/2024/agosto/06/exp1/WireBeet-3'
    with tempfile.TemporaryDirectory() as d:
        z.extract(stem + '.jws', d); z.extract(stem + '.csv', d)
        j = cary_reader.read(f'{d}/{stem}.jws').traces
        c = cary_reader.read(f'{d}/{stem}.csv').traces
    assert [t.kind for t in j] == ['cd', 'ht', 'absorbance'] == [t.kind for t in c]
    for u, v in zip(j, c):
        assert np.allclose(u.y, v.y, atol=2e-3) and np.allclose(u.x, v.x)
