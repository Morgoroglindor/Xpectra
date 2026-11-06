"""The Origin-style tools: plot details, axes, legend, annotations, Abs + Ex + Em, derivative panel, blanks, dilution,
math, integrate, batch, worksheet, styles, undo, comparison and rate dialogs, sessions of all of it."""
import json
import os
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
    w.show_kinds(('absorbance', 'fluorescence'))
    w.layout_mode.setCurrentIndex(3); w.redraw_now()
    ax = w.spec_plot.ax
    assert len(w.spec_plot.panels) == 1 and ax.get_ylabel() == 'Normalised signal'
    assert max(np.nanmax(ln.get_ydata()) for ln in _lines(ax)) == pytest.approx(1, abs=0.01)
    w.close()
    w = spectra_viewer.MainWindow([dsw_file('b.DSW', [('abs', x, y, '9/21/2026 10:00:00 AM')])])
    w.d2_panel.setChecked(True); w.redraw_now()
    c = w.spec_plot
    assert len(c.panels) == 2 and 'd²' in c.panels[1].get_ylabel() and c.panels[1].get_legend() is None
    assert c.side and c.panels[1].get_box_aspect() is None                     # beside the spectra, filling the area
    c.draw()
    a, b = (p_.get_window_extent() for p_ in c.panels)
    assert b.x0 > a.x1 and abs(a.y0 - b.y0) < 2                                  # side by side, level
    assert c.panels[0].get_xlabel() == c.panels[1].get_xlabel() != ''
    from types import SimpleNamespace as NS
    assert w.panel_at(c, NS(x=b.x0 - 5, y=b.y0)) == 1 and w.panel_at(c, NS(x=a.x0 - 5, y=a.y0)) == 0
    w.close()


def test_legend_hide_and_size(app, dsw_file, monkeypatch):
    import spectra_viewer
    from types import SimpleNamespace as NS
    x, y = spectrum(peak=450, height=0.9)
    w = spectra_viewer.MainWindow([dsw_file('a.DSW', [('abs', x, y, '9/21/2026 10:00:00 AM')])])
    w.redraw_now()
    c = w.spec_plot
    assert w.legend_on.isVisibleTo(w.legend_on.parent()) and w.font_legend.parent() is w.legend_on.parent()  # one row
    size = w.font_legend.value()
    c.draw(); bb = c.ax.get_legend().get_window_extent()
    e = NS(x=(bb.x0 + bb.x1) / 2, y=(bb.y0 + bb.y1) / 2, button='up')
    assert w._legend_wheel(c, e) and w.font_legend.value() == size + 0.5        # the wheel over the legend: its size
    w.redraw_now()
    assert c.ax.get_legend().get_texts()[0].get_fontsize() == pytest.approx(size + 0.5)
    assert not w._legend_wheel(c, NS(x=bb.x0 - 200, y=bb.y0 - 200, button='up'))   # elsewhere: the zoom
    from PyQt6 import QtWidgets
    seen = []
    monkeypatch.setattr(QtWidgets.QMenu, 'exec', lambda m, *a: seen.extend(x_.text() for x_ in m.actions()))
    w._plot_menu('spectra', c, 0, 450.0, 0.5)
    assert 'Hide the legend' in seen and 'Legend text larger' in seen
    w.legend_on.setChecked(False); w.redraw_now()
    assert c.ax.get_legend() is None
    w.close()


def test_analysis_values_from_the_derivative(app, dsw_file, tmp_path):
    import spectra
    import spectra_viewer
    x = np.arange(300, 701, 1.0)
    files = []
    for k, t in enumerate((0, 10, 20)):
        y = (0.9 - 0.3 * k) * np.exp(-((x - 500) / 30) ** 2) + 0.2 * np.exp(-((x - 430) / 60) ** 2)
        files.append(dsw_file(f'r_{t}min.DSW', [('abs', x, y, '9/21/2026 10:00:00 AM')]))
    w = spectra_viewer.MainWindow(files)
    w.tabs.setCurrentIndex(1); w.k_wls.setValue([[500, None]]); w.redraw_now()
    plain = [r[2][0] for r in w.kinetics_rows(w.all_traces())]
    w.k_signal.setCurrentIndex(w.k_signal.findData(2)); w.redraw_now()
    rows = w.kinetics_rows(w.all_traces())
    d2 = [r[2][0] for r in rows]
    assert [r[1] for r in rows] == [0, 10, 20]
    assert all(v < 0 for v in d2) and d2[0] < d2[1] < d2[2]                    # a band: a minimum, shrinking with it
    assert plain[0] > plain[1] > plain[2] and d2 != plain
    assert 'd²' in w.kin_plot.ax.get_ylabel() and 'd²A 500 nm' in w.kinetics_table(rows, [500], [])[0]
    assert w.options().deriv == 0                                              # the Spectra tab stays as it was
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
    fl = [t for t in w.all_traces(any_experiment=True) if t.kind == 'fluorescence'][0]
    uv = [t for t in w.all_traces(any_experiment=True) if t.kind == 'absorbance'][0]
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


def test_experiment_tabs_and_combinations(app, dsw_file, fbsw_file, tmp_path):
    import session
    import spectra_viewer
    x, y = spectrum(peak=450, height=0.9)
    ir = tmp_path / 'ir.csv'
    ir.write_text('Wavenumber [1/cm];Transmittance %;\n' + ''.join(
        f'{v},0;{100 - 40 * np.exp(-((v - 1700) / 20) ** 2):.3f};\n'.replace('.', ',') for v in range(4000, 399, -2)), encoding='utf-8')
    jw = tmp_path / 'cd.jws'
    jw.write_bytes(_jws_old_bytes(800, 200, [np.sin(np.linspace(0, 9, 601)), np.full(601, 300.0)]))
    w = spectra_viewer.MainWindow([dsw_file('a.DSW', [('abs', x, y, '9/21/2026 10:00:00 AM')]), fbsw_file(), str(jw), str(ir)])
    titles = [w.exp_tabs.tabText(i) for i in range(w.exp_tabs.count())]
    assert titles == ['UV-vis', 'Infrared'] and w.exp_key == ('ir', 'raman')
    assert not w.kind_row.isVisibleTo(w)                                       # one kind here: no Show boxes
    w.redraw_now()
    assert [t.kind for t in w.all_traces()] == ['ir']
    ax = w.spec_plot.ax
    assert ax.xaxis_inverted() and ax.get_xlabel().startswith('Wavenumber') and ax.get_ylabel() == 'Transmittance (%)'
    rows = w.peaks_table()[1]
    assert abs(rows[0][4] - 1700) < 3                                          # the dip is the band
    assert w.ax_x.label.text() == 'Wavenumber' and w.peak_table.horizontalHeaderItem(2).text() == 'Band (cm⁻¹)'
    # UV-vis holds absorbance, fluorescence and CD; the list follows the tab; All / None leave the other tabs alone
    w.show_experiment(('absorbance',)); w.redraw_now()
    assert w.exp_key == ('absorbance', 'fluorescence', 'cd')
    assert {'absorbance', 'fluorescence', 'cd'} <= {t.kind for t in w.all_traces()} and 'ir' not in {t.kind for t in w.all_traces()}
    assert w.kind_row.isVisibleTo(w) and all(w.kind_boxes[k].isVisibleTo(w) for k in ('absorbance', 'fluorescence', 'cd'))
    assert not w.kind_boxes['ir'].isVisibleTo(w)
    w.tick_all(False)
    assert w.all_traces() == [] and w.all_traces(any_experiment=True)
    w.tick_all(True)
    # Show boxes leave a kind out
    w.kind_boxes['fluorescence'].setChecked(False); w.redraw_now()
    kinds = {t.kind for t in w.all_traces()}                                   # (All ticked the HT channel too)
    assert 'fluorescence' not in kinds and len(w.spec_plot.panels) == len(kinds)
    # each tab keeps its own settings
    w.axis_opts['spectra']['x'] = 'UV title'; w.annots['spectra'].append({'kind': 'text', 'panel': 0, 'x': 400.0, 'y': 0.2, 'text': 'uv'})
    w.k_wls.setValue([[450, None]])
    w.show_experiment('ir'); w.redraw_now()
    assert w.axis_opts['spectra'] == {} and w.annots['spectra'] == [] and w.kinetics_wavelengths() == []
    w.show_experiment('cd'); w.redraw_now()
    assert w.spec_plot.panels[0].get_xlabel() in ('', 'UV title') and w.kinetics_wavelengths() == [450]
    assert w.spec_plot.panels[-1].get_xlabel() == 'UV title' and 'CD (mdeg)' in [a.get_ylabel() for a in w.spec_plot.panels]
    w.tabs.setCurrentIndex(2); w.redraw_now()
    assert w.map_tab.choice.count() >= 1
    w.tabs.setCurrentIndex(0)
    # kept in a session
    p = str(tmp_path / 's.spvs'); session.save(w, p)
    w2 = spectra_viewer.MainWindow(); session.load(w2, p); w2.redraw_now()
    assert w2.exp_key == ('absorbance', 'fluorescence', 'cd') and len(w2.spec_plot.panels) == len(w.spec_plot.panels)
    assert not w2.kind_boxes['fluorescence'].isChecked()
    assert w2.kinetics_wavelengths() == [450]
    w2.show_experiment('ir'); w2.show_experiment('absorbance')
    assert w2.axis_opts['spectra'].get('x') == 'UV title' and w2.kinetics_wavelengths() == [450]
    # a 0.12 session (a tab per kind, combined tabs) opens in the tab of its radiation
    w2.experiments_restore({'combos': [['absorbance', 'cd']], 'current': ['cd'], 'states': [{'key': ['ir'], 'axis': {'x': 'IR t'}}]})
    assert w2.exp_key == ('absorbance', 'fluorescence', 'cd')
    w2.show_experiment('ir'); assert w2.axis_opts['spectra'].get('x') == 'IR t'
    # show_kinds: only these
    w.show_kinds(('absorbance', 'cd')); w.redraw_now()
    assert w.exp_key == ('absorbance', 'fluorescence', 'cd') and w.exp_hidden == {'fluorescence'}
    w.close_all(); assert w.exp_tabs.count() == 0 and not w.exp_hidden
    w.close(); w2.close()


def _jdx(tmp_path, body, kind='INFRARED SPECTRUM', extra=''):
    p = tmp_path / 'a.jdx'
    p.write_text(f'##TITLE=Lupenone\n##JCAMP-DX=4.24\n##DATA TYPE={kind}\n##XUNITS=1/CM\n##YUNITS=TRANSMITTANCE\n##XFACTOR=1\n'
                 f'##YFACTOR=0.01\n##FIRSTX=4000\n##LASTX=3994\n##NPOINTS=7\n{extra}##XYDATA=(X++(Y..Y))\n{body}\n##END=\n', encoding='latin-1')
    return str(p)


def test_jcamp_plain_and_compressed(tmp_path):
    import cary_reader
    t = cary_reader.read(_jdx(tmp_path, '4000 100 90 80 70\n3996 60 50 40')).traces[0]
    assert t.kind == 'ir' and t.name == 'Lupenone' and np.allclose(t.y, [1, .9, .8, .7, .6, .5, .4]) and t.x[-1] == 3994
    t = cary_reader.read(_jdx(tmp_path, '4000 +100+90+80+70\n3996 +60+50+40')).traces[0]      # PAC
    assert np.allclose(t.y, [1, .9, .8, .7, .6, .5, .4])
    t = cary_reader.read(_jdx(tmp_path, '4000 A00I0H0G0\n3996 F0E0D0')).traces[0]             # SQZ
    assert np.allclose(t.y, [1, .9, .8, .7, .6, .5, .4])
    t = cary_reader.read(_jdx(tmp_path, '4000 A00j0j0j0\n3997 G0j0j0j0')).traces[0]           # DIF with its check value
    assert np.allclose(t.y, [1, .9, .8, .7, .6, .5, .4])
    t = cary_reader.read(_jdx(tmp_path, '4000 A00j0Tj0\n3997 G0j0j0j0')).traces[0]              # DUP
    assert np.allclose(t.y, [1, .9, .8, .7, .6, .5, .4])
    assert cary_reader.read(_jdx(tmp_path, '4000 1 2 3 4 5 6 7', 'RAMAN SPECTRUM')).traces[0].kind == 'raman'
    with pytest.raises(ValueError, match='NMR'):
        cary_reader.read(_jdx(tmp_path, '4000 1 2 3 4 5 6 7', 'NMR SPECTRUM'))
    with pytest.raises(ValueError, match='declared'):
        cary_reader.read(_jdx(tmp_path, '4000 1 2 3'))
    # several spectra in one file: the first too (the LINK's type is not theirs)
    p = tmp_path / 'link.jdx'
    block = '##TITLE=s{k}\n##DATA TYPE=INFRARED SPECTRUM\n##XUNITS=1/CM\n##YUNITS=ABSORBANCE\n##YFACTOR=1\n##FIRSTX=4000\n##LASTX=3998\n##NPOINTS=3\n##XYDATA=(X++(Y..Y))\n4000 1 2 3\n##END=\n'
    p.write_text('##TITLE=all\n##JCAMP-DX=5\n##DATA TYPE=LINK\n##BLOCKS=2\n' + block.format(k=1) + block.format(k=2) + '##END=\n', encoding='latin-1')
    assert [t.name for t in cary_reader.read(str(p)).traces] == ['s1', 's2']
    # x directly followed by a compressed y: not one number with an exponent (found on a real file)
    t = cary_reader.read(_jdx(tmp_path, '4000E00j0j0j0\n3997D70j0j0j0')).traces[0]
    assert len(t.y) == 7 and t.y[0] == pytest.approx(5.0) and t.y[1] == pytest.approx(4.9) and t.y[-1] == pytest.approx(4.4)
    t = cary_reader.read(_jdx(tmp_path, '4000 1.0E+2 9.0E+1 8.0E+1 7.0E+1\n3996 6.0E+1 5.0E+1 4.0E+1')).traces[0]
    assert np.allclose(t.y, [1, .9, .8, .7, .6, .5, .4])                        # real exponents still are


def _spc(exper=4, xtype=1, ytype=128, floats=True, nsub=1, xvals=False):
    import struct
    n = 50
    h = bytearray(512)
    h[0] = 128 if xvals else 0
    h[1], h[2] = 0x4B, exper
    h[3] = 0x80 if floats else 0x10
    struct.pack_into('<i', h, 4, n)
    struct.pack_into('<dd', h, 8, 4000.0, 400.0)
    struct.pack_into('<i', h, 24, nsub)
    h[28], h[29] = xtype, ytype
    out = bytes(h)
    x = np.linspace(4000, 400, n)
    if xvals:
        out += x.astype('<f4').tobytes()
    for k in range(nsub):
        y = 50.0 + k + 40 * np.exp(-((x - 1700) / 100) ** 2)
        sub = bytearray(32); sub[1] = 0x80 if floats else 0x10
        out += bytes(sub) + (y.astype('<f4').tobytes() if floats else np.round(y / 2.0 ** 16 * 2 ** 32).astype('<i4').tobytes())
    return out


def test_spc_files(tmp_path):
    import cary_reader
    p = tmp_path / 'a.spc'
    p.write_bytes(_spc()); t = cary_reader.read(str(p)).traces[0]
    assert t.kind == 'ir' and t.y_label == 'Transmittance' and t.x[0] == 4000 and 85 < t.y.max() < 90
    p.write_bytes(_spc(floats=False)); t2 = cary_reader.read(str(p)).traces[0]
    assert np.allclose(t.y, t2.y, atol=1e-3)
    p.write_bytes(_spc(exper=10, xtype=13, ytype=12)); t = cary_reader.read(str(p)).traces[0]
    assert t.kind == 'raman' and t.x_label.startswith('Raman shift')
    p.write_bytes(_spc(nsub=3)); assert len(cary_reader.read(str(p)).traces) == 3
    p.write_bytes(_spc(xvals=True)); assert abs(cary_reader.read(str(p)).traces[0].x[-1] - 400) < 1e-3
    q = bytearray(_spc()); q[1] = 0x4C; p.write_bytes(bytes(q))
    with pytest.raises(ValueError, match='version'):
        cary_reader.read(str(p))
    p.write_bytes(_spc(exper=0, xtype=9))                                       # mass spectra and NMR are said to be so
    with pytest.raises(ValueError, match='mass'):
        cary_reader.read(str(p))
    p.write_bytes(_spc(exper=0, xtype=10))
    with pytest.raises(ValueError, match='NMR'):
        cary_reader.read(str(p))
    # the old format: x as floats, the 32-bit values with their 16-bit words swapped (checked on real files)
    import struct
    old = bytearray(224); old[1] = 0x4D; old[16] = 1; old[17] = 128
    struct.pack_into('<h', old, 2, 16)
    struct.pack_into('<fff', old, 4, 3.0, 100.0, 300.0)
    vals = [100, -200, 300]
    data = b''.join(struct.pack('<HH', ((v * 65536) >> 16) & 0xFFFF, (v * 65536) & 0xFFFF) for v in vals)
    p.write_bytes(bytes(old) + bytes(32) + data)
    t = cary_reader.read(str(p)).traces[0]
    assert np.allclose(t.y, [100 * 65536 / 65536, -200, 300]) and t.x[-1] == 300 and t.kind == 'ir'


def test_xray_files(tmp_path):
    import cary_reader
    tt = np.arange(5.0, 15.0, 0.5)
    counts = (100 + 900 * np.exp(-((tt - 10) / 0.8) ** 2)).round()
    p = tmp_path / 'a.xrdml'
    p.write_text('<?xml version="1.0"?><xrdMeasurements xmlns="http://www.xrdml.com/XRDMeasurement/1.5"><sample><name>Bx</name></sample>'
                 '<xrdMeasurement><scan><dataPoints><positions axis="2Theta" unit="deg"><startPosition>5</startPosition>'
                 f'<endPosition>14.5</endPosition></positions><intensities unit="counts">{" ".join(map(str, counts))}</intensities>'
                 '</dataPoints></scan></xrdMeasurement></xrdMeasurements>', encoding='utf-8')
    t = cary_reader.read(str(p)).traces[0]
    assert t.kind == 'xrd' and t.name == 'Bx' and t.x_label == '2θ (°)' and t.x[-1] == 14.5 and t.y[10] == counts[10]
    p = tmp_path / 'a.ras'
    p.write_text('*RAS_DATA_START\n*FILE_COMMENT "Bx ras"\n*RAS_INT_START\n' + ''.join(f'{a} {b} 2\n' for a, b in zip(tt, counts))
                 + '*RAS_INT_END\n*RAS_DATA_END\n', encoding='latin-1')
    t = cary_reader.read(str(p)).traces[0]
    assert t.name == 'Bx ras' and t.y[10] == 2 * counts[10]                     # with its attenuation
    p = tmp_path / 'a.uxd'
    p.write_text('; comment\n_START=5\n_STEPSIZE=0.5\n' + ''.join(f'{b}\n' for b in counts), encoding='latin-1')
    t = cary_reader.read(str(p)).traces[0]
    assert t.x[1] == 5.5 and t.y[10] == counts[10]
    p = tmp_path / 'b.uxd'                                                      # several values a row, several scans
    p.write_text('_START=10\n_STEPSIZE=0.5\n_COUNTS\n4 81 144\n9 1\n_START=20\n_2THETACPS\n20 100\n20.25 64\n', encoding='latin-1')
    u = cary_reader.read(str(p)).traces
    assert len(u) == 2 and list(u[0].y) == [4, 81, 144, 9, 1] and u[0].x[-1] == 12 and list(u[1].x) == [20, 20.25]
    p = tmp_path / 'a.xy'
    p.write_text('# 2theta counts\n' + ''.join(f'{a} {b}\n' for a, b in zip(tt, counts)), encoding='latin-1')
    assert cary_reader.read(str(p)).traces[0].kind == 'xrd'
    p = tmp_path / 'b.csv'
    p.write_text('2Theta,Intensity\n' + ''.join(f'{a},{b}\n' for a, b in zip(tt, counts)), encoding='utf-8')
    assert cary_reader.read(str(p)).traces[0].kind == 'xrd'
    p = tmp_path / 'r.txt'
    p.write_text('Raman shift (cm-1)\tIntensity\n' + ''.join(f'{a}\t{b}\n' for a, b in zip(tt * 100, counts)), encoding='utf-8')
    assert cary_reader.read(str(p)).traces[0].kind == 'raman'


IR_REAL = 'C:/Users/alexa/Downloads/iv lupenona novo_01.csv'


@pytest.mark.skipif(not __import__('os').path.isfile(IR_REAL), reason='the lupenone file is not here')
def test_real_ir_file():
    import cary_reader
    t = cary_reader.read(IR_REAL).traces[0]
    assert t.kind == 'ir' and t.name.startswith('Lupenona_22') and t.y_label == 'Transmittance (%)' and len(t.x) == 5018
    assert t.x[0] == 4000.216 and t.y[0] == 99.36


def test_corrections_of_ir_raman_xray(app, tmp_path):
    import cary_reader
    import spectra
    import spectra_viewer
    # IR: %T <-> absorbance, ATR, the dips stay marked or become peaks
    x = np.arange(400.0, 4000.0, 2.0)
    a_true = 0.5 * np.exp(-((x - 1700) / 20) ** 2) + 0.2 * np.exp(-((x - 800) / 20) ** 2)
    t = cary_reader.Trace('ir', x, 100 * 10 ** (-a_true), [], {'Kind': 'ir', 'X Mode': 'Wavenumbers', 'Y Mode': 'Transmittance (%)'})
    O = spectra.Options
    xs, a = spectra.processed(t, O(ir_y='abs'))
    assert np.allclose(a, a_true, atol=1e-9) and spectra.y_label(t, O(ir_y='abs')) == 'Abs'
    _x, a2 = spectra.processed(t, O(ir_y='abs', atr=True))
    i, j = np.argmin(abs(x - 800)), np.argmin(abs(x - 1700))
    assert a2[i] == pytest.approx(0.2 * 0.8, rel=1e-3) and a2[j] == pytest.approx(0.5 * 1.7, rel=1e-3)
    assert 'ATR' in spectra.y_label(t, O(ir_y='abs', atr=True))
    _x, back = spectra.processed(t, O(atr=True))                                # stays in %T
    assert back.max() <= 100.001 and back[j] == pytest.approx(100 * 10 ** (-0.85), rel=1e-3)
    # backgrounds: a sloping or curved background goes, the band stays
    g = np.arange(100.0, 1100.0, 1.0)
    band = 50 * np.exp(-((g - 600) / 5) ** 2)
    curved = 0.00002 * (g - 300) ** 2 + 5
    r = cary_reader.Trace('r', g, band + curved, [], {'Kind': 'raman', 'X Mode': 'Raman shift (cm⁻¹)', 'Y Mode': 'Intensity (a.u.)'})
    for mode in ('rubber', 'als', 'snip'):
        _x, y = spectra.processed(r, O(background=mode, bg_width=60))
        k = np.argmin(abs(g - 600))
        assert y[k] == pytest.approx(50, abs=4), mode
        far = abs(g - 600) > 60
        assert np.abs(y[far]).mean() < 1.5, mode
    # T background keeps the top at 100 %
    sl = cary_reader.Trace('ir', x, 100 * 10 ** (-a_true) - 5 * (x / 4000), [], {'Kind': 'ir', 'X Mode': 'Wavenumbers', 'Y Mode': 'Transmittance (%)'})
    _x, y = spectra.processed(sl, O(background='rubber'))
    assert abs(np.median(y) - 100) < 0.5
    # spikes go; a real band of 7+ points stays
    rng = np.random.default_rng(0)
    noisy = band + rng.normal(0, 0.3, len(g))
    spiked = noisy.copy(); spiked[300] += 80; spiked[800:802] += 60
    clean = spectra.remove_spikes(spiked)
    assert abs(clean[300]) < 3 and abs(clean[800]) < 3 and clean[500] == pytest.approx(spiked[500], abs=1e-9)
    assert clean[np.argmin(abs(g - 600))] == pytest.approx(noisy[np.argmin(abs(g - 600))], abs=1e-9)
    # K-alpha-2: a doublet becomes one peak
    tt = np.arange(20.0, 50.0, 0.01)
    t1 = 40.0
    t2 = 2 * np.degrees(np.arcsin(np.sin(np.radians(t1 / 2)) * spectra.CU_KA2 / spectra.CU_KA1))
    doublet = 100 * np.exp(-((tt - t1) / 0.03) ** 2) + 50 * np.exp(-((tt - t2) / 0.03) ** 2)
    single = spectra.strip_ka2(tt, doublet)
    assert abs(single[np.argmin(abs(tt - t2))]) < 3 and single.max() == pytest.approx(100, abs=2)
    # the window: only on those tabs, and they reach the plot
    p = tmp_path / 'i.csv'
    p.write_text('Wavenumber [1/cm];Transmittance %;\n' + ''.join(f'{v:.0f};{u:.3f}\n'.replace('.', ',') for v, u in zip(x, t.y)), encoding='utf-8')
    w = spectra_viewer.MainWindow([str(p)])
    w.show(); app.processEvents(); w.redraw_now()
    assert w.corr_section.isVisibleTo(w.corr_section.parentWidget()) and w.ir_y.isEnabled() and not w.ka2_on.isEnabled()
    w.ir_y.setCurrentIndex(w.ir_y.findData('abs')); w.redraw_now()
    assert w.spec_plot.ax.get_ylabel() == 'Abs' and abs(w.peaks_table()[1][0][4] - 1700) < 3
    w.close()


def test_spa_y_codes(tmp_path):
    import struct
    import cary_reader
    n = 100
    head = bytearray(600)
    head[30:34] = b'name'
    def entry(i, key, pos, size=0):
        at = 288 + 16 * i
        head[at] = key
        struct.pack_into('<II', head, at + 2, pos, size)
    entry(0, 2, 400)
    entry(1, 3, 600, 4 * n)
    struct.pack_into('<I', head, 404, n)
    struct.pack_into('<ff', head, 416, 4000.0, 400.0)
    data = (np.linspace(1, 2, n)).astype('<f4').tobytes()
    p = tmp_path / 'a.spa'
    for code, label, kind in ((17, 'Abs', 'ir'), (11, 'Transmittance (%)', 'ir'), (31, 'Raman intensity', 'raman')):
        struct.pack_into('<I', head, 412, code)
        p.write_bytes(bytes(head) + data)
        t = cary_reader.read(str(p)).traces[0]
        assert t.y_label == label and t.kind == kind and t.name == 'name' and t.x[0] == 4000


def test_y_axis_follows_each_tab(app, tmp_path):
    """A tab with values around 100 must not freeze y for one with values around 100000 (it did: rounding the Y fields)."""
    import spectra_viewer
    a = tmp_path / 'a.csv'
    a.write_text('Wavenumber [1/cm];Transmittance %\n' + ''.join(f'{v};{90 + 9 * np.sin(v / 50):.3f}\n' for v in range(400, 4000, 4)), encoding='utf-8')
    b = tmp_path / 'b.xy'
    b.write_text(''.join(f'{v / 10} {1000 + 90000 * np.exp(-((v / 10 - 30) / 1) ** 2):.0f}\n' for v in range(100, 600)), encoding='latin-1')
    w = spectra_viewer.MainWindow([str(a), str(b)])
    w.show(); app.processEvents()
    for key, top in ((('ir',), 99), (('xrd',), 91000), (('ir',), 99), (('xrd',), 91000)):
        w.show_experiment(key); w.redraw_now(); app.processEvents(); w.redraw_now(); app.processEvents()
        assert w.spec_plot.ax.get_ylim()[1] >= top and w.spec_plot.ax.get_ylim()[1] < 3 * top, key
        assert w.auto_y.isChecked() and not (w.spec_plot.view or {}).get('y')
        cur = w.tree.currentItem()
        assert cur is not None and not cur.isHidden()
    assert w.peak_table.item(0, 5).text() == '30.0'                              # 2-theta with a decimal
    w.close()


def test_stacking_different_kinds_gives_a_panel_each(app, dsw_file, tmp_path):
    import spectra_viewer
    x, y = spectrum(peak=450, height=0.9)
    jw = tmp_path / 'cd.jws'
    jw.write_bytes(_jws_old_bytes(800, 200, [np.sin(np.linspace(0, 9, 601)), np.full(601, 300.0)]))
    w = spectra_viewer.MainWindow([dsw_file('a.DSW', [('abs', x, y, '9/21/2026 10:00:00 AM')]), str(jw)])
    w.show_kinds(('absorbance', 'cd'))
    w.layout_mode.setCurrentIndex(1); w.mode.setCurrentIndex(0); w.redraw_now()
    assert len(w.spec_plot.panels) == 1 and w.spec_plot.ax2 is not None          # one plot, two y axes: as chosen
    for layout in (0, 1):
        w.layout_mode.setCurrentIndex(layout); w.mode.setCurrentIndex(2); w.redraw_now()
        c = w.spec_plot
        assert len(c.panels) == 2 and not c.twins, layout
        assert c.panels[0].get_ylabel().startswith('Abs') and c.panels[1].get_ylabel().startswith('CD')
        assert c.panels[0].get_xlim() == c.panels[1].get_xlim()                  # on one wavelength axis
    w.close()


def test_title_box_and_legend_editor(app, dsw_file, tmp_path, monkeypatch):
    import graph_tools
    import spectra_viewer
    from types import SimpleNamespace as NS
    x, y = spectrum(peak=450, height=0.9)
    jw = tmp_path / 'cd.jws'
    jw.write_bytes(_jws_old_bytes(800, 200, [np.sin(np.linspace(0, 9, 601)), np.full(601, 300.0)]))
    w = spectra_viewer.MainWindow([dsw_file('a.DSW', [('abs', x, y, '9/21/2026 10:00:00 AM')]), str(jw)])
    w.show_kinds(('absorbance', 'cd')); w.mode.setCurrentIndex(2); w.redraw_now()
    w.plot_title.setText('B2Beet, pH 5'); w.title_typed(); w.font_label.setValue(14); w.redraw_now()
    assert w.spec_plot.panels[0].get_title() == 'B2Beet, pH 5' and w.spec_plot.panels[0].title.get_size() == 15
    # kept when a kind is left out
    w.show_kinds(('cd',)); w.redraw_now()
    assert w.plot_title.text() == 'B2Beet, pH 5' and w.spec_plot.ax.get_title() == 'B2Beet, pH 5'
    w.show_kinds(('absorbance', 'cd')); w.redraw_now()
    # the legend of both panels can be renamed
    labels = [lab for ax in w.spec_plot.panels for lab in ax.get_legend_handles_labels()[1]]
    d = graph_tools.LegendDialog(w, 'spectra', labels)
    d.table.item(0, 1).setText('UV-vis, pH 5'); d.table.item(1, 1).setText('CD, pH 5'); d.apply(); w.redraw_now()
    shown = [t.get_text() for ax in w.spec_plot.panels for t in ax.get_legend().get_texts()]
    assert shown == ['UV-vis, pH 5', 'CD, pH 5']
    # a double-click on the legend opens the editor, and leaves the zoom alone
    opened = []
    monkeypatch.setattr(w, 'open_legend', lambda *a: opened.append(a))
    c = w.spec_plot; c.draw()
    bb = c.panels[0].get_legend().get_window_extent()
    assert w._edit_at('spectra', c, 0, NS(x=bb.x0 + 2, y=bb.y0 + 2)) is True and opened
    w.plot_title.setText(''); w.title_typed(); w.redraw_now()
    assert c.panels[0].get_title() == ''
    w.close()


def test_second_graph_has_its_own_y(app, dsw_file, tmp_path):
    import graph_tools
    import spectra_viewer
    from types import SimpleNamespace as NS
    x, y = spectrum(peak=450, height=0.9)
    jw = tmp_path / 'cd.jws'
    jw.write_bytes(_jws_old_bytes(800, 200, [20 * np.sin(np.linspace(0, 9, 601)), np.full(601, 300.0)]))
    w = spectra_viewer.MainWindow([dsw_file('a.DSW', [('abs', x, y, '9/21/2026 10:00:00 AM')]), str(jw)])
    w.show_kinds(('absorbance', 'cd')); w.mode.setCurrentIndex(2); w.show(); app.processEvents(); w.redraw_now()
    c = w.spec_plot
    top = c.panels[0].get_ylim()
    d = graph_tools.AxisDialog(w, 'spectra', c, panel=1)
    assert d.panel.count() == 2 and d.panel.currentData() == 1 and d.yt.placeholderText().startswith('CD')
    d.yt.setText('Δε'); d.y0.setText('-50'); d.y1.setText('50'); d.ys.setText('25'); d.revy.setChecked(True); d.apply(); w.redraw_now()
    a, b = c.panels
    assert b.get_ylabel() == 'Δε' and sorted(b.get_ylim()) == [-50, 50] and b.yaxis_inverted()
    assert abs(b.get_yticks()[1] - b.get_yticks()[0]) == 25
    assert a.get_ylabel().startswith('Abs') and a.get_ylim() == pytest.approx(top) and not a.yaxis_inverted()   # the first untouched
    # switching graph in the dialog keeps what was typed for the other
    d = graph_tools.AxisDialog(w, 'spectra', c)
    d.yt.setText('Absorbance'); d.panel.setCurrentIndex(1)
    assert d.yt.text() == 'Δε'
    d.panel.setCurrentIndex(0); assert d.yt.text() == 'Absorbance'
    d.apply(); w.redraw_now()
    assert a.figure is c.fig and c.panels[0].get_ylabel() == 'Absorbance' and c.panels[1].get_ylabel() == 'Δε'
    # two graphs: a Y slider each, left the top one, right the bottom one, each leaving the other alone
    assert w.ax_y2.isVisibleTo(w) and not w.ax_panel.isVisibleTo(w)
    assert w.ax_y.label.text().startswith('Absorbance') and w.ax_y2.label.text().startswith('Δε')
    before = c.panels[0].get_ylim()
    w.ax_y2.slider.setValues(-10, 10, emit=True)
    assert sorted(c.panels[1].get_ylim()) == [-10, 10] and c.panels[0].get_ylim() == before and c.panels[1].yaxis_inverted()
    w.ax_y.slider.setValues(0.1, 0.5, emit=True)
    assert sorted(c.panels[0].get_ylim()) == pytest.approx([0.1, 0.5]) and sorted(c.panels[1].get_ylim()) == [-10, 10]
    assert not w.auto_y.isChecked()
    w.redraw_now()                                                               # kept on a redraw
    assert sorted(c.panels[1].get_ylim()) == [-10, 10] and sorted(w.ax_y2.slider.values()) == pytest.approx([-10, 10])
    w.auto_y.setChecked(True); w.redraw_now()
    assert (w.spec_plot.view or {}).get('y') in (None, {})
    # one graph: the right slider goes
    w.show_kinds(('cd',)); w.redraw_now()
    assert not w.ax_y2.isVisibleTo(w)
    w.show_kinds(('absorbance', 'cd')); w.redraw_now()
    c = w.spec_plot
    # a double-click beside a graph opens that graph
    c.draw()
    bb = c.panels[1].get_window_extent()
    assert w.panel_at(c, NS(y=(bb.y0 + bb.y1) / 2)) == 1
    bb = c.panels[0].get_window_extent()
    assert w.panel_at(c, NS(y=(bb.y0 + bb.y1) / 2)) == 0
    w.close()


def _pe_sp_bytes(first, last, y, x_label='cm-1', y_label='%T', alias='sample.sp'):
    import struct
    def member(bid, body):
        return struct.pack('<hi', bid, len(body)) + body
    def text(t):
        return struct.pack('<HH', 29987, len(t)) + t.encode('latin-1')
    y = np.asarray(y, '<f8')
    body = (member(-29838, struct.pack('<H', 29981) + struct.pack('<dd', first, last)) +
            member(-29835, struct.pack('<Hi', 29995, len(y))) + member(-29833, text(x_label)) + member(-29832, text(y_label)) +
            member(-29823, text(alias)) + member(-29828, struct.pack('<HI', 29974, y.nbytes) + y.tobytes()))
    head = b'PEPE2D constant interval DataSet file'.ljust(44, b'\0')
    return head + struct.pack('<hi', 120, len(body)) + body


def test_perkinelmer_sp_and_asc(app, tmp_path):
    import cary_reader
    import spectra_viewer
    y = 60 - 40 * np.exp(-((np.linspace(4000, 400, 1801) - 1700) / 15) ** 2)
    p = tmp_path / 'KBr_1.sp'
    p.write_bytes(_pe_sp_bytes(4000, 400, y))
    t = cary_reader.read(str(p)).traces[0]
    assert t.kind == 'ir' and t.name == 'sample' and t.y_label == 'Transmittance (%)' and t.x[0] == 4000 and t.x[-1] == 400
    assert np.allclose(t.y, y)
    p.write_bytes(_pe_sp_bytes(800, 200, np.linspace(0, 1, 601), 'nm', 'A'))
    assert cary_reader.read(str(p)).traces[0].kind == 'absorbance'
    q = tmp_path / 'KBr_1.asc'
    q.write_text('PE IR       SPECTRUM    SPECTRUM    ASCII       PEDS        1.60\nheader\n#HDR\n-1\n#GR\nCM-1\n%T\n1\n0\n4000\n-2\n3\n8\n60\n20\n#DATA\n'
                 '4000.000000\t60.0 \n3998.000000\t55.0 \n3996.000000\t20.0 \n', encoding='latin-1')
    a = cary_reader.read(str(q)).traces[0]
    assert a.kind == 'ir' and list(a.y) == [60, 55, 20] and a.y_label == 'Transmittance (%)'
    other = tmp_path / 'other.asc'
    other.write_text('1 2\n3 4\n5 6\n', encoding='latin-1')
    with pytest.raises(ValueError):
        cary_reader.read(str(other))
    with pytest.raises(ValueError, match='PerkinElmer'):
        (tmp_path / 'bad.sp').write_bytes(b'PEPE' + bytes(100))
        cary_reader.read(str(tmp_path / 'bad.sp'))
    # a folder: the .sp, not also its .asc export
    p.write_bytes(_pe_sp_bytes(4000, 400, y))
    assert [os.path.basename(f) for f in spectra_viewer.folder_files(str(tmp_path))] == ['bad.sp', 'KBr_1.sp', 'other.asc']


PE_REAL = 'C:/Users/alexa/Desktop/OS2022DEZ(12)123'


@pytest.mark.skipif(not os.path.isdir(PE_REAL), reason='the PerkinElmer folder is not here')
def test_real_perkinelmer_files_match_their_exports():
    import glob
    import cary_reader
    for sp in glob.glob(PE_REAL + '/*.sp'):
        a, b = cary_reader.read(sp).traces[0], cary_reader.read(sp[:-3] + '.asc').traces[0]
        assert a.kind == b.kind == 'ir' and np.allclose(a.x, b.x) and np.allclose(a.y, b.y, atol=1e-5), sp


def test_derivative_labels_follow_the_x_axis():
    import cary_reader
    import spectra
    O = spectra.Options
    for kind, info, want in (('ir', {'Kind': 'ir', 'Y Mode': 'Abs'}, 'd²Abs/dν̃² (cm²)'),
                             ('xrd', {'Kind': 'xrd', 'Y Mode': 'Intensity (counts)'}, 'd²Intensity/d2θ² (counts °⁻²)'),
                             ('absorbance', {'Y Mode': 'Abs'}, 'd²Abs/dλ² (nm⁻²)')):
        t = cary_reader.Trace('t', np.arange(10.0), np.arange(10.0), [], info)
        assert spectra.y_label(t, O(deriv=2)) == want, kind


def test_epsilon_at_one_wavelength_gives_the_others(app, dsw_file):
    import spectra_viewer
    x = np.arange(300, 701, 1.0)
    files = []
    for k, t in enumerate((0, 10, 20)):
        y = (1.0 - 0.3 * k) * (0.8 * np.exp(-((x - 500) / 30) ** 2) + 0.4 * np.exp(-((x - 420) / 30) ** 2))
        files.append(dsw_file(f'r_{t}min.DSW', [('abs', x, y, '9/21/2026 10:00:00 AM')]))
    w = spectra_viewer.MainWindow(files)
    w.tabs.setCurrentIndex(1); w.k_wls.setValue([[500, 58000], [420, None]]); w.k_conc.setChecked(True); w.redraw_now()
    e420 = w.k_wls.derived_at(420)
    assert e420 == pytest.approx(58000 * 0.4 / 0.8, rel=0.02)                   # from A(420)/A(500) of the first spectrum
    assert w.k_wls.value() == [[500, 58000], [420, None]]                       # (worked out, so not saved as typed)
    lines = {ln.get_label(): ln.get_ydata() for ln in w.kin_plot.ax.lines}
    assert np.allclose(lines['420 nm'], lines['500 nm'], rtol=0.02)              # one concentration at both
    # typing over it: that ε is used
    it = w.k_wls.table.item(1, 1); it.setText('10000'); w.redraw_now()
    assert w.k_wls.value() == [[500, 58000], [420, 10000]] and w.k_wls.derived_at(420) is None
    w.close()


def test_broken_files_noted_under_the_list(app, dsw_file, tmp_path, monkeypatch):
    import spectra_viewer
    from PyQt6 import QtWidgets
    monkeypatch.setattr(QtWidgets.QMessageBox, 'warning', lambda *a, **k: pytest.fail('no window for broken files'))
    empty = tmp_path / 'r_50min.DSW'                                            # as the Cary 50 left one: a header, no scan
    empty.write_bytes(b'\x11Varian UV-VIS-NIR'.ljust(62, b'\0') + b'r\x05\0\0')
    w = spectra_viewer.MainWindow([dsw_file('r_45min.DSW'), str(empty)])
    assert len(w.files) == 1 and w.broken_row.isVisibleTo(w)
    assert 'r_50min.DSW' in w.broken_note.text() and 'empty' in w.broken_note.text()
    w.close_all(); assert not w.broken_row.isVisibleTo(w)
    w.close()


def test_replicates_averaged_and_clock_check(app, dsw_file):
    import spectra
    import spectra_viewer
    x = np.arange(300, 701, 1.0)
    files = []
    for name, h, clock in (('r_0min', 1.0, '10:00:00'), ('r_10min', 0.8, '10:10:00'), ('r_20min1', 0.62, '10:20:00'),
                           ('r_20_min2', 0.58, '10:21:00'), ('r_30min', 0.5, '10:52:00')):   # 30 min: collected at 52
        y = h * np.exp(-((x - 500) / 30) ** 2)
        files.append(dsw_file(f'{name}.DSW', [('s', x, y, f'9/21/2026 {clock} AM')]))
    w = spectra_viewer.MainWindow(files)
    w.tabs.setCurrentIndex(1); w.k_wls.setValue([[500, None]]); w.redraw_now()
    lab, col, t, a = w._kin_series[0]
    assert list(t) == [0, 10, 20, 30] and a[2] == pytest.approx(0.60, abs=1e-3)
    bars = [c for c in w.kin_plot.ax.containers]
    assert bars                                                                 # the replicate's error bar
    assert 'replicates' in w.k_note.text() and 'r_30min.DSW says 30 min' in w.k_note.text()
    w.k_avg.setChecked(False); w.redraw_now()
    assert len(w._kin_series[0][2]) == 5
    xs, m, sd, n = spectra.average_replicates([1, 2, 2, 3], [1.0, 2.0, 4.0, 5.0])
    assert list(xs) == [1, 2, 3] and m[1] == 3 and sd[1] == pytest.approx(np.sqrt(2)) and list(n) == [1, 2, 1]
    w.close()


def test_eps_reference_cd_units_energy_axis_stokes_journal(app, dsw_file, fbsw_file, tmp_path):
    import graph_tools
    import spectra
    import spectra_viewer
    from conftest import emission
    x = np.arange(300, 701, 1.0)
    std = dsw_file('standard.DSW', [('pure', x, 0.5 * np.exp(-((x - 500) / 30) ** 2) + 0.25 * np.exp(-((x - 420) / 30) ** 2),
                                     '9/21/2026 9:00:00 AM')])
    run = [dsw_file(f'r_{t}min.DSW', [('s', x, (1 - 0.3 * k) * np.exp(-((x - 500) / 30) ** 2), '9/21/2026 10:00:00 AM')])
           for k, t in enumerate((0, 10, 20))]
    w = spectra_viewer.MainWindow([std] + run)
    w.tabs.setCurrentIndex(1); w.k_wls.setValue([[500, 58000], [420, None]]); w.redraw_now()
    assert w.k_wls.derived_at(420) == pytest.approx(0, abs=50)                 # the run's first spectrum: no 420 band
    pure = w.files[0].traces[0]
    w.set_eps_reference(pure); w.redraw_now()
    assert w.k_wls.derived_at(420) == pytest.approx(58000 * 0.25 / 0.5, rel=0.02)
    # an energy axis on top of UV-vis
    w.tabs.setCurrentIndex(0); w.top_axis.setCurrentIndex(w.top_axis.findData('ev')); w.redraw_now()
    tops = w.spec_plot.ax.child_axes
    assert tops and tops[0].get_xlabel() == 'Energy (eV)'
    lo, hi = w.spec_plot.ax.get_xlim()
    w.spec_plot.draw()
    ticks = [float(t.get_text().replace('−', '-')) for t in tops[0].get_xticklabels() if t.get_text()]
    assert {2.0, 2.5, 3.0, 3.5, 4.0} <= set(ticks)                             # eV of 300-700 nm (1.77-4.13)
    assert tops[0]._functions[0](np.array([500.0]))[0] == pytest.approx(2.4797, abs=1e-3)
    # one-click journal figure
    p = tmp_path / 'fig.pdf'
    import figure_dialog
    wmm, hmm = figure_dialog.quick_save(w, 'single', str(p))
    assert p.stat().st_size > 1000 and wmm == 82.5
    w.close()
    # CD as Δε and [θ]
    jw = tmp_path / 'cd.jws'
    jw.write_bytes(_jws_old_bytes(800, 200, [10 * np.ones(601), np.full(601, 300.0)]))
    w = spectra_viewer.MainWindow([str(jw)]); w.redraw_now()
    cd = next(t for t in w.all_traces() if t.kind == 'cd')
    w.cd_unit.setCurrentIndex(w.cd_unit.findData('de')); w.cd_conc.setValue(50); w.cd_path.setValue(0.1); w.redraw_now()
    o = w.options()
    assert spectra.y_label(cd, o).startswith('Δε')
    assert np.nanmedian(spectra.processed(cd, o)[1]) == pytest.approx(10 / (32982 * 50e-6 * 0.1), rel=1e-3)
    o2 = spectra.Options(**{**o.__dict__, 'cd_unit': 'theta'})
    assert np.nanmedian(spectra.processed(cd, o2)[1]) == pytest.approx(10 / (10 * 50e-6 * 0.1), rel=1e-3)
    assert w.spec_plot.ax.get_ylabel().startswith('Δε')
    w.cd_unit.setCurrentIndex(0); w.close()
    # Stokes shift: absorption 450, emission 570
    w = spectra_viewer.MainWindow([dsw_file('dye_pH7_abs.DSW'), fbsw_file('dye_pH7_Ex445.FBSW')])
    d = graph_tools.StokesDialog(w)
    r = d.rows()[0]
    assert float(r[1]) == pytest.approx(570, abs=1) and float(r[3]) == pytest.approx(450, abs=1)
    assert float(r[4]) == pytest.approx(120, abs=2) and float(r[5]) == pytest.approx(1e7 / 450 - 1e7 / 570, rel=0.01)
    d.table.item(0, 3).setText('460')                                          # typed over
    assert float(d.rows()[0][4]) == pytest.approx(110, abs=1.5)
    assert spectra.stokes_shift(450, 570)[2] == pytest.approx(1239.84193 / 450 - 1239.84193 / 570)
    d.close(); w.close()
