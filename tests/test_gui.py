import os

import numpy as np
import fitting
import pytest

from conftest import spectrum

QtWidgets = pytest.importorskip('PyQt6.QtWidgets')


@pytest.fixture(scope='module')
def app():
    import theme
    return QtWidgets.QApplication.instance() or theme.make_app(['test'], 'Xpectra test')


def test_open_draw_kinetics_export(app, dsw_file, tmp_path, monkeypatch):
    import spectra_viewer
    paths = [dsw_file(f'run_t{m}min.DSW', [('s', *spectrum(height=h), '9/21/2026 10:00:00 AM')])
             for m, h in ((0, 1.0), (10, 0.8))]
    multi = dsw_file('pair.DSW', [('a', *spectrum(400), '9/21/2026 10:00:00 AM'),
                                  ('b', *spectrum(500), '9/21/2026 10:05:00 AM')])
    w = spectra_viewer.MainWindow(paths + [multi])
    w.redraw_now()
    assert len(w.all_traces()) == 4
    assert w.peak_table.rowCount() == 4
    assert w.peak_table.item(0, 1).text() == 'UV-vis'
    assert float(w.peak_table.item(0, 2).text()) == pytest.approx(450, abs=1.1)
    w.set_cursor(450.0); w.redraw_now()
    assert float(w.peak_table.item(0, 4).text()) == pytest.approx(1.002, abs=0.01)
    w.mode.setCurrentIndex(2); w.redraw_now()                # stack
    lines = [l for l in w.spec_plot.ax.get_lines() if l.get_label().startswith('run_t')]
    assert lines[1].get_ydata().min() > lines[0].get_ydata().max() * 0.9      # each on its own level

    w.k_wls.setText('450'); w.tabs.setCurrentIndex(1); w.redraw_now()
    assert w.kin_table.rowCount() == 4                        # the pair has no time in its name: listed, not plotted
    assert w.kin_table.item(0, 4).text() == '0.00' and w.kin_table.item(1, 4).text() == '10.00'

    out = tmp_path / 'k.csv'
    monkeypatch.setattr(w, '_ask_save', lambda *a: str(out))
    w.export_csv()
    assert out.read_text().splitlines()[0].startswith('Series,File,Spectrum,Collected,Time (min),A 450 nm')
    fig = tmp_path / 'k.png'
    monkeypatch.setattr(w, '_ask_save', lambda *a: str(fig))
    w.save_figure()
    assert fig.stat().st_size > 1000

    w.tabs.setCurrentIndex(0)
    w.tree.setCurrentItem(w.tree.topLevelItem(2))
    w.close_selected(); w.redraw_now()
    assert len(w.all_traces()) == 2
    w.close()


def test_kinetics_table_file(app, tmp_path):
    import spectra_viewer
    p = tmp_path / 'cinetica_absorbancia_maxima.csv'
    p.write_text('tempo_min,abs_maxima,lambda_maximo_nm\n0.0,0.90,442.0\n10.0,0.87,444.0\n20.0,0.83,446.0\n')
    w = spectra_viewer.MainWindow([str(p)])
    w.redraw_now()
    assert w.tabs.currentIndex() == 1                         # a table opens on the Kinetics tab
    assert [c.name for c in w.table_columns()] == ['abs_maxima', 'lambda_maximo_nm']
    assert w.kin_plot.ax2 is not None                         # the nm column on its own axis
    assert w.kin_table.rowCount() == 6 and w.kin_table.item(1, 4).text() == '10.00'
    assert w.all_traces() == []
    w.tree.setCurrentItem(w.tree.topLevelItem(0).child(1))
    assert 'nm axis' in w.details.toPlainText()
    w.close()


def test_uv_and_fluorescence_together(app, dsw_file, fbsw_file):
    import spectra_viewer
    w = spectra_viewer.MainWindow([dsw_file(), fbsw_file()])
    assert w.exp_tabs.count() == 1 and w.exp_key == ('absorbance', 'fluorescence', 'cd')   # both in the UV-vis tab
    w.redraw_now()
    assert sorted(t.kind for t in w.all_traces()) == ['absorbance', 'fluorescence']
    assert len(w.spec_plot.panels) == 2                       # UV-vis above, fluorescence below, one wavelength axis
    assert w.spec_plot.panels[1].get_ylabel().startswith('Intensity')
    assert [w.peak_table.item(r, 1).text() for r in range(2)] == ['UV-vis', 'Fluor. emission, Ex 445 nm']
    w.layout_mode.setCurrentIndex(1); w.redraw_now()          # one plot: fluorescence on a right-hand axis
    assert len(w.spec_plot.panels) == 1 and w.spec_plot.ax2 is not None
    w.mode.setCurrentIndex(1); w.redraw_now()                 # normalised: one scale, no second axis
    assert w.spec_plot.ax2 is None
    w.close()


def test_main_block_is_last():
    """Run as a program, spectra_viewer.py starts main() at its `if __name__ == '__main__'` block: anything defined after
    it does not exist yet while the window draws (a NameError in the installed program, not in these tests)."""
    import ast
    import spectra_viewer
    tree = ast.parse(open(spectra_viewer.__file__, encoding='utf-8').read())
    last = tree.body[-1]
    assert isinstance(last, ast.If) and ast.unparse(last.test) == "__name__ == '__main__'"


def test_kinetics_fit_map_and_exports(app, dsw_file, tmp_path, monkeypatch):
    import spectra_viewer
    paths = [dsw_file(f'run_t{m}min.DSW', [('s', *spectrum(height=0.9 * np.exp(-0.01 * m) + 0.05), '9/21/2026 10:00:00 AM')])
             for m in range(0, 200, 20)]
    w = spectra_viewer.MainWindow(paths)
    assert not hasattr(w, 'side')                                          # no kinetics analysis on the Spectra tab
    w.k_fit.set_state((True, 'exp1', '', '')); w.k_fit.group.push(w.k_fit)
    assert w.map_tab.side.fit.state()[0]                                   # one fit setting for Kinetics and Map
    w.set_cursor(450.0); w.redraw_now()
    w._cursor_to_kinetics(); w.redraw_now()                                # "Use in kinetics": the Kinetics tab
    assert w.tabs.currentIndex() == 1 and w.k_wls.text() == '450'
    (label, r), = w._kin_fits
    assert r.params['k'][0] == pytest.approx(0.01, rel=0.02)
    assert 'k = 0.0100' in w.k_results.text()
    w.tabs.setCurrentIndex(0)
    w.deriv.setCurrentIndex(2); w.redraw_now()                             # 2nd derivative: bands are minima
    assert w.peak_table.item(0, 5).text() == '450'
    w.deriv.setCurrentIndex(0)
    w.tabs.setCurrentIndex(2); w.redraw_now()
    m = w.map_tab
    assert len(m.values) == 10 and m.sel_wl == pytest.approx(450, abs=1)    # starts at the λ cursor
    m._key('up'); assert m.sel_row == 1
    m._clicked(0, 500.0, 120.0); assert m.sel_row == 6 and m.sel_wl == 500
    assert 'Time (min) = 120' in m.info.text()
    out = tmp_path / 'map.csv'
    monkeypatch.setattr(w, '_ask_save', lambda *a: str(out))
    w.export_csv()
    assert out.read_text().splitlines()[0].startswith('Time (min),')
    fits = tmp_path / 'fits.csv'
    monkeypatch.setattr(w, '_ask_save', lambda *a: str(fits))
    w.export_fits()
    assert 'First order (exponential)' in fits.read_text()
    w.close()


def test_sliders_and_empty_kinetics(app, dsw_file):
    import spectra_viewer
    paths = [dsw_file(f'run_t{m}min.DSW', [('s', *spectrum(height=0.9 - 0.004 * m), '9/21/2026 10:00:00 AM')])
             for m in range(0, 100, 20)]
    w = spectra_viewer.MainWindow(paths)
    w.redraw_now()
    ax = w.spec_plot.ax
    w.ax_x.changed.emit(400.0, 500.0)                                   # the wavelength range slider
    assert ax.get_xlim() == pytest.approx((400, 500))
    w.ax_y.slider.setValues(0.0, 0.5, emit=True)                         # the absorbance range slider
    assert ax.get_ylim() == pytest.approx((0, 0.5)) and not w.auto_y.isChecked()
    w.redraw_now()                                                       # a redraw keeps both
    assert w.spec_plot.ax.get_xlim() == pytest.approx((400, 500)) and w.spec_plot.ax.get_ylim() == pytest.approx((0, 0.5))
    w.auto_y.setChecked(True); w.redraw_now()
    assert w.spec_plot.ax.get_ylim()[1] == pytest.approx(0.9, abs=0.1)
    w.cursor_slider.setValue(900); w.redraw_now()                        # the λ slider: 0.5 nm steps
    assert w.cursor_wl == 450.0 and w.cursor_spin.value() == 450.0
    w.tabs.setCurrentIndex(1); w.redraw_now()                            # Kinetics: empty until a wavelength is given
    assert w.k_wls.text() == '' and w.kin_table.rowCount() == 0
    assert 'Choose a wavelength' in ' '.join(t.get_text() for t in w.kin_plot.ax.texts)
    w.k_wls.setText('450'); w.redraw_now()
    assert w.kin_table.rowCount() == 5
    w.k_lo.setText('20'); w.k_hi.setText('60'); w.redraw_now()          # only x from 20 to 60
    assert [w.kin_table.item(r, 4).text() for r in range(w.kin_table.rowCount())] == ['20.00', '40.00', '60.00']
    w.tabs.setCurrentIndex(2); w.redraw_now()
    m = w.map_tab
    m.row_slider.setValue(3); assert m.sel_row == 3 and 'Time (min) 60' in m.row_label.text()
    m.wl_slider.setValue(int(np.argmin(np.abs(m.grid - 500)))); assert m.sel_wl == pytest.approx(500, abs=1)
    w.close()


def test_many_scans_drawn_as_one_collection(app, dsw_file):
    import spectra_viewer
    traces = [(f'Sample1_{k}', *spectrum(height=0.9 - 0.01 * k), '3/4/2026 12:25:33 PM') for k in range(1, 61)]
    w = spectra_viewer.MainWindow([dsw_file('run.DSW', traces)])
    w.redraw_now()
    ax = w.spec_plot.ax
    (lc,) = [c for c in ax.collections if isinstance(c, spectra_viewer.LineCollection)]
    assert len(lc.get_segments()) == 60 and not [l for l in ax.lines if not l.get_label().startswith('_')]
    assert ax.get_xlim() == pytest.approx((199.95, 800.07), abs=0.01)     # exactly the file's wavelengths
    assert (w.ax_x.lo.value(), w.ax_x.hi.value()) == pytest.approx((199.95, 800.07), abs=0.06)
    assert ax.get_ylim()[1] == pytest.approx(0.9, abs=0.1)
    assert w.peak_table.rowCount() == 60
    w.close()


def test_kinetics_run_separated_by_cell(app, tmp_path, monkeypatch):
    import spectra_viewer
    from test_reader import _bsk
    w = spectra_viewer.MainWindow([_bsk(tmp_path)])
    w.redraw_now()
    top = w.tree.topLevelItem(0)
    assert [top.child(k).text(0) for k in range(top.childCount())] == [
        'Sample1   (4 scans, 0–15 min)', 'Sample2   (4 scans, 0–15 min)', 'Baselines   (1)', 'Time traces   (1)']
    s1 = [w.colors[id(top.child(0).child(k).data(0, spectra_viewer.ROLE_TRACE))] for k in range(4)]
    assert len(set(s1)) == 4                                   # each scan of a cell its own shade (by time)
    top.child(1).setCheckState(0, spectra_viewer.QtCore.Qt.CheckState.Unchecked)   # untick a whole cell
    w.redraw_now()
    assert {t.name.split('_')[0] for t in w.all_traces()} == {'Sample1'}
    top.child(1).setCheckState(0, spectra_viewer.QtCore.Qt.CheckState.Checked)
    w.layout_mode.setCurrentIndex(2); w.redraw_now()            # Panel per series
    assert len(w.spec_plot.panels) == 2
    monkeypatch.setattr(spectra_viewer.QtWidgets.QFileDialog, 'getExistingDirectory', lambda *a: str(tmp_path))
    w.export_series()
    assert (tmp_path / 'run_Sample1.csv').exists() and (tmp_path / 'run_Sample2.csv').exists()
    w.close()


def test_kinetics_concentration_fit_table_and_arrhenius(app, dsw_file):
    import spectra_viewer
    from arrhenius_dialog import ArrheniusDialog, temperature_in
    paths = [dsw_file(f'run_t{m}min.DSW', [('s', *spectrum(height=0.9 * np.exp(-0.01 * m) + 0.05), '9/21/2026 10:00:00 AM')])
             for m in range(0, 200, 20)]
    w = spectra_viewer.MainWindow(paths)
    w.tabs.setCurrentIndex(1); w.k_wls.setText('450')
    w.k_conc.setChecked(True); w.k_wls.setValue([[450, 50000]]); w.k_path.setValue(1.0)
    w.k_fit.set_state((True, 'exp1', '', '', '')); w.k_fit.group.push(w.k_fit); w.redraw_now()
    assert len(w.kin_plot.panels) == 2                                       # the fit and its residuals
    (label, r), = w._kin_fits
    assert r.params['A'][0] == pytest.approx(0.9 / 50000 * 1e6, rel=0.02)    # µM: A / (ε l)
    assert w.kin_plot.ax.get_ylabel() == 'Concentration (µM)'
    assert w.k_fit_table.rowCount() == 1 and w.k_fit_table.horizontalHeaderItem(3).text() == 'A'
    assert temperature_in('cell 40C') == 40 and temperature_in('T_313K') == pytest.approx(39.85)
    T = np.array([15, 25, 35, 45.0])
    fits = [(f'{t:g} °C', fitting.FitResult('exp1', params={'A': (1, 0), 'k': (1e11 * np.exp(-75e3 / (8.314462618 * (t + 273.15))), 0),
                                                              'C': (0, 0)})) for t in T]
    d = ArrheniusDialog(fits, 'min')
    assert 'Ea (kJ/mol) = 75' in d.results.text()
    d.close(); w.close()


def test_difference_spectra_isosbestic_and_dialogs(app, dsw_file):
    import spectra_viewer
    from analysis_dialogs import BandsDialog, SVDDialog
    traces = [(f'Sample1_{k}', *spectrum(height=0.9 - 0.1 * k), '3/4/2026 12:25:33 PM') for k in range(4)]
    w = spectra_viewer.MainWindow([dsw_file('run.DSW', traces)])
    w.diff_mode.setCurrentIndex(w.diff_mode.findData('first')); w.redraw_now()
    ys = [l.get_ydata() for l in w.spec_plot.ax.lines if not l.get_label().startswith('_')]
    assert np.nanmax(np.abs(ys[0])) == pytest.approx(0, abs=1e-9)          # the first minus itself
    assert w.spec_plot.ax.get_ylabel().startswith('Δ')
    w.diff_mode.setCurrentIndex(0); w.iso_on.setChecked(True); w.redraw_now()
    assert hasattr(w, '_isosbestic')
    x, y = spectra_viewer.spectra.processed(w.all_traces()[0], w.options())
    d = BandsDialog('s', x, y, 300, 700, 'Abs', w); d.close()
    grid = np.arange(300, 701, 2.0)
    d = SVDDialog('m', np.arange(5.0), grid, np.array([np.exp(-((grid - 450) / 40) ** 2) * (1 - 0.1 * k) for k in range(5)]),
                  'Time', '', w); d.close()
    w.close()


def test_eem_pka_and_quantum_yield_windows(app, dsw_file, tmp_path):
    import conftest
    import spectra_viewer
    from analysis_dialogs import PkaDialog
    from qy_dialog import QuantumYieldDialog, STANDARD
    paths = []
    for ex in (400, 445, 490):                         # one sample at three excitations: an EEM
        params = [(k, f'{ex:.2f}' if k == 'Ex. Wavelength (nm)' else v) for k, v in conftest.FLUOR_PARAMS]
        p = tmp_path / f'sampleA_Ex{ex}.FBSW'
        p.write_bytes(conftest.make_dsw([('sampleA', *conftest.emission(height=800 - ex), '10/5/2026 2:31:16 PM')], params))
        paths.append(str(p))
    paths.append(dsw_file('abs_pH7.DSW', [('s', *spectrum(peak=445, height=0.05), '9/21/2026 10:00:00 AM')]))
    w = spectra_viewer.MainWindow(paths)
    w.show_eem()
    mt = w.map_tab
    assert mt.choice.currentText() == 'EEM' and list(mt.values) == [400, 445, 490]
    assert mt.picker.state()[0] == 'ex' and mt.scale.currentData() == 'log'
    mt.contours.setChecked(True); w.redraw_now()
    fl = [t for t in w.all_traces(ticked_only=False, any_experiment=True) if t.kind == 'fluorescence']
    uv = [t for t in w.all_traces(ticked_only=False, any_experiment=True) if t.kind != 'fluorescence']
    d = QuantumYieldDialog(fl, uv, w.options(), rows=fl[1:3])
    assert d.table.cellWidget(1, 0).currentData() == STANDARD
    d.table.cellWidget(0, 3).setCurrentIndex(1)                         # A read from the UV-vis spectrum at Ex 445
    assert d.table.cellWidget(0, 4).value() == pytest.approx(0.052, abs=0.002)
    assert d.result.text().startswith('Φ = ')
    d.close()
    pH = np.arange(2, 11.0); grid = np.arange(350, 650, 2.0)
    S = np.array([np.exp(-((grid - 430) / 40) ** 2), np.exp(-((grid - 530) / 40) ** 2)])
    import analysis
    Z = analysis.species_fractions(pH, [6.0]) @ S + np.random.default_rng(2).normal(0, 0.003, (len(pH), len(grid)))
    d = PkaDialog('t', pH, grid, Z, 'pH', 'Abs')
    assert d.text.text().startswith('pKa = 6.00') and not d.warnings
    d.n.setValue(2)
    assert d.warnings                                                   # a second pKa that is not there: said
    d.close(); w.close()


def test_settings_and_tables_fold_away(app, dsw_file):
    import spectra_viewer
    import theme
    w = spectra_viewer.MainWindow([dsw_file()])
    w.resize(1500, 900); w.show(); app.processEvents(); w.redraw_now(); app.processEvents()
    plot_w, plot_h = w.spec_plot.width(), w.spec_plot.height()
    w.spec_side.btn.click(); app.processEvents()                                # the arrow on its edge
    assert not w.spec_side.is_open and not w.kin_side.is_open                   # every tab's settings panel
    assert not w.fold_acts['side'].isChecked() and w.spec_side.width() <= 20
    w.fold_acts['bottom'].setChecked(False); app.processEvents()                # View menu
    assert not w.spec_bottom.is_open and not w.peak_table.isVisibleTo(w) and w.cursor_spin.isVisibleTo(w)
    app.processEvents()
    assert w.spec_plot.width() > plot_w + 150 and w.spec_plot.height() > plot_h + 80   # the room goes to the plot
    assert str(theme.settings().value('panels/side')) == 'false'
    w.close()
    w2 = spectra_viewer.MainWindow([]); w2.show(); app.processEvents()
    assert not w2.spec_side.is_open and not w2.kin_bottom.is_open               # as it was left
    w2.set_folds('side', True); w2.set_folds('bottom', True); app.processEvents()
    assert w2.spec_side.is_open and w2.peak_table.isVisibleTo(w2) and w2.spec_side.width() > 200
    w2.close()


def test_ir_and_raman_share_a_wavenumber_axis(app, tmp_path):
    import spectra_viewer
    from test_reader import _opus_bytes, _wdf_bytes
    x = np.linspace(4000, 400, 1801)
    a = tmp_path / 'film.0'; a.write_bytes(_opus_bytes(4000, 400, 0.5 * np.exp(-((x - 1700) / 15) ** 2)))
    rs = np.linspace(1200, 2800, 801)
    r = tmp_path / 'graphene.wdf'; r.write_bytes(_wdf_bytes(rs, [100 + 1000 * np.exp(-((rs - 1582) / 10) ** 2)]))
    w = spectra_viewer.MainWindow([str(a), str(r)])
    assert [w.exp_tabs.tabText(i) for i in range(w.exp_tabs.count())] == ['Infrared']
    w.show_kinds(('ir', 'raman')); w.redraw_now()
    assert len(w.spec_plot.panels) == 2 and w.spec_plot.panels[-1].get_xlabel() == 'Wavenumber (cm⁻¹)'
    w.close()


def test_series_one_at_a_time_and_stored_baselines_unticked(app, tmp_path):
    import series_widgets
    import spectra_viewer
    from conftest import make_dsw, spectrum
    paths = []
    for k, t in enumerate((0, 10, 20, 30)):
        samples = [(b, *spectrum(530, 0.1 + 0.2 * k), f'11/8/2026 8:{10 * k:02d}:00 PM') for b in ('NaOH', 'KOH')]
        stored = [(b, spectrum(530, 0)[0], np.full(601, 0.8), '11/8/2026 7:46:21 PM') for b in ('NaOH', 'KOH')]
        p = tmp_path / f'50_950_t{t}min_.BSW'
        p.write_bytes(make_dsw(samples) + b'\x0e\0\0\0TBaselineStore' + make_dsw(stored)[82:])
        paths.append(str(p))
    w = spectra_viewer.MainWindow(paths)
    w.hide_blanks.setChecked(False); w.redraw_now()                             # (as the user has it)
    assert all(not t.is_blank for t in w.all_traces())                          # the stored baselines start unticked
    assert w.series_row.isVisibleTo(w) and [w.series_pick.itemText(i) for i in range(w.series_pick.count())] == \
        ['all', 'NaOH', 'KOH']
    w.step_series(1); w.redraw_now()
    assert {t.name for t in w.all_traces()} == {'NaOH'} and len(w.all_traces()) == 4
    w.step_series(1); assert w.series_pick.currentText() == 'KOH'
    w.step_series(1); assert w.series_pick.currentText() == 'all'                # round through all
    w.tick_all(True); w.redraw_now()                                            # ticked on purpose: drawn, not a kinetics point
    w.tabs.setCurrentIndex(1); w.k_wls.setValue([[530, None]]); w.redraw_now()
    assert [len(s[2]) for s in w._kin_series] == [4, 4]
    # the results stay a few lines; the series that cannot be fitted share one line
    import fitting
    text = series_widgets.fit_text([(f'sample{k}', fitting.fit('exp1', [1.0], [1.0])) for k in range(6)], 'min')
    assert text.count('<br>') == 0 and 'Not fitted - sample0, sample1, sample2, sample3 and 2 more: 1 point:' in text
    w.close()


def test_move_and_sort_files(app, dsw_file):
    import spectra_viewer
    names = ['Trp_D2_15ul_690uL.DSW', 'Trp_D2_30ul_675uL.DSW', 'Trp_D2_5ul_700uL.DSW', 'Trp_D2_7ul_700uL.DSW']
    w = spectra_viewer.MainWindow([dsw_file(n) for n in names])
    order = lambda: [w.tree.topLevelItem(i).text(0) for i in range(w.tree.topLevelItemCount())]
    assert order() == names
    w.tree.setCurrentItem(w.tree.topLevelItem(2)); w.move_files(-1); w.move_files(-1)
    assert order()[0] == 'Trp_D2_5ul_700uL.DSW' and [os.path.basename(f.path) for f in w.files] == order()
    w.redraw_now()
    assert w.all_traces()[0].path.endswith('Trp_D2_5ul_700uL.DSW')             # the plot and legend follow
    w.move_files(-1); assert order()[0] == 'Trp_D2_5ul_700uL.DSW'               # already first
    w.sort_files()
    assert order() == ['Trp_D2_5ul_700uL.DSW', 'Trp_D2_7ul_700uL.DSW', 'Trp_D2_15ul_690uL.DSW', 'Trp_D2_30ul_675uL.DSW']
    w.close()


def test_eps_from_c0_and_the_fit_and_the_offset_note(app, dsw_file):
    import spectra_viewer
    from conftest import make_dsw
    x = np.linspace(800.07, 199.95, 601)
    paths = []
    for t in (2, 5, 10, 20, 40, 60):                                            # A -> B, 20 µM, l = 1 cm
        frac = np.exp(-0.05 * t)
        y = 20e-6 * (frac * 10000 * np.exp(-((x - 430) / 30) ** 2) + (1 - frac) * 40000 * np.exp(-((x - 515) / 30) ** 2))
        paths.append(dsw_file(f'rx_{t}_min.DSW', [('s', x, y - 0.05, '11/2/2026 8:00:00 PM')]))   # with a -0.05 offset
    w = spectra_viewer.MainWindow(paths)
    w.redraw_now()
    assert w.offset_row.isVisibleTo(w) and '6 spectra sit below zero' in w.offset_note.text()
    w.zero_offset(); w.redraw_now()
    assert not w.offset_row.isVisibleTo(w)
    w.tabs.setCurrentIndex(1); w.k_wls.setValue([[430, None], [515, None]]); w.k_c0.setValue(20)
    w.k_fit.on.setChecked(True); w.k_fit.model.setCurrentIndex(w.k_fit.model.findData('exp1')); w.redraw_now()
    eps = {wl: (s, e) for _l, wl, s, e in w._kin_eps}
    assert eps[430][0][0] == pytest.approx(10000, rel=0.03)                     # what was put in: from the fit at t = 0
    assert eps[515][1][0] == pytest.approx(40000, rel=0.03)                     # the product: the plateau
    assert w.k_wls.derived_at(430) == pytest.approx(10000 * np.exp(-0.1), rel=0.03)   # (the first spectrum is at 2 min)
    w.k_sv.setChecked(True); w.redraw_now()
    assert w.kin_plot.ax.get_ylabel() == 'F₀ / F'
    w.close()
