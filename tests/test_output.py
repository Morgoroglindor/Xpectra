"""Session save / restore, the publication figure, the report and the Portuguese interface."""
import numpy as np
import pytest

from conftest import spectrum


@pytest.fixture(scope='module')
def app():
    from PyQt6 import QtWidgets
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def _window(dsw_file):
    import spectra_viewer
    paths = [dsw_file(f'run_t{m}min.DSW', [('s', *spectrum(height=0.9 * np.exp(-0.01 * m) + 0.05), '9/21/2026 10:00:00 AM')])
             for m in range(0, 200, 20)]
    w = spectra_viewer.MainWindow(paths)
    w.k_wls.setText('450')
    w.k_fit.set_state((True, 'exp1', '', '', '')); w.k_fit.group.push(w.k_fit)
    w.tabs.setCurrentIndex(2); w.redraw_now()
    w.tabs.setCurrentIndex(1); w.redraw_now()
    return w


def test_session_round_trip(app, dsw_file, tmp_path):
    import session
    import spectra_viewer
    w = _window(dsw_file)
    leaves = list(w._leaves())
    leaves[3].setCheckState(0, spectra_viewer.QtCore.Qt.CheckState.Unchecked)
    t0 = leaves[0].data(0, spectra_viewer.ROLE_TRACE)
    w.colors[id(t0)] = '#123456'
    w.sm_method.setCurrentIndex(1); w.set_cursor(452.0); w.map_tab.contours.setChecked(True)
    w.set_reference(leaves[5].data(0, spectra_viewer.ROLE_TRACE))
    path = str(tmp_path / 'a.spvs')
    session.save(w, path)
    w2 = spectra_viewer.MainWindow()
    assert session.load(w2, path) == []
    assert len(w2.all_traces()) == len(w.all_traces()) == 9
    t2 = next(w2._leaves()).data(0, spectra_viewer.ROLE_TRACE)
    assert w2.colors[id(t2)] == '#123456' and w2.sm_method.currentIndex() == 1 and w2.cursor_wl == 452.0
    assert w2.k_wls.text() == '450' and w2.tabs.currentIndex() == 1 and w2.map_tab.contours.isChecked()
    assert w2.ref_trace.path == leaves[5].data(0, spectra_viewer.ROLE_TRACE).path
    assert [lab for where, lab, _r in w2.current_fits() if where == 'Analysis'] == ['450 nm']
    w2.open_paths([path])                                   # a session dropped on the window replaces what is open
    assert len(w2.files) == 10
    w.close(); w2.close()


def test_publication_figure_and_report(app, dsw_file, tmp_path):
    import figure_dialog
    import openpyxl
    import report
    w = _window(dsw_file)
    fig = figure_dialog.render(w, ['spectra', 'kinetics', 'map'], 177.8, 120, columns=2, font=7, letters='(a)')
    assert fig.get_size_inches() == pytest.approx((7.0, 120 / 25.4))
    labels = [sf._suptitle.get_text() for sf in fig.subfigs if sf._suptitle is not None]
    assert labels == ['(a)', '(b)', '(c)']
    sizes = {t.get_size() for ax in fig.get_axes() for t in ax.get_xticklabels()}
    assert sizes == {6.0}
    for ext in ('png', 'svg', 'tif', 'pdf'):
        figure_dialog.save(fig, str(tmp_path / f'f.{ext}'), 150)
        assert (tmp_path / f'f.{ext}').stat().st_size > 1000
    d = figure_dialog.FigureDialog(w)
    d.preset.setCurrentIndex(d.preset.findData('RSC · double column'))
    assert d.width.value() == 171
    d.update_preview(); assert d.preview.pixmap() is not None and not d.preview.pixmap().isNull()
    d.close()
    report.write(w, str(tmp_path / 'r.pdf'))
    assert (tmp_path / 'r.pdf').read_bytes()[:4] == b'%PDF'
    report.write(w, str(tmp_path / 'r.xlsx'))
    wb = openpyxl.load_workbook(tmp_path / 'r.xlsx')
    assert {'Files', 'Spectra', 'Peaks', 'Analysis', 'Fit results', 'Map', 'About'} <= set(wb.sheetnames)
    assert wb['Spectra'].max_column == 11 and wb['Map'].max_row == 11
    w.close()


def test_portuguese_and_back(app, dsw_file):
    import i18n
    import spectra_viewer
    from qy_dialog import QuantumYieldDialog, STANDARD
    w = _window(dsw_file)
    i18n.set_language('pt')
    try:
        assert w.tabs.tabText(0) == 'Espectros' and w.menuBar().actions()[0].text() == '&Arquivo'
        assert w.mode.itemText(2) == 'Empilhar'
        assert w.mode.currentIndex() == 0                     # translating the lists does not change them
        w.redraw_now()
        assert w.kin_table.horizontalHeaderItem(0).text() == 'Série'
        fl = [t for t in w.all_traces()]
        d = QuantumYieldDialog(fl, [], w.options(), rows=fl[:2])
        spectra_viewer.theme.register_window(d)                # as the program opens it
        assert d.table.cellWidget(1, 0).currentText() == 'Padrão' and d.table.cellWidget(1, 0).currentData() == STANDARD
        d.close()
        i18n.set_language('en')
        assert w.tabs.tabText(0) == 'Spectra' and w.mode.itemText(2) == 'Stack'
    finally:
        i18n.set_language('en')
    assert i18n.tr('Bands of x', 'pt') == 'Bandas de x' and i18n.tr('anything else', 'pt') == 'anything else'
    w.close()


def test_paper_style_time_unit_and_epsilon_presets(app, dsw_file):
    import figure_dialog
    import spectra_viewer
    # a time series: one band falls (450 nm), another rises (550 nm)
    x = np.linspace(800.07, 199.95, 601)
    paths = [dsw_file(f'hyd_t{m}min.DSW', [('s', x, 0.6 * np.exp(-m / 60) * np.exp(-((x - 450) / 25) ** 2)
                                            + 0.5 * (1 - np.exp(-m / 60)) * np.exp(-((x - 550) / 25) ** 2) + 0.002,
                                            '9/21/2026 10:00:00 AM')]) for m in range(0, 241, 30)]
    w = spectra_viewer.MainWindow(paths)
    w.paper_act.setChecked(True); w.redraw_now()
    lines = [ln for ln in w.spec_plot.ax.lines if not ln.get_label().startswith('_')]
    assert lines[0].get_color().lower() == spectra_viewer.PAPER_FIRST.lower()        # t0 orange, the last black
    assert lines[-1].get_color() == spectra_viewer.matplotlib_colors.to_hex(spectra_viewer.theme.T['fig_fg'])
    assert w.spec_plot.ax.get_box_aspect() == pytest.approx(spectra_viewer.PAPER_ASPECT)
    assert w.spec_plot.ax.xaxis.label.get_fontfamily()[0] == 'Arial'
    w.set_aspect('custom', 0.81); w.redraw_now()
    assert w.spec_plot.ax.get_box_aspect() == pytest.approx(0.81)
    w.paper_act.setChecked(False); w.redraw_now()
    assert w.spec_plot.ax.get_box_aspect() == pytest.approx(0.81)                    # a chosen shape stays without paper style
    w.set_aspect('fill'); w.redraw_now(); assert w.spec_plot.ax.get_box_aspect() is None
    w.set_aspect('auto'); w.redraw_now()
    assert w.spec_plot.ax.get_box_aspect() == pytest.approx(spectra_viewer.ORIGIN_ASPECT)   # Origin's shape by default
    assert w.aspect_combo.currentData() == 'auto'
    w.col_map.setCurrentIndex(w.col_map.findData('Blues')); w.line_w.setValue(2.5); w.redraw_now()
    lines = [ln for ln in w.spec_plot.ax.lines if not ln.get_label().startswith('_')]
    assert len({ln.get_color() for ln in lines}) == len(lines) and lines[0].get_linewidth() == 2.5
    w.col_map.setCurrentIndex(0); w.line_w.setValue(1.3)
    lo, hi = w.ax_y.slider.values()                                                 # the vertical Abs slider: high on top
    assert w.ax_y.slider.vertical and w.ax_y.slider._x(hi) < w.ax_y.slider._x(lo)
    w.paper_act.setChecked(True); w.redraw_now()
    assert sorted(w._trends) == [(pytest.approx(450, abs=3), 'down'), (pytest.approx(550, abs=3), 'up')]
    assert not w.spec_plot.ax.spines['top'].get_visible() and not w.spec_plot.ax.spines['right'].get_visible()
    w.k_wls.setText('450'); w.k_tunit.setCurrentIndex(w.k_tunit.findData('h'))
    w.k_fit.set_state((True, 'exp1', '', '', '')); w.k_fit.group.push(w.k_fit)
    w.tabs.setCurrentIndex(1); w.redraw_now()
    (label, r), = w._kin_fits
    assert r.params['k'][0] == pytest.approx(1.0, rel=0.02)                          # 1/60 min⁻¹ = 1 h⁻¹
    assert w.kin_plot.panels[-1].get_xlabel() == 'Time (h)'
    fit_line = [ln for ln in w.kin_plot.ax.lines if ln.get_linestyle() == '-']
    assert fit_line and fit_line[0].get_color() == spectra_viewer.PAPER_FIT
    # several wavelengths, each with its own ε; one without ε gets it from the typed one and the first spectrum
    w.k_wls.setValue([[450, 58000], [550, None]]); w.k_conc.setChecked(True); w.redraw_now()
    assert w.kinetics_wavelengths() == [450, 550] and w.k_wls.eps_at(450) == 58000
    assert [lab for lab, _r in w._kin_fits] == ['450 nm', '550 nm'] and w.k_wls.derived_at(550)
    # with no ε at all, they are left out of the concentration plot
    w.k_wls.setValue([[450, None], [550, None]]); w.redraw_now()
    assert w._kin_fits == [] and '450' in w.k_note.text() and '550' in w.k_note.text()
    w.k_wls.setValue([[450, 58000], [550, None]]); w.redraw_now()
    w.k_wls.table.item(1, 1).setText('27000'); w.redraw_now()
    assert [lab for lab, _r in w._kin_fits] == ['450 nm', '550 nm']
    w.k_aspect.setCurrentIndex(w.k_aspect.findData('fill'))
    w.k_fit.set_state((False, 'exp1', '', '', '')); w.k_fit.group.push(w.k_fit); w.redraw_now()
    assert w.kin_plot.ax.get_box_aspect() is None
    w.set_k_aspect(0.6); w.redraw_now(); assert w.kin_plot.ax.get_box_aspect() == pytest.approx(0.6)
    assert w.tabs.tabText(1) == 'Analysis'
    fig = figure_dialog.render(w, ['spectra', 'kinetics'], 177.8, 70, columns=2, paper=True)
    assert fig.get_axes()[0].xaxis.label.get_fontfamily()[0] == 'Arial'
    assert w._paper_override is None
    w.paper_act.setChecked(False); w.close()


def test_text_and_axes_settings(app, dsw_file, tmp_path):
    import session
    import spectra_viewer
    w = _window(dsw_file)
    w.tabs.setCurrentIndex(0)
    w.font_family.set_family('Times New Roman')
    w.font_tick.setValue(14); w.font_label.setValue(16); w.frame.setCurrentIndex(w.frame.findData('open'))
    w.ticks_dir.setCurrentIndex(w.ticks_dir.findData('in')); w.minor_on.setChecked(True)
    w.grid_mode.setCurrentIndex(w.grid_mode.findData('off')); w.comma.setChecked(True); w.redraw_now()
    ax = w.spec_plot.ax
    assert ax.xaxis.label.get_fontfamily()[0] == 'Times New Roman' and ax.xaxis.label.get_size() == 16
    assert ax.get_xticklabels()[0].get_size() == 14
    assert not ax.spines['top'].get_visible() and not ax.spines['right'].get_visible()
    assert not any(gl.get_visible() for gl in ax.get_xgridlines())
    w.spec_plot.draw()
    assert any(',' in t.get_text() for t in ax.get_yticklabels())                  # 0,2 0,4 ...
    path = str(tmp_path / 's.spvs'); session.save(w, path)
    w2 = spectra_viewer.MainWindow(); session.load(w2, path)
    assert w2.font_family.family() == 'Times New Roman' and w2.comma.isChecked()
    w.close(); w2.close()


def test_fit_bar_number_of_pka(app):
    from series_widgets import FitControls
    f = FitControls()
    assert f.model.findData('pka2') < 0 and f.model.findData('pka') >= 0       # one "pKa" entry
    f.model.setCurrentIndex(f.model.findData('pka')); f.npka.setValue(3)
    assert f.state()[1] == 'pka3' and f.settings()[1] == 'pka3' and f.share.findData('pKa1,pKa2,pKa3') > 0
    f.set_state((True, 'pka2', '', '', '')); assert f.npka.value() == 2 and f.model_key() == 'pka2'
    f.set_state((True, 'exp1', '', '', '')); assert f.npka.isHidden()
