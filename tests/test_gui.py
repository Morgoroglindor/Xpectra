import pytest

from conftest import spectrum

QtWidgets = pytest.importorskip('PyQt6.QtWidgets')


@pytest.fixture(scope='module')
def app():
    import theme
    return QtWidgets.QApplication.instance() or theme.make_app(['test'], 'UV viewer test')


def test_open_draw_kinetics_export(app, dsw_file, tmp_path, monkeypatch):
    import uv_viewer
    paths = [dsw_file(f'run_t{m}min.DSW', [('s', *spectrum(height=h), '9/21/2026 10:00:00 AM')])
             for m, h in ((0, 1.0), (10, 0.8))]
    multi = dsw_file('pair.DSW', [('a', *spectrum(400), '9/21/2026 10:00:00 AM'),
                                  ('b', *spectrum(500), '9/21/2026 10:05:00 AM')])
    w = uv_viewer.MainWindow(paths + [multi])
    w.redraw_now()
    assert len(w.all_traces()) == 4
    assert w.peak_table.rowCount() == 4
    assert float(w.peak_table.item(0, 1).text()) == pytest.approx(450, abs=1.1)
    w.set_cursor(450.0); w.redraw_now()
    assert float(w.peak_table.item(0, 3).text()) == pytest.approx(1.002, abs=0.01)
    w.mode.setCurrentIndex(1); w.redraw_now()                # stack

    w.k_wls.setText('450'); w.tabs.setCurrentIndex(1); w.redraw_now()
    assert w.kin_table.rowCount() == 4                        # the pair has no time in its name: listed, not plotted
    assert w.kin_table.item(0, 3).text() == '0.00' and w.kin_table.item(1, 3).text() == '10.00'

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
