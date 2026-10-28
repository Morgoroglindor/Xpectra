import datetime

import numpy as np
import pytest

import cary_reader
import spectra
from conftest import spectrum


def test_reads_points_name_and_text(dsw_file):
    f = cary_reader.read(dsw_file())
    assert len(f.traces) == 1
    t = f.traces[0]
    x, y = spectrum()
    assert t.name == 'sample1'
    assert np.allclose(t.x, x.astype('f4')) and np.allclose(t.y, y.astype('f4'))
    assert t.info['Instrument'] == 'Cary 50' and t.info['Y Mode'] == 'Abs' and t.info['Start (nm)'] == '800.0'
    assert t.collected == datetime.datetime(2026, 9, 23, 17, 20, 32)
    assert t.x_label == 'Wavelength (nm)'


def test_several_traces_in_one_file(dsw_file):
    traces = [(f'sample{i}', *spectrum(400 + 50 * i), f'9/21/2026 10:{20 + i}:00 AM') for i in range(3)]
    f = cary_reader.read(dsw_file('series.DSW', traces))
    assert [t.name for t in f.traces] == ['sample0', 'sample1', 'sample2']
    for i, t in enumerate(f.traces):
        x, y = t.sorted()
        assert spectra.lambda_max(x, y)[0] == pytest.approx(400 + 50 * i, abs=1.1)


def test_cell_blanks_and_series(dsw_file):
    names = ['reacao', 'controle', 'Cell1 Blank', 'Cell2 Blank']
    files = [cary_reader.read(dsw_file(f'run_t{m}min.BSW', [(n, *spectrum(), '9/23/2026 10:20:53 AM') for n in names]))
             for m in (0, 10)]
    assert [t.is_blank for t in files[0].traces] == [False, False, True, True]
    samples = [t for f in files for t in f.traces if not t.is_blank]
    assert spectra.series_names(samples) == ['reacao', 'controle']
    assert spectra.series_names(samples[:1] + samples[3:]) == [None]      # names that do not repeat: one series


def test_control_on_its_own_clock(dsw_file):
    """reaçao_e_controle_t100min_c50.BSW: the reaction at 100 min (file name), the control 'controle_50' at 50 min."""
    traces = []
    for m, c in ((90, 40), (100, 50)):
        f = cary_reader.read(dsw_file(f'reacao_e_controle_t{m}min_c{c}.BSW',
                                      [('reacao', *spectrum(), '9/23/2026 10:00:00 AM'),
                                       (f'controle_{c}', *spectrum(), '9/23/2026 10:00:00 AM')]))
        traces += f.traces
    assert spectra.series_key('controle_50') == 'controle' and spectra.series_key('sample7') == 'sample'
    rows = spectra.kinetics(traces, [450.0], spectra.Options(), 'scan')
    assert [(r[3], r[1]) for r in rows] == [('reacao', 90), ('reacao', 100), ('controle', 40), ('controle', 50)]
    rows = spectra.kinetics(traces, [450.0], spectra.Options(), 'name')
    assert [r[1] for r in rows] == [90, 100, 90, 100]


def test_not_a_cary_file(tmp_path):
    p = tmp_path / 'x.DSW'
    p.write_bytes(b'hello' * 100)
    with pytest.raises(ValueError):
        cary_reader.read(str(p))


def test_csv_export(tmp_path):
    p = tmp_path / 'scan.csv'
    rows = ['sample6,,sample7,,', 'Wavelength (nm),Abs,Wavelength (nm),Abs,',
            '800.0691528,0.8355,800.0691528,-0.0029,', '798.9576416,0.8328,798.9576416,-0.0026,', '', '',
            'sample6', 'Collection Time: 9/21/2026 10:59:00 AM', 'Instrument                        Cary 50',
            'sample7', 'Collection Time: 9/21/2026 11:01:00 AM']
    p.write_text('\n'.join(rows))
    f = cary_reader.read(str(p))
    assert [t.name for t in f.traces] == ['sample6', 'sample7']
    assert f.traces[1].y[1] == pytest.approx(-0.0026)
    assert f.traces[0].info['Instrument'] == 'Cary 50'
    assert f.traces[1].collected == datetime.datetime(2026, 9, 21, 11, 1)


def test_time_from_name():
    assert spectra.time_from_name('x_TFA_5uL_2mL_t100min.DSW') == 100
    assert spectra.time_from_name('x_controle_escuro_t0_bom.DSW') == 0
    assert spectra.time_from_name('x_t1.5h.DSW') == 90
    assert spectra.time_from_name('Hbt_40_960_AcOEt_23-09.DSW') is None


def test_kinetics_sorted_by_time(dsw_file):
    files = [cary_reader.read(dsw_file(f'run_t{m}min.DSW', [('s', *spectrum(height=h), '9/21/2026 10:00:00 AM')]))
             for m, h in ((20, 0.6), (0, 1.0), (10, 0.8))]
    rows = spectra.kinetics([f.traces[0] for f in files], [450.0], spectra.Options())
    assert [r[1] for r in rows] == [0, 10, 20] and {r[3] for r in rows} == {None}
    assert [round(r[2][0], 2) for r in rows] == [1.0, 0.8, 0.6]


def test_options_zero_and_normalise(dsw_file):
    t = cary_reader.read(dsw_file()).traces[0]
    x, y = spectra.processed(t, spectra.Options(zero_on=True, zero_wl=800, normalize=True, norm_lo=300, norm_hi=700))
    assert spectra.abs_at(x, y, 800) == pytest.approx(0, abs=1e-6)
    assert np.max(y[(x >= 300) & (x <= 700)]) == pytest.approx(1)


def test_spectra_csv_roundtrip(dsw_file, tmp_path):
    t = cary_reader.read(dsw_file()).traces[0]
    out = tmp_path / 'out.csv'
    spectra.write_spectra_csv(str(out), [t, t], spectra.Options())
    lines = out.read_text().splitlines()
    assert lines[0].startswith('Wavelength (nm),') and len(lines) == 602


def test_over_range_masked(dsw_file):
    """Below the solvent cutoff the Cary reads 10.0 with noise just above: left out of lambda max, peaks and Abs."""
    x, y = spectrum(470, 0.8)
    rng = np.random.default_rng(0)
    low = x < 255
    y[low] = rng.normal(0, 0.4, low.sum())
    y[(x > 232) & (x < 236)] = 10.0
    t = cary_reader.read(dsw_file('cut.DSW', [('s', x, y, '9/23/2026 5:20:32 PM')])).traces[0]
    sx, sy = t.sorted()
    assert 236 <= spectra.cutoff(sx, sy) <= 256
    px, py = spectra.processed(t, spectra.Options())
    assert np.isnan(spectra.abs_at(px, py, 234)) and spectra.abs_at(px, py, 470) == pytest.approx(0.802, abs=0.01)
    assert spectra.lambda_max(px, py)[0] == pytest.approx(470, abs=1.1)
    rx, ry = spectra.processed(t, spectra.Options(mask_over=False))
    assert spectra.lambda_max(rx, ry)[1] == pytest.approx(10)


def test_noisy_short_end_masked_without_over_range(dsw_file):
    x, y = spectrum(470, 0.8)
    low = x < 240
    y[low] = 1.0 + np.random.default_rng(1).normal(0, 0.3, low.sum())
    t = cary_reader.read(dsw_file('noisy.DSW', [('s', x, y, '9/23/2026 5:20:32 PM')])).traces[0]
    assert 225 <= spectra.cutoff(*t.sorted()) < 241
    clean = cary_reader.read(dsw_file('clean.DSW')).traces[0]
    assert spectra.cutoff(*clean.sorted()) is None
    flat = np.full(601, 0.003) + np.random.default_rng(2).normal(0, 0.0005, 601)
    assert spectra.find_peaks(x[::-1], flat, 5) == []      # a blank has no peaks


def test_plain_tables(tmp_path):
    k = tmp_path / 'k.csv'
    k.write_text('Tempo (h);Abs 450\n0;0,90\n0,5;0,80\n1;0,70\n')       # ; with decimal commas, hours
    f = cary_reader.read(str(k))
    assert isinstance(f, cary_reader.TableFile)
    assert list(f.columns[0].x) == [0, 30, 60] and f.columns[0].y[1] == pytest.approx(0.8)
    s = tmp_path / 's.csv'
    s.write_text('wavelength_nm,amostra1,amostra2\n400,0.1,0.2\n401,0.2,0.3\n402,0.3,0.4\n')
    f = cary_reader.read(str(s))
    assert [t.name for t in f.traces] == ['amostra1', 'amostra2'] and f.traces[0].x_label == 'wavelength_nm'
    bad = tmp_path / 'b.csv'
    bad.write_text('nome,valor\n1,2\n3,4\n')
    with pytest.raises(ValueError):
        cary_reader.read(str(bad))


def test_fluorescence_scan(fbsw_file):
    t = cary_reader.read(fbsw_file()).traces[0]
    assert t.kind == 'fluorescence' and t.y_label == 'Intensity (a.u.)' and t.excitation == 445
    assert t.describe == 'Fluor. emission, Ex 445 nm' and t.slits == (10, 10)
    assert spectra.scatter_regions(t) == [(425, 465), (860, 920)]
    x, y = spectra.processed(t, spectra.Options())
    assert spectra.lambda_max(x, y, 250, 900)[0] == pytest.approx(570, abs=1)   # not the scatter at 475 or 888
    rx, ry = spectra.processed(t, spectra.Options(mask_over=False))
    assert spectra.lambda_max(rx, ry, 250, 900)[0] < 480
