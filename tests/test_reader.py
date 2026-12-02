import datetime
import os

import numpy as np
import pytest

import cary_reader
import fitting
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
    assert spectra.series_key('controle_50') == 'controle' and spectra.series_key('sample7') == 'sample7'
    assert spectra.series_key('MeOH_K2CO3') == 'MeOH_K2CO3' and spectra.series_key('Sample2_14') == 'Sample2'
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
    # a number with its unit and no t (this lab's 2026/Novembro names)
    assert spectra.time_from_name('rx_malonaBeet_pH_10_NH3_10min.DSW') == 10
    assert spectra.time_from_name('rx_malonaBeet_pH_10_NH3_5min.DSW') == 5
    assert spectra.time_from_name('rx_malonaBeet_pH_10_NH3_40min1.DSW') == 40
    assert spectra.time_from_name('rx_malonaBeet_pH_10_NH3_40_min2.DSW') == 40
    assert spectra.time_from_name('x_2h.DSW') == 120 and spectra.time_from_name('x_30s.DSW') == 0.5
    assert spectra.time_from_name('x_TFA_5uL_2mL.DSW') is None
    assert spectra.time_from_name('HBt_agua_50_950_pH_10.DSW') is None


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


def _bsk(tmp_path):
    """A scanning-kinetics run like the Cary's .BSK: two cells scanned each cycle ('[Time]' in minutes), a time
    trace at 535 nm made from cell 1 (absorbance against time, starting at 0), and the baselines."""
    import struct
    from conftest import _s
    b = bytearray(b'\x11Varian UV-VIS-NIR' + b'\0' * 45 + b'\x0f\0\0\0TContinuumStore')

    def scan(name, x, y, lines):
        nonlocal b
        b += b'\x95' * 37 + struct.pack('<4i', 110550, 720, 0, 0)
        b += np.column_stack([x, y]).astype('<f4').tobytes() + _s(name)
        for line in ['Collection Time: 3/4/2026 12:25:33 PM', 'Parameter List :', f'{"Instrument":<34}Cary 50',
                     f'{"Ordinate mode":<34}Abs'] + lines:
            b += _s(line)
        b += b'\xff\xff\xff\xff\0\0\0\0'
    for k, t in enumerate((0.0, 5.0, 10.0, 15.0), 1):
        for cell, rate in ((1, 0.05), (2, 0.0)):
            scan(f'Sample{cell}_{k}', *spectrum(535, 0.8 * np.exp(-rate * t) + 0.1), [f'[Time] , {t + 0.15 * (cell - 1):.3f}'])
    tt = np.arange(0, 100.0, 5.0)                                # real ones have 18+ points
    scan('Sample1_1_535.00_1', tt, 0.8 * np.exp(-0.05 * tt) + 0.1, [])
    scan('Blank1', *spectrum(535, 0.0), [])
    p = tmp_path / 'run.BSK'
    p.write_bytes(bytes(b))
    return str(p)


def test_scanning_kinetics_bsk(tmp_path):
    f = cary_reader.read(_bsk(tmp_path))
    assert [t.name for t in f.traces][:3] == ['Sample1_1', 'Sample2_1', 'Sample1_2']
    assert f.traces[1].elapsed == pytest.approx(0.15) and f.traces[2].elapsed == 5.0
    assert [t.name for t in f.traces if t.is_blank] == ['Blank1']
    (col,) = f.columns                                           # the time trace: a kinetics column, from t = 0
    assert col.name == "Sample1_1 at 535 nm" and col.x[0] == 0 and len(col.x) == 20
    scans = [t for t in f.traces if not t.is_blank]
    assert spectra.series_names(scans) == ['Sample1', 'Sample2']  # one series per cell, all in one file
    assert spectra.resolve_source(scans, 'auto') == 'run'
    rows = spectra.kinetics(scans, [535.0], spectra.Options(), 'auto')
    s1 = [(r[1], round(r[2][0], 3)) for r in rows if r[3] == 'Sample1']
    assert s1[0] == (0.0, 0.902) and s1[-1][0] == 15.0
    r = fitting.fit('exp1', [x for x, _ in s1], [y for _, y in s1])
    assert r.params['k'][0] == pytest.approx(0.05, rel=0.01)


def _opus_bytes(x0, x1, y, plf='AB'):
    """A minimal OPUS file: the directory at 24, an acquisition block (PLF), the AB data block and its parameters."""
    import struct

    def param(name, typ, raw):
        raw = raw + b'\0' * (-len(raw) % 2)
        return name.encode() + b'\0' + struct.pack('<HH', typ, len(raw) // 2) + raw

    def pblock(items):
        body = b''.join(items) + b'END\0' + b'\0' * 4
        return body + b'\0' * (-len(body) % 4)
    acq = pblock([param('PLF', 2, plf.encode() + b'\0\0')])
    abp = pblock([param('NPT', 0, struct.pack('<i', len(y))), param('FXV', 1, struct.pack('<d', x0)),
                  param('LXV', 1, struct.pack('<d', x1)), param('CSF', 1, struct.pack('<d', 1.0)),
                  param('DXU', 2, b'WN\0\0')])
    data = np.asarray(y, '<f4').tobytes()
    blocks, pos, body = [(48, 0, acq), (15, 16, data), (31, 16, abp)], 504, b''
    head = bytearray(504); head[:4] = b'\x0a\x0a\xfe\xfe'
    for k, (dt, ch, blob) in enumerate(blocks):
        cur = 24 + 12 * k
        head[cur], head[cur + 1] = dt, ch
        struct.pack_into('<ii', head, cur + 4, len(blob) // 4, pos)
        body += blob; pos += len(blob)
    return bytes(head) + body


def _wdf_bytes(x, spectra):
    import struct
    n, m = len(x), len(spectra)
    h = bytearray(0x200); h[:4] = b'WDF1'; struct.pack_into('<iq', h, 4, 1, 0x200)
    struct.pack_into('<iqqiiii', h, 0x3C, n, m, m, 1, 1, n, 0)
    struct.pack_into('<if', h, 0x98, 1, 1e7 / 532)
    h[0xF0:0xF0 + 5] = b'graph'
    xl = b'XLST' + struct.pack('<iq', 0, 24 + 4 * n) + struct.pack('<ii', 1, 1) + np.asarray(x, '<f4').tobytes()
    da = b'DATA' + struct.pack('<iq', 0, 16 + 4 * n * m) + np.asarray(spectra, '<f4').tobytes()
    return bytes(h) + xl + da


def test_bruker_opus_and_renishaw_wdf(tmp_path):
    import spectra_viewer
    x = np.linspace(4000, 400, 1801)
    y = 0.5 * np.exp(-((x - 1700) / 15) ** 2)
    p = tmp_path / 'sample_A.0'
    p.write_bytes(_opus_bytes(4000, 400, y))
    t = cary_reader.read(str(p)).traces[0]
    assert t.kind == 'ir' and t.name == 'sample_A' and t.y_label.startswith('Abs') and np.allclose(t.y, y, atol=1e-6)
    p2 = tmp_path / 'sample_B.1'
    p2.write_bytes(_opus_bytes(4000, 400, 1 - y, 'TR'))
    t2 = cary_reader.read(str(p2)).traces[0]
    assert 'Transmittance' in t2.y_label and t2.y.max() == pytest.approx(100, abs=0.1)
    rs = np.linspace(1200, 2800, 801)
    sp = [100 + 1000 * np.exp(-((rs - c) / 10) ** 2) for c in (1582, 2680)]
    w = tmp_path / 'graphene.wdf'
    w.write_bytes(_wdf_bytes(rs, sp))
    f = cary_reader.read(str(w))
    assert len(f.traces) == 2 and f.traces[0].kind == 'raman' and f.traces[0].name == 'graph #1'
    xs, ys = f.traces[1].sorted()
    assert xs[np.argmax(ys)] == pytest.approx(2680, abs=2)
    other = tmp_path / 'notes.1'; other.write_text('not a spectrum')               # a number at the end is not enough
    names = [os.path.basename(q) for q in spectra_viewer.folder_files(str(tmp_path))]
    assert 'sample_A.0' in names and 'graphene.wdf' in names and 'notes.1' not in names


def test_stored_baselines_of_a_multi_cell_bsw(tmp_path):
    """A multi-cell .BSW keeps each cell's baseline after the scans, under the same names, in a TBaselineStore section:
    they are baselines (hidden with the cell blanks, out of the kinetics), not a second measurement."""
    from conftest import make_dsw
    bases = ('NaOH', 'KOH')
    files = []
    for k, t in enumerate((0, 10, 20)):
        samples = [(b, *spectrum(530, 0.1 + 0.3 * k), f'11/8/2026 7:{50 + 2 * k}:10 PM') for b in bases]
        stored = [(b, spectrum(530, 0.0)[0], np.full(601, 0.8), '11/8/2026 7:46:21 PM') for b in bases]
        p = tmp_path / f'50_950_t{t}min_.BSW'
        p.write_bytes(make_dsw(samples) + b'\x0e\0\0\0TBaselineStore' + make_dsw(stored)[82:])
        files.append(str(p))
    tr = [t for p in files for t in cary_reader.read(p).traces]
    assert [t.is_blank for t in tr[:4]] == [False, False, True, True]
    scans = [t for t in tr if not t.is_blank]
    assert spectra.series_names(scans) == ['NaOH', 'KOH']
    rows = spectra.kinetics(scans, [530], spectra.Options())
    assert [r[1] for r in rows if r[3] == 'NaOH'] == [0, 10, 20]
    assert [round(r[2][0], 1) for r in rows if r[3] == 'NaOH'] == [0.1, 0.4, 0.7]       # no 0.8 baseline among them


def test_series_from_the_file_names(tmp_path):
    """Scans that do not name their series ('sample1' in every file): the file names without the time do;
    the same scan names in files of two series: both."""
    from conftest import make_dsw
    paths = []
    for base, h in (('NaOH', 0.5), ('KOH', 0.3)):
        for t in (0, 5, 10):
            p = tmp_path / f'{base}_t{t}min.DSW'
            p.write_bytes(make_dsw([('sample1', *spectrum(530, h + t / 100), '11/8/2026 7:50:10 PM')]))
            paths.append(str(p))
    tr = [cary_reader.read(p).traces[0] for p in paths]
    keys, key_of = spectra.series_of(tr)
    assert keys == ['NaOH', 'KOH'] and key_of(tr[4]) == 'KOH'
    rows = spectra.kinetics(tr, [530], spectra.Options())
    assert [(r[3], r[1]) for r in rows] == [('NaOH', 0), ('NaOH', 5), ('NaOH', 10), ('KOH', 0), ('KOH', 5), ('KOH', 10)]
    assert spectra.file_key(tr[0]) == 'NaOH'
    for name, key in (('rx_malonaBeet_pH_10_NH3_40min1', 'rx_malonaBeet_pH_10_NH3'), ('t30_KOH', 'KOH'),
                      ('KOH_3', 'KOH'), ('reaçao_e_controle_t100min_c50', 'reaçao_e_controle')):
        assert spectra.file_key(cary_reader.Trace('s', np.zeros(2), np.zeros(2), path=f'C:/x/{name}.DSW')) == key, name
    # each file with a reaction and a control: four series
    both = []
    for base in ('NaOH', 'KOH'):
        for t in (0, 5):
            p = tmp_path / f'two_{base}_t{t}min.DSW'
            p.write_bytes(make_dsw([('reacao', *spectrum(530, 0.5), '11/8/2026 7:50:10 PM'),
                                    ('controle', *spectrum(530, 0.1), '11/8/2026 7:50:10 PM')]))
            both += cary_reader.read(str(p)).traces
    assert spectra.series_names(both) == ['two_NaOH · reacao', 'two_NaOH · controle', 'two_KOH · reacao',
                                          'two_KOH · controle']
    # a pH titration (one scan per file, named by pH) stays one series
    ph = []
    for v in (2, 3, 4, 5):
        p = tmp_path / f'pH_{v}_50_950.DSW'
        p.write_bytes(make_dsw([(str(v), *spectrum(530, 0.5), '11/8/2026 7:50:10 PM')]))
        ph += cary_reader.read(str(p)).traces
    assert spectra.series_names(ph) == [None]


def test_folders_opened_together(tmp_path):
    """Multi-cell runs whose scans name the series (NaOH, KOH) next to a run of one scan a file numbered by the
    instrument (sample4, sample5, ...): the second goes by its file name, and each run's clock is checked on its own."""
    from conftest import make_dsw
    tr = []
    for k, t in enumerate((0, 10, 20)):
        p = tmp_path / f'50_950_t{t}min_.BSW'
        p.write_bytes(make_dsw([(b, *spectrum(530, 0.2 + 0.2 * k), f'11/8/2026 8:{10 * k:02d}:00 PM') for b in ('NaOH', 'KOH')]))
        tr += cary_reader.read(str(p)).traces
    for k, t in enumerate((5, 10, 15, 20)):
        p = tmp_path / f'rx_malonaBeet_NH3_{t}_min.DSW'
        p.write_bytes(make_dsw([(f'sample{4 + k}', *spectrum(530, 0.1 * k), f'11/2/2026 9:{5 * k:02d}:00 PM')]))
        tr += cary_reader.read(str(p)).traces
    p = tmp_path / 'HBt_MeCN_DBU.DSW'                                    # sample4 again, in a file with no time
    p.write_bytes(make_dsw([('sample4', *spectrum(530, 0.5), '11/16/2026 4:37:00 PM')]))
    tr += cary_reader.read(str(p)).traces
    keys, key_of = spectra.series_of(tr)
    assert keys == ['NaOH', 'KOH', 'rx_malonaBeet_NH3', 'HBt_MeCN_DBU']
    rows = spectra.kinetics(tr, [530], spectra.Options())
    assert [r[1] for r in rows if r[3] == 'rx_malonaBeet_NH3'] == [5, 10, 15, 20]
    assert spectra.clock_mismatches([(r[0], r[1], r[3]) for r in rows]) == []      # (days apart: not one clock)


def test_plain_table_of_emission_is_fluorescence(tmp_path):
    """A two-column export whose header says Intensity (or Emission, counts, CPS) is a fluorescence spectrum: λmax is
    its maximum, not the absorbance cutoff's."""
    rows = ''.join(f'{x},{100 * 2.718281828 ** (-((x - 522) / 16) ** 2):.3f}\n' for x in range(450, 650))
    p = tmp_path / 'emission.csv'
    p.write_text('Wavelength (nm),Intensity\n' + rows)
    t = cary_reader.read(str(p)).traces[0]
    assert t.kind == 'fluorescence' and t.x_label == 'Wavelength (nm)'
    p.write_text('Wavelength (nm),Abs\n' + rows)
    assert cary_reader.read(str(p)).traces[0].kind == 'absorbance'


def test_shimadzu_uvprobe_spc(tmp_path):
    """UVProbe's .spc is an OLE file (not the Galactic SPC): x and y as doubles in DataSpectrumStorage/Data, the
    measuring mode in the method's text pages, the collection time in DataSetHeaderInfo. Checked on real UV-1800 files
    (Desktop\rearquivoshimadzu, when present)."""
    import glob
    real = sorted(glob.glob(r'C:/Users/alexa/Desktop/rearquivoshimadzu/*.spc'))
    if not real:
        pytest.skip('no UVProbe files here')
    f = cary_reader.read(real[0])
    t = f.traces[0]
    assert t.kind == 'absorbance' and t.y_label == 'Abs' and len(t.x) == 201
    assert t.x.min() == 200 and t.x.max() == 400 and t.info['Instrument'] == 'UV-1800 Series'
    assert t.collected is not None and t.collected.year == 2026
    x, y = t.sorted()
    assert 270 < x[(x > 250)][np.argmax(y[x > 250])] < 300                     # tryptophan's band
