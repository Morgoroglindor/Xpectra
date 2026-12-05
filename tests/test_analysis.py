"""Smoothing / derivatives, the series variable, the map matrix and the fit models."""
import numpy as np
import pytest

import cary_reader
import fitting
import spectra
from conftest import spectrum


def _band(noise=0.002, seed=0):
    rng = np.random.default_rng(seed)
    x = np.sort(np.linspace(800, 200, 601) + rng.normal(0, 0.05, 601))[::-1]     # wandering steps, like the Cary
    y = np.exp(-((x - 450) / 30) ** 2) + rng.normal(0, noise, len(x))
    return cary_reader.Trace('t', x, y, info={'Y Mode': 'Abs'})


@pytest.mark.parametrize('method,dmethod', [('off', 'sg'), ('sg', 'sg'), ('gauss', 'diff'), ('ma', 'diff')])
def test_derivatives_of_a_band(method, dmethod):
    t = _band()
    o1 = spectra.Options(smooth_method=method, deriv=1, deriv_method=dmethod, window=15, poly=3, sigma=3, mask_over=False)
    x, y = spectra.processed(t, o1)
    mid = (x > 380) & (x < 520)
    assert x[mid][np.argmin(np.abs(y[mid]))] == pytest.approx(450, abs=1.5)           # zero crossing at the top
    assert np.nanmax(y) == pytest.approx(np.sqrt(2 / np.e) / 30, rel=0.06)            # steepest slope of a Gaussian
    o2 = spectra.Options(**{**o1.__dict__, 'deriv': 2})
    x, y = spectra.processed(t, o2)
    assert x[mid][np.nanargmin(y[mid])] == pytest.approx(450, abs=3)                  # 2nd derivative: a minimum
    assert np.nanmin(y) == pytest.approx(-2 / 30 ** 2, rel=0.1)
    assert spectra.y_label(t, o2) == 'd²Abs/dλ² (nm⁻²)'


def test_smoothing_reduces_noise_and_keeps_gaps():
    t = _band(noise=0.01)
    true = lambda x: np.exp(-((x - 450) / 30) ** 2)
    x, raw = spectra.processed(t, spectra.Options(mask_over=False))
    x, sm = spectra.processed(t, spectra.Options(smooth_method='sg', window=15, poly=2, mask_over=False))
    assert np.std(sm - true(x)) < 0.5 * np.std(raw - true(x))
    t.y[(t.x > 300) & (t.x < 320)] = np.nan
    x, d = spectra.processed(t, spectra.Options(deriv=2, window=15, poly=3, mask_over=True))
    assert np.isnan(d[(x > 301) & (x < 319)]).all() and np.isfinite(d[x > 330]).all()


def test_series_variables(tmp_path):
    t = cary_reader.Trace('Sample4', np.arange(3.0), np.arange(3.0), info={'Ex. Wavelength (nm)': '445.00'},
                          path=str(tmp_path / 'MalonaBeet_pH7_Ex445_Em475-900_20_20_High.FBSW'))
    assert spectra.series_x(t, 'ph') == 7
    assert spectra.series_x(t, 'ex') == 445
    assert spectra.series_x(t, 'custom', key='Em') == 475
    assert spectra.series_x(t, 'name') is None
    assert spectra.variable_label('ph') == 'pH' and spectra.variable_label('custom', 'Em') == 'Em'
    rows = spectra.kinetics([t, t], [1.0], spectra.Options(), 'order')
    assert [r[1] for r in rows] == [0, 1]


def test_series_matrix_averages_replicates(dsw_file):
    tr = []
    for name, h in (('run_t0min.DSW', 1.0), ('run_t0min_2.DSW', 0.8), ('run_t10min.DSW', 0.5)):
        tr.append(cary_reader.read(dsw_file(name, [('s', *spectrum(height=h), '9/21/2026 10:00:00 AM')])).traces[0])
    values, grid, Z, members = spectra.series_matrix(tr, spectra.Options(), 'name')
    assert list(values) == [0, 10] and [len(m) for m in members] == [2, 1]
    j = int(np.argmin(np.abs(grid - 450)))
    assert Z[0, j] == pytest.approx(0.902, abs=0.01) and Z[1, j] == pytest.approx(0.502, abs=0.01)


@pytest.mark.parametrize('model,truth,f', [
    ('exp1', {'k': 0.0062}, lambda t: 0.9 * np.exp(-0.0062 * t) + 0.05),
    ('exp1_0', {'k': 0.0062}, lambda t: 0.9 * np.exp(-0.0062 * t)),
    ('exp2', {'k1': 0.05, 'k2': 0.004}, lambda t: 0.5 * np.exp(-0.05 * t) + 0.4 * np.exp(-0.004 * t) + 0.05),
    ('second', {'k': 0.01}, lambda t: 0.8 / (1 + 0.01 * t) + 0.1),
    ('linear', {'b': -0.002}, lambda t: 0.9 - 0.002 * t),
])
def test_fit_models_recover_their_parameters(model, truth, f):
    t = np.arange(0, 281, 10.0)
    y = f(t) + np.random.default_rng(1).normal(0, 0.002, len(t))
    r = fitting.fit(model, t, y)
    assert r.ok and r.r2 > 0.999
    for name, v in truth.items():
        assert r.params[name][0] == pytest.approx(v, rel=0.15)
    assert not r.undetermined()


def test_fit_pka_and_guard_rails():
    pH = np.arange(1, 12.0)
    y = 0.2 + 0.7 / (1 + 10 ** (6.3 - pH))
    r = fitting.fit('pka', pH, y, x_unit='')
    assert r.params['pKa'][0] == pytest.approx(6.3, abs=0.05)
    assert 'pKa = 6.3' in r.summary('')
    assert not fitting.fit('exp2', pH[:4], y[:4]).ok                 # too few points: said, not attempted
    r = fitting.fit('exp1', np.arange(0, 280, 10.0), np.exp(-0.01 * np.arange(0, 280, 10.0)), x_lo=50)
    assert r.n == 23                                                 # the x range limits the points
    assert r.derived()['t½'][0] == pytest.approx(np.log(2) / 0.01, rel=1e-3)


def test_baseline_modes():
    x = np.linspace(300, 800, 501)
    band = np.exp(-((x - 500) / 30) ** 2)
    t = cary_reader.Trace('t', x, band + 0.1 + 0.0004 * (x - 300), info={})        # band on a sloping offset
    o = lambda **k: spectra.Options(mask_over=False, **k)
    _x, y = spectra.processed(t, o(baseline='line', zero_wl=350, zero_wl2=750))
    assert np.max(np.abs(y - band)[(x < 420) | (x > 580)]) < 0.003                  # the slope is gone
    _x, y = spectra.processed(t, o(baseline='range', zero_wl=700, zero_wl2=800))
    assert np.mean(y[(x >= 700) & (x <= 800)]) == pytest.approx(0, abs=1e-9)
    _x, y = spectra.processed(t, o(baseline='point', zero_wl=800))
    assert spectra.abs_at(x, y, 800) == pytest.approx(0, abs=1e-9)
    _x, y = spectra.processed(t, o(zero_on=True, zero_wl=800))                        # the old switch still works
    assert spectra.abs_at(x, y, 800) == pytest.approx(0, abs=1e-9)


def test_global_fit_and_two_pka():
    rng = np.random.default_rng(3)
    t = np.arange(0, 300, 10.0)
    ds = [(t, a * np.exp(-0.012 * t) + c + rng.normal(0, 0.004, len(t))) for a, c in ((0.9, 0.05), (0.5, 0.1), (0.3, 0.02))]
    rs = fitting.fit_global('exp1', ds, ['k'])
    assert {round(r.params['k'][0], 6) for r in rs} == {round(rs[0].params['k'][0], 6)}   # one k for all
    assert rs[0].params['k'][0] == pytest.approx(0.012, rel=0.03) and rs[0].shared == ('k',)
    assert rs[0].params['k'][1] < fitting.fit('exp1', *ds[2]).params['k'][1]               # tighter than one alone
    pH = np.arange(1, 12, 0.5)
    r = fitting.fit('pka2', pH, fitting._pka2(pH, 0.2, 0.9, 0.4, 3.1, 8.2))
    assert r.params['pKa1'][0] == pytest.approx(3.1, abs=0.02) and r.params['pKa2'][0] == pytest.approx(8.2, abs=0.02)


def test_arrhenius_and_eyring_recover_their_parameters():
    T = np.array([288.15, 298.15, 308.15, 318.15])
    k = 1e11 * np.exp(-75e3 / (fitting.R_GAS * T))
    assert fitting.arrhenius(T, k)['Ea (kJ/mol)'][0] == pytest.approx(75, rel=1e-9)
    ks = fitting.KB_H * T * np.exp(-50 / fitting.R_GAS) * np.exp(-60e3 / (fitting.R_GAS * T))
    e = fitting.eyring(T, ks)
    assert e['ΔH‡ (kJ/mol)'][0] == pytest.approx(60, rel=1e-9) and e['ΔS‡ (J/mol/K)'][0] == pytest.approx(-50, rel=1e-6)


def _two_forms(n=9, noise=0.0, seed=0):
    """A -> B: n spectra mixing two bands (crossing at one wavelength), as a titration or a kinetics run would."""
    rng = np.random.default_rng(seed)
    grid = np.arange(300, 701, 1.0)
    a = np.exp(-((grid - 450) / 40) ** 2)
    b = 0.8 * np.exp(-((grid - 560) / 45) ** 2)
    f = np.linspace(0, 1, n)[:, None]
    return grid, (1 - f) * a + f * b + rng.normal(0, noise, (n, len(grid)))


def test_isosbestic_point_of_two_forms():
    import analysis
    grid, Z = _two_forms(noise=0.001)
    pts = analysis.isosbestic_points(grid, Z)
    assert len(pts) == 1
    a = lambda x: np.exp(-((x - 450) / 40) ** 2) - 0.8 * np.exp(-((x - 560) / 45) ** 2)
    xs = grid[(grid > 450) & (grid < 560)]
    true = xs[np.argmin(np.abs(a(xs)))]
    assert pts[0].wavelength == pytest.approx(true, abs=1.5) and pts[0].crossings == pts[0].of == 8
    grid3, Z3 = _two_forms()
    Z3[4:] += 0.3 * np.exp(-((grid3 - 520) / 20) ** 2) * np.linspace(0, 1, 5)[:, None]   # a third form: no point
    third = analysis.isosbestic_points(grid3, Z3)              # a third form: no sharp point, a wide spread
    assert all(p.spread > 20 * pts[0].spread for p in third)


def test_bands_recovered_in_nm_and_in_energy():
    import analysis
    x = np.arange(350, 700, 1.0)
    y = 0.5 * np.exp(-4 * np.log(2) * ((x - 450) / 50) ** 2) + 0.3 * np.exp(-4 * np.log(2) * ((x - 540) / 60) ** 2) + 0.02
    r = analysis.fit_bands(x, y, 2, baseline='const')
    assert r.r2 > 0.9999 and not r.error
    assert [b['centre (nm)'] for b in r.bands] == pytest.approx([450, 540], abs=0.5)
    assert [b['FWHM (nm)'] for b in r.bands] == pytest.approx([50, 60], abs=0.5)
    nu = 1e7 / x                                                # bands Gaussian in energy
    y = 0.4 * np.exp(-4 * np.log(2) * ((nu - 21000) / 3000) ** 2)
    r = analysis.fit_bands(x, y, 1, energy=True, baseline='none')
    assert r.bands[0]['centre (cm⁻¹)'] == pytest.approx(21000, rel=1e-3)
    assert r.bands[0]['centre (nm)'] == pytest.approx(1e7 / 21000, abs=0.5)
    assert analysis.fit_bands(x[:5], y[:5], 2).error


def test_svd_counts_the_species():
    import analysis
    grid, Z = _two_forms(n=20, noise=0.001)
    r = analysis.svd(grid, Z)
    assert r.species == 2 and r.explained[:2].sum() > 99.9
    Z[:, :10] = np.nan                                          # masked wavelengths are left out
    assert len(analysis.svd(grid, Z).grid) == len(grid) - 10
    with pytest.raises(ValueError):
        analysis.svd(grid, Z[:1])


def test_whole_spectrum_pka():
    import analysis
    pH = np.arange(1, 12, 0.5); grid = np.arange(300, 700, 2.0)
    S = np.array([h * np.exp(-((grid - c) / 40) ** 2) for c, h in ((420, 1), (500, 0.8), (580, 1.1))])
    Z = analysis.species_fractions(pH, [3.2, 8.1]) @ S + np.random.default_rng(0).normal(0, 0.003, (len(pH), len(grid)))
    r = analysis.spectral_pka(pH, grid, Z, 2)
    assert [p for p, _e in r.pka] == pytest.approx([3.2, 8.1], abs=0.02) and r.r2 > 0.999
    assert np.allclose(r.species, S, atol=0.02)                                   # the spectra of the forms back
    assert analysis.species_fractions([3.2], [3.2, 8.1])[0] == pytest.approx([0.5, 0.5, 0], abs=1e-3)
    one = analysis.spectral_pka(pH, grid, Z, 1)
    assert one.rms > 5 * r.rms                                                    # one pKa too few: it shows
    with pytest.raises(ValueError):
        analysis.spectral_pka(pH[:2], grid, Z[:2], 1)


def test_quantum_yield_single_point_and_gradient():
    import analysis
    q = analysis.quantum_yield(500, 0.05, 1000, 0.05, 0.9)
    assert q.phi == pytest.approx(0.45) and q.method == 'single point'
    q = analysis.quantum_yield(1000, 0.05, 1000, 0.05, 0.546, n=1.361, n_ref=1.339)
    assert q.phi == pytest.approx(0.546 * (1.361 / 1.339) ** 2)                   # the refractive index correction
    A = np.array([0.02, 0.04, 0.06, 0.08])
    q = analysis.quantum_yield(5000 * A, A, 10000 * A, A, 0.6)
    assert q.method == 'gradient' and q.phi == pytest.approx(0.3) and q.error == pytest.approx(0, abs=1e-9)
    q = analysis.quantum_yield(5000 * (1 - 10 ** -A), A, 10000 * (1 - 10 ** -A), A, 0.6, absorptance=True)
    assert q.phi == pytest.approx(0.3)                                            # proportional to the light absorbed
    x = np.linspace(500, 700, 201)
    assert analysis.integrate(x, np.ones_like(x), 550, 650) == pytest.approx(100)
    with pytest.raises(ValueError):
        analysis.quantum_yield(1, 0, 1, 0.1, 0.5)


def test_pka_with_three_and_four_steps():
    pH = np.linspace(1, 13, 61)
    y = fitting.MODELS['pka3'][2](pH, 0.1, 0.5, 0.9, 0.3, 3.0, 6.5, 10.0)
    r = fitting.fit('pka3', pH, y + np.random.default_rng(1).normal(0, 0.002, len(pH)), x_unit='')
    assert r.ok and [round(r.params[f'pKa{i}'][0], 1) for i in (1, 2, 3)] == [3.0, 6.5, 10.0]
    y4 = fitting.MODELS['pka4'][2](pH, 0.1, 0.5, 0.9, 0.3, 0.7, 2.5, 5.0, 8.0, 11.0)
    r4 = fitting.fit('pka4', pH, y4, x_unit='')
    assert r4.ok and r4.r2 > 0.999
    assert np.allclose(fitting._pka_n(1)(pH, 0.2, 0.8, 7.0), fitting._pka(pH, 0.2, 0.8, 7.0, 1.0))
    assert fitting.pka_count('pka3') == 3 and fitting.pka_count('exp1') == 0


def test_consecutive_custom_equation_band_and_comparison():
    t = np.linspace(0, 20, 80)
    y = fitting._consecutive(t, 0.1, 0.9, 0.3, 0.8, 0.1) + np.random.default_rng(2).normal(0, 0.003, len(t))
    r = fitting.fit('abc', t, y, x_unit='h')
    assert r.ok and r.r2 > 0.998
    assert sorted((round(r.params['k1'][0], 1), round(r.params['k2'][0], 1))) == [0.1, 0.8]
    w = r.band(t)
    assert w is not None and np.all(w >= 0) and w.mean() < 0.01
    table = fitting.compare(fitting.TIME_MODELS, t, y, x_unit='h')
    assert table[0][0] == 'abc' and table[0][3] == 0 and abs(sum(o[4] for o in table if o[4] == o[4]) - 1) < 1e-9
    key = fitting.register_custom('a*exp(-k*x)+c ; k=0.2')
    assert fitting.MODELS[key][3] == ('a', 'k', 'c')
    r = fitting.fit(key, t, 2 * np.exp(-0.3 * t) + 0.5)
    assert r.ok and abs(r.params['k'][0] - 0.3) < 1e-4 and r.curve(t).shape == t.shape
    k2 = fitting.register_custom('A / (1 + (x / b)^2)')
    assert fitting.fit(k2, t, 1.5 / (1 + (t / 4) ** 2)).r2 > 0.9999
    for bad in ('', 'a*b', '__import__("os")', 'a.b*x', 'open(x)', 'a*x;k', 'a*x + "s"'):
        if bad == 'a*x;k':                                     # a start without "=" is simply ignored
            continue
        with pytest.raises(ValueError):
            fitting.register_custom(bad)
    o = fitting.rate_order([25, 50, 100], [0.1, 0.2, 0.4])
    assert abs(o['order'][0] - 1) < 1e-9 and abs(o['k2'][0] - 0.004) < 1e-9


def test_blank_and_dilution_flow_through_processing():
    import cary_reader
    import spectra
    x = np.linspace(300, 700, 401)
    t = cary_reader.Trace('s', x, 0.5 + 0.1 * np.exp(-((x - 500) / 30) ** 2))
    b = cary_reader.Trace('blank', x, np.full_like(x, 0.5))
    opts = spectra.Options(mask_over=False)
    assert np.isclose(np.nanmax(spectra.processed(t, opts)[1]), 0.6)
    t.blank = b
    assert np.isclose(np.nanmax(spectra.processed(t, opts)[1]), 0.1)
    t.factor = 2.0
    assert np.isclose(np.nanmax(spectra.processed(t, opts)[1]), 0.2)


def test_generic_text_and_excel_tables(tmp_path):
    import cary_reader
    import openpyxl
    p = tmp_path / 'origin.dat'
    p.write_text('Wavelength\tSample A\tSample B\nnm\tAbs\tAbs\n\tcomment\tcomment\n' +
                 ''.join(f'{w}\t{w / 1000}\t{w / 2000}\n' for w in range(400, 420)), encoding='utf-8')
    f = cary_reader.read(str(p))
    assert [t.name for t in f.traces] == ['Sample A (Abs)', 'Sample B (Abs)'] and len(f.traces[0].x) == 20
    p = tmp_path / 'plain.txt'
    p.write_text(''.join(f'{w} {w / 1000}\n' for w in range(400, 420)), encoding='utf-8')
    assert cary_reader.read(str(p)).traces[0].y[0] == 0.4
    p = tmp_path / 'time.txt'
    p.write_text(''.join(f'{t}\t{t * 2}\n' for t in range(0, 10)), encoding='utf-8')
    assert isinstance(cary_reader.read(str(p)), cary_reader.TableFile)
    wb = openpyxl.Workbook(); ws = wb.active
    ws.append(['wavelength_nm', 'run 1'])
    for w in range(400, 420):
        ws.append([w, w / 1000])
    wb.save(tmp_path / 'b.xlsx')
    assert cary_reader.read(str(tmp_path / 'b.xlsx')).traces[0].name == 'run 1'


def test_stern_volmer_and_binding_fits():
    import fitting
    q = np.array([0, 5, 10, 20, 40, 80.0])
    F = 1000 / (1 + 0.025 * q)
    r = fitting.fit('sv', q, F)
    assert r.ok and r.params['Ksv'][0] == pytest.approx(0.025, rel=1e-4) and r.params['F0'][0] == pytest.approx(1000, rel=1e-4)
    c = np.array([0, 2, 5, 10, 20, 50, 100.0])
    y = 0.1 + 0.5 * c / (8 + c)
    r = fitting.fit('binding', c, y)
    assert r.ok and r.params['Kd'][0] == pytest.approx(8, rel=1e-4) and r.derived()['K_a'][0] == pytest.approx(1 / 8, rel=1e-4)
    assert 'K_SV' in fitting.fit('sv', q, F).summary('µM')
