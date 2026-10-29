"""
fitting.py - fitting a series (the value at a wavelength against time, pH, ...) to a model. No Qt here.

    r = fitting.fit('exp1', x, y)           # FitResult: r.params {'k': (value, error), ...}, r.r2, r.curve(xs)
    r.summary()                             # 'k = 0.0123 ± 0.0004 min⁻¹ · t½ = 56.4 min · R² = 0.998'

Models (MODELS): first-order exponential (decay or rise, with or without an offset), two exponentials, second order,
linear (zero order) and titration curves with 1 to 4 pKa for pH series (PKA_MODELS). Starting values come from the data, and the exponential
rates are searched over the range of x first, so a fit does not need hand-made guesses.
"""
import math
import warnings
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import OptimizeWarning, curve_fit


def _exp1(x, A, k, C):
    return A * np.exp(-k * x) + C


def _exp1_0(x, A, k):
    return A * np.exp(-k * x)


def _exp2(x, A1, k1, A2, k2, C):
    return A1 * np.exp(-k1 * x) + A2 * np.exp(-k2 * x) + C


def _second(x, A, k, C):
    return A / (1 + k * x) + C


def _linear(x, a, b):
    return a + b * x


def _pka(x, low, high, pKa, n):
    return low + (high - low) / (1 + 10 ** (n * (pKa - x)))


def _pka2(x, low, mid, high, pKa1, pKa2):
    """A diprotic acid H2A / HA / A: the signal of each form weighted by its fraction."""
    a = 10.0 ** np.clip(x - pKa1, -30, 30)
    b = 10.0 ** np.clip(2 * x - pKa1 - pKa2, -60, 60)
    return (low + mid * a + high * b) / (1 + a + b)


def _pka_n(n):
    """A polyprotic acid with n pKa (H_nA ... A): the signal of each of the n + 1 forms (y0 ... yn) weighted by its
    fraction; form j has 10^(j·x − pKa₁ − … − pKaⱼ) relative to the most protonated one."""
    def f(x, *p):
        levels, pkas = np.asarray(p[:n + 1], float), np.asarray(p[n + 1:], float)
        x = np.asarray(x, float)
        logs = np.array([j * x - pkas[:j].sum() for j in range(n + 1)])        # log10 of each form, relative
        logs -= logs.max(axis=0)
        w = 10.0 ** np.clip(logs, -300, 0)
        return (levels[:, None] * w).sum(axis=0) / w.sum(axis=0)
    return f


# key: (label, formula, function, parameter names)
MODELS = {
    'exp1': ('First order (exponential)', 'y = A·e^(−k·x) + C', _exp1, ('A', 'k', 'C')),
    'exp1_0': ('First order, no offset', 'y = A·e^(−k·x)', _exp1_0, ('A', 'k')),
    'exp2': ('Two exponentials', 'y = A₁·e^(−k₁·x) + A₂·e^(−k₂·x) + C', _exp2, ('A1', 'k1', 'A2', 'k2', 'C')),
    'second': ('Second order', 'y = A / (1 + k·x) + C', _second, ('A', 'k', 'C')),
    'linear': ('Linear (zero order)', 'y = a + b·x', _linear, ('a', 'b')),
    'pka': ('pKa', 'y = low + (high − low) / (1 + 10^(n·(pKa − x)))', _pka, ('low', 'high', 'pKa', 'n')),
    'pka2': ('pKa (2)', 'y = (low + mid·10^(x−pKa₁) + high·10^(2x−pKa₁−pKa₂)) / (1 + 10^(x−pKa₁) + '
             '10^(2x−pKa₁−pKa₂))', _pka2, ('low', 'mid', 'high', 'pKa1', 'pKa2')),
    'pka3': ('pKa (3)', 'y = Σⱼ yⱼ·10^(j·x − pKa₁ − … − pKaⱼ) / Σⱼ 10^(j·x − pKa₁ − … − pKaⱼ), j = 0 … 3', _pka_n(3),
             ('y0', 'y1', 'y2', 'y3', 'pKa1', 'pKa2', 'pKa3')),
    'pka4': ('pKa (4)', 'y = Σⱼ yⱼ·10^(j·x − pKa₁ − … − pKaⱼ) / Σⱼ 10^(j·x − pKa₁ − … − pKaⱼ), j = 0 … 4', _pka_n(4),
             ('y0', 'y1', 'y2', 'y3', 'y4', 'pKa1', 'pKa2', 'pKa3', 'pKa4')),
}
PKA_MODELS = {1: 'pka', 2: 'pka2', 3: 'pka3', 4: 'pka4'}   # the number of pKa -> the model (the fit bar shows one "pKa")


def pka_count(model):
    """How many pKa a model has (0: not a titration model)."""
    return next((n for n, m in PKA_MODELS.items() if m == model), 0)


@dataclass
class FitResult:
    model: str
    params: dict = field(default_factory=dict)              # name -> (value, standard error)
    r2: float = math.nan
    rmse: float = math.nan
    n: int = 0
    error: str = ''                                         # why there is no fit ('' when there is one)
    x_unit: str = 'min'
    shared: tuple = ()                                      # parameters fitted in common with other series (global fit)

    @property
    def ok(self):
        return not self.error

    def curve(self, xs):
        f = MODELS[self.model][2]
        return f(np.asarray(xs, float), *[v for v, _e in self.params.values()])

    def derived(self):
        """Half-lives and the like: {'t½': (value, error)}."""
        p, out = self.params, {}
        if self.model in ('exp1', 'exp1_0') and p['k'][0] > 0:
            k, ek = p['k']
            out['t½'] = (math.log(2) / k, math.log(2) / k ** 2 * ek)
            out['τ'] = (1 / k, ek / k ** 2)
        elif self.model == 'exp2':
            for i in '12':
                k, ek = p['k' + i]
                if k > 0:
                    out['t½' + ('₁' if i == '1' else '₂')] = (math.log(2) / k, math.log(2) / k ** 2 * ek)
        elif self.model == 'second' and p['k'][0] > 0:
            k, ek = p['k']
            out['t½'] = (1 / k, ek / k ** 2)                 # the time to lose half of A
        return out

    def undetermined(self):
        """Parameters the data do not pin down: an error larger than the value (too many parameters for the data)."""
        return [n for n, (v, e) in self.params.items() if not (math.isfinite(e) and abs(e) < abs(v))]

    def summary(self, unit=None):
        """'k = 0.0123 ± 0.0004 min⁻¹ · t½ = 56.4 ± 1.8 min · R² = 0.998' (unit: the x unit, e.g. 'min')."""
        if not self.ok:
            return self.error
        u = self.x_unit if unit is None else unit
        parts = []
        for name, (v, e) in self.params.items():
            suffix = f' {u}⁻¹' if u and name.startswith('k') else ''
            parts.append(f'{_label(name)} = {_num(v, e)}{suffix}')
        for name, (v, e) in self.derived().items():
            parts.append(f'{name} = {_num(v, e)}{" " + u if u else ""}')
        parts.append(f'R² = {self.r2:.4f}')
        bad = self.undetermined()
        if bad:
            parts.append('⚠ not determined by these data: ' + ', '.join(_label(n) for n in bad))
        return ' · '.join(parts)


def _label(name):
    return {'A1': 'A₁', 'A2': 'A₂', 'k1': 'k₁', 'k2': 'k₂', 'pKa1': 'pKa₁', 'pKa2': 'pKa₂', 'pKa3': 'pKa₃',
            'pKa4': 'pKa₄', 'y0': 'y₀', 'y1': 'y₁', 'y2': 'y₂', 'y3': 'y₃', 'y4': 'y₄'}.get(name, name)


def _num(v, e):
    """'0.0123 ± 0.0004': the value to the precision of its error (4 significant digits without one)."""
    if not math.isfinite(v):
        return 'n/a'
    if not (e and math.isfinite(e) and e > 0):
        return f'{v:.4g}'
    d = max(0, 1 - int(math.floor(math.log10(e))))
    d = min(d, 8)
    return f'{v:.{d}f} ± {e:.{d}f}'


def fit(model, x, y, x_lo=None, x_hi=None, x_unit='min'):
    """Fit y(x) to MODELS[model] using the finite points inside [x_lo, x_hi]."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y)
    if x_lo is not None:
        m &= x >= x_lo
    if x_hi is not None:
        m &= x <= x_hi
    x, y = x[m], y[m]
    o = np.argsort(x, kind='stable'); x, y = x[o], y[o]
    _label_, _f, f, names = MODELS[model]
    res = FitResult(model, n=len(x), x_unit=x_unit)
    if len(x) < len(names) + 1:
        res.error = f'{len(x)} points: a {MODELS[model][0].lower()} fit needs at least {len(names) + 1}'
        return res
    if np.ptp(x) == 0:
        res.error = 'all points at the same x'
        return res
    try:
        with np.errstate(over='ignore', invalid='ignore'), warnings.catch_warnings():
            warnings.simplefilter('ignore', OptimizeWarning)    # no errors estimated: shown as such, and flagged
            p, cov = _fit(model, f, x, y)                       # (trial rates far off overflow on the way)
    except (RuntimeError, ValueError, FloatingPointError) as e:
        res.error = f'the fit did not converge ({e.__class__.__name__})'
        return res
    with np.errstate(invalid='ignore'):
        err = np.sqrt(np.diag(cov)) if cov is not None and np.all(np.isfinite(cov)) else np.full(len(p), np.nan)
    resid = y - f(x, *p)
    ss = float(np.sum((y - y.mean()) ** 2))
    res.params = {n: (float(v), float(e)) for n, v, e in zip(names, p, err)}
    res.r2 = 1 - float(np.sum(resid ** 2)) / ss if ss > 0 else math.nan
    res.rmse = float(np.sqrt(np.mean(resid ** 2)))
    return res


def _fit(model, f, x, y):
    """curve_fit from starting values taken from the data; for the exponentials, the best of several rates."""
    span = float(np.ptp(x))
    y0, y1 = float(y[0]), float(y[-1])
    kw = dict(maxfev=20000)
    if model == 'linear':
        b, a = np.polyfit(x, y, 1)
        return curve_fit(f, x, y, p0=[a, b], **kw)
    if model == 'pka':
        lo, hi = y0, y1
        mid = (lo + hi) / 2
        i = int(np.argmin(np.abs(y - mid)))
        return curve_fit(f, x, y, p0=[lo, hi, float(x[i]), 1.0], **kw)
    if model == 'pka2':                                     # the two steepest steps, tried in a few spreads
        best = None
        for a, b in ((1 / 3, 2 / 3), (1 / 4, 3 / 4), (1 / 5, 1 / 2), (1 / 2, 4 / 5)):
            p1, p2 = x[0] + a * span, x[0] + b * span
            mid = float(np.interp((p1 + p2) / 2, x, y))
            try:
                p, cov = curve_fit(f, x, y, p0=[y0, mid, y1, p1, p2], **kw)
            except (RuntimeError, ValueError, FloatingPointError):
                continue
            sse = float(np.sum((y - f(x, *p)) ** 2))
            if best is None or sse < best[0]:
                best = (sse, p, cov)
        if best is None:
            raise RuntimeError('no start converged')
        p, cov = best[1], best[2]
        if p[3] > p[4]:                                     # pKa1 the lower one
            p = p[[2, 1, 0, 4, 3]]; cov = cov[np.ix_([2, 1, 0, 4, 3], [2, 1, 0, 4, 3])]
        return p, cov
    if model in ('pka3', 'pka4'):                           # the pKa spread over x in a few ways; the best fit wins
        n = pka_count(model)
        best = None
        for a, b in ((1 / (n + 1), n / (n + 1)), (0.1, 0.9), (0.2, 0.8), (0.05, 0.6), (0.4, 0.95), (0.25, 0.65)):
            pk = list(x[0] + np.linspace(a, b, n) * span)
            edges = [x[0]] + [(pk[i] + pk[i + 1]) / 2 for i in range(n - 1)] + [x[-1]]
            levels = [y0] + [float(np.interp(e, x, y)) for e in edges[1:-1]] + [y1]
            try:
                p, cov = curve_fit(f, x, y, p0=levels + pk, **kw)
            except (RuntimeError, ValueError, FloatingPointError):
                continue
            sse = float(np.sum((y - f(x, *p)) ** 2))
            if np.all(np.isfinite(p)) and (best is None or sse < best[0]):
                best = (sse, p, cov)
        if best is None:
            raise RuntimeError('no start converged')
        return best[1], best[2]
    rates = np.geomspace(0.1, 30, 12) / span                # rates whose 1/k spans the data range
    best = None
    for k in rates:
        try:
            if model == 'exp1':
                p0 = [y0 - y1, k, y1]
            elif model == 'exp1_0':
                p0 = [y0, k]
            elif model == 'second':
                p0 = [y0 - y1, k, y1]
            else:                                           # exp2: a fast and a slow part
                p0 = [(y0 - y1) * 0.5, 3 * k, (y0 - y1) * 0.5, k / 3, y1]
            p, cov = curve_fit(f, x, y, p0=p0, **kw)
        except (RuntimeError, ValueError, FloatingPointError):
            continue
        sse = float(np.sum((y - f(x, *p)) ** 2))
        if np.all(np.isfinite(p)) and (best is None or sse < best[0]):
            best = (sse, p, cov)
    if best is None:
        raise RuntimeError('no starting rate converged')
    p, cov = best[1], best[2]
    if model == 'exp2' and p[1] < p[3]:                     # report the fast component first
        p = p[[2, 3, 0, 1, 4]]
        cov = cov[np.ix_([2, 3, 0, 1, 4], [2, 3, 0, 1, 4])]
    return p, cov


# ------------------------------------------------------------------------------------------------ global fits
def fit_global(model, datasets, shared, x_lo=None, x_hi=None, x_unit='min'):
    """Fit several series at once with the parameters named in `shared` common to all of them (e.g. one rate k for
    every cell, or one pKa for every wavelength) and the others their own. datasets: [(x, y)]. Returns a FitResult per
    series; shared parameters carry the same value and error in each, and R² is each series' own.
    Starting values: each series fitted alone, the shared ones their median."""
    shared = tuple(p for p in shared if p in MODELS[model][3])
    if not shared or len(datasets) < 2:
        return [fit(model, x, y, x_lo, x_hi, x_unit) for x, y in datasets]
    names = MODELS[model][3]
    f = MODELS[model][2]
    alone = [fit(model, x, y, x_lo, x_hi, x_unit) for x, y in datasets]
    if not all(r.ok for r in alone):
        bad = [i + 1 for i, r in enumerate(alone) if not r.ok]
        out = []
        for r in alone:
            r2 = FitResult(model, x_unit=x_unit, n=r.n)
            r2.error = f'global fit needs every series to fit alone first (series {bad} did not)'
            out.append(r2)
        return out
    own = [p for p in names if p not in shared]
    data = []
    for x, y in datasets:
        x, y = np.asarray(x, float), np.asarray(y, float)
        m = np.isfinite(x) & np.isfinite(y)
        if x_lo is not None:
            m &= x >= x_lo
        if x_hi is not None:
            m &= x <= x_hi
        data.append((x[m], y[m]))
    p0 = [float(np.median([r.params[p][0] for r in alone])) for p in shared]
    for r in alone:
        p0 += [r.params[p][0] for p in own]

    def unpack(v):
        common = dict(zip(shared, v[:len(shared)]))
        out, k = [], len(shared)
        for _ in data:
            d = dict(common); d.update(zip(own, v[k:k + len(own)])); k += len(own)
            out.append([d[p] for p in names])
        return out

    def resid(v):
        return np.concatenate([y - f(x, *ps) for (x, y), ps in zip(data, unpack(v))])

    from scipy.optimize import least_squares
    with np.errstate(over='ignore', invalid='ignore'):
        sol = least_squares(resid, np.array(p0, float), x_scale='jac', max_nfev=20000)
    J = sol.jac
    dof = max(len(sol.fun) - len(sol.x), 1)
    s2 = float(np.sum(sol.fun ** 2)) / dof
    try:
        cov = np.linalg.inv(J.T @ J) * s2
        err = np.sqrt(np.clip(np.diag(cov), 0, None))
    except np.linalg.LinAlgError:
        err = np.full(len(sol.x), np.nan)
    errs = unpack(err)
    results = []
    for (x, y), ps, es in zip(data, unpack(sol.x), errs):
        r = FitResult(model, n=len(x), x_unit=x_unit, shared=shared)
        r.params = {p: (float(v), float(e)) for p, v, e in zip(names, ps, es)}
        resid_i = y - f(x, *ps)
        ss = float(np.sum((y - y.mean()) ** 2))
        r.r2 = 1 - float(np.sum(resid_i ** 2)) / ss if ss > 0 else math.nan
        r.rmse = float(np.sqrt(np.mean(resid_i ** 2)))
        results.append(r)
    return results


# ------------------------------------------------------------------------------------------------ rate against temperature
R_GAS = 8.314462618                                         # J mol-1 K-1
KB_H = 1.380649e-23 / 6.62607015e-34                        # Boltzmann / Planck, s-1 K-1


def arrhenius(T_K, k):
    """ln k = ln A - Ea / (R T): Ea (kJ/mol) and ln A with their standard errors, from rates k (any unit) at T (K)."""
    from scipy.stats import linregress
    T_K, k = np.asarray(T_K, float), np.asarray(k, float)
    m = np.isfinite(T_K) & np.isfinite(k) & (k > 0) & (T_K > 0)
    if m.sum() < 2:
        raise ValueError('needs rates at two temperatures or more')
    r = linregress(1 / T_K[m], np.log(k[m]))
    se = r.stderr if m.sum() > 2 else math.nan
    ie = r.intercept_stderr if m.sum() > 2 else math.nan
    return {'Ea (kJ/mol)': (-r.slope * R_GAS / 1000, se * R_GAS / 1000), 'ln A': (r.intercept, ie),
            'R²': (r.rvalue ** 2, math.nan), 'slope': r.slope, 'intercept': r.intercept}


def eyring(T_K, k_per_s):
    """ln(k/T) = ln(kB/h) + ΔS‡/R - ΔH‡/(R T): ΔH‡ (kJ/mol), ΔS‡ (J/mol/K) and ΔG‡ at 298.15 K, from rates in s-1."""
    from scipy.stats import linregress
    T_K, k = np.asarray(T_K, float), np.asarray(k_per_s, float)
    m = np.isfinite(T_K) & np.isfinite(k) & (k > 0) & (T_K > 0)
    if m.sum() < 2:
        raise ValueError('needs rates at two temperatures or more')
    r = linregress(1 / T_K[m], np.log(k[m] / T_K[m]))
    se = r.stderr if m.sum() > 2 else math.nan
    ie = r.intercept_stderr if m.sum() > 2 else math.nan
    dH = -r.slope * R_GAS
    dS = (r.intercept - math.log(KB_H)) * R_GAS
    dG = dH - 298.15 * dS
    return {'ΔH‡ (kJ/mol)': (dH / 1000, se * R_GAS / 1000), 'ΔS‡ (J/mol/K)': (dS, ie * R_GAS),
            'ΔG‡ 298 K (kJ/mol)': (dG / 1000, math.nan), 'R²': (r.rvalue ** 2, math.nan),
            'slope': r.slope, 'intercept': r.intercept}
