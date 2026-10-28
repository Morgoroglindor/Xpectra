"""
fitting.py - fitting a series (the value at a wavelength against time, pH, ...) to a model. No Qt here.

    r = fitting.fit('exp1', x, y)           # FitResult: r.params {'k': (value, error), ...}, r.r2, r.curve(xs)
    r.summary()                             # 'k = 0.0123 ± 0.0004 min⁻¹ · t½ = 56.4 min · R² = 0.998'

Models (MODELS): first-order exponential (decay or rise, with or without an offset), two exponentials, second order,
linear (zero order) and a titration curve (pKa) for pH series. Starting values come from the data, and the exponential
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


# key: (label, formula, function, parameter names)
MODELS = {
    'exp1': ('First order (exponential)', 'y = A·e^(−k·x) + C', _exp1, ('A', 'k', 'C')),
    'exp1_0': ('First order, no offset', 'y = A·e^(−k·x)', _exp1_0, ('A', 'k')),
    'exp2': ('Two exponentials', 'y = A₁·e^(−k₁·x) + A₂·e^(−k₂·x) + C', _exp2, ('A1', 'k1', 'A2', 'k2', 'C')),
    'second': ('Second order', 'y = A / (1 + k·x) + C', _second, ('A', 'k', 'C')),
    'linear': ('Linear (zero order)', 'y = a + b·x', _linear, ('a', 'b')),
    'pka': ('Titration (pKa)', 'y = low + (high − low) / (1 + 10^(n·(pKa − x)))', _pka, ('low', 'high', 'pKa', 'n')),
}


@dataclass
class FitResult:
    model: str
    params: dict = field(default_factory=dict)              # name -> (value, standard error)
    r2: float = math.nan
    rmse: float = math.nan
    n: int = 0
    error: str = ''                                         # why there is no fit ('' when there is one)
    x_unit: str = 'min'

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
    return {'A1': 'A₁', 'A2': 'A₂', 'k1': 'k₁', 'k2': 'k₂'}.get(name, name)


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
