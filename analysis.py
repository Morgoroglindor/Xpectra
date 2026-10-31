"""
analysis.py - analyses of a set of spectra (no Qt here):

    isosbestic_points(grid, Z)          wavelengths where the spectra of a series all cross (A -> B with no third form)
    fit_bands(x, y, n, ...)             a spectrum as a sum of Gaussian / Lorentzian bands (in nm or in energy)
    svd(Z)                              singular values, spectral components and their profiles; how many species
    spectral_pka(values, grid, Z, n)    pKa from whole spectra of a titration, and the spectra of the forms
    quantum_yield(F, A, F_ref, ...)     relative fluorescence quantum yield (single point or gradient)

Z is a matrix of spectra on a common wavelength grid (rows: spectra, e.g. spectra.series_matrix()).
"""
import math
from dataclasses import dataclass, field

import numpy as np
from scipy import signal
from scipy.optimize import curve_fit


# ------------------------------------------------------------------------------------------------ isosbestic points
EDGE = 10.0                                                 # nm at each end of the scans where crossings are ignored


@dataclass
class Isosbestic:
    wavelength: float                                       # nm (median of the crossings)
    value: float                                            # the mean absorbance there
    spread: float                                           # standard deviation of the spectra there
    crossings: int                                          # spectra crossing the first one near here
    of: int                                                 # spectra compared (all but the first)


def isosbestic_points(grid, Z, share=0.75, window=6.0, strong=0.2):
    """Isosbestic points of the spectra Z (rows, in the order of the series: the first is the reference) on grid
    (nm, ascending): where at least `share` of the spectra cross the first one within +- window nm (real data scatter
    by several nm), and the spectra differ around there (within 20 nm the differences reach `strong` of their largest
    anywhere: no crossings in the noise of a flat baseline). Rows with NaN where masked."""
    Z = np.asarray(Z, float)
    if Z.shape[0] < 3:
        return []
    D = Z[1:] - Z[0]
    big = np.nanmax(np.abs(D))
    if not big > 0:
        return []
    cross = []                                              # (wavelength, spectrum)
    for i, d in enumerate(D):
        ok = np.isfinite(d[:-1]) & np.isfinite(d[1:])
        s = ok & (np.sign(d[:-1]) * np.sign(d[1:]) < 0)
        for j in np.flatnonzero(s):
            x0, x1, d0, d1 = grid[j], grid[j + 1], d[j], d[j + 1]
            cross.append((x0 + (x1 - x0) * d0 / (d0 - d1), i))
    if not cross:
        return []
    cross.sort()
    pos = np.array([w for w, _i in cross])
    clusters = []                                           # the densest +- window spots first, each taken once
    left = np.ones(len(cross), bool)
    while left.any():
        best, best_set = None, set()
        for j in np.flatnonzero(left):
            near = left & (np.abs(pos - pos[j]) <= window)
            got = {cross[k][1] for k in np.flatnonzero(near)}
            if len(got) > len(best_set):
                best, best_set = j, got
        near = left & (np.abs(pos - pos[best]) <= window)
        clusters.append([cross[k] for k in np.flatnonzero(near)])
        left &= ~near
    out, n = [], D.shape[0]
    for cl in clusters:
        spectra_in = {i for _w, i in cl}
        if len(spectra_in) < max(2, share * n):
            continue
        w = float(np.median([w for w, _i in cl]))
        if w < grid[0] + EDGE or w > grid[-1] - EDGE:       # the ends of a scan are its noisiest part
            continue
        near = (grid >= w - 20) & (grid <= w + 20)
        if not near.any() or np.nanmax(np.abs(D[:, near])) < strong * big:
            continue
        col = np.array([np.interp(w, grid, z) for z in Z])
        col = col[np.isfinite(col)]
        out.append(Isosbestic(w, float(np.mean(col)), float(np.std(col)), len(spectra_in), n))
    return out


# ------------------------------------------------------------------------------------------------ band deconvolution
SHAPES = (('gauss', 'Gaussian'), ('lorentz', 'Lorentzian'))


def _band(x, c, w, h, shape):
    """A band of centre c, full width at half maximum w and height h."""
    if shape == 'lorentz':
        return h / (1 + ((x - c) / (w / 2)) ** 2)
    return h * np.exp(-4 * math.log(2) * ((x - c) / w) ** 2)


@dataclass
class BandFit:
    x: np.ndarray                                           # nm, the range fitted
    y: np.ndarray
    total: np.ndarray = None
    components: list = field(default_factory=list)          # arrays, one per band, on x
    baseline: np.ndarray = None
    bands: list = field(default_factory=list)               # dicts: centre (nm), fwhm (nm), height, area, share (%)
    r2: float = math.nan
    error: str = ''


def band_starts(x, y, n):
    """Starting centres (nm) for n bands: the deepest minima of the 2nd derivative (bands, also hidden ones), then
    evenly spread if there are fewer."""
    step = float(np.median(np.diff(x))) or 1.0
    w = max(5, int(round(15 / step)) | 1)
    if len(y) > w + 2:
        d2 = signal.savgol_filter(y, w, 3, deriv=2)
        idx, props = signal.find_peaks(-d2, prominence=0)
        order = np.argsort(-props['prominences'])
        starts = sorted(float(x[i]) for i in idx[order][:n])
    else:
        starts = []
    if len(starts) < n:
        extra = np.linspace(x[0], x[-1], n + 2)[1:-1]
        starts = sorted(starts + [float(e) for e in extra[:n - len(starts)]])
    return starts


def fit_bands(x, y, n, shape='gauss', energy=False, baseline='const', starts=None):
    """y(x) (x in nm, ascending, finite) as n bands + a baseline ('none', 'const' or 'linear'). energy=True fits the
    bands in wavenumber (cm-1; symmetric in energy, as absorption bands are) and reports them back in nm."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    res = BandFit(x, y)
    if len(x) < 3 * n + 3:
        res.error = 'too few points for that many bands'
        return res
    u = 1e7 / x if energy else x                            # the axis the bands are symmetric on
    starts = list(starts) if starts else band_starts(x, y, n)
    c0 = [1e7 / s if energy else s for s in starts]
    span = float(u.max() - u.min())
    w0 = span / (2 * n)
    h0 = [max(float(np.interp(c, u[::-1] if energy else u, y[::-1] if energy else y)), 1e-6) for c in c0]
    nb = {'none': 0, 'const': 1, 'linear': 2}[baseline]

    def model(uu, *p):
        out = np.zeros_like(uu)
        for k in range(n):
            out = out + _band(uu, p[3 * k], p[3 * k + 1], p[3 * k + 2], shape)
        if nb >= 1:
            out = out + p[3 * n]
        if nb == 2:
            out = out + p[3 * n + 1] * (uu - u.mean())
        return out
    p0, lo, hi = [], [], []
    w_min = max(3 * float(np.median(np.abs(np.diff(u)))), span / 50)   # no needle bands (3 points, 2 % of the range)
    for c, h in zip(c0, h0):
        p0 += [c, max(w0, 2 * w_min), h]; lo += [u.min() - 0.1 * span, w_min, 0]; hi += [u.max() + 0.1 * span, span * 2, np.inf]
    if nb >= 1:
        p0.append(0.0); lo.append(-np.inf); hi.append(np.inf)
    if nb == 2:
        p0.append(0.0); lo.append(-np.inf); hi.append(np.inf)
    try:
        p, _cov = curve_fit(model, u, y, p0=p0, bounds=(lo, hi), maxfev=40000)
    except (RuntimeError, ValueError) as e:
        res.error = f'the fit did not converge ({e.__class__.__name__})'
        return res
    res.total = model(u, *p)
    res.components = [_band(u, p[3 * k], p[3 * k + 1], p[3 * k + 2], shape) for k in range(n)]
    base = np.zeros_like(u)
    if nb >= 1:
        base = base + p[3 * n]
    if nb == 2:
        base = base + p[3 * n + 1] * (u - u.mean())
    res.baseline = base
    areas = [float(abs(np.trapezoid(cmp, x))) for cmp in res.components]   # in nm, whatever the fit axis
    total_area = sum(areas) or 1.0
    for k in range(n):
        c, w, h = p[3 * k], p[3 * k + 1], p[3 * k + 2]
        if energy:
            centre = 1e7 / c
            fwhm = 1e7 / (c - w / 2) - 1e7 / (c + w / 2)
        else:
            centre, fwhm = c, w
        res.bands.append({'centre (nm)': float(centre), 'FWHM (nm)': float(fwhm), 'height': float(h),
                          'area': areas[k], 'share (%)': 100 * areas[k] / total_area,
                          **({'centre (cm⁻¹)': float(c), 'FWHM (cm⁻¹)': float(w)} if energy else {})})
    order = np.argsort([b['centre (nm)'] for b in res.bands])
    res.bands = [res.bands[i] for i in order]
    res.components = [res.components[i] for i in order]
    ss = float(np.sum((y - y.mean()) ** 2))
    res.r2 = 1 - float(np.sum((y - res.total) ** 2)) / ss if ss > 0 else math.nan
    return res


# ------------------------------------------------------------------------------------------------ SVD
EXPLAINED = 99.9                                            # % of the variance the estimated species explain


@dataclass
class SVDResult:
    s: np.ndarray                                           # singular values
    spectra: np.ndarray                                     # rows: the spectral components (on the grid kept)
    profiles: np.ndarray                                    # rows: their weight in each spectrum (against the variable)
    grid: np.ndarray                                        # wavelengths kept (no NaN in any spectrum)
    explained: np.ndarray                                   # share of the variance (%)
    species: int                                            # the estimated number of components above the noise


def svd(grid, Z, max_components=8):
    """Singular value decomposition of the spectra Z (rows) on grid: Z = sum_k s_k * profile_k (x) spectrum_k.
    Wavelengths where any spectrum is NaN (masked) are left out. The number of species is estimated as the components
    it takes to explain EXPLAINED % of the variance (the rest: noise, drift) - an estimate to weigh against the
    singular values themselves (a clear drop after the last real one)."""
    Z = np.asarray(Z, float)
    keep = np.all(np.isfinite(Z), axis=0)
    g, M = np.asarray(grid)[keep], Z[:, keep]
    if M.shape[0] < 2 or M.shape[1] < 3:
        raise ValueError('needs at least two spectra sharing three wavelengths')
    U, s, Vt = np.linalg.svd(M, full_matrices=False)
    k = min(max_components, len(s))
    var = s ** 2 / np.sum(s ** 2) * 100
    species = int(np.searchsorted(np.cumsum(var), EXPLAINED) + 1)
    species = max(1, min(species, k))
    for i in range(k):                                      # a sign that reads: the spectral component mostly positive
        if np.sum(Vt[i]) < 0:
            Vt[i] *= -1; U[:, i] *= -1
    return SVDResult(s[:k], Vt[:k], (U[:, :k] * s[:k]).T, g, var[:k], species)


# ------------------------------------------------------------------------------------------------ whole-spectrum pKa
@dataclass
class PkaResult:
    pka: list                                               # [(value, standard error)] in ascending order
    species: np.ndarray                                     # rows: the spectrum of each form, most protonated first
    grid: np.ndarray                                        # wavelengths used
    values: np.ndarray                                      # pH of the spectra used
    fitted: np.ndarray                                      # the model of each spectrum (rows) on grid
    data: np.ndarray                                        # the spectra fitted (rows) on grid
    r2: float = math.nan
    rms: float = math.nan

    def fractions(self, pH):
        return species_fractions(pH, [p for p, _e in self.pka])


def species_fractions(pH, pkas):
    """Fractions of the n+1 forms of an acid with n pKa (H_nA first) at each pH: rows pH, columns forms."""
    pH = np.atleast_1d(np.asarray(pH, float))
    logs = [np.zeros_like(pH)]                              # log10 of [H_(n-i)A] / [H_nA]
    for p in pkas:
        logs.append(logs[-1] + pH - p)
    L = np.array(logs).T
    L -= L.max(axis=1, keepdims=True)
    F = 10.0 ** L
    return F / F.sum(axis=1, keepdims=True)


def spectral_pka(values, grid, Z, n_pka=1, starts=None):
    """pKa from whole spectra (rows of Z at the pH in values): every spectrum is a mix of n_pka + 1 forms in the
    proportions the pKa give (Henderson-Hasselbalch); for each set of pKa the spectra of the forms come from linear
    least squares, and the pKa are what makes the residual smallest over all wavelengths at once. Wavelengths where any
    spectrum is NaN are left out."""
    from scipy.optimize import least_squares
    values = np.asarray(values, float)
    Z = np.asarray(Z, float)
    keep = np.all(np.isfinite(Z), axis=0)
    g, M = np.asarray(grid)[keep], Z[:, keep]
    n = len(values)
    if n < n_pka + 2 or M.shape[1] < 2:
        raise ValueError(f'needs at least {n_pka + 2} spectra sharing two wavelengths for {n_pka} pKa')

    def resid(p):
        C = species_fractions(values, np.sort(p))
        S, *_ = np.linalg.lstsq(C, M, rcond=None)
        return (M - C @ S).ravel()
    lo, hi = float(values.min()), float(values.max())
    if starts is None:                                      # the best of a coarse grid of starting points
        cands = np.linspace(lo, hi, 9)[1:-1]
        best = None
        import itertools
        for combo in itertools.combinations(cands, n_pka):
            ss = float(np.sum(resid(np.array(combo)) ** 2))
            if best is None or ss < best[0]:
                best = (ss, np.array(combo))
        starts = best[1]
    r = least_squares(resid, np.asarray(starts, float), bounds=(lo - 1.5, hi + 1.5))
    p = np.sort(r.x)
    C = species_fractions(values, p)
    S, *_ = np.linalg.lstsq(C, M, rcond=None)
    fit = C @ S
    ss = float(np.sum((M - fit) ** 2))
    dof = max(M.size - n_pka - S.size, 1)
    try:
        cov = np.linalg.inv(r.jac.T @ r.jac) * ss / dof
        err = np.sqrt(np.abs(np.diag(cov)))[np.argsort(r.x)]
    except np.linalg.LinAlgError:
        err = np.full(n_pka, np.nan)
    tot = float(np.sum((M - M.mean()) ** 2))
    return PkaResult([(float(a), float(e)) for a, e in zip(p, err)], S, g, values, fit, M,
                     1 - ss / tot if tot > 0 else math.nan, math.sqrt(ss / M.size))


# ------------------------------------------------------------------------------------------------ global kinetics
def sequential_populations(t, rates):
    """A -> B -> ... first order: the share of each of the len(rates) + 1 species at times t (from 0), starting all as
    the first (Bateman); nearly equal rates are nudged apart, which changes nothing that can be measured."""
    t = np.asarray(t, float)
    k = np.array(list(rates), float)
    for i in range(len(k)):
        for j in range(i):
            if abs(k[i] - k[j]) < 1e-6 * max(abs(k[i]), abs(k[j]), 1e-30):
                k[i] *= 1 + 1e-5 * (i - j)
    n = len(k)
    C = np.zeros((len(t), n + 1))
    for j in range(n):                                      # species j decays with k[j]
        total = np.zeros(len(t))
        for i in range(j + 1):
            d = np.prod([k[m] - k[i] for m in range(j + 1) if m != i])
            total += np.exp(-k[i] * t) / d
        C[:, j] = np.prod(k[:j]) * total
    C[:, n] = 1 - C[:, :n].sum(axis=1)
    return C


@dataclass
class GlobalKinetics:
    rates: list                                             # [(k, error)], as fitted
    orders: list                                            # [{'rates', 'spectra', 'populations', 'negative'}] best first
    grid: np.ndarray                                        # the wavelengths used
    times: np.ndarray                                       # from the first scan
    fit: np.ndarray
    data: np.ndarray
    r2: float
    rmse: float
    at_limit: bool = False                                  # a rate at SLOWEST_RATE: a steady drift, not a step


SLOWEST_RATE = 0.05                                         # per the length of the run (t½ about 14 runs)


def global_kinetics(times, grid, Z, n_steps=2):
    """A -> B (-> C (-> D)) over whole spectra (rows of Z at `times`): for each set of rates the species' spectra come from
    linear least squares, and the rates are what makes the residual smallest over all wavelengths at once. Wavelengths
    where any spectrum is NaN are left out. The same curves fit whichever rate belongs to which step, so `orders` holds
    every assignment with the share of negative absorbance its spectra would need (a species cannot absorb less than
    nothing): lowest first. Time zero is the first scan."""
    import itertools
    from scipy.optimize import least_squares
    times = np.asarray(times, float)
    order = np.argsort(times, kind='stable')
    times = times[order] - times[order][0]
    Z = np.asarray(Z, float)[order]
    keep = np.all(np.isfinite(Z), axis=0)
    g, M = np.asarray(grid)[keep], Z[:, keep]
    if len(times) < n_steps + 3 or M.shape[1] < 2:
        raise ValueError(f'needs at least {n_steps + 3} spectra sharing two wavelengths for {n_steps} steps')
    span = float(times.max())
    if span <= 0:
        raise ValueError('all the spectra at the same time')

    def resid(logk):
        C = sequential_populations(times, np.exp(logk))
        S, *_ = np.linalg.lstsq(C, M, rcond=None)
        return (M - C @ S).ravel()
    slowest = np.log(SLOWEST_RATE / span)                   # slower than this is a drift: the run cannot time it
    grid_k = np.log(np.geomspace(0.1, 40, 10) / span)
    tried = sorted(((float(np.sum(resid(np.array(c)) ** 2)), c) for c in itertools.combinations(grid_k, n_steps)),
                   key=lambda s: s[0])
    best = None
    for _ss, start in tried[:4]:
        r = least_squares(resid, np.array(start), x_scale=1.0, bounds=(slowest, np.log(1e4 / span)))
        if best is None or r.cost < best.cost:
            best = r
    k = np.exp(best.x)
    fit_C = sequential_populations(times, k)
    S, *_ = np.linalg.lstsq(fit_C, M, rcond=None)
    fit = fit_C @ S
    ss = float(np.sum((M - fit) ** 2))
    dof = max(M.size - n_steps - S.size, 1)
    try:
        cov = np.linalg.inv(best.jac.T @ best.jac) * ss / dof
        err = k * np.sqrt(np.abs(np.diag(cov)))
    except np.linalg.LinAlgError:
        err = np.full(n_steps, np.nan)
    orders = []
    for perm in itertools.permutations(range(n_steps)):
        ks = k[list(perm)]
        C = sequential_populations(times, ks)
        Si, *_ = np.linalg.lstsq(C, M, rcond=None)
        total = float(np.sum(np.abs(Si))) or 1.0
        orders.append({'rates': [(float(k[i]), float(err[i])) for i in perm], 'spectra': Si, 'populations': C,
                       'negative': float(-np.sum(Si[Si < 0])) / total,
                       'peak': float(np.nanmax(np.abs(Si)))})
    orders.sort(key=lambda o: o['negative'])
    tot = float(np.sum((M - M.mean()) ** 2))
    return GlobalKinetics([(float(a), float(b)) for a, b in zip(k, err)], orders, g, times, fit, M,
                          1 - ss / tot if tot > 0 else math.nan, math.sqrt(ss / M.size),
                          bool(np.any(k < 1.05 * SLOWEST_RATE / span)))


# ------------------------------------------------------------------------------------------------ quantum yield
# Fluorescence standards: (name, quantum yield, solvent, refractive index). Literature values (Brouwer, Pure Appl. Chem.
# 83, 2213 (2011) and the papers it cites); they are starting points - use the value your lab uses (it is editable).
QY_STANDARDS = (
    ('Quinine sulfate, 0.5 M H₂SO₄', 0.546, '0.5 M H₂SO₄', 1.339),
    ('Quinine sulfate, 0.1 M HClO₄', 0.60, '0.1 M HClO₄', 1.333),
    ('Fluorescein, 0.1 M NaOH', 0.925, '0.1 M NaOH', 1.334),
    ('Rhodamine 6G, ethanol', 0.94, 'Ethanol', 1.361),
    ('Rhodamine 101, ethanol', 0.913, 'Ethanol', 1.361),
    ('Cresyl violet, methanol', 0.54, 'Methanol', 1.329),
    ('Coumarin 153, ethanol', 0.53, 'Ethanol', 1.361),
)
SOLVENTS = (('Water', 1.333), ('0.1 M NaOH', 1.334), ('0.5 M H₂SO₄', 1.339), ('0.1 M HClO₄', 1.333),
            ('Methanol', 1.329), ('Ethanol', 1.361), ('Acetonitrile', 1.344), ('Ethyl acetate', 1.372),
            ('Acetone', 1.359), ('THF', 1.407), ('Dichloromethane', 1.424), ('Chloroform', 1.446),
            ('DMF', 1.431), ('DMSO', 1.479), ('Toluene', 1.497), ('Cyclohexane', 1.426))


def integrate(x, y, lo, hi):
    """The area under y(x) between lo and hi (nm); NaN points left out."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = (x >= lo) & (x <= hi) & np.isfinite(y)
    if m.sum() < 2:
        return math.nan
    o = np.argsort(x[m])
    return float(np.trapezoid(y[m][o], x[m][o]))


def light_absorbed(A, absorptance=False):
    """What the fluorescence is proportional to: A itself (dilute), or the fraction of light absorbed, 1 - 10^-A."""
    A = np.asarray(A, float)
    return 1 - 10 ** -A if absorptance else A


@dataclass
class QuantumYield:
    phi: float
    error: float                                            # standard error (gradient method), else NaN
    method: str                                             # 'single point' / 'gradient'
    slope: float = math.nan                                 # integrated F per unit absorbed (sample)
    slope_ref: float = math.nan


def quantum_yield(F, A, F_ref, A_ref, phi_ref, n=1.333, n_ref=1.333, absorptance=False):
    """Relative quantum yield: phi = phi_ref * (F / f(A)) / (F_ref / f(A_ref)) * n^2 / n_ref^2, F the integrated
    emission, f(A) the light absorbed at the excitation wavelength. With several solutions of each (lists), the
    slopes of F against f(A) (lines through the origin) replace the ratios - the gradient method, with its error."""
    F, A, F_ref, A_ref = (np.atleast_1d(np.asarray(v, float)) for v in (F, A, F_ref, A_ref))
    fa, fr = light_absorbed(A, absorptance), light_absorbed(A_ref, absorptance)
    if np.any(fa <= 0) or np.any(fr <= 0):
        raise ValueError('every absorbance must be above zero')

    def slope(x, y):
        s = float(np.sum(x * y) / np.sum(x * x))
        if len(x) < 2:
            return s, math.nan
        res = y - s * x
        return s, math.sqrt(float(np.sum(res ** 2)) / (len(x) - 1) / float(np.sum(x * x)))
    k, ek = slope(fa, F)
    kr, ekr = slope(fr, F_ref)
    phi = phi_ref * k / kr * n ** 2 / n_ref ** 2
    if len(F) > 1 and len(F_ref) > 1:
        err = abs(phi) * math.sqrt((ek / k) ** 2 + (ekr / kr) ** 2)
        return QuantumYield(phi, err, 'gradient', k, kr)
    return QuantumYield(phi, math.nan, 'single point', k, kr)
