"""
analysis.py - analyses of a set of spectra (no Qt here):

    isosbestic_points(grid, Z)          wavelengths where the spectra of a series all cross (A -> B with no third form)
    fit_bands(x, y, n, ...)             a spectrum as a sum of Gaussian / Lorentzian bands (in nm or in energy)
    svd(Z)                              singular values, spectral components and their profiles; how many species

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
