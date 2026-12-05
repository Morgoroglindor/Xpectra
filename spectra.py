"""
spectra.py - the numbers behind the viewer: processing a trace for display, absorbance at a wavelength, peaks,
series (the value at a wavelength against time, pH, ... over a set of scans) and the CSV tables. No Qt here.

    x, y = processed(trace, opts)           # mask, smoothing, derivative, zero, normalisation (Options)
    abs_at(x, y, 450.0, window=2)           # mean absorbance over 448-452 nm (or interpolated when window=0)
    find_peaks(x, y, rel_prominence=5)      # [(wavelength, absorbance), ...] highest first
    series_x(trace, 'ph')                   # the series variable of a scan: time, pH, Ex, a number in its name
"""
import csv
import math
import os
import re
import warnings
from dataclasses import dataclass

import numpy as np
from scipy import ndimage, signal


SMOOTHING = (('off', 'Off'), ('sg', 'Savitzky-Golay'), ('ma', 'Moving average'), ('gauss', 'Gaussian'))
DERIV_METHODS = (('sg', 'Savitzky-Golay'), ('diff', 'Finite differences'))


@dataclass
class Options:
    smooth_method: str = 'off'                              # SMOOTHING: off / sg / ma / gauss
    window: int = 11                                        # points (odd) for Savitzky-Golay and the moving average
    poly: int = 2                                           # Savitzky-Golay polynomial order
    sigma: float = 2.0                                      # Gaussian width (nm)
    deriv: int = 0                                          # 0, 1 or 2: the derivative d^n y / d lambda^n
    deriv_method: str = 'sg'                                # DERIV_METHODS: Savitzky-Golay or finite differences
    zero_on: bool = False                                   # subtract the absorbance at zero_wl (scattering / drift)
    zero_wl: float = 800.0
    baseline: str = ''                                      # BASELINES ('' = 'point' when zero_on, else none)
    zero_wl2: float = 700.0                                 # the second wavelength of 'range' / 'line'
    anchors: tuple = ()                                     # the wavelengths of an 'anchors' baseline
    anchor_curve: str = 'linear'                            # through them: 'linear' or 'pchip' (smooth)
    normalize: bool = False                                 # divide by the maximum inside [norm_lo, norm_hi]
    norm_lo: float = 250.0
    norm_hi: float = 800.0
    mask_over: bool = True                                  # leave out unusable regions: cutoff() / scatter_regions()
    ht_limit: float = 800.0                                 # CD: above this detector voltage (V) the reading is not used
    ir_y: str = ''                                          # IR: '' as measured, 'abs' absorbance, 'trans' % transmittance
    atr: bool = False                                       # IR: the ATR correction (A x wavenumber / 1000)
    spikes: bool = False                                    # IR, Raman, X-ray: remove cosmic-ray spikes
    background: str = 'none'                                # BACKGROUNDS
    bg_width: int = 100                                     # its width, in points
    ka2: bool = False                                       # X-ray: strip Cu K-alpha-2
    cd_unit: str = 'mdeg'                                   # CD_UNITS: CD as measured or per concentration
    cd_conc: float = 0.0                                    # CD: the concentration (µM; 0 = not given)
    cd_path: float = 1.0                                    # CD: the path length (cm)
    cd_residues: int = 1                                    # CD: residues (peptide bonds) for the mean residue ellipticity


OVER_RANGE = 9.9                                            # the Cary writes 10.0 where no light gets through
ROUGH = 0.05                                                # point-to-point jitter (Abs) that counts as noise
REACH = 40.0                                                # nm above the last over-range point searched for noise
LOW_END = 100.0                                             # nm from the short end searched for noise without over range
MIN_ROUGH = 3                                               # jittery points it takes there
SATURATED = 999.5                                           # Cary Eclipse readings stop at 1000 a.u.
MIN_PROMINENCE = 0.005                                      # Abs: smaller bumps are never peaks (flat blanks)


def cutoff(x, y):
    """The wavelength (x ascending) below which the scan is not usable (the solvent cutoff): the last over-range point
    (no light gets through) and the jittery stretch just above it; without over-range points, the jittery stretch at
    the short end (at least MIN_ROUGH points within LOW_END nm of it). None when the scan is clean.
    On the Cary 50 files this lands at 205-250 nm, where heptane / TFA / ethyl acetate stop letting light through."""
    if len(y) < 3:
        return None
    rough = np.zeros(len(y), bool)                          # far from the line through its two neighbours
    rough[1:-1] = np.abs(y[1:-1] - (y[:-2] + y[2:]) / 2) > ROUGH
    over = np.abs(y) >= OVER_RANGE
    if over.any():
        last = float(x[over].max())
        near = rough & (x > last) & (x <= last + REACH)
        return float(x[near].max()) if near.any() else last
    low = rough & (x <= x[0] + LOW_END)
    return float(x[low].max()) if low.sum() >= MIN_ROUGH else None


def scatter_regions(trace):
    """[(lo, hi) nm] of a fluorescence scan taken by scattered light, not emission: the excitation light itself (an
    emission scan starting just above Ex), +- the two slit widths together (20 nm when not stored), and its second order
    at 2 x Ex, +- 1.5 times that (it is broader: on the Eclipse files its foot reaches ~25 nm out with 10 nm slits).
    For an excitation scan the same around Em and Em / 2. [] for absorbance or unknown scans."""
    if getattr(trace, 'kind', 'absorbance') != 'fluorescence':
        return []
    ex_slit, em_slit = trace.slits
    w = (ex_slit or 10) + (em_slit or 10)
    mode = trace.scan_mode.lower()
    if mode.startswith('ex') and trace.emission:
        em = trace.emission
        return [(em - w, em + w), (em / 2 - 1.5 * w, em / 2 + 1.5 * w)]
    if trace.excitation:
        ex = trace.excitation
        return [(ex - w, ex + w), (2 * ex - 1.5 * w, 2 * ex + 1.5 * w)]
    return []


def _scatter_tail(x, y, region, away):
    """The rest of the scattered-excitation tail past `region` (lo, hi): the points beyond it, moving away from the
    excitation (away=+1: to longer wavelengths), while the signal (5-point mean) keeps falling - an emission band rises
    out of the tail - up to two more region widths. x ascending."""
    lo, hi = region
    w = (hi - lo) / 2
    sm = np.convolve(np.pad(y, 2, mode='edge'), np.ones(5) / 5, mode='valid')     # no dip at the ends
    idx = np.flatnonzero((x > hi) & (x <= hi + 2 * w)) if away > 0 else np.flatnonzero((x < lo) & (x >= lo - 2 * w))[::-1]
    m = np.zeros(len(x), bool)
    for a, b in zip(idx, idx[1:]):
        if not sm[b] < sm[a]:
            break
        m[a] = True
    return m


def masked(trace, x, y):
    """Boolean mask of the points left out: below the solvent cutoff (absorbance); in a scatter region or saturated
    (fluorescence)."""
    if getattr(trace, 'kind', 'absorbance') not in ('absorbance', 'fluorescence'):  # (CD: by its HT voltage, in _processed)
        return np.zeros(len(x), bool)
    if getattr(trace, 'kind', 'absorbance') == 'fluorescence':
        m = y >= SATURATED                                  # the detector at its ceiling: the top is not measured
        regions = scatter_regions(trace)
        for lo, hi in regions:
            m |= (x >= lo) & (x <= hi)
        if regions:
            m |= _scatter_tail(x, y, regions[0], away=-1 if trace.scan_mode.lower().startswith('ex') else 1)
        return m
    cut = cutoff(x, y)
    return x <= cut if cut is not None else np.zeros(len(x), bool)


def processed(trace, opts):
    """(x ascending, y) after the display options; with opts.mask_over the masked() points are NaN. Kept with the
    trace for each set of options (a redraw asks for every spectrum several times: plot, table, series plot, map);
    the arrays are read-only - copy them to change them."""
    key = (tuple(sorted(opts.__dict__.items())), id(trace.__dict__.get('blank')), trace.__dict__.get('factor', 1.0),
           id(trace.__dict__.get('ife')), trace.__dict__.get('ife_path', 1.0))
    cache = trace.__dict__.setdefault('_processed', {})
    if key not in cache:
        if len(cache) > 8:                                  # options change while you work: keep the recent ones
            cache.pop(next(iter(cache)))
        x, y = _processed(trace, opts)
        x.flags.writeable = False; y.flags.writeable = False
        cache[key] = (x, y)
    return cache[key]


def _processed(trace, opts):
    x, y = trace.sorted()
    x = x.copy()
    y = y.copy()
    if opts.mask_over:
        y[masked(trace, x, y)] = np.nan
        ht = trace.__dict__.get('ht')                       # CD: too little light reaches the detector above the limit
        if ht is not None and trace.kind == 'cd':
            hx, hy = ht.sorted()
            y[np.interp(x, hx, hy) > opts.ht_limit] = np.nan
    blank = trace.__dict__.get('blank')                     # the solvent / blank scan of this spectrum
    if blank is not None:
        bx, by = blank.sorted()
        y = y - np.interp(x, bx, by, left=np.nan, right=np.nan)
    y = y * trace.__dict__.get('factor', 1.0)               # the dilution correction
    if trace.kind == 'cd' and opts.cd_unit != 'mdeg' and cd_convertible(trace, opts):
        y = y * cd_factor(opts)
    if not uses_nm(trace):
        y = vibrational_corrections(trace, x, y, opts)
    if trace.__dict__.get('ife') is not None:
        y = y * inner_filter(trace, x, trace.ife, trace.__dict__.get('ife_path', 1.0))
    if opts.smooth_method != 'off' or opts.deriv:
        ok = np.isfinite(y)
        edges = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
        out = np.full(len(y), np.nan)
        for a, b in zip(edges[::2], edges[1::2]):           # each unmasked stretch on its own
            out[a:b] = _smooth_derive(x[a:b], y[a:b], opts)
        y = out
    mode = opts.baseline or ('point' if opts.zero_on else 'none')
    if mode != 'none' and not opts.deriv:                   # a derivative has no offset to remove
        y = y - (anchor_baseline(x, y, opts.anchors, opts.anchor_curve) if mode == 'anchors'
                 else baseline_of(x, y, mode, opts.zero_wl, opts.zero_wl2))
    if opts.normalize:
        m = (x >= min(opts.norm_lo, opts.norm_hi)) & (x <= max(opts.norm_lo, opts.norm_hi)) & np.isfinite(y)
        if not uses_nm(trace):                              # the range is in nm: IR, Raman, X-ray over their whole scan
            m = np.isfinite(y)
        top = (np.max(np.abs(y[m])) if opts.deriv else np.max(y[m])) if m.any() else np.nan
        if np.isfinite(top) and top != 0:
            y = y / top
    return x, y


BASELINES = (('none', 'None'), ('point', 'At λ'), ('range', 'Mean over λ₁–λ₂'), ('line', 'Line λ₁ → λ₂'),
             ('anchors', 'Anchor points'))
BASE_HALF = 2.0                                             # nm each side averaged at a 'line' end


def inner_filter(trace, x, absorbance, path_cm=1.0):
    """The inner-filter factor of a fluorescence scan at x: 10^((A_ex + A_em) / 2) (Lakowicz; a 1 cm cell read at its
    centre), A from the UV-vis spectrum `absorbance`, scaled from its path to 1 cm; beyond its range the nearest value.
    Emission scans: A_ex fixed, A_em along x; excitation scans the other way. NaN where A > 3 (no light gets through);
    1 without the fixed wavelength."""
    ax, ay = absorbance.sorted()
    ok = np.isfinite(ay)
    ax, ay = ax[ok], ay[ok] / path_cm
    excitation_scan = (trace.scan_mode or '').lower().startswith('exc')
    fixed = trace.emission if excitation_scan else trace.excitation
    if fixed is None or not len(ax):
        return 1.0
    along = np.interp(x, ax, ay)
    at_fixed = float(np.interp(fixed, ax, ay))
    out = 10.0 ** ((np.clip(along, 0, None) + max(at_fixed, 0.0)) / 2)
    return np.where((along > 3) | (at_fixed > 3), np.nan, out)


BACKGROUNDS = (('none', 'None'), ('rubber', 'Rubber band'), ('als', 'Asymmetric least squares'), ('snip', 'SNIP'))
CU_KA1, CU_KA2, KA2_RATIO = 1.54056, 1.54439, 0.5           # Å; Cu K-alpha-2 / K-alpha-1


def is_transmittance(label):
    return 'ransm' in label


def _percent(y, label):
    """Transmittance as % (a file may hold 0-1)."""
    top = np.nanmax(y) if np.isfinite(y).any() else 100.0
    return y if '%' in label or top > 1.5 else y * 100.0


def to_absorbance(y, label):
    with np.errstate(divide='ignore', invalid='ignore'):
        t = _percent(y, label) / 100.0
        return np.where(t > 0, -np.log10(t), np.nan)


def remove_spikes(y, threshold=8.0, longest=3):
    """Cosmic rays: at most `longest` points standing far above both neighbours (threshold x the point-to-point noise),
    where the spectrum on each side is flat compared with that height; bridged by a straight line. A band, however
    sharp, has flanks that climb towards its top, so it stays."""
    y = np.array(y, float)
    n = len(y)
    ok = np.isfinite(y)
    if ok.sum() < 8:
        return y
    d = np.diff(y)
    d = d[np.isfinite(d)]
    noise = 1.4826 * np.median(np.abs(d - np.median(d))) / math.sqrt(2) or 1e-12
    i = 2
    while i < n - 2:
        for run in range(1, longest + 1):
            j = i + run                                     # the run is y[i:j], its neighbours y[i-1] and y[j]
            if j + 1 >= n or not np.all(ok[[i - 2, i - 1, j, j + 1]]) or not ok[i:j].all():
                continue
            height = float(np.min(y[i:j])) - max(y[i - 1], y[j])
            flanks = abs(y[i - 1] - y[i - 2]) + abs(y[j] - y[j + 1])
            if height > threshold * noise and height > 3 * flanks:
                y[i:j] = np.interp(np.arange(i, j), (i - 1, j), (y[i - 1], y[j]))
                i = j
                break
        else:
            i += 1
    return y


def rubber_band(x, y):
    """The lower convex hull of the spectrum: what a rubber band stretched under it would touch."""
    hull = []
    for p in zip(x, y):
        while len(hull) >= 2 and (hull[-1][0] - hull[-2][0]) * (p[1] - hull[-2][1]) - \
                (hull[-1][1] - hull[-2][1]) * (p[0] - hull[-2][0]) <= 0:
            hull.pop()
        hull.append(p)
    hx, hy = zip(*hull)
    return np.interp(x, hx, hy)


def als_baseline(y, width=100, p=0.01, rounds=10):
    """Asymmetric least squares (Eilers & Boelens): a smooth curve kept under the peaks; the stiffness is width^4."""
    from scipy import sparse
    from scipy.sparse.linalg import spsolve
    n = len(y)
    D = sparse.diags([1.0, -2.0, 1.0], [0, 1, 2], shape=(n - 2, n))
    penalty = float(width) ** 4 * (D.T @ D)
    w = np.ones(n)
    z = y
    for _ in range(rounds):
        z = spsolve((sparse.diags(w) + penalty).tocsc(), w * y)
        w = np.where(y > z, p, 1 - p)
    return z


def snip_baseline(y, width=100):
    """SNIP (Ryan; Morhac): each point lowered to the mean of its neighbours at growing distances, up to `width`."""
    z = np.array(y, float)
    n = len(z)
    for m in range(1, min(int(width), n // 2 - 1) + 1):
        mean = (z[:-2 * m] + z[2 * m:]) / 2
        z[m:-m] = np.minimum(z[m:-m], mean)
    return z


def strip_ka2(two_theta, y):
    """Rachinger: each point of Cu K-alpha-1 is the reading minus half of K-alpha-1 where K-alpha-2 of this angle
    falls, working up from low angle. 2-theta ascending."""
    out = np.array(y, float)
    for i, t in enumerate(two_theta):
        s = np.sin(np.radians(t / 2)) * CU_KA1 / CU_KA2     # the K-alpha-1 angle whose K-alpha-2 lands on t
        if s >= 1:
            continue
        t1 = 2 * np.degrees(np.arcsin(s))
        if t1 > two_theta[0]:
            out[i] = y[i] - KA2_RATIO * np.interp(t1, two_theta[:i + 1], out[:i + 1])
    return out


def vibrational_corrections(trace, x, y, opts):
    """The corrections of IR, Raman and X-ray spectra, in order: spikes, IR's y (%T, absorbance, ATR), background,
    K-alpha-2. Only over the points with a value."""
    kind, label = trace.kind, trace.y_label
    ok = np.isfinite(y)
    if ok.sum() < 8:
        return y
    xs, ys = x[ok], y[ok].astype(float)
    if opts.spikes:
        ys = remove_spikes(ys)
    is_t = kind == 'ir' and is_transmittance(label)
    if kind == 'ir' and (opts.ir_y or opts.atr):
        a = to_absorbance(ys, label) if is_t else ys
        if opts.atr:                                        # penetration depth grows with wavelength
            a = a * xs / 1000.0
        want_abs = opts.ir_y == 'abs' or (not is_t and opts.ir_y != 'trans')
        ys = a if want_abs else 100.0 * 10.0 ** (-a)
        is_t = not want_abs
    if opts.background != 'none':
        finite = np.isfinite(ys)
        v = 100.0 - _percent(ys, label) if is_t else ys     # the background under the dips of a transmittance
        fn = {'rubber': lambda u: rubber_band(xs[finite], u), 'als': lambda u: als_baseline(u, opts.bg_width),
              'snip': lambda u: snip_baseline(u, opts.bg_width)}[opts.background]
        v = np.array(v, float)
        v[finite] = v[finite] - fn(v[finite])
        ys = 100.0 - v if is_t else v
    if kind == 'xrd' and opts.ka2:
        ys = strip_ka2(xs, ys)
    out = np.array(y, float)
    out[ok] = ys
    return out


def uses_nm(trace):
    return getattr(trace, 'kind', 'absorbance') not in ('ir', 'raman', 'xrd')


def peak_text(trace, x):
    """A peak's position for a label: 2-theta with one decimal, the others whole."""
    return f'{x:.1f}' if getattr(trace, 'kind', '') == 'xrd' else f'{x:.0f}'


def x_unit(trace):
    """The unit of a trace's x, for labels."""
    return {'ir': 'cm⁻¹', 'raman': 'cm⁻¹', 'xrd': '°'}.get(getattr(trace, 'kind', ''), 'nm')


def anchor_baseline(x, y, anchors, curve='linear'):
    """The baseline through the spectrum's own value (mean over +- BASE_HALF nm) at each anchor wavelength: straight
    lines, or a smooth curve that does not overshoot them (PCHIP). Beyond the first and last anchor it stays level.
    Anchors outside the scan, or in a masked region, are left out. 0 without any."""
    pts = []
    for w in sorted(set(anchors)):
        m = (x >= w - BASE_HALF) & (x <= w + BASE_HALF) & np.isfinite(y)
        if m.any():
            pts.append((float(w), float(np.mean(y[m]))))
    if not pts:
        return 0.0
    if len(pts) == 1:
        return pts[0][1]
    wx, wy = map(np.array, zip(*pts))
    if curve == 'pchip' and len(pts) >= 3:
        from scipy.interpolate import PchipInterpolator
        return PchipInterpolator(wx, wy)(np.clip(x, wx[0], wx[-1]))
    return np.interp(x, wx, wy)


def baseline_of(x, y, mode, wl1, wl2):
    """What a spectrum's baseline correction subtracts: 'point' the value at wl1; 'range' the mean over wl1..wl2 (a
    flat region, e.g. 700-800 nm: less noisy than one point); 'line' the straight line through the means at wl1 and
    wl2 (+- BASE_HALF nm) - a sloping offset from scattering or lamp drift, e.g. under a band from 350 to 650 nm.
    0 when the wavelengths are outside the scan."""
    if mode == 'point':
        v = abs_at(x, y, wl1)
        return 0.0 if math.isnan(v) else v
    lo, hi = sorted((wl1, wl2))
    if mode == 'range':
        m = (x >= lo) & (x <= hi) & np.isfinite(y)
        return float(np.mean(y[m])) if m.any() else 0.0
    if mode == 'line':
        def mean_at(w):
            m = (x >= w - BASE_HALF) & (x <= w + BASE_HALF) & np.isfinite(y)
            return float(np.mean(y[m])) if m.any() else math.nan
        a, b = mean_at(wl1), mean_at(wl2)
        if math.isnan(a) or math.isnan(b) or wl1 == wl2:
            return 0.0
        return a + (b - a) * (x - wl1) / (wl2 - wl1)
    return 0.0


def _odd_window(w, n, poly=0):
    """An odd window of at most n points, above the polynomial order."""
    w = int(w) | 1
    if w > n:
        w = n if n % 2 else n - 1
    return w if w > poly else 0


def _smooth_derive(x, y, opts):
    """Smoothing and derivative of one unmasked stretch (x ascending). The points are resampled to an even step (the
    median spacing: the Cary's steps wander ~10 %), filtered there and read back at the original wavelengths."""
    n = len(x)
    if n < 3:
        return y if not opts.deriv else np.full(n, np.nan)
    step = float(np.median(np.diff(x)))
    xu = np.arange(x[0], x[-1] + step / 2, step)
    yu = np.interp(xu, x, y)
    method = opts.smooth_method
    w = _odd_window(opts.window, len(xu), opts.poly)
    if method == 'ma' and w:
        yu = ndimage.uniform_filter1d(yu, w, mode='nearest')
    elif method == 'gauss' and opts.sigma > 0:
        yu = ndimage.gaussian_filter1d(yu, opts.sigma / step, mode='nearest')
    elif method == 'sg' and w and not (opts.deriv and opts.deriv_method == 'sg'):
        yu = signal.savgol_filter(yu, w, opts.poly, mode='interp')      # (a Savitzky-Golay derivative smooths itself)
    if opts.deriv:
        wd = _odd_window(opts.window, len(xu), max(opts.poly, opts.deriv))
        if opts.deriv_method == 'sg' and wd:
            yu = signal.savgol_filter(yu, wd, max(opts.poly, opts.deriv), deriv=opts.deriv, delta=step, mode='interp')
        else:
            for _ in range(opts.deriv):
                yu = np.gradient(yu, step)
    return np.interp(x, xu, yu)


CD_UNITS = (('mdeg', 'mdeg (as measured)'), ('de', 'Δε (M⁻¹ cm⁻¹)'), ('theta', '[θ] molar ellipticity'),
            ('mre', '[θ] per residue (proteins)'))
CD_LABELS = {'de': 'Δε (M⁻¹ cm⁻¹)', 'theta': '[θ] (deg cm² dmol⁻¹)', 'mre': '[θ]MR (deg cm² dmol⁻¹ residue⁻¹)'}


def cd_convertible(trace, opts):
    """A CD in mdeg with a concentration given: it can be shown as Δε or [θ]."""
    return opts.cd_conc > 0 and opts.cd_path > 0 and 'mdeg' in (trace.y_label or '')


def cd_factor(opts):
    """mdeg -> the chosen unit, with c in M and l in cm: [θ] = θ(mdeg) / (10 c l) in deg cm² dmol⁻¹;
    Δε = [θ] / 3298.2 = θ(mdeg) / (32982 c l) in M⁻¹ cm⁻¹; per residue: [θ] / the number of residues."""
    c, l = opts.cd_conc * 1e-6, opts.cd_path
    theta = 1.0 / (10 * c * l)
    return {'de': theta / 3298.2, 'theta': theta, 'mre': theta / max(opts.cd_residues, 1)}.get(opts.cd_unit, 1.0)


def y_label(trace, opts):
    """'Abs', 'dAbs/dλ (nm⁻¹)', 'd²Intensity/dλ² (a.u. nm⁻²)', ... for what processed() returns."""
    base = trace.y_label
    if getattr(trace, 'kind', '') == 'cd' and opts.cd_unit != 'mdeg' and cd_convertible(trace, opts):
        base = CD_LABELS[opts.cd_unit]
    if getattr(trace, 'kind', '') == 'ir':                  # the y the corrections leave
        if opts.ir_y == 'abs' or (opts.atr and not opts.ir_y and not is_transmittance(base)):
            base = 'Abs'
        elif opts.ir_y == 'trans':
            base = 'Transmittance (%)'
        if opts.atr:
            base = f'{base.split(" (")[0]}, ATR corrected'
    if not opts.deriv:
        return base
    name, unit = (base.split(' (', 1) + [''])[:2]
    unit = unit.rstrip(')')
    var, per1, per2 = {'ir': ('ν̃', 'cm', 'cm²'), 'raman': ('ν̃', 'cm', 'cm²'),   # d/d(wavenumber): per cm⁻¹ = cm
                       'xrd': ('2θ', '°⁻¹', '°⁻²')}.get(getattr(trace, 'kind', ''), ('λ', 'nm⁻¹', 'nm⁻²'))
    per = per1 if opts.deriv == 1 else per2
    d = 'd' if opts.deriv == 1 else 'd²'
    return f'{d}{name}/d{var}{"" if opts.deriv == 1 else "²"} ({(unit + " ") if unit else ""}{per})'


def abs_at(x, y, wl, window=0.0):
    """y at wavelength wl (x ascending): interpolated, or the mean over wl +- window/2 when window > 0.
    NaN outside the scan."""
    if not len(x) or wl < x[0] - 1e-9 or wl > x[-1] + 1e-9:
        return math.nan
    ok = np.isfinite(y)
    if not ok.all():                                        # masked points: no value there, none made up across them
        i = int(np.clip(np.searchsorted(x, wl), 0, len(x) - 1))
        if not ok[i] or not ok[max(i - 1, 0)]:
            return math.nan
        x, y = x[ok], y[ok]
    if window > 0:
        m = (x >= wl - window / 2) & (x <= wl + window / 2)
        if m.any():
            return float(np.mean(y[m]))
    return float(np.interp(wl, x, y))


def find_peaks(x, y, rel_prominence=5.0, lo=None, hi=None, max_peaks=8, min_prominence=MIN_PROMINENCE):
    """Local maxima (wavelength, y) inside [lo, hi], highest first, that stand out by at least rel_prominence % of the
    spectrum's height there (so noise on the flat part is not a peak, whatever the scale) and by min_prominence (in
    absorbance: 0 for a derivative, whose values are far smaller)."""
    m = np.ones(len(x), bool)
    if lo is not None:
        m &= x >= lo
    if hi is not None:
        m &= x <= hi
    m &= np.isfinite(y)
    if m.sum() < 3:
        return []
    span = float(np.max(y[m]) - np.min(y[m]))
    if not span > 0:
        return []
    found = []
    edges = np.flatnonzero(np.diff(np.r_[0, m.astype(int), 0]))
    for a, b in zip(edges[::2], edges[1::2]):               # each unmasked stretch on its own: a mask edge is no peak
        if b - a >= 3:
            idx, _ = signal.find_peaks(y[a:b], prominence=max(span * rel_prominence / 100, min_prominence))
            found += [(float(x[a + i]), float(y[a + i])) for i in idx]
    return sorted(found, key=lambda p: -p[1])[:max_peaks]


def lambda_max(x, y, lo=None, hi=None):
    """(wavelength, y) of the highest point inside [lo, hi]."""
    m = np.ones(len(x), bool)
    if lo is not None:
        m &= x >= lo
    if hi is not None:
        m &= x <= hi
    m &= np.isfinite(y)
    if not m.any():
        return math.nan, math.nan
    i = int(np.argmax(np.where(m, y, -np.inf)))
    return float(x[i]), float(y[i])


# ------------------------------------------------------------------------------------------------ kinetics
_T_NAME = re.compile(r'(?:^|[_\-\s])t\s*=?\s*(\d+(?:[.,]\d+)?)\s*(min|h|s)?(?=$|[_\-\s.])', re.I)
# a number with a unit and no t: '_10min', '_40min1' (a replicate number after the unit), '_40_min2', '_1.5h', '_30s'
_T_UNIT = re.compile(r'(?:^|[_\-\s])(\d+(?:[.,]\d+)?)(?:[_\s]?(min|mins|minutos?|minutes?|hrs?|horas?|hours?|seg|segundos?|'
                     r'sec|seconds?)|(h|s))(?![a-z])', re.I)


def time_from_name(name):
    """Minutes written in a file name: '..._t30min' -> 30, '..._t1.5h' -> 90, '..._t0_bom' -> 0, '..._NH3_10min' -> 10,
    '..._40min1' -> 40; None if there is none."""
    stem = os.path.splitext(os.path.basename(name))[0]
    found = [(m.start(), m.group(1), m.group(2)) for m in _T_NAME.finditer(stem)]
    found += [(m.start(), m.group(1), m.group(2) or m.group(3)) for m in _T_UNIT.finditer(stem)]
    if not found:
        return None
    _at, v, unit = max(found)                               # the last one wins ("..._t2_..._t30min")
    v = float(v.replace(',', '.'))
    unit = (unit or 'min').lower()
    return v * 60 if unit[0] == 'h' else v / 60 if unit[0] == 's' else v


_T_SCAN = re.compile(r'_(\d+(?:[.,]\d+)?)$')
_SERIES = re.compile(r'[_\s-]+\d+(?:[.,]\d+)?$')         # '_12' or ' 12' (not the 3 of K2CO3)


def time_from_scan_name(name):
    """Minutes at the end of a scan name after an underscore: 'controle_50' -> 50 (the control's own clock in a
    multi-cell run); None for 'controle' or 'sample7'."""
    m = _T_SCAN.search(name.strip())
    return float(m.group(1).replace(',', '.')) if m else None


def series_key(name):
    """The series a scan belongs to: its name without a trailing number after a separator ('controle_50' ->
    'controle', 'Sample2_14' -> 'Sample2'; 'MeOH_K2CO3' stays)."""
    return _SERIES.sub('', name.strip()) or name.strip()


def trace_key(t):
    """The series of a scan: series_key of its name, and for fluorescence its excitation wavelength too (the same
    samples measured at Ex 480 and Ex 531 are two series)."""
    k = series_key(t.name)
    ex = getattr(t, 'excitation', None) if getattr(t, 'kind', '') == 'fluorescence' else None
    return f'{k} · Ex ≈{5 * round(ex / 5):g}' if ex else k     # 530 and 531 nm (as the instrument writes it): one series


def file_key(t):
    """The series a scan belongs to by its file name: the name without its time ('NaOH_t30min' -> 'NaOH',
    'rx_malonaBeet_NH3_40min1' -> 'rx_malonaBeet_NH3'; a name that starts with the time: what follows it), without a
    trailing number when it has no time ('KOH_3' -> 'KOH'); with the excitation of a fluorescence scan, as trace_key."""
    stem = os.path.splitext(os.path.basename(t.path or t.name))[0]
    spans = [m.span() for m in _T_NAME.finditer(stem)] + [m.span() for m in _T_UNIT.finditer(stem)]
    if spans:
        a, b = max(spans)
        k = stem[:a].strip(' _-') or stem[b:].lstrip('0123456789').strip(' _-')
    else:
        k = _SERIES.sub('', stem.strip())
    k = k or stem
    ex = getattr(t, 'excitation', None) if getattr(t, 'kind', '') == 'fluorescence' else None
    return f'{k} · Ex ≈{5 * round(ex / 5):g}' if ex else k


_UNNAMED = re.compile(r'sample\s*\d*', re.I)               # the Cary's own scan names: Sample1, sample4, ...


def _groups(keys):
    """The keys, in order of first appearance, when they really group the scans: several keys, one that comes back,
    and on average two scans or more each (a titration whose scans are named by their pH, with one pH measured twice,
    is still one series); else None."""
    count = {}
    for k in keys:
        count[k] = count.get(k, 0) + 1
    if len(count) > 1 and any(n > 1 for n in count.values()) and len(keys) >= 2 * len(count):
        return list(count)
    return None


def series_of(traces):
    """Kinetics series: (keys, key function). By the scan names (trace_key: multi-cell runs save 'reacao' and
    'controle', or a base each - 'NaOH', 'KOH' - in every file; a scanning-kinetics .BSK holds Sample1_1, Sample2_1, ...;
    a fluorescence titration at two excitations), else by the file names without their time (file_key: 'NaOH_t5min',
    'KOH_t5min', ... with scans all called 'sample1'), both when the same scan names come in files of several series
    ('NaOH_t5min' and 'KOH_t5min', each with 'reacao' and 'controle'). One series: ([None], a function giving None)."""
    traces = list(traces)
    by_scan = _groups([trace_key(t) for t in traces])
    by_file = _groups([file_key(t) for t in traces])
    # a scan name that says nothing goes by its file name: the instrument's own numbering ('sample4'), or a name met
    # only once - when the scans of two folders are open together, a run of one scan a file next to multi-cell runs
    seen = {}
    for t in traces:
        seen[trace_key(t)] = seen.get(trace_key(t), 0) + 1
    mute = lambda t: seen[trace_key(t)] == 1 or (getattr(t, 'count', 1) == 1 and bool(_UNNAMED.fullmatch(t.name.strip())))
    named = [t for t in traces if not mute(t)]
    if named and len(named) < len(traces) and _groups([trace_key(t) for t in named]):
        mixed = lambda t: file_key(t) if mute(t) else trace_key(t)
        keys = _groups([mixed(t) for t in traces])
        if keys:
            return keys, mixed
    if by_scan and by_file:
        files_of = {}
        for t in traces:
            files_of.setdefault(trace_key(t), {}).setdefault(file_key(t), 0)
            files_of[trace_key(t)][file_key(t)] += 1
        if any(sum(n > 1 for n in f.values()) > 1 for f in files_of.values()):   # a scan name in two series of files
            fn = lambda t: f'{file_key(t)} · {trace_key(t)}'
            return list(dict.fromkeys(fn(t) for t in traces)), fn
        return by_scan, trace_key
    if by_scan:
        return by_scan, trace_key
    if by_file:
        return by_file, file_key
    return [None], lambda t: None


def series_names(traces):
    """The kinetics series of these scans (series_of), [None] when they are one."""
    return series_of(traces)[0]


# The series variable: what each scan of a series is plotted against (the Kinetics tab, the side plot, the map).
VARIABLES = (('auto', 'Time - automatic'), ('run', 'Time - kinetics run (.BSK [Time])'),
             ('name', 'Time - file name (…_t30min)'),
             ('scan', 'Time - scan name (controle_50), else file name'), ('clock', 'Time - collection time'),
             ('ph', 'pH - scan name (7.2), else file name (…_pH7, ph_2-2)'), ('ex', 'Excitation wavelength'),
             ('em', 'Emission wavelength'), ('scannum', 'The scan name as a number (7.2, 0.25, …)'),
             ('custom', 'Number after a text (type it)'), ('order', 'Order in the list'))
# A number in a name: 7, 7.2, 7,2 - and 7-2 / 0-25 (a dash before one or two digits is a decimal point in this lab's
# names: ph_2-2 = pH 2.2, H3PO4_0-25 = 0.25 M; a range such as Em475-900 has more digits and stays 475).
_NUM = r'(\d+(?:[.,]\d+|-\d{1,2}(?!\d))?)'
_PH = re.compile(r'(?:^|[_\-\s])pH\s*[=_]?\s*' + _NUM, re.I)
_BARE = re.compile(r'^\s*(-?\d+(?:[.,]\d+)?)\s*$')


def _num(text):
    return float(text.replace(',', '.').replace('-', '.'))


def number_after(text, key):
    """The number written right after `key` in text ('Ex' in 'B4Beet_Ex521_...' -> 521); None if there is none."""
    if not key:
        return None
    m = re.search(re.escape(key) + r'\s*[=_]?\s*' + _NUM, text, re.I)
    return _num(m.group(1)) if m else None


def variable_label(source, key=''):
    return {'ph': 'pH', 'ex': 'Excitation (nm)', 'em': 'Emission (nm)', 'order': 'Spectrum no.',
            'scannum': 'Value (scan name)', 'custom': key or 'Value'}.get(source, 'Time (min)')


def series_x(trace, source='name', first=None, key=''):
    """The series variable of a scan, or None when it has none. source (VARIABLES): 'name' / 'scan' / 'clock' times in
    minutes ('clock': collection time minus `first`, a datetime), 'ph' from the file name, 'ex' / 'em' from the
    instrument's text (fluorescence), 'custom': the number after `key` in the file name (else the scan name).
    'auto' and 'order' are settled by series() over the whole set."""
    stem = os.path.splitext(os.path.basename(trace.path or trace.name))[0]
    if source == 'run':
        return getattr(trace, 'elapsed', None)
    if source == 'scan':
        t = time_from_scan_name(trace.name)
        return t if t is not None else time_from_name(trace.path or trace.name)
    if source == 'name':
        return time_from_name(trace.path or trace.name)
    if source in ('ph', 'scannum'):                         # a scan named by its value: '7.2', '0.9'
        m = _BARE.match(trace.name)
        if m:
            return float(m.group(1).replace(',', '.'))
        if source == 'scannum':
            return None
        m = _PH.search(stem) or _PH.search(trace.name)
        return _num(m.group(1)) if m else None
    if source in ('ex', 'em'):
        v = getattr(trace, 'excitation' if source == 'ex' else 'emission', None)
        return v if v is not None else number_after(stem, 'Ex' if source == 'ex' else 'Em')
    if source == 'custom':
        v = number_after(stem, key)
        return v if v is not None else number_after(trace.name, key)
    c = getattr(trace, 'collected', None)
    if c is None or first is None:
        return None
    return (c - first).total_seconds() / 60


def scan_time(trace, first=None, source='name'):
    """Minutes for a trace in a kinetics series (series_x for the time sources)."""
    return series_x(trace, source, first)


def resolve_source(traces, source):
    """'auto': the run time of scanning kinetics (.BSK) when the scans have one, else the file names when any of them
    holds a time, else the clock."""
    if source == 'auto':
        if any(getattr(t, 'elapsed', None) is not None for t in traces):
            return 'run'
        return 'name' if any(time_from_name(t.path or t.name) is not None for t in traces) else 'clock'
    return source


def kinetics(traces, wavelengths, opts, source='auto', window=0.0, key=''):
    """Rows (trace, x, [y at each wavelength], series) sorted by series and x; traces without an x go last. x is the
    series variable (series_x; time in minutes by default). series is None when everything is one series
    (series_names). With the clock each series counts from its own first scan; 'order' numbers each series' scans."""
    source = resolve_source(traces, source)
    groups, key_of = series_of(traces)
    name_key = key
    key = key_of
    first = {}
    for t in traces:
        if t.collected is not None:
            k = key(t)
            first[k] = min(first.get(k, t.collected), t.collected)
    rows, count = [], {}
    for t in traces:
        x, y = processed(t, opts)
        k = key(t)
        if source == 'order':
            v = float(count.get(k, 0)); count[k] = v + 1
        else:
            v = series_x(t, source, first.get(k), name_key)
        rows.append((t, v, [abs_at(x, y, wl, window) for wl in wavelengths], k))
    order = {g: i for i, g in enumerate(groups)}
    rows.sort(key=lambda r: (order[r[3]], r[1] is None, r[1] if r[1] is not None else 0))
    return rows


def series_matrix(traces, opts, source='auto', key=''):
    """The spectra of one series as a map: (values, grid, Z, members). values: the series variable, ascending, one
    per row (scans with the same value - replicates - are averaged); grid: wavelengths (an even step: the median step
    of the scans, over the range of all of them); Z: rows x wavelengths, NaN outside a scan and where it is masked;
    members: the scans of each row. Scans without a value are left out."""
    rows = [r for r in kinetics(traces, [], opts, source, key=key) if r[1] is not None]
    if not rows:
        return np.array([]), np.array([]), np.zeros((0, 0)), []
    data = [(v, t, *processed(t, opts)) for t, v, _vals, _ser in rows]
    lo = min(float(x[0]) for *_a, x, _y in data); hi = max(float(x[-1]) for *_a, x, _y in data)
    step = float(np.median(np.concatenate([np.diff(x) for *_a, x, _y in data if len(x) > 1]))) or 1.0
    grid = np.arange(lo, hi + step / 2, step)
    values, Z, members = [], [], []
    for v in sorted({d[0] for d in data}):
        acc = []
        for vv, t, x, y in data:
            if vv != v:
                continue
            ok = np.isfinite(y)
            z = np.full(len(grid), np.nan)
            if ok.sum() >= 2:
                z = np.interp(grid, x[ok], y[ok], left=np.nan, right=np.nan)
                z[np.interp(grid, x, ok.astype(float)) < 0.999] = np.nan      # inside a masked stretch
            acc.append(z)
        values.append(v)
        with warnings.catch_warnings():                   # a wavelength no replicate covers stays NaN, quietly
            warnings.simplefilter('ignore', RuntimeWarning)
            Z.append(np.nanmean(acc, axis=0) if len(acc) > 1 else acc[0])
        members.append([t for vv, t, _x, _y in data if vv == v])
    return np.array(values, float), grid, np.array(Z), members


# ------------------------------------------------------------------------------------------------ CSV tables
def write_spectra_csv(path, traces, opts, transform=None):
    """One wavelength column when all traces share their wavelengths, otherwise a (wavelength, y) pair per trace.
    transform(trace, x, y) -> y: what the display does on top of the processing (a difference spectrum)."""
    data = [processed(t, opts) for t in traces]
    if transform is not None:
        data = [(x, transform(t, x, y)) for t, (x, y) in zip(traces, data)]
    same = all(len(x) == len(data[0][0]) and np.allclose(x, data[0][0]) for x, _ in data)
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        if same:
            w.writerow([traces[0].x_label] + [t.label for t in traces])
            for i, xv in enumerate(data[0][0]):
                w.writerow([_f(xv)] + [_f(y[i]) for _, y in data])
        else:
            w.writerow(sum(([t.x_label, t.label] for t in traces), []))
            for i in range(max(len(x) for x, _ in data)):
                w.writerow(sum(([_f(x[i]), _f(y[i])] if i < len(x) else ['', ''] for x, y in data), []))


def write_table_csv(path, header, rows):
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for r in rows:
            w.writerow([_f(v) if isinstance(v, float) else ('' if v is None else v) for v in r])


def _f(v):
    return '' if v is None or (isinstance(v, float) and math.isnan(v)) else f'{float(v):.6g}'


# ------------------------------------------------------------------------------------------------ replicates, clock
def average_replicates(x, y):
    """Points at the same x (replicates: '..._40min1', '..._40_min2') as one: (x, mean, standard deviation, count),
    sorted by x; the deviation is 0 where there is a single point. NaN y (excluded) are left out of the means."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    keys = np.round(x, 6)
    xs = np.unique(keys[np.isfinite(keys)])
    mean, sd, n = [], [], []
    for v in xs:
        vals = y[(keys == v) & np.isfinite(y)]
        n.append(len(vals))
        mean.append(float(np.mean(vals)) if len(vals) else math.nan)
        sd.append(float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0)
    return xs, np.array(mean), np.array(sd), np.array(n)


def clock_mismatches(rows, tolerance=None):
    """Spectra whose time in the file name disagrees with when the instrument collected them. rows: (trace, minutes
    from the name[, ...][, series]). Each series is checked on its own (runs on other days have other clocks): its
    clock is lined up with the names by the median offset (the names count from the mixing, the clock from the first
    scan); a point more than `tolerance` minutes off (default: 2 min or 10 % of the run, the larger) is listed as
    (trace, name minutes, clock minutes)."""
    groups = {}
    for r in rows:
        groups.setdefault(r[-1] if len(r) > 2 else None, []).append((r[0], r[1]))
    if len(groups) > 1:
        return [m for g in groups.values() for m in clock_mismatches(g, tolerance)]
    rows = next(iter(groups.values()), [])
    pts = [(t, float(v), (t.collected - min(r[0].collected for r in rows if r[0].collected is not None)).total_seconds() / 60)
           for t, v in rows if v is not None and getattr(t, 'collected', None) is not None]
    if len(pts) < 3:
        return []
    offset = float(np.median([v - c for _t, v, c in pts]))
    span = max(v for _t, v, _c in pts) - min(v for _t, v, _c in pts)
    tol = tolerance if tolerance is not None else max(2.0, 0.1 * span)
    return [(t, v, c + offset) for t, v, c in pts if abs(v - (c + offset)) > tol]


# ------------------------------------------------------------------------------------------------ Stokes shift
def stokes_shift(l_abs, l_em):
    """(Δλ nm, Δν̃ cm⁻¹, ΔE eV) between an absorption maximum and an emission maximum, both in nm."""
    return l_em - l_abs, 1e7 / l_abs - 1e7 / l_em, 1239.84193 / l_abs - 1239.84193 / l_em


def emission_max(trace, opts, lo=None, hi=None):
    """λ of the emission maximum of a fluorescence scan, above its excitation wavelength + 15 nm (the scattered
    excitation light is not the band); None if there is no point."""
    x, y = processed(trace, opts)
    ex = getattr(trace, 'excitation', None)
    if ex:
        lo = max(lo if lo is not None else -math.inf, ex + 15)
    m = np.isfinite(y) & (x >= (lo if lo is not None else -math.inf)) & (x <= (hi if hi is not None else math.inf))
    return float(x[m][np.argmax(y[m])]) if m.any() else None


def name_match(a, b):
    """How alike two spectrum names are: the length of their common start, case ignored ('HaloBeet_pH7_abs' and
    'HaloBeet_pH7_Ex480' -> 13)."""
    a, b = a.lower(), b.lower()
    n = 0
    while n < min(len(a), len(b)) and a[n] == b[n]:
        n += 1
    return n


# ------------------------------------------------------------------------------------------------ baseline offset
OFFSET = 0.01                                               # Abs below zero that counts as an offset


def below_zero(traces, opts, share=0.1):
    """Absorbance spectra that sit below zero at their long-wavelength end (the last `share` of the scan, where nothing
    should absorb): [(trace, median there, λ of that end)]. A blank or baseline that drifted leaves the whole spectrum
    low; zeroing at that end puts it back."""
    out = []
    for t in traces:
        if getattr(t, 'kind', '') != 'absorbance' or not uses_nm(t):
            continue
        x, y = processed(t, opts)
        ok = np.isfinite(y)
        if ok.sum() < 10:
            continue
        x, y = x[ok], y[ok]
        n = max(3, int(len(x) * share))
        tail = float(np.median(y[-n:]))
        if tail < -OFFSET:
            out.append((t, tail, float(x[-1])))
    return out
