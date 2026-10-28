"""
spectra.py - the numbers behind the viewer: processing a trace for display, absorbance at a wavelength, peaks,
kinetics (absorbance against time over a series of scans) and the CSV tables. No Qt here.

    y = processed(trace, opts)              # smoothing, zero at a wavelength, normalisation (Options)
    abs_at(x, y, 450.0, window=2)           # mean absorbance over 448-452 nm (or interpolated when window=0)
    find_peaks(x, y, rel_prominence=5)      # [(wavelength, absorbance), ...] highest first
    scan_time(trace, first)                 # minutes: from the file name (..._t30min) or the collection time
"""
import csv
import math
import os
import re
from dataclasses import dataclass

import numpy as np
from scipy import signal


@dataclass
class Options:
    smooth: int = 0                                         # Savitzky-Golay window in points (0 = off)
    zero_on: bool = False                                   # subtract the absorbance at zero_wl (scattering / drift)
    zero_wl: float = 800.0
    normalize: bool = False                                 # divide by the maximum inside [norm_lo, norm_hi]
    norm_lo: float = 250.0
    norm_hi: float = 800.0
    mask_over: bool = True                                  # leave out unusable regions: cutoff() / scatter_regions()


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
    at 2 x Ex, +- 1.5 times that (it is broader: on the Eclipse files its foot reaches ~25 nm out with 10 nm slits). For an excitation scan the same around Em and Em / 2. [] for absorbance or unknown scans."""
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
    """(x ascending, y) after the display options; with opts.mask_over the masked() points are NaN."""
    x, y = trace.sorted()
    y = y.copy()
    if opts.mask_over:
        y[masked(trace, x, y)] = np.nan
    ok = np.isfinite(y)
    if opts.smooth and opts.smooth >= 5 and ok.sum() > opts.smooth:
        w = opts.smooth | 1                                 # odd window
        y[ok] = signal.savgol_filter(y[ok], w, 2)
    if opts.zero_on:
        y = y - abs_at(x, y, opts.zero_wl)
    if opts.normalize:
        m = (x >= min(opts.norm_lo, opts.norm_hi)) & (x <= max(opts.norm_lo, opts.norm_hi))
        top = np.nanmax(y[m]) if m.any() else np.nan
        if np.isfinite(top) and top != 0:
            y = y / top
    return x, y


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


def find_peaks(x, y, rel_prominence=5.0, lo=None, hi=None, max_peaks=8):
    """Local maxima (wavelength, y) inside [lo, hi], highest first, that stand out by at least rel_prominence % of the
    spectrum's height there (so noise on the flat part is not a peak, whatever the scale)."""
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
            idx, _ = signal.find_peaks(y[a:b], prominence=max(span * rel_prominence / 100, MIN_PROMINENCE))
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


def time_from_name(name):
    """Minutes written in a file name: '..._t30min' -> 30, '..._t1.5h' -> 90, '..._t0_bom' -> 0; None if there is none."""
    stem = os.path.splitext(os.path.basename(name))[0]
    m = None
    for m in _T_NAME.finditer(stem):
        pass                                                # the last one wins ("..._t2_..._t30min")
    if m is None:
        return None
    v = float(m.group(1).replace(',', '.'))
    unit = (m.group(2) or 'min').lower()
    return v * 60 if unit == 'h' else v / 60 if unit == 's' else v


_T_SCAN = re.compile(r'_(\d+(?:[.,]\d+)?)$')
_SERIES = re.compile(r'[_\s-]*\d+(?:[.,]\d+)?$')


def time_from_scan_name(name):
    """Minutes at the end of a scan name after an underscore: 'controle_50' -> 50 (the control's own clock in a
    multi-cell run); None for 'controle' or 'sample7'."""
    m = _T_SCAN.search(name.strip())
    return float(m.group(1).replace(',', '.')) if m else None


def series_key(name):
    """The series a scan belongs to: its name without a trailing number ('controle_50' -> 'controle')."""
    return _SERIES.sub('', name.strip()) or name.strip()


def series_names(traces):
    """Kinetics series: one per series_key when a key comes back in several files (multi-cell runs save 'reacao' and
    'controle' in every file), else one series ([None]) for everything."""
    files = {}
    for t in traces:
        files.setdefault(series_key(t.name), set()).add(t.path)
    if len(files) > 1 and any(len(p) > 1 for p in files.values()):
        return list(files)                                  # in order of first appearance
    return [None]


def scan_time(trace, first=None, source='name'):
    """Minutes for a trace in a kinetics series. source: 'name' (file name), 'scan' (the number ending the scan name,
    else the file name) or 'clock' (collection time minus `first`, a datetime). None when unknown."""
    if source == 'scan':
        t = time_from_scan_name(trace.name)
        return t if t is not None else time_from_name(trace.path or trace.name)
    if source == 'name':
        return time_from_name(trace.path or trace.name)
    c = trace.collected
    if c is None or first is None:
        return None
    return (c - first).total_seconds() / 60


def kinetics(traces, wavelengths, opts, source='auto', window=0.0):
    """Rows (trace, minutes, [y at each wavelength], series) sorted by series and time; traces without a time go last.
    series is None when everything is one series (series_names). source 'auto': the file names when any of them holds
    a time, else the clock. With the clock each series counts from its own first scan."""
    if source == 'auto':
        source = 'name' if any(time_from_name(t.path or t.name) is not None for t in traces) else 'clock'
    groups = series_names(traces)
    key = (lambda t: None) if groups == [None] else (lambda t: series_key(t.name))
    first = {}
    for t in traces:
        if t.collected is not None:
            k = key(t)
            first[k] = min(first.get(k, t.collected), t.collected)
    rows = []
    for t in traces:
        x, y = processed(t, opts)
        k = key(t)
        rows.append((t, scan_time(t, first.get(k), source), [abs_at(x, y, wl, window) for wl in wavelengths], k))
    order = {g: i for i, g in enumerate(groups)}
    rows.sort(key=lambda r: (order[r[3]], r[1] is None, r[1] if r[1] is not None else 0))
    return rows


# ------------------------------------------------------------------------------------------------ CSV tables
def write_spectra_csv(path, traces, opts):
    """One wavelength column when all traces share their wavelengths, otherwise a (wavelength, y) pair per trace."""
    data = [processed(t, opts) for t in traces]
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
