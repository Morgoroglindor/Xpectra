"""
cary_reader.py - reads Varian / Agilent Cary WinUV scan files (.DSW data, .BSW baseline) and the instrument's CSV export.

    f = cary_reader.read('sample.DSW')      # CaryFile: f.traces is a list of Trace
    t = f.traces[0]; t.name, t.x, t.y, t.info['Instrument'], t.collected

Binary layout (worked out from Cary 50 / Scan 3.00 files; checked against the CSV the instrument exported for the same
scans, which it matched to the last digit):
    a length byte + "Varian UV-VIS-NIR", then "TContinuumStore" and a block header per trace;
    each trace's points are a run of little-endian float32 pairs (x, y), e.g. wavelength (nm) and Abs, in scan order
    (800 -> 200 nm); right after the run: an int32 length + the trace name ("sample1"), then int32-length-prefixed text
    lines (collection time, operator, software, parameter list, method log). The next trace's header follows.
The headers between are not decoded: the reader finds each run of points and checks that a name follows it.
"""
import csv
import datetime as _dt
import os
import re
import struct
from dataclasses import dataclass, field

import numpy as np

EXTENSIONS = ('.dsw', '.bsw', '.csv')                         # what the viewer offers to open
MAGIC = b'Varian UV'
_BLANK = re.compile(r'(cell\s*\d+\s+)?blank', re.I)
MIN_POINTS = 10                                             # shorter float runs are header values, not a scan


@dataclass
class Trace:
    name: str
    x: np.ndarray                                           # as stored (usually descending wavelength)
    y: np.ndarray
    lines: list = field(default_factory=list)               # the text stored with the trace, line by line
    info: dict = field(default_factory=dict)                # 'Instrument': 'Cary 50', 'Y Mode': 'Abs', ...
    path: str = ''
    index: int = 0                                          # position in its file
    count: int = 1                                          # spectra in its file

    @property
    def collected(self):
        """Collection time as a datetime, or None."""
        return parse_time(self.info.get('Collection Time', ''))

    @property
    def is_blank(self):
        """A cell blank the instrument stores with multi-cell scans ('Cell1 Blank', 'Cell2 Blank')."""
        return bool(_BLANK.fullmatch(self.name.strip()))

    @property
    def x_label(self):
        mode = self.info.get('X Mode', 'Nanometers')
        return {'Nanometers': 'Wavelength (nm)', 'Wavenumbers': 'Wavenumber (cm⁻¹)'}.get(mode, mode)

    @property
    def y_label(self):
        return self.info.get('Y Mode', 'Abs')

    @property
    def file_name(self):
        return os.path.basename(self.path)

    @property
    def label(self):
        """'file' for a file with one spectrum, 'file: sample7' when the file holds several."""
        stem = os.path.splitext(self.file_name)[0]
        return f'{stem}: {self.name}' if self.count > 1 else stem

    def sorted(self):
        """x ascending, y alongside (for interpolation)."""
        o = np.argsort(self.x, kind='stable')
        return self.x[o], self.y[o]


@dataclass
class CaryFile:
    path: str
    traces: list


def read(path):
    """Read a .DSW / .BSW / exported .csv file. Raises ValueError when the file is not one of these."""
    ext = os.path.splitext(path)[1].lower()
    if ext == '.csv':
        traces = read_csv(path)
    else:
        with open(path, 'rb') as fh:
            traces = parse_binary(fh.read())
    if not traces:
        raise ValueError(f'No spectra found in {os.path.basename(path)}')
    for i, t in enumerate(traces):
        t.path, t.index, t.count = path, i, len(traces)
        t.info = parse_info(t.lines)
    return CaryFile(path, traces)


# ------------------------------------------------------------------------------------------------ binary .DSW / .BSW
def parse_binary(b):
    if MAGIC not in b[:64]:
        raise ValueError('Not a Cary WinUV file (no "Varian UV" header)')
    traces, pos = [], 0
    while True:
        found = _next_run(b, pos)
        if found is None:
            return traces
        start, n = found
        xy = np.frombuffer(b, '<f4', 2 * n, start).reshape(n, 2).astype(float)
        p = start + 8 * n
        name, p = _string(b, p)
        lines = []
        while True:
            s, q = _string(b, p)
            if s is None:
                break
            lines.append(s); p = q
        traces.append(Trace(name, xy[:, 0].copy(), xy[:, 1].copy(), lines))
        pos = p


def _next_run(b, pos):
    """(offset, points) of the next run of >= MIN_POINTS (x, y) float32 pairs from pos whose x steps evenly in one
    direction and that is followed by a name; None when there is none."""
    best = None
    for phase in range(4):                                  # the points may start at any byte: try the 4 alignments
        first = pos + ((phase - pos) % 4)
        cnt = (len(b) - first) // 4
        if cnt < 2 * MIN_POINTS:
            continue
        with np.errstate(invalid='ignore', over='ignore'):
            f = np.frombuffer(b, '<f4', cnt, first).astype(float)
            x0, x1 = f[:-2], f[2:]
            d = x1 - x0
            ok = (np.isfinite(x0) & np.isfinite(x1) & (np.abs(x0) > 1) & (np.abs(x0) < 1e6)
                  & (np.abs(d) > 1e-4) & (np.abs(d) < np.abs(x0) * 0.2))
        for i in np.flatnonzero(ok):
            off = first + 4 * i
            if best is not None and off >= best[0]:
                break
            n = _run_length(f, i)
            if n >= MIN_POINTS and _string(b, off + 8 * n)[0] is not None:
                best = (off, n)
                break
    return best


def _run_length(f, i):
    """Points in the run of pairs starting at float index i: x keeps its direction and steps within 5x of the first."""
    step = f[i + 2] - f[i]
    n, j = 1, i
    while j + 3 < len(f):
        x, y, xn = f[j], f[j + 1], f[j + 2]
        if not (np.isfinite(y) and np.isfinite(xn)):
            break
        d = xn - x
        if d * step <= 0 or not (abs(step) / 5 <= abs(d) <= abs(step) * 5):
            break
        n += 1; j += 2
    if j + 1 < len(f) and np.isfinite(f[j + 1]):            # the last pair has no following x to check against
        return n
    return n - 1


def _string(b, p):
    """An int32-length-prefixed text at p: (text, offset after it), or (None, p) when there is none."""
    if p + 4 > len(b):
        return None, p
    n = struct.unpack_from('<i', b, p)[0]
    if not 0 <= n <= 4096 or p + 4 + n > len(b):
        return None, p
    raw = b[p + 4:p + 4 + n]
    if any(c < 32 and c not in (9, 10, 13) for c in raw):
        return None, p
    return raw.decode('latin-1').rstrip(), p + 4 + n


# ------------------------------------------------------------------------------------------------ CSV export
def read_csv(path):
    """The CSV Cary WinUV writes next to a scan ("Autoconvert: Ascii"): a row of trace names, a row of axis titles,
    the (x, y) column pairs, then a blank row and each trace's text."""
    with open(path, newline='', encoding='latin-1') as fh:
        rows = list(csv.reader(fh))
    if len(rows) < 3:
        raise ValueError('Not a Cary CSV export')
    names = [c.strip() for c in rows[0][::2]]
    while names and not names[-1]:
        names.pop()
    if not names or 'Abs' not in ','.join(rows[1]) and '%T' not in ','.join(rows[1]) and 'nm' not in ','.join(rows[1]):
        raise ValueError('Not a Cary CSV export (no "Wavelength (nm),Abs" header)')
    cols = [([], []) for _ in names]
    r = 2
    while r < len(rows) and rows[r] and any(c.strip() for c in rows[r]):
        for k, (xs, ys) in enumerate(cols):
            try:
                xs.append(float(rows[r][2 * k])); ys.append(float(rows[r][2 * k + 1]))
            except (IndexError, ValueError):
                pass                                        # a shorter trace has ended
        r += 1
    text = [(row[0] if row else '').rstrip() for row in rows[r:]]
    blocks, cur = {}, None                                  # each trace's text starts with a line holding its name
    for line in text:
        if line in names and line not in blocks:
            cur = line; blocks[cur] = []
        elif cur is not None:
            blocks[cur].append(line)
    out = []
    for name, (xs, ys) in zip(names, cols):
        lines = [l for l in blocks.get(name, []) if l]
        out.append(Trace(name, np.array(xs), np.array(ys), lines))
    return [t for t in out if len(t.x)]


# ------------------------------------------------------------------------------------------------ the text
_PARAM = re.compile(r'^\s*(\S.*?)\s{2,}(\S.*)$')


def parse_info(lines):
    """{'Collection Time': '9/23/2026 5:20:32 PM', 'Instrument': 'Cary 50', 'Start (nm)': '800.0', ...}"""
    info = {}
    for line in lines:
        s = line.strip()
        if not s:
            continue
        if ':' in s and not _PARAM.match(s.split(':', 1)[0] + ' '):
            k, v = s.split(':', 1)
        else:
            m = _PARAM.match(s)
            if not m:
                continue
            k, v = m.groups()
        k, v = k.strip(), v.strip()
        if k and k not in info:
            info[k] = v
    return info


def parse_time(s):
    s = (s or '').strip()
    for fmt in ('%m/%d/%Y %I:%M:%S %p', '%d/%m/%Y %H:%M:%S', '%m/%d/%Y %H:%M:%S', '%Y-%m-%d %H:%M:%S'):
        try:
            return _dt.datetime.strptime(s, fmt)
        except ValueError:
            pass
    return None
