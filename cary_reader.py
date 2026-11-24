"""
cary_reader.py - reads Varian / Agilent Cary scan files - UV-vis (Cary 50 etc.: .DSW data, .BSW baseline,
.BSK scanning kinetics) and fluorescence (Cary Eclipse: .FBSW, .FDSW) -, the instruments' CSV export, and plain CSV
tables: spectra (first column wavelength) or kinetics (first column time, e.g. tempo_min,abs_maxima,...).
A scanning-kinetics .BSK holds the repeated scans of each cell (Sample1_1, Sample2_1, Sample1_2, ...), each with its
time in the run ('[Time] , 3.000' minutes: Trace.elapsed), and the run's baselines (Blank1, Blank2, ...).

    f = cary_reader.read('sample.DSW')      # CaryFile: f.traces is a list of Trace
    t = f.traces[0]; t.name, t.x, t.y, t.info['Instrument'], t.collected
    k = cary_reader.read('cinetica.csv')    # TableFile: k.columns is a list of Column (x = minutes)
    f.entries / k.entries                   # what the file holds, whichever kind it is

Binary layout (worked out from Cary 50 / Scan 3.00 files; checked against the CSV the instrument exported for the same
scans, which it matched to the last digit):
    a length byte + "Varian UV-VIS-NIR", then "TContinuumStore" and a block header per trace;
    each trace's points are a run of little-endian float32 pairs (x, y), e.g. wavelength (nm) and Abs, in scan order
    (800 -> 200 nm); right after the run: an int32 length + the trace name ("sample1"), then int32-length-prefixed text
    lines (collection time, operator, software, parameter list, method log). The next trace's header follows.
The headers between are not decoded: the reader finds each run of points and checks that a name follows it.
The Cary Eclipse writes the same container (its "Data mode: Fluorescence" text says what the trace is); checked against
its CSV exports too. Trace.kind is 'absorbance', 'fluorescence', 'cd' or 'ht' (JASCO circular dichroism: read_jasco).
"""
import csv
import datetime as _dt
import math
import os
import re
import struct
from dataclasses import dataclass, field

import numpy as np

EXTENSIONS = ('.dsw', '.bsw', '.bsk', '.fbsw', '.fdsw', '.csv', '.txt', '.dat', '.xlsx', '.jws', '.spc', '.spa', '.dx',
              '.jdx', '.dpt', '.xrdml', '.ras', '.rasx', '.uxd', '.brml', '.xy', '.xye', '.sp', '.asc', '.wdf')   # what the viewer opens
# (and Bruker OPUS, whose names end in a number: .0, .1, ... - other_formats.is_opus)
BINARY = ('.dsw', '.bsw', '.bsk', '.fbsw', '.fdsw', '.jws', '.spc', '.spa', '.dx', '.jdx', '.dpt', '.xrdml', '.ras',
          '.rasx', '.uxd', '.brml', '.xy', '.xye', '.sp', '.wdf')
TEXT_EXPORTS = ('.csv', '.asc')                             # left out of a folder when its instrument file is there
MAGIC = b'Varian UV'
_BLANK = re.compile(r'(cell\s*\d+\s+)?blank\s*\d*', re.I)      # 'Cell1 Blank'; 'Blank2' in a .BSK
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
    baseline: bool = False                                  # set by read() for the baselines of a .BSK run

    @property
    def elapsed(self):
        """Minutes since the start of a scanning-kinetics run ('[Time] , 3.000' in a .BSK), or None."""
        try:
            return float(self.info.get('[Time]', '').replace(',', '.'))
        except ValueError:
            return None

    @property
    def collected(self):
        """Collection time as a datetime, or None."""
        return parse_time(self.info.get('Collection Time', ''))

    @property
    def is_blank(self):
        """A blank / baseline: the cell blanks of multi-cell scans ('Cell1 Blank'), the baselines of a scanning-
        kinetics run ('Blank2', or a scan without a run time such as 'MeOH': self.baseline), the stored baselines of a
        multi-cell .BSW (self.baseline)."""
        return self.baseline or bool(_BLANK.fullmatch(self.name.strip()))

    @property
    def kind(self):
        """'fluorescence' (Cary Eclipse: 'Data mode  Fluorescence'), 'absorbance', or from a JASCO: 'cd', 'ht'."""
        if self.info.get('Kind'):                           # other_formats: 'ir', 'raman', 'xrd'
            return self.info['Kind']
        mode = self.info.get('Y Mode', '')
        if mode.startswith('CD'):
            return 'cd'
        if mode.startswith('HT'):
            return 'ht'
        return 'fluorescence' if self.info.get('Data mode', '').lower().startswith(('fluor', 'phosph', 'biolum', 'chemi')) \
            or 'intensity' in self.info.get('Y Mode', '').lower() else 'absorbance'

    @property
    def scan_mode(self):
        """'Emission', 'Excitation', 'Synchronous', ... for fluorescence; '' otherwise."""
        return self.info.get('Scan mode', '') if self.kind == 'fluorescence' else ''

    def _nm(self, key):
        try:
            return float(self.info.get(key, '').split()[0])
        except (ValueError, IndexError):
            return None

    @property
    def excitation(self):
        """Excitation wavelength (nm) of an emission scan, or None."""
        return self._nm('Ex. Wavelength (nm)')

    @property
    def emission(self):
        """Emission wavelength (nm) of an excitation scan, or None."""
        return self._nm('Em. Wavelength (nm)')

    @property
    def slits(self):
        """(excitation, emission) slit widths in nm; None where not stored."""
        return self._nm('Ex. Slit (nm)'), self._nm('Em. Slit (nm)')

    @property
    def x_label(self):
        mode = self.info.get('X Mode', 'Nanometers')
        return {'Nanometers': 'Wavelength (nm)', 'Wavenumbers': 'Wavenumber (cm⁻¹)'}.get(mode, mode)

    @property
    def y_label(self):
        if self.kind == 'fluorescence':
            return 'Intensity (a.u.)'
        return self.info.get('Y Mode') or self.info.get('Ordinate mode') or 'Abs'

    @property
    def describe(self):
        """'UV-vis', 'Fluor. emission, Ex 445 nm', 'Fluor. excitation, Em 520 nm'."""
        if self.kind in ('cd', 'ht', 'ir', 'raman', 'xrd'):
            return {'cd': 'CD', 'ht': 'HT voltage', 'ir': 'IR', 'raman': 'Raman', 'xrd': 'X-ray'}[self.kind]
        if self.kind != 'fluorescence':
            return 'UV-vis'
        mode = self.scan_mode.lower() or 'emission'
        if mode.startswith('em') and self.excitation:
            return f'Fluor. emission, Ex {self.excitation:g} nm'
        if mode.startswith('ex') and self.emission:
            return f'Fluor. excitation, Em {self.emission:g} nm'
        return f'Fluor. {mode}'

    @property
    def file_name(self):
        return os.path.basename(self.path)

    @property
    def label(self):
        """'file' for a file with one spectrum, 'file: sample7' when the file holds several."""
        stem = os.path.splitext(self.file_name)[0]
        return f'{stem}: {self.name}' if self.count > 1 and self.name != stem else stem

    def sorted(self):
        """x ascending, y alongside (for interpolation)."""
        o = np.argsort(self.x, kind='stable')
        return self.x[o], self.y[o]


@dataclass
class CaryFile:
    path: str
    traces: list                                            # the spectra
    columns: list = field(default_factory=list)             # time traces stored with them (.BSK): Column

    @property
    def entries(self):
        return self.traces + self.columns


@dataclass
class Column:
    """One column of a kinetics table against time (minutes)."""
    name: str                                               # the column header: 'abs_maxima'
    x: np.ndarray                                           # minutes
    y: np.ndarray
    path: str = ''
    index: int = 0
    count: int = 1
    time_header: str = ''                                   # the time column's header: 'tempo_min'
    lines: list = field(default_factory=list)               # text stored with it (a .BSK time trace)
    absorbance: bool = False                                # values are absorbances (a .BSK time trace)

    is_blank = False

    @property
    def is_wavelength(self):
        """A wavelength column (lambda_maximo_nm): drawn on its own nm axis. A .BSK time trace ('... at 547.76 nm')
        holds absorbances, whatever its name says."""
        return not self.absorbance and bool(_WL_HEAD.search(self.name))

    @property
    def file_name(self):
        return os.path.basename(self.path)

    @property
    def label(self):
        stem = os.path.splitext(self.file_name)[0]
        return f'{stem}: {self.name}' if self.count > 1 else stem


@dataclass
class TableFile:
    path: str
    columns: list
    rows: list = field(default_factory=list)                # the file's text rows (header first), for the details

    @property
    def entries(self):
        return self.columns


def read(path):
    """Read a .DSW / .BSW file, a Cary .csv export or a plain CSV table (CaryFile, or TableFile for a kinetics table).
    Raises ValueError when the file is none of these."""
    ext = os.path.splitext(path)[1].lower()
    if ext in ('.jws', '.txt', '.csv', '.dat'):
        f = read_jasco(path)
        if f is not None:
            return f
    if ext == '.jws':
        raise ValueError(f'{os.path.basename(path)}: not a JASCO file this program knows')
    import other_formats
    f = other_formats.read(path)
    if f is not None:
        return f
    if ext == '.xlsx':
        table = read_excel(path)
        if isinstance(table, TableFile):
            return table
        traces = table
    elif ext in ('.txt', '.dat'):
        table = read_table(path)
        if isinstance(table, TableFile):
            return table
        traces = table
    elif ext == '.csv':
        try:
            traces = read_csv(path)
        except ValueError:
            table = read_table(path)
            if isinstance(table, TableFile):
                return table
            traces = table
    else:
        with open(path, 'rb') as fh:
            traces = parse_binary(fh.read())
    if not traces:
        size = os.path.getsize(path)
        if size < 1024:                                     # the instrument saved the file but no scan in it
            raise ValueError(f'empty: no scan in it ({size} bytes; the run was probably stopped before it was saved)')
        raise ValueError(f'No spectra found in {os.path.basename(path)}')
    for t in traces:
        t.info = parse_info(t.lines) if t.lines else (t.info or {})
        rt = _run_time(t.lines)                             # '[Time] , 3.000' of a scanning-kinetics scan
        if rt is not None:
            t.info['[Time]'] = rt
    columns = []
    if any(t.elapsed is not None for t in traces):          # a scanning-kinetics run: sort out what is not a scan
        spectra_, columns = [], []
        for t in traces:
            if t.elapsed is not None:
                spectra_.append(t)
                continue
            m = _TIME_TRACE.search(t.name)
            if m and len(t.x) > 1 and t.x[0] < t.x[-1] and abs(t.x[0]) < 1e-6 + float(np.median(np.diff(t.x))) * 50:
                columns.append(Column(f'{t.name[:m.start()]} at {float(m.group(1)):g} nm', t.x.copy(), t.y.copy(),
                                      path, len(columns), 0, 'Time (min)', t.lines, absorbance=True))
            else:
                t.baseline = True                           # a spectrum without a run time: the run's baseline
                spectra_.append(t)
        traces = spectra_
        for k in columns:
            k.count = len(columns)
    for i, t in enumerate(traces):
        t.path, t.index, t.count = path, i, len(traces)
    return CaryFile(path, traces, columns)


_TIME_TRACE = re.compile(r'_(\d{3,4}(?:\.\d+)?)_\d+$')   # 'Sample1_1_534.90_1': absorbance at 534.90 nm against time


# ------------------------------------------------------------------------------------------------ binary .DSW / .BSW
_STORE = re.compile(rb'T[A-Z][A-Za-z]{2,30}Store')        # the sections of a WinUV file: TContinuumStore (a scan), ...


def parse_binary(b):
    if MAGIC not in b[:64]:
        raise ValueError('Not a Cary WinUV file (no "Varian UV" header)')
    # a scan inside a TBaselineStore section is a stored baseline, not a measurement: a multi-cell .BSW keeps the
    # baseline of each cell after the scans, under the samples' own names ('NaOH' twice); the instrument's .csv
    # export leaves them out
    stores = [(m.start(), m.group() == b'TBaselineStore') for m in _STORE.finditer(b)]
    traces, pos = [], 0
    while True:
        found = _next_run(b, pos)
        if found is None:
            return traces
        start, n = _extend_back(b, *found, pos)
        in_baseline = next((base for at, base in reversed(stores) if at < start), False)
        xy = np.frombuffer(b, '<f4', 2 * n, start).reshape(n, 2).astype(float)
        p = start + 8 * n
        name, p = _string(b, p)
        lines = []
        while True:
            s, q = _string(b, p)
            if s is None:
                break
            lines.append(s); p = q
        traces.append(Trace(name, xy[:, 0].copy(), xy[:, 1].copy(), lines, baseline=in_baseline))
        pos = p


WINDOWS = (16384, 262144, None)                             # bytes searched after a scan before looking further


def _next_run(b, pos):
    """(offset, points) of the next run of >= MIN_POINTS (x, y) float32 pairs from pos whose x steps evenly in one
    direction and that is followed by a name; None when there is none. The next scan usually starts within a few
    kB, so a small window is searched first (a scanning-kinetics .BSK holds hundreds of scans)."""
    for size in WINDOWS:
        end = len(b) if size is None else min(len(b), pos + size)
        found = _search(b, pos, end)
        if found is not None or end >= len(b):
            return found
    return None


def _search(b, pos, end):
    best = None
    for phase in range(4):                                  # the points may start at any byte: try the 4 alignments
        first = pos + ((phase - pos) % 4)
        cnt = (end - first) // 4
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
            if i + 2 * n + 3 >= len(f) and end < len(b):    # the run reaches the window's end: measure it in full
                with np.errstate(invalid='ignore', over='ignore'):
                    g = np.frombuffer(b, '<f4', (len(b) - off) // 4, off).astype(float)
                n = _run_length(g, 0)
            if n >= MIN_POINTS and _string(b, off + 8 * n)[0] is not None:
                best = (off, n)
                break
    return best


def _extend_back(b, start, n, pos):
    """Pairs just before a found run that continue its step: a time trace starting at 0 (the run search skips x
    near 0, which never starts a wavelength scan)."""
    if n < 2:
        return start, n
    x1, x2 = struct.unpack_from('<f', b, start)[0], struct.unpack_from('<f', b, start + 8)[0]
    step = x2 - x1
    while start - 8 >= pos:
        x, y = struct.unpack_from('<ff', b, start - 8)
        if not (math.isfinite(x) and math.isfinite(y) and abs(y) < 1e6):
            break
        cur = struct.unpack_from('<f', b, start)[0]
        if abs((cur - x) - step) > 0.25 * abs(step):
            break
        start -= 8; n += 1
    return start, n


def _run_length(f, i):
    """Points in the run of pairs starting at float index i: x keeps its direction and steps within 5x of the first.
    Checked with numpy in growing chunks (a false start ends within the first one)."""
    step = f[i + 2] - f[i]
    a = abs(step)
    n, chunk = 1, 64
    while True:
        x = f[i + 2 * (n - 1)::2][:chunk + 1]               # pairs n-1 ... (their x), and their y next to them
        y = f[i + 2 * (n - 1) + 1::2][:chunk + 1]
        m = min(len(x), len(y))
        if m < 2:
            break
        x, y = x[:m], y[:m]
        d = np.diff(x)
        with np.errstate(invalid='ignore'):
            ok = np.isfinite(y[:-1]) & np.isfinite(x[1:]) & (d * step > 0) & (np.abs(d) >= a / 5) & (np.abs(d) <= a * 5)
        bad = np.flatnonzero(~ok)
        if len(bad):
            n += int(bad[0])
            break
        n += len(ok)
        if m < chunk + 1:
            break
        chunk *= 4
    last_y = i + 2 * (n - 1) + 1                            # the last pair has no following x to check against
    return n if last_y < len(f) and np.isfinite(f[last_y]) else n - 1


def _string(b, p):
    """An int32-length-prefixed text at p: (text, offset after it), or (None, p) when there is none."""
    if p + 4 > len(b):
        return None, p
    n = struct.unpack_from('<i', b, p)[0]
    if not 0 <= n <= 4096 or p + 4 + n > len(b):
        return None, p
    raw = b[p + 4:p + 4 + n]
    if _CONTROL.search(raw):                                # control characters (but tab / line breaks): not text
        return None, p
    return raw.decode('latin-1').rstrip(), p + 4 + n


_CONTROL = re.compile(rb'[\x00-\x08\x0b\x0c\x0e-\x1f]')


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
    head = ','.join(rows[1])
    if not names or not any(k in head for k in ('Abs', '%T', 'nm', 'Intensity')):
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
    # the text rows whole: '[Time] , 3.000' and the method log's 'Old:0, New:1' have commas of their own
    text = [','.join(row).rstrip(', ').rstrip() for row in rows[r:]]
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


# ------------------------------------------------------------------------------------------------ plain CSV tables
_TIME_HEAD = re.compile(r'^\s*(tempo|time|t\b|t_|min|minutes?|hora|hours?|h\b|seg|s\b|sec|seconds?)', re.I)
_WL_HEAD = re.compile(r'lambda|λ|comprimento|wavelength|wl\b|\bnm\b|_nm\b|\(nm\)', re.I)


_FLUOR_HEAD = re.compile(r'intensit|emiss|fluor|\bcounts?\b|\bcps\b|\bPL\b|photolum', re.I)


def _y_info(head, heads):
    """A plain table's column: fluorescence when the table says so in its headers (Intensity, Emission, counts, CPS,
    PL), else absorbance, as before."""
    if any(_FLUOR_HEAD.search(h or '') for h in heads):
        return {'Data mode': 'Fluorescence', 'Y Mode': 'Intensity (a.u.)'}
    return {'Y Mode': 'Abs'}

def _time_factor(header):
    """Minutes per unit of a time column, from its header: tempo_min / time (h) / t_s."""
    h = header.lower()
    if re.search(r'(\b|_|\()(h|hora|horas|hours?)(\b|_|\))', h):
        return 60.0
    if re.search(r'(\b|_|\()(s|seg|sec|seconds?|segundos?)(\b|_|\))', h):
        return 1 / 60
    return 1.0


def _number(s, comma):
    s = s.strip()
    return float(s.replace(',', '.') if comma else s)


def read_table(path):
    """A CSV with a header row and numeric columns. First column time (tempo_min, time (h), t_s) -> TableFile with one
    Column per other column (x in minutes); first column wavelength -> a Trace per other column (spectra).
    Separators , ; or tab; with ; a decimal comma is accepted."""
    with open(path, newline='', encoding='utf-8-sig', errors='replace') as fh:
        text = fh.read()
    lines = [l for l in text.splitlines() if l.strip()]
    if len(lines) < 3:
        raise ValueError('Not a table: fewer than two rows of numbers')
    probe = lines[min(len(lines) - 1, 3)]                   # (a row of numbers: a header may have fewer separators)
    sep = max((';', '\t', ','), key=lambda c: lines[0].count(c) + probe.count(c))
    if not any(c in probe for c in ';\t,'):                  # columns separated by spaces
        rows = [l.split() for l in lines]
        comma = False
    else:
        comma = sep != ','
        rows = list(csv.reader(lines, delimiter=sep))
    return _table_rows(rows, comma, path, lines)


def read_excel(path):
    """The first sheet with numbers of an .xlsx file: the same layouts as read_table (x in the first column)."""
    import openpyxl
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        for ws in wb.worksheets:
            rows = [['' if c is None else c for c in r] for r in ws.iter_rows(values_only=True)]
            rows = [[str(c) if not isinstance(c, str) else c for c in r] for r in rows if any(c != '' for c in r)]
            if len(rows) >= 2:
                try:
                    return _table_rows(rows, False, path, [','.join(r) for r in rows[:200]])
                except ValueError:
                    continue
    finally:
        wb.close()
    raise ValueError('No sheet with a column of x and columns of numbers')


def _is_number(s, comma):
    try:
        _number(s, comma)
        return True
    except ValueError:
        return False


def _table_rows(rows, comma, path, lines):
    """Rows of text cells -> TableFile (time in the first column) or a Trace per column (wavelength in the first).
    Several header rows are accepted, as Origin writes (long name, units, comments): the first is the names, the units
    are added to them. Without any header, a first column that looks like wavelengths (over 100, in steps) is taken as
    wavelength, one that starts near 0 as minutes."""
    start = next((i for i, r in enumerate(rows)
                  if len(r) >= 2 and all(_is_number(c, comma) for c in r[:2] if c.strip()) and r[0].strip()), None)
    if start is None:
        raise ValueError('Not a Cary file or a table with a header and numeric columns')
    n_cols = max(len(rows[start]), 2)
    if start:
        head = [h.strip() for h in rows[0]]
        if start >= 2:                                      # units in the second header row
            units = rows[1]
            head = [f'{h} ({units[k].strip()})' if k < len(units) and units[k].strip() and units[k].strip() not in h else h
                    for k, h in enumerate(head)]
    else:
        v = _number(rows[0][0], comma)
        head = ['wavelength (nm)' if v > 100 else 'time (min)'] + [f'column {k}' for k in range(1, n_cols)]
    while head and not head[-1]:
        head.pop()
    data = []
    for r in rows[start:]:
        try:
            data.append([_number(c, comma) if c.strip() else np.nan for c in r[:len(head)]])
        except ValueError:
            break                                           # text after the numbers (notes): stop there
    if len(head) < 2 or len(data) < 2 or any(len(r) < len(head) for r in data):
        raise ValueError('Not a Cary file or a table with a header and numeric columns')
    a = np.array(data, float)
    first = head[0]
    if _TIME_HEAD.search(first):
        x = a[:, 0] * _time_factor(first)
        cols = [Column(h or f'column {k}', x.copy(), a[:, k], path, k - 1, len(head) - 1, first)
                for k, h in enumerate(head[1:], 1)]
        return TableFile(path, cols, lines[:200])
    if _WL_HEAD.search(first):
        return [Trace(h or f'column {k}', a[:, 0].copy(), a[:, k], [], {'X Mode': first, **_y_info(h, head[1:])})
                for k, h in enumerate(head[1:], 1)]
    raise ValueError(f'Not a Cary file, and the first column ("{first}") is neither time (tempo_min, time) '
                     'nor wavelength (wavelength_nm, lambda)')


# ------------------------------------------------------------------------------------------------ JASCO (circular dichroism)
JWS_OLD = b'L~S '                                           # Spectra Manager I (J-715, J-720)
JWS_OLE = b'\xd0\xcf\x11\xe0'                               # Spectra Manager II (J-815): an OLE compound file
JWS_CHANNELS = {0x10000103: 'CD (mdeg)', 0x1001: 'HT (V)', 0x2001: 'Abs'}  # the channel codes of a J-815's DataInfo
_OLD_DEFAULT = ('CD (mdeg)', 'HT (V)', 'Abs')               # the old format's channels: not labelled, always in this order


def read_jasco(path):
    """A JASCO file: .jws (both generations), or its text export (.txt / .csv, 'TITLE ... ORIGIN JASCO ... XYDATA').
    CaryFile with a Trace per channel; None when the file is not one (the other readers try it)."""
    with open(path, 'rb') as fh:
        head = fh.read(400)
        if head.startswith(JWS_OLD):
            return _channels_file(path, *_jws_old(head + fh.read()))
        if head.startswith(JWS_OLE):
            return _channels_file(path, *_jws_ole(path))
    if head[:5] == b'TITLE' and b'JASCO' in head:
        return _channels_file(path, *_jasco_text(path))
    return None


def _jws_old(raw):
    """Spectra Manager I: channels and points at byte 128, first and last x and the step after them; the data, 32-bit
    floats channel after channel, end the file."""
    channels, n = struct.unpack_from('<ii', raw, 128)
    x0, x1 = struct.unpack_from('<dd', raw, 136)
    size = channels * n * 4
    if not (0 < channels <= 8 and n > 1 and 0 < size <= len(raw) - 136):
        raise ValueError('Not a JASCO spectrum (unexpected header)')
    data = np.frombuffer(raw, '<f4', channels * n, len(raw) - size).astype(float)
    x = np.linspace(x0, x1, n)
    return None, x, [(_OLD_DEFAULT[c] if c < len(_OLD_DEFAULT) else f'Channel {c + 1}', data[c * n:(c + 1) * n])
                     for c in range(channels)], {}


def _jws_ole(path):
    """Spectra Manager II: streams DataInfo (channels, points, x range, channel codes) and Y-Data (as above)."""
    import olefile
    with olefile.OleFileIO(path) as ole:
        if not (ole.exists('DataInfo') and ole.exists('Y-Data')):
            raise ValueError('A JASCO file without a spectrum (a batch or a method?)')
        info = ole.openstream('DataInfo').read()
        y = ole.openstream('Y-Data').read()
    channels, n = struct.unpack_from('<L', info, 12)[0], struct.unpack_from('<L', info, 20)[0]
    x0, x1 = struct.unpack_from('<dd', info, 24)
    if not (0 < channels <= 8 and n > 1 and len(y) >= channels * n * 4):
        raise ValueError('Not a JASCO spectrum (unexpected header)')
    codes = struct.unpack_from(f'<{channels}L', info, 48)
    data = np.frombuffer(y, '<f4', channels * n).astype(float)
    x = np.linspace(x0, x1, n)
    return None, x, [(JWS_CHANNELS.get(codes[c], f'Channel {c + 1}'), data[c * n:(c + 1) * n]) for c in range(channels)], {}


_JASCO_UNIT = re.compile(r'^\s*(CD|HT|ABSORBANCE|ABS)\b\s*\[?\s*([^\]]*)\]?', re.I)


def _unit_label(text):
    m = _JASCO_UNIT.match(text)
    if not m:
        return text.strip() or 'Signal'
    what = m.group(1).upper()
    if what.startswith('ABS'):
        return 'Abs'
    return f'{what} ({m.group(2).strip() or ("mdeg" if what == "CD" else "V")})'


def _jasco_text(path):
    """The text export: 'NAME<sep>value' rows, XYDATA, then x and the channels; separator tab or ; and, as the PC's
    language has it, a decimal comma. Anything after the numbers is text."""
    with open(path, newline='', encoding='latin-1') as fh:
        lines = fh.read().splitlines()
    sep = ';' if ';' in lines[0] else '\t' if '\t' in lines[0] else ','
    head = {}
    i = 0
    for i, line in enumerate(lines):
        if line.strip() == 'XYDATA':
            break
        k, _, v = line.partition(sep)
        head[k.strip()] = v.strip()
    else:
        raise ValueError('A JASCO text file without XYDATA')
    rows = []
    for line in lines[i + 1:]:
        cells = line.split(sep)
        try:
            rows.append([float(c.replace(',', '.')) for c in cells if c.strip()])
        except ValueError:
            break
        if not cells or not rows[-1]:
            rows.pop()
            break
    if len(rows) < 2:
        raise ValueError('A JASCO text file without data')
    a = np.array([r[:len(rows[0])] for r in rows if len(r) >= len(rows[0])], float)
    names = [head.get('YUNITS', 'CD [mdeg]')] + [head.get(f'Y{k}UNITS', f'Channel {k}') for k in range(2, a.shape[1])]
    return (head.get('TITLE') or None, a[:, 0], [(_unit_label(names[c]), a[:, c + 1]) for c in range(a.shape[1] - 1)],
            {'date': head.get('DATE', ''), 'time': head.get('TIME', ''), 'lines': lines[:i]})


def _channels_file(path, title, x, channels, extra):
    """A Trace per channel, named by the file; only the first ticked at the start. The HT voltage goes with the CD, for
    masking where the detector is out of its range."""
    stem = os.path.splitext(os.path.basename(path))[0]
    name = title or stem
    info = {'X Mode': 'Nanometers'}
    d, t = extra.get('date', ''), extra.get('time', '')
    m = re.match(r'(\d\d)/(\d\d)/(\d\d)$', d)                 # yy/mm/dd
    if m and t:
        info['Collection Time'] = f'{m.group(3)}/{m.group(2)}/20{m.group(1)} {t}'
    traces = []
    for k, (unit, y) in enumerate(channels):
        tr = Trace(name if k == 0 else f'{name} {unit.split(" ")[0]}', x.copy(), np.array(y, float),
                   list(extra.get('lines', [])), {**info, 'Y Mode': unit}, path, k, len(channels))
        tr.channel_off = k > 0
        if channels[0][0].startswith('CD'):
            tr.experiment = 'cd'                            # all its channels stay in the CD tab
        traces.append(tr)
    ht = next((tr for tr in traces if tr.kind == 'ht'), None)
    if ht is not None:
        for tr in traces:
            if tr is not ht:
                tr.ht = ht
    return CaryFile(path, traces, [])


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


_RUN_TIME = re.compile(r'^\[Time\]\s*,\s*(-?\d+(?:\.\d+)?)')


def _run_time(lines):
    for line in lines:
        m = _RUN_TIME.match(line.strip())
        if m:
            return m.group(1)
    return None


def parse_time(s):
    s = (s or '').strip()
    for fmt in ('%m/%d/%Y %I:%M:%S %p', '%d/%m/%Y %H:%M:%S', '%m/%d/%Y %H:%M:%S', '%Y-%m-%d %H:%M:%S'):
        try:
            return _dt.datetime.strptime(s, fmt)
        except ValueError:
            pass
    return None
