"""
other_formats.py - infrared, Raman and X-ray diffraction files, as Traces of kind 'ir', 'raman' or 'xrd':

    text tables     .csv .txt .dat with a header naming wavenumber, Raman shift or 2-theta; .dpt (IR), .xy .xye (XRD)
    PerkinElmer     .sp (Spectrum, the binary file) and its .asc export: IR, and UV-vis from a Lambda
    JCAMP-DX        .dx .jdx (infrared, Raman, UV-vis): plain, and the compressed forms (PAC, SQZ, DIF, DUP)
    Thermo          .spc (Galactic / GRAMS, new format), .spa (OMNIC)
    Shimadzu        .spc of UVProbe (UV-1800, UV-2600, ...: an OLE file, not the Galactic format)
    Bruker OPUS     .0, .1, ... (FT-IR; the file name ends in a number): absorbance, else the sample's single channel
    Renishaw WiRE   .wdf (Raman): one spectrum, or a series / map as one spectrum each
    X-ray           .xrdml (PANalytical), .ras .rasx (Rigaku), .uxd .brml (Bruker)

read(path) returns a CaryFile, or None when the file is none of these (the other readers try it). Only the text tables
and every format here were tried on real files from public test sets (see the README; tests/test_real_formats.py); a file a
reader does not understand gives a message.
"""
import csv
import math
import os
import re
import struct
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

import cary_reader
from cary_reader import CaryFile, Trace

X_MODES = {'ir': 'Wavenumbers', 'raman': 'Raman shift (cm⁻¹)', 'xrd': '2θ (°)'}
_WAVENUMBER = re.compile(r'wave ?numbers?|cm[-⁻]1|1/cm|cm\^-1', re.I)
_RAMAN = re.compile(r'raman', re.I)
_THETA = re.compile(r'2[ _-]?theta|2θ|two[ _-]?theta|\bangle\b', re.I)
_TRANSMIT = re.compile(r'transmit|\b%?T\b', re.I)
_ABS = re.compile(r'\babs', re.I)


def trace_of(path, name, x, y, kind, y_mode, x_mode=None, info=None):
    meta = {'Kind': kind, 'X Mode': x_mode or X_MODES.get(kind, 'Nanometers'), 'Y Mode': y_mode, **(info or {})}
    if kind in ('absorbance', 'fluorescence'):             # as the Cary files say it
        meta.pop('Kind')
        if kind == 'fluorescence':
            meta['Data mode'] = 'Fluorescence'
    return Trace(name, np.array(x, float), np.array(y, float), [], meta, path)


def file_of(path, traces):
    if not traces:
        raise ValueError(f'No spectrum in {os.path.basename(path)}')
    for i, t in enumerate(traces):
        t.index, t.count, t.path = i, len(traces), path
    return CaryFile(path, traces, [])


def read(path):
    ext = os.path.splitext(path)[1].lower()
    fn = {'.dx': read_jcamp, '.jdx': read_jcamp, '.spc': read_spc, '.spa': read_spa, '.xrdml': read_xrdml,
          '.ras': read_ras, '.rasx': read_rasx, '.uxd': read_uxd, '.brml': read_brml, '.xy': read_xy, '.xye': read_xy,
          '.dpt': read_xy, '.sp': read_pe_sp}.get(ext)
    if fn:
        return fn(path)
    if ext == '.asc':
        return read_pe_asc(path)
    if ext == '.wdf':
        return read_wdf(path)
    if is_opus(path):
        return read_opus(path)
    if ext in ('.csv', '.txt', '.dat'):
        return read_headed(path)
    return None


def _stem(path):
    return os.path.splitext(os.path.basename(path))[0]


def _num(text, comma=False):
    return float(text.strip().replace(',', '.') if comma else text.strip())


# ------------------------------------------------------------------------------------------------ text tables
def read_headed(path):
    """A table whose header says what x is ('Raman shift [1/cm]; Transmittance %'); None if it does not. The y column
    decides between infrared and Raman: some programs write 'Raman shift' over any cm-1 axis, also for % transmittance.
    Lines starting with ; or # before the header are a title."""
    with open(path, newline='', encoding='utf-8-sig', errors='replace') as fh:
        lines = [l.rstrip('\r\n') for _i, l in zip(range(100000), fh)]
    title, i = None, 0
    while i < len(lines) and (not lines[i].strip() or lines[i][0] in ';#'):
        if lines[i].strip() and title is None:
            title = lines[i].strip(';# \t') or None
        i += 1
    if i + 2 >= len(lines):
        return None
    head = lines[i]
    sep = max((';', '\t', ','), key=head.count)
    if not head.count(sep):
        return None
    cols = [c.strip() for c in next(csv.reader([head], delimiter=sep))]
    while cols and not cols[-1]:
        cols.pop()
    if len(cols) < 2:
        return None
    x_head = cols[0]
    y_head = ' '.join(cols[1:])
    if _THETA.search(x_head):
        kind = 'xrd'
    elif _WAVENUMBER.search(x_head) or _RAMAN.search(x_head):
        ir_y = _TRANSMIT.search(y_head) or _ABS.search(y_head)
        kind = 'ir' if ir_y or not _RAMAN.search(x_head) else 'raman'
    else:
        return None
    comma = sep != ','
    rows = []
    for line in lines[i + 1:]:
        cells = next(csv.reader([line], delimiter=sep), [])[:len(cols)]
        try:
            if len(cells) < len(cols):
                raise ValueError
            rows.append([_num(c, comma) if c.strip() else math.nan for c in cells])
        except ValueError:
            break
    if len(rows) < 2:
        return None
    a = np.array(rows, float)
    many = len(cols) > 2
    traces = []
    for k, name in enumerate(cols[1:], 1):
        y_mode = _y_mode(name, kind)
        traces.append(trace_of(path, name if many else (title or _stem(path)), a[:, 0], a[:, k], kind, y_mode))
    return file_of(path, traces)


def _y_mode(text, kind):
    if _TRANSMIT.search(text):
        return 'Transmittance (%)' if '%' in text or kind == 'ir' else 'Transmittance'
    if _ABS.search(text):
        return 'Abs'
    return text.strip() or ('Intensity (counts)' if kind == 'xrd' else 'Intensity (a.u.)')


def read_xy(path):
    """Columns of numbers without a header: .xy / .xye (2-theta, intensity, error), .dpt (Bruker OPUS: wavenumber, value)."""
    ir = path.lower().endswith('.dpt')
    x, y = [], []
    with open(path, encoding='latin-1') as fh:
        for line in fh:
            if not line.strip() or line.lstrip()[0] in "#;'*!":
                continue
            cells = re.split(r'[,;\s]+', line.strip())
            try:
                x.append(float(cells[0])); y.append(float(cells[1]))
            except (ValueError, IndexError):
                if x:
                    break
    if len(x) < 2:
        raise ValueError(f'No columns of numbers in {os.path.basename(path)}')
    kind = 'ir' if ir else 'xrd'
    return file_of(path, [trace_of(path, _stem(path), x, y, kind, 'Signal' if ir else 'Intensity (counts)')])


# ------------------------------------------------------------------------------------------------ PerkinElmer
PE_RANGE, PE_DELTA, PE_POINTS, PE_XLABEL, PE_YLABEL, PE_ALIAS, PE_DATA = -29838, -29836, -29835, -29833, -29832, -29823, -29828


def _pe_kind(x_label, y_label):
    """(kind, x mode, y mode) from PerkinElmer's axis labels ('cm-1', '%T'; 'nm', 'A')."""
    xl, yl = x_label.strip().lower(), y_label.strip()
    if 'nm' in xl:
        return 'absorbance', 'Nanometers', 'Abs' if yl.upper() in ('A', 'ABS') else yl or 'Signal'
    y_mode = {'%T': 'Transmittance (%)', 'T': 'Transmittance', 'A': 'Abs', 'ABS': 'Abs', '%R': 'Reflectance (%)',
              'KM': 'Kubelka-Munk', 'LOG(1/R)': 'log(1/R)'}.get(yl.upper(), yl or 'Signal')
    return 'ir', 'Wavenumbers', y_mode


def read_pe_sp(path):
    """PerkinElmer .sp ('PEPE' ... 'DataSet file'): after the 44-byte title, blocks of (id int16, size int32, body); the
    data set block holds members - x range (2 doubles), point count, axis labels, and the values as doubles. Each member
    body starts with a 2-byte type code; a string then has its 2-byte length, the values their 4-byte size."""
    with open(path, 'rb') as fh:
        b = fh.read()
    if not b.startswith(b'PEPE') or len(b) < 60:
        raise ValueError(f'{os.path.basename(path)}: not a PerkinElmer spectrum')
    members = {}

    def walk(pos, end):
        while pos + 6 <= end:
            bid, size = struct.unpack_from('<hi', b, pos)
            if size < 0 or pos + 6 + size > end:
                return
            if bid in (120,):                               # the data set: its members inside
                walk(pos + 6, pos + 6 + size)
            elif bid < 0:
                members.setdefault(bid, b[pos + 6:pos + 6 + size])
            pos += 6 + size
    walk(44, len(b))

    def text(bid):
        body = members.get(bid)
        if not body or len(body) < 4:
            return ''
        n = struct.unpack_from('<H', body, 2)[0]
        return body[4:4 + n].decode('latin-1', 'replace')
    try:
        first, last = struct.unpack_from('<dd', members[PE_RANGE], 2)
        n = struct.unpack_from('<i', members[PE_POINTS], 2)[0]
        data = members[PE_DATA]
        size = struct.unpack_from('<I', data, 2)[0]
        if not (1 < n <= size // 8 <= (len(data) - 6) // 8):
            raise ValueError
        y = np.frombuffer(data, '<f8', n, 6).astype(float)
    except (KeyError, struct.error, ValueError):
        raise ValueError(f'{os.path.basename(path)}: a PerkinElmer file this program cannot read (not a single spectrum?)') from None
    kind, x_mode, y_mode = _pe_kind(text(PE_XLABEL), text(PE_YLABEL))
    name = os.path.splitext(text(PE_ALIAS))[0] or _stem(path)
    return file_of(path, [trace_of(path, name, np.linspace(first, last, n), y, kind, y_mode, x_mode,
                                   {'Instrument': 'PerkinElmer'})])


def read_pe_asc(path):
    """PerkinElmer's ASCII export (.asc, first line 'PE IR' / 'PE UV'): header lines, #GR with x and y units, then #DATA
    rows of x and y. None when it is another kind of .asc."""
    with open(path, encoding='latin-1') as fh:
        lines = fh.read().splitlines()
    if not lines or not lines[0].startswith('PE '):
        return None
    try:
        gr = lines.index('#GR')
        start = lines.index('#DATA') + 1
    except ValueError:
        raise ValueError(f'{os.path.basename(path)}: a PerkinElmer text file without #GR / #DATA') from None
    x, y = [], []
    for line in lines[start:]:
        cells = line.split()
        if len(cells) < 2:
            if x:
                break
            continue
        try:
            x.append(float(cells[0])); y.append(float(cells[1]))
        except ValueError:
            break
    if len(x) < 2:
        raise ValueError(f'{os.path.basename(path)}: no data after #DATA')
    kind, x_mode, y_mode = _pe_kind(lines[gr + 1], lines[gr + 2])
    t = trace_of(path, _stem(path), x, y, kind, y_mode, x_mode, {'Instrument': 'PerkinElmer'})
    t.lines = [l for l in lines[:start - 1] if l.strip()]
    return file_of(path, [t])


# ------------------------------------------------------------------------------------------------ JCAMP-DX
_LDR = re.compile(r'^##\s*([^=]+?)\s*=\s*(.*)$')
_ASDF = re.compile(r'[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]\d+)?|[@A-Ia-i]\d*|[%J-Rj-r]\d*|[S-Zs]\d*')
_PLAIN = re.compile(r'^[\s,;+\-.\deE]*$')                 # only plain numbers (4400E839 is x, then a compressed y)
_SQZ = {c: v for v, c in enumerate('@ABCDEFGHI')} | {c: -(v + 1) for v, c in enumerate('abcdefghi')}
_DIF = {c: v for v, c in enumerate('%JKLMNOPQR')} | {c: -(v + 1) for v, c in enumerate('jklmnopqr')}
_DUP = {c: v + 1 for v, c in enumerate('STUVWXYZs')}


def _asdf_line(line):
    """(x, [y values], whether the line ended in a DIF form) of one data line, with the compressed forms expanded."""
    if _PLAIN.match(line) and not re.search(r'\d[eE]\d{3}', line):
        numbers = re.findall(r'[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?', line)
        return (float(numbers[0]), [float(v) for v in numbers[1:]], False) if numbers else (None, [], False)
    tokens = _ASDF.findall(line)
    if not tokens:
        return None, [], False
    x = float(tokens[0])
    ys, last_diff, prev = [], False, None
    for tok in tokens[1:]:
        c = tok[0]
        if c in _SQZ:
            prev = float(str(abs(_SQZ[c])) + tok[1:]) * (-1 if _SQZ[c] < 0 else 1)
            ys.append(prev); last_diff = False
        elif c in _DIF:
            d = float(str(abs(_DIF[c])) + tok[1:]) * (-1 if _DIF[c] < 0 else 1)
            prev = (prev if prev is not None else 0.0) + d
            ys.append(prev); last_diff = True
        elif c in _DUP:
            for _ in range(int(str(_DUP[c]) + tok[1:]) - 1):
                if last_diff:
                    prev += d
                ys.append(prev)
        else:
            prev = float(tok)
            ys.append(prev); last_diff = False
    return x, ys, last_diff


def read_jcamp(path):
    with open(path, encoding='latin-1') as fh:
        lines = fh.read().splitlines()
    blocks, cur, data, key = [], {}, None, None
    for line in lines:
        m = _LDR.match(line)
        if m:
            key = m.group(1).upper().replace(' ', '').replace('-', '').replace('_', '')
            if key == 'TITLE' and data is None:             # a new block: not the settings of the LINK around it
                cur = {}
            if key == 'END':
                if data is not None:
                    blocks.append((cur, data))
                cur, data = {}, None
                continue
            if key in ('XYDATA', 'XYPOINTS', 'PEAKTABLE'):
                data = (key, m.group(2), [])
            else:
                cur.setdefault(key, m.group(2).strip())
            continue
        if data is not None and line.strip() and not line.startswith('$$'):
            data[2].append(line.split('$$')[0])
    if data is not None:
        blocks.append((cur, data))
    if not blocks:
        raise ValueError(f'{os.path.basename(path)}: a JCAMP file without XY data (NMR or a link file?)')
    traces = []
    kinds_seen = []
    for head, (form, _spec, rows) in blocks:
        kinds_seen.append(head.get('DATATYPE', ''))
        kind = _jcamp_kind(head)
        if kind is None:
            continue
        x, y = _jcamp_xy(head, form, rows)
        x_units = head.get('XUNITS', '').upper()
        x_mode = {'ir': 'Wavenumbers', 'raman': 'Raman shift (cm⁻¹)'}.get(kind) if '1/CM' in x_units or 'WAVENUMBER' in x_units \
            else None
        if 'MICRO' in x_units:
            x_mode = 'Wavelength (µm)'
        elif 'NANO' in x_units:
            x_mode = 'Nanometers'
        traces.append(trace_of(path, head.get('TITLE') or _stem(path), x, y, kind, _jcamp_y(head, kind), x_mode))
    if not traces:
        raise ValueError(f'{os.path.basename(path)}: JCAMP data of type "{", ".join(sorted(set(kinds_seen))) or "unknown"}": '
                         f'this program reads optical spectra (IR, Raman, UV-vis) and diffraction')
    return file_of(path, traces)


def _jcamp_kind(head):
    t = head.get('DATATYPE', '').upper()
    units = head.get('XUNITS', '').upper()
    if 'INFRARED' in t or t.startswith('IR'):
        return 'ir'
    if 'RAMAN' in t:
        return 'raman'
    if 'UV' in t or 'VIS' in t:
        return 'absorbance'
    if 'FLUOR' in t:
        return 'fluorescence'
    if 'DIFFRACT' in t or 'XRD' in t or 'X-RAY' in t:
        return 'xrd'
    if not t and '1/CM' in units:
        return 'ir'
    return None


def _jcamp_y(head, kind):
    u = head.get('YUNITS', '')
    up = u.upper()
    if 'TRANSMIT' in up:
        return 'Transmittance (%)' if 'PERCENT' in up or '%' in up else 'Transmittance'
    if 'ABSORB' in up:
        return 'Abs'
    return u.title() or ('Intensity (counts)' if kind == 'xrd' else 'Intensity (a.u.)')


def _jcamp_xy(head, form, rows):
    xf, yf = float(head.get('XFACTOR', 1) or 1), float(head.get('YFACTOR', 1) or 1)
    if form in ('XYPOINTS', 'PEAKTABLE'):
        pts = re.findall(r'([-+.\dEe]+)\s*[, ]\s*([-+.\dEe]+)', ' ; '.join(rows))
        if not pts:
            raise ValueError('JCAMP points that cannot be read')
        a = np.array(pts, float)
        return a[:, 0] * xf, a[:, 1] * yf
    y, last_dif = [], False
    for row in rows:
        _x, ys, dif = _asdf_line(row)
        if last_dif and ys:                                 # the first y of a line repeats the last one: a check
            ys = ys[1:]
        y.extend(ys)
        last_dif = dif
    n = int(float(head.get('NPOINTS', len(y))))
    if len(y) < 2 or abs(len(y) - n) > 1:
        raise ValueError(f'JCAMP data: {len(y)} values read, {n} declared')
    y = np.array(y[:n], float)
    x = np.linspace(float(head['FIRSTX']), float(head['LASTX']), len(y))
    return x, y * yf


# ------------------------------------------------------------------------------------------------ Thermo
SPC_KINDS = {4: 'ir', 5: 'ir', 6: 'absorbance', 7: 'xrd', 10: 'raman', 11: 'fluorescence'}   # fexper
SPC_X = {1: 'ir', 2: 'ir', 3: 'absorbance', 13: 'raman', 18: 'xrd'}                          # fxtype
SPC_X_NAMES = {0: 'x', 1: 'Wavenumbers', 2: 'Wavelength (µm)', 3: 'Nanometers', 4: 'Time (s)', 5: 'Time (min)', 13: 'Raman shift (cm⁻¹)',
               14: 'Energy (eV)', 17: 'Channel', 18: '2θ (°)', 22: 'Data points'}
SPC_Y = {1: 'Interferogram', 2: 'Abs', 3: 'Kubelka-Munk', 4: 'Counts', 5: 'Volts', 10: 'log(1/R)', 11: 'Percent',
         12: 'Intensity (a.u.)', 13: 'Relative intensity', 14: 'Energy', 128: 'Transmittance', 129: 'Reflectance', 131: 'Emission'}
SPC_NOT_OPTICAL = {9: 'mass spectrum (m/z)', 10: 'NMR (ppm)'}                                # fxtype


def _spc_trace(path, name, x, y, exper, xtype, ytype, labels, comment):
    if xtype in SPC_NOT_OPTICAL:
        raise ValueError(f'{os.path.basename(path)}: a {SPC_NOT_OPTICAL[xtype]} SPC file: this program reads optical spectra '
                         'and diffraction')
    x_mode = labels[0] if labels and labels[0] else SPC_X_NAMES.get(xtype, 'x')
    named = 'absorbance' if 'wavelength' in x_mode.lower() or '(nm)' in x_mode.lower() else None   # the file's own title
    kind = SPC_KINDS.get(exper) or SPC_X.get(xtype) or named or 'ir'
    y_mode = labels[1] if labels and len(labels) > 1 and labels[1] else SPC_Y.get(ytype) or (
        'Intensity (counts)' if kind == 'xrd' else 'Intensity (a.u.)')
    return trace_of(path, name, x, y, kind, y_mode, x_mode, {'Comment': comment} if comment else None)


def _axis_labels(raw):
    """The file's own axis titles (30 bytes, x and y and z separated by zero bytes)."""
    return [c.decode('latin-1').strip() for c in raw.split(b'\0')[:3]]


def read_spc_old(path, b):
    """The old SPC format (byte 1 = 0x4D): a 224-byte header, points and x range as floats, then blocks each with its
    32-byte header; the 32-bit values have their two 16-bit words the other way round."""
    flags, exp = b[0], struct.unpack_from('<h', b, 2)[0]
    npts = int(struct.unpack_from('<f', b, 4)[0])
    first, last = struct.unpack_from('<ff', b, 8)
    xtype, ytype = b[16], b[17]
    comment = b[64:194].split(b'\0')[0].decode('latin-1').strip()
    labels = _axis_labels(b[194:224]) if flags & 32 else None
    if not 1 < npts < 10_000_000:
        raise ValueError(f'{os.path.basename(path)}: not an SPC layout this program knows')
    x = np.linspace(first, last, npts)
    pos, traces = 224, []
    while pos + 32 <= len(b):
        sub_exp = struct.unpack_from('<b', b, pos + 1)[0]
        n = struct.unpack_from('<I', b, pos + 16)[0] or npts
        if n != npts or pos + 32 + 4 * n > len(b):
            break
        use = sub_exp if 0 < sub_exp < 128 else exp
        pos += 32
        if use == 128:
            y = np.frombuffer(b, '<f4', n, pos).astype(float)
        else:
            words = np.frombuffer(b, '<u2', 2 * n, pos).astype(np.int64)
            raw = words[0::2] * 65536 + words[1::2]
            raw = np.where(raw >= 2 ** 31, raw - 2 ** 32, raw)
            y = raw * 2.0 ** (use - 32)
        pos += 4 * n
        traces.append((x, y))
    if not traces:
        raise ValueError(f'{os.path.basename(path)}: not an SPC layout this program knows')
    stem = _stem(path)
    return file_of(path, [_spc_trace(path, stem if len(traces) == 1 else f'{stem}_{k + 1}', xk, yk, 0, xtype, ytype, labels, comment)
                          for k, (xk, yk) in enumerate(traces)])


def read_spc(path):
    """Thermo Galactic / GRAMS .spc, the new format (byte 1 = 0x4B): a 512-byte header, then x (when not evenly spaced)
    and a block per spectrum, each with a 32-byte header."""
    with open(path, 'rb') as fh:
        b = fh.read()
    if b.startswith(OLE_MAGIC):                             # Shimadzu UVProbe's own .spc: another format, same name
        return read_uvprobe(path)
    if len(b) < 256:
        raise ValueError(f'{os.path.basename(path)}: too short for an SPC file')
    flags, version, exper, exp = b[0], b[1], b[2], struct.unpack_from('<b', b, 3)[0]
    if version == 0x4D:
        return read_spc_old(path, b)
    if version != 0x4B:
        raise ValueError(f'{os.path.basename(path)}: an SPC version not read yet (0x{version:02X}): export it as text')
    npts = struct.unpack_from('<i', b, 4)[0]
    first, last = struct.unpack_from('<dd', b, 8)
    nsub = struct.unpack_from('<i', b, 24)[0] or 1
    xtype, ytype = b[28], b[29]
    comment = b[88:218].split(b'\0')[0].decode('latin-1').strip()
    labels = _axis_labels(b[218:248]) if flags & 32 else None
    if xtype in SPC_NOT_OPTICAL:
        _spc_trace(path, '', [], [], exper, xtype, ytype, labels, comment)   # says why
    pos = 512
    single16, xvals, xyxy = bool(flags & 1), bool(flags & 128), bool(flags & 64)
    x = None
    if xvals and not xyxy:
        if pos + 4 * npts > len(b):
            raise ValueError('SPC file cut short')
        x = np.frombuffer(b, '<f4', npts, pos).astype(float)
        pos += 4 * npts
    elif not xyxy:
        if npts < 2:
            raise ValueError('SPC file without points')
        x = np.linspace(first, last, npts)
    traces = []
    stem = _stem(path)
    for k in range(nsub):
        if pos + 32 > len(b):
            raise ValueError('SPC file cut short')
        sub_exp = struct.unpack_from('<b', b, pos + 1)[0]
        sub_n = struct.unpack_from('<i', b, pos + 16)[0]
        pos += 32
        n = npts
        xk = x
        if xyxy:
            n = sub_n
            xk = np.frombuffer(b, '<f4', n, pos).astype(float)
            pos += 4 * n
        scale_exp = sub_exp if 0 < sub_exp < 128 else exp
        if exp == -128:                                     # IEEE floats
            y = np.frombuffer(b, '<f4', n, pos).astype(float); pos += 4 * n
        elif single16:
            y = np.frombuffer(b, '<i2', n, pos).astype(float) * 2.0 ** scale_exp / 2 ** 16; pos += 2 * n
        else:
            y = np.frombuffer(b, '<i4', n, pos).astype(float) * 2.0 ** scale_exp / 2 ** 32; pos += 4 * n
        name = stem if nsub == 1 else f'{stem}_{k + 1}'
        traces.append(_spc_trace(path, name, xk, y, exper, xtype, ytype, labels, comment))
    return file_of(path, traces)


def read_spa(path):
    """Thermo OMNIC .spa: a table of 16-byte entries from byte 288; entry key 2 gives the header's position (points at
    +4, first and last x at +16, +20), key 3 the data's position and size (32-bit floats)."""
    with open(path, 'rb') as fh:
        b = fh.read()
    if len(b) < 600:
        raise ValueError(f'{os.path.basename(path)}: too short for a SPA file')
    title = b[30:286].split(b'\0')[0].decode('latin-1').strip() or _stem(path)
    info = data = size = None
    for i in range(64):
        at = 288 + 16 * i
        if at + 16 > len(b):
            break
        key = b[at]
        if key == 2 and info is None:
            info = struct.unpack_from('<I', b, at + 2)[0]
        elif key == 3 and data is None:
            data, size = struct.unpack_from('<II', b, at + 2)
    if None in (info, data) or info + 24 > len(b) or data + size > len(b):
        raise ValueError(f'{os.path.basename(path)}: not a SPA layout this program knows')
    n = struct.unpack_from('<I', b, info + 4)[0]
    first, last = struct.unpack_from('<ff', b, info + 16)
    y_code = struct.unpack_from('<I', b, info + 12)[0]
    if not (1 < n <= size // 4 + 1 and 0 < first < 1e6 and 0 < last < 1e6):
        raise ValueError(f'{os.path.basename(path)}: not a SPA layout this program knows')
    y = np.frombuffer(b, '<f4', min(n, size // 4), data).astype(float)
    y_mode = {11: 'Transmittance (%)', 17: 'Abs', 16: 'Reflectance (%)', 12: 'log(1/R)', 20: 'Kubelka-Munk', 22: 'Volts',
              26: 'Photoacoustic', 31: 'Raman intensity'}.get(y_code, 'Signal')
    return file_of(path, [trace_of(path, title, np.linspace(first, last, len(y)), y, 'raman' if y_code == 31 else 'ir', y_mode)])


# ------------------------------------------------------------------------------------------------ X-ray
def _local(tag):
    return tag.rsplit('}', 1)[-1]


def read_xrdml(path):
    """PANalytical .xrdml: XML, each dataPoints with its positions (start and end, or a list) and its intensities."""
    root = ET.parse(path).getroot()
    sample = None
    for e in root.iter():
        if _local(e.tag) == 'sample':
            sample = next((k.text.strip() for k in e if _local(k.tag) in ('name', 'id') and k.text and k.text.strip()), None)
            break
    traces = []
    for dp in (e for e in root.iter() if _local(e.tag) == 'dataPoints'):
        y = None
        pos = {}
        for e in dp:
            tag = _local(e.tag)
            if tag in ('counts', 'intensities') and e.text:
                y = np.array(e.text.split(), float)
            elif tag == 'positions':
                pos[e.get('axis')] = e
        p = pos.get('2Theta')
        if y is None or p is None:
            continue
        kids = {_local(k.tag): k.text for k in p}
        if kids.get('listPositions'):
            x = np.array(kids['listPositions'].split(), float)
        else:
            x = np.linspace(float(kids['startPosition']), float(kids['endPosition']), len(y))
        traces.append(trace_of(path, sample or _stem(path), x[:len(y)], y[:len(x)], 'xrd', 'Intensity (counts)'))
    if not traces:
        raise ValueError(f'{os.path.basename(path)}: no 2-theta scan in this XRDML file')
    return file_of(path, traces)


def _three_columns(lines):
    """Rows 'x y [attenuation]' -> x, y x attenuation (Rigaku)."""
    x, y = [], []
    for line in lines:
        cells = line.split()
        if len(cells) < 2:
            continue
        try:
            xv, yv = float(cells[0]), float(cells[1])
            att = float(cells[2]) if len(cells) > 2 else 1.0
        except ValueError:
            continue
        x.append(xv); y.append(yv * att)
    return x, y


def read_ras(path):
    """Rigaku .ras: text; *FILE_COMMENT "..." and each scan between *RAS_INT_START and *RAS_INT_END."""
    with open(path, encoding='latin-1') as fh:
        lines = fh.read().splitlines()
    title = None
    traces, block = [], None
    for line in lines:
        s = line.strip()
        if s.startswith('*FILE_COMMENT') or s.startswith('*FILE_SAMPLE'):
            v = s.partition(' ')[2].strip().strip('"')
            title = title or v or None
        if s.startswith('*RAS_INT_START'):
            block = []
        elif s.startswith('*RAS_INT_END'):
            x, y = _three_columns(block or [])
            if len(x) > 1:
                traces.append(trace_of(path, title or _stem(path), x, y, 'xrd', 'Intensity (counts)'))
            block = None
        elif block is not None:
            block.append(s)
    return file_of(path, traces)


def read_rasx(path):
    """Rigaku .rasx: a zip holding Data*/Profile*.txt, rows 'x y attenuation'."""
    traces = []
    with zipfile.ZipFile(path) as z:
        for name in sorted(n for n in z.namelist() if re.search(r'Profile\d*\.txt$', n)):
            x, y = _three_columns(z.read(name).decode('utf-8', 'replace').splitlines())
            if len(x) > 1:
                traces.append(trace_of(path, _stem(path), x, y, 'xrd', 'Intensity (counts)'))
    return file_of(path, traces)


def read_uxd(path):
    """Bruker .uxd: text; _KEY=value and ; comments. After _COUNTS / _CPS rows of values at _START + _STEPSIZE each; after
    _2THETACOUNTS / _2THETACPS pairs; without either, as the row looks. The settings carry over; each section is a scan."""
    start = step = None
    scans, x, y = [], [], []
    pairs = None

    def close():
        nonlocal x, y
        if len(x) > 1:
            scans.append((x, y))
        x, y = [], []
    with open(path, encoding='latin-1') as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith(';'):
                continue
            if s.startswith('_'):
                k, eq, v = s.partition('=')
                k = k.strip().upper()
                if not eq and k in ('_COUNTS', '_CPS', '_2THETACOUNTS', '_2THETACPS', '_THETACOUNTS', '_THETACPS'):
                    close()
                    pairs = 'THETA' in k
                    continue
                try:
                    if k in ('_START', '_2THETA'):
                        close()
                        start = float(v)
                    elif k == '_STEPSIZE':
                        step = float(v)
                except ValueError:
                    pass
                continue
            try:
                cells = [float(c) for c in s.replace(',', ' ').split()]
            except ValueError:
                continue
            if pairs or (pairs is None and len(cells) == 2):
                if len(cells) >= 2:
                    x.append(cells[0]); y.append(cells[1])
            elif start is not None and step:
                for v in cells:
                    x.append(start + step * len(y)); y.append(v)
    close()
    if not scans:
        raise ValueError(f'{os.path.basename(path)}: no scan in this UXD file')
    stem = _stem(path)
    return file_of(path, [trace_of(path, stem if len(scans) == 1 else f'{stem}_{k + 1}', a, b, 'xrd', 'Intensity (counts)')
                          for k, (a, b) in enumerate(scans)])


def read_brml(path):
    """Bruker .brml: a zip with Experiment*/RawData*.xml, each <Datum> a comma list: ..., 2-theta (third), ..., counts (last)."""
    traces = []
    with zipfile.ZipFile(path) as z:
        for name in sorted(n for n in z.namelist() if re.search(r'RawData\d*\.xml$', n)):
            root = ET.fromstring(z.read(name))
            x, y = [], []
            for e in root.iter():
                if _local(e.tag) == 'Datum' and e.text:
                    cells = e.text.split(',')
                    if len(cells) >= 4:
                        x.append(float(cells[2])); y.append(float(cells[-1]))
            if len(x) > 1:
                traces.append(trace_of(path, _stem(path), x, y, 'xrd', 'Intensity (counts)'))
    return file_of(path, traces)


# ------------------------------------------------------------------------------------------------ Bruker OPUS
OPUS_MAGIC = b'\x0a\x0a\xfe\xfe'
_OPUS_NAME = re.compile(r'\.\d{1,4}$')
# the data blocks (type, channel) in the order taken: AB (absorbance / transmittance as processed), the sample's single
# channel ScSm, the reference's ScRf; a data block's parameters are in the block of type + 16, same channel
OPUS_SPECTRA = ((15, 16, 'AB'), (7, 4, 'ScSm'), (11, 4, 'ScRf'))


def is_opus(path):
    """A Bruker OPUS file: its name ends in a number (.0, .1, .0001) and it starts with the OPUS mark."""
    if not _OPUS_NAME.search(path):
        return False
    try:
        with open(path, 'rb') as fh:
            return fh.read(4) == OPUS_MAGIC
    except OSError:
        return False


def _opus_blocks(b):
    """The directory at byte 24: entries of 12 bytes - type, channel, text type (1 byte each, 1 spare), size in
    4-byte words, offset."""
    out = []
    for cur in range(24, min(len(b), 504) - 11, 12):
        dtype, chan, ttype = b[cur], b[cur + 1], b[cur + 2]
        size, off = struct.unpack_from('<ii', b, cur + 4)
        if off <= 0:
            break
        if off + 4 * size <= len(b):
            out.append((dtype, chan, ttype, size, off))
    return out


def _opus_params(b, off, size):
    """A parameter block: three-letter name, a spare byte, type (0 int, 1 double, 2-4 text), size in 2-byte words."""
    out, cur, end = {}, off, off + 4 * size
    while cur + 8 <= end:
        name = b[cur:cur + 3].decode('latin-1')
        if name == 'END':
            break
        typ, n = struct.unpack_from('<HH', b, cur + 4)
        raw = b[cur + 8:cur + 8 + 2 * n]
        if typ == 0 and len(raw) >= 4:
            out[name] = struct.unpack_from('<i', raw)[0]
        elif typ == 1 and len(raw) >= 8:
            out[name] = struct.unpack_from('<d', raw)[0]
        elif typ in (2, 3, 4):
            out[name] = raw.split(b'\0')[0].decode('latin-1', 'replace')
        cur += 8 + 2 * n
    return out


def read_opus(path):
    with open(path, 'rb') as fh:
        b = fh.read()
    if not b.startswith(OPUS_MAGIC):
        raise ValueError(f'{os.path.basename(path)}: not a Bruker OPUS file')
    blocks = _opus_blocks(b)
    params = {(d, c): _opus_params(b, off, size) for d, c, _t, size, off in blocks if d >= 16 and d not in (0,)}
    data = {(d, c): (size, off) for d, c, _t, size, off in blocks}
    info = {}
    for d in (160, 32, 48, 96):                             # sample, instrument, acquisition, optics
        info.update({k: v for k, v in params.get((d, 0), {}).items() if isinstance(v, (str, int, float))})
    for d, c, what in OPUS_SPECTRA:
        p = params.get((d + 16, c))
        if (d, c) not in data or not p or not p.get('NPT'):
            continue
        n = int(p['NPT'])
        size, off = data[(d, c)]
        if n > size:
            continue
        y = np.frombuffer(b, '<f4', n, off).astype(float) * float(p.get('CSF', 1.0) or 1.0)
        x = np.linspace(float(p['FXV']), float(p['LXV']), n)
        if what == 'AB':                                    # what OPUS made of it: absorbance or transmittance
            plf = str(info.get('PLF', 'AB')).upper()
            y_mode = {'TR': 'Transmittance', 'AB': 'Absorbance', 'RAM': 'Raman intensity', 'KM': 'Kubelka-Munk',
                      'REF': 'Reflectance'}.get(plf, 'Absorbance')
            if plf == 'TR' and np.nanmax(y) <= 1.5:         # a fraction: as %
                y = y * 100
                y_mode = 'Transmittance (%)'
        else:
            y_mode = 'Single channel (a.u.)'
        dxu = str(p.get('DXU', 'WN')).upper()
        kind = 'raman' if 'RAM' in str(info.get('PLF', '')).upper() or dxu == 'RAM' else 'ir'
        if dxu not in ('WN', 'MI', 'RAM', ''):
            raise ValueError(f'{os.path.basename(path)}: an OPUS {dxu} axis (an interferogram?) is not a spectrum')
        x_mode = 'Wavenumbers' if kind == 'ir' else 'Raman shift (cm⁻¹)'
        if dxu == 'MI':                                     # micrometres -> wavenumber
            x = 1e4 / x
        name = _stem(path)                                  # (SNM, the sample field, is often the same in every file)
        when = f"{p.get('DAT', '')} {str(p.get('TIM', '')).split(' (')[0]}".strip()
        extra = {'Instrument': 'Bruker OPUS', 'Block': what, **({'Collected': when} if when else {}),
                 **{k: str(info[k]) for k in ('SNM', 'SFM', 'INS', 'NSS', 'RES', 'DTC', 'BMS', 'SRC') if k in info}}
        return file_of(path, [trace_of(path, name, x, y, kind, y_mode, x_mode, extra)])
    raise ValueError(f'{os.path.basename(path)}: an OPUS file with no spectrum this program reads '
                     '(only an interferogram or a phase?)')


# ------------------------------------------------------------------------------------------------ Renishaw WiRE
WDF_UNITS = {0: '', 1: 'Raman shift (cm⁻¹)', 2: 'Wavenumbers', 3: 'Nanometers', 4: 'eV', 5: 'µm', 6: 'Counts',
             17: 'Intensity', 18: 'Relative intensity'}
MAX_WDF_SPECTRA = 500


def _wdf_blocks(b):
    """Blocks of 4-letter name, uid (int32), size (int64, header included)."""
    out, pos = {}, 0
    while pos + 16 <= len(b):
        name = b[pos:pos + 4].decode('ascii', 'replace')
        uid, size = struct.unpack_from('<iq', b, pos + 4)
        if size < 16:
            break
        out.setdefault(name, (pos, size))
        pos += size
    return out


def read_wdf(path):
    with open(path, 'rb') as fh:
        b = fh.read()
    if not b.startswith(b'WDF1') or len(b) < 0x200:
        raise ValueError(f'{os.path.basename(path)}: not a Renishaw WiRE file')
    npts, capacity, count = struct.unpack_from('<iqq', b, 0x3C)
    _accum, ny, nx = struct.unpack_from('<iii', b, 0x3C + 20)
    laser = struct.unpack_from('<f', b, 0x98 + 4)[0]
    title = b[0xF0:0x200].split(b'\0')[0].decode('utf-8', 'replace').strip()
    blocks = _wdf_blocks(b)
    if 'DATA' not in blocks or 'XLST' not in blocks or npts <= 1 or count <= 0:
        raise ValueError(f'{os.path.basename(path)}: a WiRE file with no finished spectrum')
    xpos, _xs = blocks['XLST']
    _xtype, xunit = struct.unpack_from('<ii', b, xpos + 16)
    x = np.frombuffer(b, '<f4', nx or npts, xpos + 24).astype(float)[:npts]
    dpos, dsize = blocks['DATA']
    have = min(count, (dsize - 16) // (4 * npts))
    if have <= 0:
        raise ValueError(f'{os.path.basename(path)}: a WiRE file with no finished spectrum')
    ys = np.frombuffer(b, '<f4', have * npts, dpos + 16).astype(float).reshape(have, npts)
    x_mode = WDF_UNITS.get(xunit, 'Raman shift (cm⁻¹)') or 'Raman shift (cm⁻¹)'
    if xunit == 3:                                          # in nm: photoluminescence, on the UV-vis axis
        kind, x_mode = 'fluorescence', 'Nanometers'
    else:
        kind = 'raman'
    stem = title or _stem(path)
    info = {'Instrument': 'Renishaw WiRE', **({'Laser (nm)': f'{1e7 / laser:.1f}' if laser > 1000 else f'{laser:.1f}'}
                                               if laser > 0 else {}),
            **({'Spectra in file': f'{count} (the first {MAX_WDF_SPECTRA} shown)'} if have > MAX_WDF_SPECTRA else {})}
    traces = [trace_of(path, stem if have == 1 else f'{stem} #{i + 1}', x, ys[i], kind, 'Intensity (counts)', x_mode, info)
              for i in range(min(have, MAX_WDF_SPECTRA))]
    return file_of(path, traces)


# ------------------------------------------------------------------------------------------------ Shimadzu UVProbe
OLE_MAGIC = b'\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1'
UVPROBE_MODES = {'absorbance': 'Abs', 'transmittance': '%T', 'reflectance': '%R', 'energy': 'Energy'}


def read_uvprobe(path):
    """Shimadzu UVProbe .spc: an OLE compound file. Each DataStorageN/DataSetGroup/DataSetM holds the spectrum as
    doubles (DataSpectrumStorage/Data/X Data.1, Y Data.1), the method as text pages (MethodStorage/PageTexts*:
    'Measuring Mode: Absorbance', the instrument) and in DataSetHeaderInfo the data set name and, at byte 12, the
    collection time as an OLE date (days since 1899-12-30)."""
    import datetime
    import olefile
    traces = []
    with olefile.OleFileIO(path) as ole:
        sets = sorted({tuple(e[:3]) for e in ole.listdir() if len(e) > 4 and e[1] == 'DataSetGroup'
                       and e[3] == 'DataSpectrumStorage'})
        for st in sets:
            base = '/'.join(st) + '/'
            try:
                x = np.frombuffer(ole.openstream(base + 'DataSpectrumStorage/Data/X Data.1').read(), '<f8')
                y = np.frombuffer(ole.openstream(base + 'DataSpectrumStorage/Data/Y Data.1').read(), '<f8')
            except OSError:
                continue
            n = min(len(x), len(y))
            if n < 2:
                continue
            text = ''
            for e in ole.listdir():
                if '/'.join(e).startswith(base + 'MethodStorage/PageTexts'):
                    text += ' | '.join(m.decode('latin-1') for m in re.findall(rb'[ -~]{2,}', ole.openstream(e).read())) + ' | '
            pairs = {k.strip(): v for k, v in re.findall(r'([A-Za-z /().]+):\s*\|?\s*([^|]*?)\s*\|', text)}
            mode = pairs.get('Measuring Mode', 'Absorbance').strip()
            info = {'Instrument': pairs.get('Instrument Type', 'Shimadzu UVProbe').strip() or 'Shimadzu UVProbe',
                    'Measuring mode': mode,
                    **{k: v.strip() for k, v in pairs.items() if k in ('Slit Width', 'Scan Speed', 'Sampling Interval',
                                                                       'Wavelength Range (nm.)') and v.strip()}}
            try:
                head = ole.openstream(base + 'DataSetHeaderInfo').read()
                when = datetime.datetime(1899, 12, 30) + datetime.timedelta(days=struct.unpack_from('<d', head, 12)[0])
                info['Collection Time'] = f'{when.month}/{when.day}/{when.year} {when:%I:%M:%S %p}'
            except (OSError, struct.error, OverflowError, ValueError):
                pass
            y_mode = UVPROBE_MODES.get(mode.lower(), mode or 'Abs')
            name = _stem(path) if len(sets) == 1 else f'{_stem(path)}_{len(traces) + 1}'
            traces.append(trace_of(path, name, x[:n], y[:n], 'absorbance', y_mode, 'Nanometers', info))
    if not traces:
        raise ValueError(f'{os.path.basename(path)}: a Shimadzu UVProbe file with no spectrum')
    return file_of(path, traces)
