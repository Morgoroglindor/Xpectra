"""
other_formats.py - infrared, Raman and X-ray diffraction files, as Traces of kind 'ir', 'raman' or 'xrd':

    text tables     .csv .txt .dat with a header naming wavenumber, Raman shift or 2-theta; .dpt (IR), .xy .xye (XRD)
    JCAMP-DX        .dx .jdx (infrared, Raman, UV-vis): plain, and the compressed forms (PAC, SQZ, DIF, DUP)
    Thermo          .spc (Galactic / GRAMS, new format), .spa (OMNIC)
    X-ray           .xrdml (PANalytical), .ras .rasx (Rigaku), .uxd .brml (Bruker)

read(path) returns a CaryFile, or None when the file is none of these (the other readers try it). Only the text tables
have been tried on an instrument's own file; the others follow the published layouts and are checked for sanity, so a
file they do not understand gives a message, not wrong numbers.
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
          '.dpt': read_xy}.get(ext)
    if fn:
        return fn(path)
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


# ------------------------------------------------------------------------------------------------ JCAMP-DX
_LDR = re.compile(r'^##\s*([^=]+?)\s*=\s*(.*)$')
_ASDF = re.compile(r'[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?|[@A-Ia-i]\d*|[%J-Rj-r]\d*|[S-Zs]\d*')
_SQZ = {c: v for v, c in enumerate('@ABCDEFGHI')} | {c: -(v + 1) for v, c in enumerate('abcdefghi')}
_DIF = {c: v for v, c in enumerate('%JKLMNOPQR')} | {c: -(v + 1) for v, c in enumerate('jklmnopqr')}
_DUP = {c: v + 1 for v, c in enumerate('STUVWXYZs')}


def _asdf_line(line):
    """(x, [y values], whether the line ended in a DIF form) of one data line, with the compressed forms expanded."""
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
    if len(y) < 2 or abs(len(y) - n) > max(2, 0.01 * n):
        raise ValueError(f'JCAMP data: {len(y)} values read, {n} declared')
    y = np.array(y[:n], float)
    x = np.linspace(float(head['FIRSTX']), float(head['LASTX']), len(y))
    return x, y * yf


# ------------------------------------------------------------------------------------------------ Thermo
SPC_KINDS = {4: 'ir', 5: 'ir', 7: 'absorbance', 8: 'xrd', 11: 'raman', 12: 'fluorescence'}
SPC_X = {1: 'ir', 2: 'ir', 3: 'absorbance', 13: 'raman', 18: 'xrd'}
SPC_Y = {2: 'Abs', 4: 'Counts', 11: 'Percent', 12: 'Intensity (a.u.)', 13: 'Relative intensity', 128: 'Transmittance',
         129: 'Reflectance', 131: 'Emission'}


def read_spc(path):
    """Thermo Galactic / GRAMS .spc, the new format (byte 1 = 0x4B): a 512-byte header, then x (when not evenly spaced)
    and a block per spectrum, each with a 32-byte header."""
    with open(path, 'rb') as fh:
        b = fh.read()
    if len(b) < 544:
        raise ValueError(f'{os.path.basename(path)}: too short for an SPC file')
    flags, version, exper, exp = b[0], b[1], b[2], struct.unpack_from('<b', b, 3)[0]
    if version != 0x4B:
        raise ValueError(f'{os.path.basename(path)}: an older SPC format (0x{version:02X}), not read yet: '
                         'send me an example, or export it as text')
    npts = struct.unpack_from('<i', b, 4)[0]
    first, last = struct.unpack_from('<dd', b, 8)
    nsub = struct.unpack_from('<i', b, 24)[0] or 1
    xtype, ytype = b[28], b[29]
    comment = b[88:218].split(b'\0')[0].decode('latin-1').strip()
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
    kind = SPC_KINDS.get(exper) or SPC_X.get(xtype) or 'ir'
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
        scale_exp = sub_exp if sub_exp else exp
        if exp == -128:                                     # IEEE floats
            y = np.frombuffer(b, '<f4', n, pos).astype(float); pos += 4 * n
        elif single16:
            y = np.frombuffer(b, '<i2', n, pos).astype(float) * 2.0 ** scale_exp / 2 ** 16; pos += 2 * n
        else:
            y = np.frombuffer(b, '<i4', n, pos).astype(float) * 2.0 ** scale_exp / 2 ** 32; pos += 4 * n
        name = stem if nsub == 1 else f'{stem}_{k + 1}'
        x_mode = 'Nanometers' if xtype == 3 else 'Wavelength (µm)' if xtype == 2 else None
        if kind in ('ir', 'raman') and xtype == 13:
            x_mode, kind = 'Raman shift (cm⁻¹)', 'raman'
        y_mode = SPC_Y.get(ytype) or ('Intensity (counts)' if kind == 'xrd' else 'Intensity (a.u.)')
        tr = trace_of(path, name, xk, y, kind, y_mode, x_mode, {'Comment': comment} if comment else None)
        traces.append(tr)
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
    return file_of(path, [trace_of(path, title, np.linspace(first, last, len(y)), y, 'ir',
                                   {17: 'Transmittance (%)', 11: 'Abs'}.get(y_code, 'Signal'))])


# ------------------------------------------------------------------------------------------------ X-ray
def _local(tag):
    return tag.rsplit('}', 1)[-1]


def read_xrdml(path):
    """PANalytical .xrdml: XML, each dataPoints with its positions (start and end, or a list) and its intensities."""
    root = ET.parse(path).getroot()
    sample = next((e.text for e in root.iter() if _local(e.tag) == 'name' and e.text), None)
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
    """Bruker .uxd: text; _KEY=value and ; comments, then rows '2-theta counts', or counts alone after _START and _STEPSIZE."""
    start = step = None
    x, y = [], []
    with open(path, encoding='latin-1') as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith(';'):
                continue
            if s.startswith('_'):
                k, _, v = s.partition('=')
                k = k.strip().upper()
                try:
                    if k in ('_START', '_2THETA'):
                        start = float(v)
                    elif k == '_STEPSIZE':
                        step = float(v)
                except ValueError:
                    pass
                continue
            cells = s.split()
            try:
                if len(cells) >= 2:
                    x.append(float(cells[0])); y.append(float(cells[1]))
                elif start is not None and step:
                    x.append(start + step * len(y)); y.append(float(cells[0]))
            except ValueError:
                continue
    if len(x) < 2:
        raise ValueError(f'{os.path.basename(path)}: no scan in this UXD file')
    return file_of(path, [trace_of(path, _stem(path), x, y, 'xrd', 'Intensity (counts)')])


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
