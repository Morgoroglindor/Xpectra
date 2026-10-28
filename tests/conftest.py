import os
import struct
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')


def _s(text):
    raw = text.encode('latin-1')
    return struct.pack('<i', len(raw)) + raw


PARAMS = [('Instrument', 'Cary 50'), ('Start (nm)', '800.0'), ('Stop (nm)', '200.0'), ('X Mode', 'Nanometers'),
          ('Y Mode', 'Abs'), ('UV-Vis Data Interval (nm)', '1.00')]


def make_dsw(traces):
    """Bytes laid out like a Cary WinUV .DSW: header with stray floats, then per trace a header, the (x, y) float32
    pairs, the name and the text lines. traces: [(name, x, y, collection time)]."""
    b = bytearray(b'\x11Varian UV-VIS-NIR' + b'\0' * 45 + b'\x0f\0\0\0TContinuumStore')
    for name, x, y, when in traces:
        b += struct.pack('<6f', 0.0125, 1.0, -5.0, 3000.0, 175.0, 2.0) + struct.pack('<2f', 200.0, 800.0)   # stray values
        b += b'\x95' * 37 + struct.pack('<4i', 110550, 720, 0, 0)
        b += np.column_stack([x, y]).astype('<f4').tobytes()
        b += _s(name)
        lines = [f'Collection Time: {when}', 'Operator Name  :', 'Scan Software Version: 3.00(339)', 'Parameter List :']
        lines += [f'{k:<34}{v:<268}' for k, v in PARAMS]
        lines += ['Method Log     :', 'Method Name    :', 'End Method Modifications']
        for line in lines:
            b += _s(line)
        b += b'\xff\xff\xff\xff\0\0\0\0'
    return bytes(b)


def spectrum(peak=450.0, height=0.8):
    x = np.linspace(800.07, 199.95, 601)
    y = height * np.exp(-((x - peak) / 30.0) ** 2) + 0.002
    return x, y


@pytest.fixture
def dsw_file(tmp_path):
    def make(name='scan_t30min.DSW', traces=None):
        traces = traces or [('sample1', *spectrum(), '9/23/2026 5:20:32 PM')]
        p = tmp_path / name
        p.write_bytes(make_dsw(traces))
        return str(p)
    return make


@pytest.fixture(autouse=True)
def _settings_file(tmp_path, monkeypatch):
    monkeypatch.setenv('UVV_SETTINGS_FILE', str(tmp_path / 'settings.ini'))
