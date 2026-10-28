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


FLUOR_PARAMS = [('Instrument', 'Cary Eclipse'), ('Data mode', 'Fluorescence'), ('Scan mode', 'Emission'),
                ('X Mode', 'Wavelength (nm)'), ('Start (nm)', '475.00'), ('Stop (nm)', '900.00'),
                ('Ex. Wavelength (nm)', '445.00'), ('Ex. Slit (nm)', '10'), ('Em. Slit (nm)', '10')]


def make_dsw(traces, params=PARAMS):
    """Bytes laid out like a Cary WinUV .DSW (or, with FLUOR_PARAMS, a Cary Eclipse .FBSW): header with stray floats,
    then per trace a header, the (x, y) float32 pairs, the name and the text lines. traces: [(name, x, y, time)]."""
    b = bytearray(b'\x11Varian UV-VIS-NIR' + b'\0' * 45 + b'\x0f\0\0\0TContinuumStore')
    for name, x, y, when in traces:
        b += struct.pack('<6f', 0.0125, 1.0, -5.0, 3000.0, 175.0, 2.0) + struct.pack('<2f', 200.0, 800.0)   # stray values
        b += b'\x95' * 37 + struct.pack('<4i', 110550, 720, 0, 0)
        b += np.column_stack([x, y]).astype('<f4').tobytes()
        b += _s(name)
        lines = [f'Collection Time: {when}', 'Operator Name  :', 'Scan Software Version: 3.00(339)', 'Parameter List :']
        lines += [f'{k:<34}{v:<268}' for k, v in params]
        lines += ['Method Log     :', 'Method Name    :', 'End Method Modifications']
        for line in lines:
            b += _s(line)
        b += b'\xff\xff\xff\xff\0\0\0\0'
    return bytes(b)


def spectrum(peak=450.0, height=0.8):
    x = np.linspace(800.07, 199.95, 601)
    y = height * np.exp(-((x - peak) / 30.0) ** 2) + 0.002
    return x, y


def emission(peak=570.0, height=800.0):
    """An emission scan 475-900 nm (Ex 445): a band, the scattered excitation tail at the start and the second-order
    scatter peak at 890 nm."""
    x = np.arange(475.0, 901.0)
    y = height * np.exp(-((x - peak) / 40.0) ** 2) + 900 * np.exp(-(x - 475) / 6) + 600 * np.exp(-((x - 888) / 5) ** 2) + 5
    return x, y


@pytest.fixture
def fbsw_file(tmp_path):
    def make(name='em_pH7.FBSW', traces=None):
        traces = traces or [('Sample4', *emission(), '10/5/2026 2:31:16 PM')]
        p = tmp_path / name
        p.write_bytes(make_dsw(traces, FLUOR_PARAMS))
        return str(p)
    return make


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
    monkeypatch.setenv('SPV_SETTINGS_FILE', str(tmp_path / 'settings.ini'))
