"""Real Cary files: SPV_SAMPLES names a folder of .DSW / .BSW / .BSK / .FBSW files (the CSV the instrument exported next
to a scan is used as the reference when it is there). Skipped without it."""
import csv
import glob
import os

import numpy as np
import pytest

import cary_reader

FOLDER = os.environ.get('SPV_SAMPLES', '')
FILES = sorted(p for p in glob.glob(os.path.join(FOLDER, '*.*')) if p.lower().endswith(cary_reader.BINARY)) if FOLDER else []
pytestmark = pytest.mark.skipif(not FILES, reason='set SPV_SAMPLES to a folder of .DSW files')


@pytest.mark.parametrize('path', FILES, ids=os.path.basename)
def test_matches_the_instrument_csv(path):
    try:
        f = cary_reader.read(path)
    except ValueError as e:                                 # a file saved without its scan: nothing to compare
        if 'empty' in str(e):
            pytest.skip(str(e))
        raise
    assert f.traces and all(len(t.x) > 10 for t in f.traces)
    assert all(t.info.get('Instrument') for t in f.traces)
    ref = os.path.splitext(path)[0] + '.csv'
    if not os.path.exists(ref):
        return
    with open(ref, newline='', encoding='latin-1') as fh:
        rows = list(csv.reader(fh))
    names = [c for c in rows[0][::2] if c]
    by_name = {t.name: t for t in f.traces}
    by_name.update({t.name: t for t in f.traces if not t.is_blank})   # a .BSW's stored baselines share the scans' names
    # the export leaves out the cell blanks of multi-cell runs and the baselines of a kinetics run; a .BSK saved before
    # the run ended lacks its last cycles, which the export (written at the end) has
    assert all(t.is_blank for t in f.traces if t.name not in names)
    if not path.lower().endswith('.bsk'):
        assert set(names) <= set(by_name)
    data = [r for r in rows[2:] if r and r[0][:1].isdigit()]
    compared = 0
    for k, name in enumerate(names):
        t = by_name.get(name)
        if t is None:
            continue
        col = np.array([[float(r[2 * k]), float(r[2 * k + 1])] for r in data if len(r) > 2 * k + 1 and r[2 * k]])
        assert len(col) == len(t.x)
        assert np.allclose(col[:, 0], t.x, atol=1e-4) and np.allclose(col[:, 1], t.y, atol=1e-6)
        compared += 1
    assert compared or all(t.is_blank for t in f.traces)
    csv_file = cary_reader.read(ref)
    assert len(csv_file.traces) + len(csv_file.columns) == len(names)
    first = by_name.get(csv_file.traces[0].name)
    if first is not None:                                   # by name: the export is of the last scan of that name
        assert csv_file.traces[0].collected == first.collected
