"""Against public test files, when SPV_WEB_SAMPLES names a folder holding them (they are not part of this project):
<folder>/spc/NAME and NAME.txt from github.com/rohanisaac/spc (test_data, test_data/txt), <folder>/jdx/*.jdx from
github.com/nzhagen/jcamp. The readers must give the reference numbers, and what each JCAMP file declares of itself."""
import glob
import os
import re

import numpy as np
import pytest

import cary_reader

HOME = os.environ.get('SPV_WEB_SAMPLES', '')
pytestmark = pytest.mark.skipif(not os.path.isdir(HOME), reason='set SPV_WEB_SAMPLES to a folder of public test files')


def test_spc_matches_the_reference_tables():
    files = [p for p in glob.glob(HOME + '/spc/*') if not p.endswith('.txt')]
    assert files
    for p in files:
        ref = []
        for line in open(p + '.txt', encoding='latin-1'):
            try:
                ref.append([float(c) for c in line.split()])
            except ValueError:
                pass
        n = max({len(r) for r in ref}, key=[len(r) for r in ref].count)
        ref = np.array([r for r in ref if len(r) == n])
        t = cary_reader.read(p).traces
        assert np.allclose(t[0].x[:len(ref)], ref[:, 0], rtol=1e-6), p
        for k, tr in enumerate(t if n - 1 == len(t) else t[:1]):
            assert np.allclose(tr.y[:len(ref)], ref[:, k + 1], rtol=1e-5, atol=1e-5), p


def test_jcamp_infrared_matches_what_it_declares():
    seen = 0
    for p in glob.glob(HOME + '/jdx/*'):
        txt = open(p, encoding='latin-1').read()
        if not re.search(r'##DATA ?TYPE\s*=\s*INFRARED', txt, re.I) or re.search(r'##DATA ?TYPE\s*=\s*LINK', txt, re.I):
            continue
        t = cary_reader.read(p).traces[0]
        n = re.search(r'##NPOINTS\s*=\s*(\d+)', txt)
        if n:
            assert abs(len(t.y) - int(n.group(1))) <= 1, p
        seen += 1
    assert seen
