"""
Drift test: hiccup's physical constants and saturation formula against
EAMxx's own source, so a change in EAMxx shows up here instead of as an IC
that is slightly out of balance with the model.

Reads physics_constants.hpp and physics_saturation_impl.hpp from a local
E3SM checkout ($E3SM_ROOT) or else from E3SM master on GitHub; skips when
neither can be read.
"""
import os
import re
import urllib.request

import pytest

from hiccup import constants

E3SM_URL = 'https://raw.githubusercontent.com/E3SM-Project/E3SM/master'
EAMXX_PHYSICS = 'components/eamxx/src/share/physics'


# --------------------------------------------------------------------------------------------------
# EAMxx source
def eamxx_file(name):
    root = os.environ.get('E3SM_ROOT')
    if root:
        with open(os.path.join(root, EAMXX_PHYSICS, name)) as f:
            return f.read()
    try:
        with urllib.request.urlopen(f'{E3SM_URL}/{EAMXX_PHYSICS}/{name}', timeout=20) as r:
            return r.read().decode()
    except OSError as e:
        pytest.skip(f'cannot read EAMxx {name} ({e}); set E3SM_ROOT to a local checkout')


@pytest.fixture(scope='module')
def eamxx():
    pc = eamxx_file('physics_constants.hpp')
    ps = eamxx_file('physics_saturation_impl.hpp')
    q = dict(re.findall(r'auto\s+(\w+)\s*=\s*quantity_t\(\s*([-+.\deE]+)', pc))
    o3 = re.search(r'gas_name\s*==\s*"o3"\s*\)\s*\{\s*return\s+([-+.\deE]+)', pc)
    lq = re.search(r'lq\[\]\s*=\s*\{([^}]*)\}', ps)
    assert o3 and lq, 'EAMxx source layout changed; update this test'
    return dict(q, MWO3=o3.group(1), lq=[float(x) for x in lq.group(1).split(',')])


# --------------------------------------------------------------------------------------------------
# Tests
@pytest.mark.parametrize('ours, theirs', [('RD', 'Rair'), ('RV', 'RH2O'), ('G', 'gravit'),
                                          ('MWDRY', 'MWdry'), ('MWH2O', 'MWH2O'),
                                          ('MWO3', 'MWO3')])
def test_constants_match_eamxx(eamxx, ours, theirs):
    assert getattr(constants, ours) == float(eamxx[theirs])


def test_murphy_koop_matches_eamxx(eamxx):
    assert list(constants.MK_LIQ) == eamxx['lq']
