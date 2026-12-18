"""
Drift test: hiccup's physical constants and saturation formula against
EAMxx's own source, so a change in EAMxx shows up here instead of as an IC
that is slightly out of balance with the model.

Reads physics_constants.hpp and physics_saturation_impl.hpp from a local
E3SM checkout ($E3SM_ROOT) or else from E3SM master on GitHub; skips when
neither can be read. Since E3SM unified its constants, physics_constants.hpp
sets most of them from the shared dictionary (pcd::name, defined in
share/util_cxx/pcd_const.h, often by an expression of other constants), so
those are read and evaluated too.
"""
import os
import re
import urllib.error
import urllib.request

import pytest

from hiccup import constants

E3SM_URL = 'https://raw.githubusercontent.com/E3SM-Project/E3SM/master'
EAMXX_PHYSICS = 'components/eamxx/src/share/physics'
PCD = 'share/util_cxx/pcd_const.h'


# --------------------------------------------------------------------------------------------------
# EAMxx source
def e3sm_file(path, required=True):
    """A file of E3SM by its path in the repository: None if it is not there
    and not required (older E3SM had no shared constants)."""
    root = os.environ.get('E3SM_ROOT')
    if root:
        if not required and not os.path.exists(os.path.join(root, path)):
            return None
        with open(os.path.join(root, path)) as f:
            return f.read()
    try:
        with urllib.request.urlopen(f'{E3SM_URL}/{path}', timeout=20) as r:
            return r.read().decode()
    except urllib.error.HTTPError as e:
        if e.code == 404 and not required:
            return None
        pytest.skip(f'cannot read E3SM {path} ({e}); set E3SM_ROOT to a local checkout')
    except OSError as e:
        pytest.skip(f'cannot read E3SM {path} ({e}); set E3SM_ROOT to a local checkout')


def evaluate(expr, names):
    """A C++ constant expression of numbers and named constants, in doubles
    as the compiler has it."""
    expr = expr.replace('pcd::', '')
    assert re.fullmatch(r'[\w\s.+\-*/()]+', expr), f'cannot evaluate {expr!r}'
    return float(eval(expr, {'__builtins__': {}}, names))


def pcd_constants():
    """Every constant of the shared dictionary, evaluated in order."""
    text = e3sm_file(PCD, required=False)
    names = {}
    for name, expr in re.findall(r'constexpr\s+double\s+(\w+)\s*=\s*([^;]+);', text or ''):
        names[name] = evaluate(expr, names)
    return names


def quantity_args(text):
    """name: first argument of each `auto name = quantity_t(arg, units)`."""
    out = {}
    for m in re.finditer(r'auto\s+(\w+)\s*=\s*quantity_t\(', text):
        depth = 0
        for j in range(m.end(), len(text)):
            if text[j] in ',)' and depth == 0:
                out[m.group(1)] = text[m.end():j].strip()
                break
            depth += {'(': 1, ')': -1}.get(text[j], 0)
    return out


@pytest.fixture(scope='module')
def eamxx():
    pc = e3sm_file(f'{EAMXX_PHYSICS}/physics_constants.hpp')
    ps = e3sm_file(f'{EAMXX_PHYSICS}/physics_saturation_impl.hpp')
    names = pcd_constants()
    q = {}
    for name, expr in quantity_args(pc).items():
        try:
            q[name] = evaluate(expr, names)
        except (AssertionError, NameError, SyntaxError, TypeError):
            pass                        # built from other quantities, not needed here
    o3 = re.search(r'gas_name\s*==\s*"o3"\s*\)\s*\{\s*return\s+([-+.\deE]+)', pc)
    lq = re.search(r'lq\[\]\s*=\s*\{([^}]*)\}', ps)
    assert o3 and lq, 'EAMxx source layout changed; update this test'
    return dict(q, MWO3=float(o3.group(1)), lq=[float(x) for x in lq.group(1).split(',')])


# --------------------------------------------------------------------------------------------------
# Tests
@pytest.mark.parametrize('ours, theirs', [('RD', 'Rair'), ('RV', 'RH2O'), ('G', 'gravit'),
                                          ('MWDRY', 'MWdry'), ('MWH2O', 'MWH2O'),
                                          ('MWO3', 'MWO3')])
def test_constants_match_eamxx(eamxx, ours, theirs):
    # rel allows for constants EAMxx builds by arithmetic, such as 1000*0.018016
    assert getattr(constants, ours) == pytest.approx(eamxx[theirs], rel=1e-14, abs=0)


def test_murphy_koop_matches_eamxx(eamxx):
    assert list(constants.MK_LIQ) == eamxx['lq']
