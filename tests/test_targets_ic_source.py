"""
EAM output, IC files as a source (--horiz none), and --vert same.
"""
import os
import shutil

import netCDF4 as nc
import numpy as np
import pytest

from hiccup.constants import MWDRY, MWO3
from hiccup.ic import make_config, make_ic
from hiccup.writer import ColumnWriter, create_cdf5

from synthetic import make_era5_ml
from test_ic import DATE, HOUR, ROOT, VERT, config, make_topo, quiet, unreadable_by_eamxx

L128 = os.path.join(ROOT, 'files_vert', 'L128_for_E3SMv4_c20260820.nc')
PAIRS = [('T_mid', 'T'), ('U', 'U'), ('V', 'V'), ('qv', 'Q'), ('qc', 'CLDLIQ'), ('qi', 'CLDICE')]


# --------------------------------------------------------------------------------------------------
# Fixtures
@pytest.fixture(scope='module')
def ics(tmp_path_factory):
    """EAMxx and EAM ICs from the same synthetic ERA5 data, and an EAMxx IC
    with extra fields as a spun-up state would have."""
    d = tmp_path_factory.mktemp('ics')
    make_era5_ml(str(d / 'src'), DATE, HOUR, nlev=20, dlat=4.0)
    inputs = dict(src_dir=str(d / 'src'), topo=make_topo(str(d / 'topo.nc')))
    res = dict(inputs=inputs, dir=d)
    for t in ('eamxx', 'eam'):
        res[t] = str(d / f'{t}.nc')
        assert make_ic(res[t], config(inputs, target=t), task=0, ntasks=1, log=quiet) == 0
    res['extra'] = str(d / 'eamxx_extra.nc')
    shutil.copy(res['eamxx'], res['extra'])
    rng = np.random.default_rng(0)
    with nc.Dataset(res['extra'], 'a') as f:
        shape = f['T_mid'].shape
        v = f.createVariable('nc', 'f4', ('time', 'ncol', 'lev'))
        v[:], v.units = rng.uniform(0, 1e8, shape), '1/kg'
        v = f.createVariable('tke', 'f4', ('time', 'ncol', 'lev'))
        v[:], v.units = 0.5, 'm2/s2'
        v = f.createVariable('w_int', 'f8', ('time', 'ncol', 'ilev'))
        v[:], v.units = 0.01, 'm/s'
        f.createVariable('p_mid', 'f4', ('time', 'ncol', 'lev'))[:] = 1.0
    return res


def ic_config(ics, atm, vert=VERT, **kw):
    args = dict(source='ic', atm=atm, topo=ics['inputs']['topo'], vert=vert, date=DATE,
                hour=HOUR, horiz='none', chunk=700)
    args.update(kw)
    return make_config(**args)


# --------------------------------------------------------------------------------------------------
# Writer
def test_level_first_columns_read_back(tmp_path):
    path = str(tmp_path / 'levfirst.nc')
    dims = [('time', 0), ('ncol', 1001), ('lev', 7), ('ilev', 8)]
    variables = [('T', 'f4', ('time', 'lev', 'ncol'), {}),
                 ('W', 'f8', ('time', 'ilev', 'ncol'), {}),
                 ('PS', 'f8', ('time', 'ncol'), {})]
    create_cdf5(path, dims, variables, numrecs=1)
    rng = np.random.default_rng(0)
    T, W, ps = rng.standard_normal((1001, 7)), rng.standard_normal((1001, 8)), rng.random(1001)
    w = ColumnWriter(path)
    for c0 in (800, 0, 400):
        c1 = min(c0 + 400, 1001)
        w.write_columns({'T': T[c0:c1], 'W': W[c0:c1], 'PS': ps[c0:c1]}, c0)
    idx = np.array([0, 5, 399, 400, 1000])
    np.testing.assert_array_equal(w.read_columns('T', idx), T[idx].astype(np.float32))
    np.testing.assert_array_equal(w.read_columns('W', idx), W[idx])
    w.close()
    with nc.Dataset(path) as o:
        np.testing.assert_array_equal(o['T'][0], T.T.astype(np.float32))
        np.testing.assert_array_equal(o['W'][0], W.T)
        np.testing.assert_array_equal(o['PS'][0], ps)


# --------------------------------------------------------------------------------------------------
# EAM output
def test_eam_matches_eamxx(ics):
    with nc.Dataset(ics['eamxx']) as a, nc.Dataset(ics['eam']) as b:
        assert b['T'].dimensions == ('time', 'lev', 'ncol')
        assert unreadable_by_eamxx(ics['eam']) == []
        assert nc.chartostring(b['check_status'][:]) == 'passed'
        for x, y in PAIRS:
            np.testing.assert_array_equal(a[x][0], b[y][0].T)
        np.testing.assert_array_equal(a['ps'][:], b['PS'][:])
        np.testing.assert_array_equal(a['phis'][:], b['PHIS'][:])
        np.testing.assert_allclose(a['o3_volume_mix_ratio'][0] * MWO3 / MWDRY, b['O3'][0].T,
                                   rtol=1e-6)
        for name in ('TS', 'TS1', 'ICEFRAC', 'SNOWHICE'):
            assert name not in b.variables


# --------------------------------------------------------------------------------------------------
# Vertical-only runs from an IC
def test_same_levels_same_surface_is_identity(ics, tmp_path):
    out = str(tmp_path / 'same.nc')
    assert make_ic(out, ic_config(ics, ics['extra']), task=0, ntasks=1, log=quiet) == 0
    with nc.Dataset(ics['extra']) as a, nc.Dataset(out) as b:
        for v in ('T_mid', 'U', 'V', 'o3_volume_mix_ratio', 'nc', 'tke', 'w_int'):
            np.testing.assert_allclose(b[v][:], a[v][:], rtol=1e-6, atol=1e-12, err_msg=v)
        np.testing.assert_allclose(b['ps'][:], a['ps'][:], rtol=1e-12)
        for v in ('qv', 'qc', 'qi'):
            np.testing.assert_allclose(b[v][:], a[v][:], rtol=1e-5, atol=1e-7, err_msg=v)
        assert b['nc'].units == '1/kg' and b['w_int'].dimensions == ('time', 'ncol', 'ilev')
        assert 'p_mid' not in b.variables
        assert b.source.startswith('EAMxx IC') and 'no horizontal interpolation' in b.method
        assert nc.chartostring(b['check_status'][:]) == 'passed'


def test_l80_to_l128_passes_check(ics, tmp_path):
    for t in ('eamxx', 'eam'):
        out = str(tmp_path / f'{t}128.nc')
        assert make_ic(out, ic_config(ics, ics[t], L128, target=t), task=0, ntasks=1,
                       log=quiet) == 0
        with nc.Dataset(out) as o:
            assert len(o.dimensions['lev']) == 128
            assert nc.chartostring(o['check_status'][:]) == 'passed'


def test_eam_ic_to_eamxx_drops_extras(ics, tmp_path):
    out = str(tmp_path / 'x.nc')
    eam = str(tmp_path / 'eam_extra.nc')
    shutil.copy(ics['eam'], eam)
    with nc.Dataset(eam, 'a') as f:
        v = f.createVariable('NUMLIQ', 'f4', ('time', 'lev', 'ncol'))
        v[:], v.units = 1e6, '1/kg'
    logs = []
    assert make_ic(out, ic_config(ics, eam, L128), task=0, ntasks=1, log=logs.append) == 0
    assert any('NUMLIQ' in s for s in logs)
    with nc.Dataset(out) as o, nc.Dataset(ics['eamxx']) as a:
        assert 'NUMLIQ' not in o.variables and o['T_mid'].dimensions == ('time', 'ncol', 'lev')
        assert abs(float(o['ps'][:].mean()) - float(a['ps'][:].mean())) < 1.0


def test_new_source_surface_moves_ps(ics, tmp_path):
    """Same grid, different smoothing: ps follows the new surface."""
    topo2 = str(tmp_path / 'topo2.nc')
    shutil.copy(ics['inputs']['topo'], topo2)
    with nc.Dataset(topo2, 'a') as t:
        t['PHIS_d'][:] = t['PHIS_d'][:] * 0.9
    out = str(tmp_path / 'smooth.nc')
    cfg = ic_config(ics, ics['eamxx'], topo=topo2, src_topo=ics['inputs']['topo'])
    assert make_ic(out, cfg, task=0, ntasks=1, log=quiet) == 0
    with nc.Dataset(out) as o, nc.Dataset(ics['eamxx']) as a, nc.Dataset(topo2) as t:
        dps = o['ps'][0] - a['ps'][0]
        high = t['PHIS_d'][:] > 9.8 * 500
        assert (dps[high] > 0).all()                   # lower surface, higher ps
        np.testing.assert_array_equal(o['phis'][0], t['PHIS_d'][:])


def test_refusals(ics, tmp_path):
    with pytest.raises(ValueError, match='only copy'):
        ic_config(ics, ics['eamxx'], vert='same')
    with pytest.raises(ValueError, match='needs --source ic'):
        config(ics['inputs'], horiz='none')
    with pytest.raises(ValueError, match='takes --horiz kdtree'):
        ic_config(ics, ics['eamxx'], horiz='bicubic')
    with pytest.raises(ValueError, match='hybrid levels'):
        make_config(source='era5-pl', atm='a', sfc='s', topo='t', vert='same', date=DATE,
                    hour=HOUR)

    # an IC from elsewhere: its phis cannot be trusted without --src-topo
    old = str(tmp_path / 'v1.nc')
    shutil.copy(ics['eamxx'], old)
    with nc.Dataset(old, 'a') as f:
        f.delncattr('surface_adjust_method')
    with pytest.raises(ValueError, match='--src-topo'):
        make_ic(str(tmp_path / 'a.nc'), ic_config(ics, old), task=0, ntasks=1, log=quiet)
    cfg = ic_config(ics, old, src_topo=ics['inputs']['topo'])
    assert make_ic(str(tmp_path / 'b.nc'), cfg, task=0, ntasks=1, log=quiet) == 0

    # an IC on another grid
    other = str(tmp_path / 'other.nc')
    shutil.copy(ics['eamxx'], other)
    with nc.Dataset(other, 'a') as f:
        f['lat'][5] = f['lat'][5] + 1.0
    with pytest.raises(ValueError, match='not on the --topo grid'):
        make_ic(str(tmp_path / 'c.nc'), ic_config(ics, other), task=0, ntasks=1, log=quiet)

    # a --src-topo with the same number of columns in another order
    shuffled = str(tmp_path / 'shuffled.nc')
    shutil.copy(ics['inputs']['topo'], shuffled)
    with nc.Dataset(shuffled, 'a') as t:
        for v in ('lat_d', 'lon_d', 'PHIS_d'):
            t[v][:] = t[v][:][::-1]
    with pytest.raises(ValueError, match='--src-topo is not on the --topo grid'):
        make_ic(str(tmp_path / 'd.nc'), ic_config(ics, ics['eamxx'], src_topo=shuffled),
                task=0, ntasks=1, log=quiet)

    # missing values in the source
    holes = str(tmp_path / 'holes.nc')
    shutil.copy(ics['extra'], holes)
    with nc.Dataset(holes, 'a') as f:
        f['tke'][0, 10, 3] = 9.96921e36                # default float fill value
    with pytest.raises(ValueError, match='tke'):
        make_ic(str(tmp_path / 'e.nc'), ic_config(ics, holes), task=0, ntasks=1, log=quiet)

    with pytest.raises(ValueError, match='February 29'):
        ic_config(ics, ics['eamxx'], date='2012-02-29')


def test_float32_coordinates_accepted(ics, tmp_path):
    """An IC that stores lat, lon in float32 is still on the --topo grid."""
    f32 = str(tmp_path / 'f32.nc')
    with nc.Dataset(ics['eamxx']) as a, nc.Dataset(f32, 'w', format='NETCDF4') as b:
        for d in a.dimensions.values():
            b.createDimension(d.name, None if d.isunlimited() else len(d))
        b.setncatts({k: a.getncattr(k) for k in a.ncattrs()})
        for name, v in a.variables.items():
            dt = 'f4' if name in ('lat', 'lon') else v.dtype
            w = b.createVariable(name, dt, v.dimensions)
            w[:] = v[:]
    out = str(tmp_path / 'g.nc')
    assert make_ic(out, ic_config(ics, f32), task=0, ntasks=1, log=quiet) == 0


# --------------------------------------------------------------------------------------------------
# Horizontal-only from reanalysis
def test_vert_same_keeps_source_levels(ics, tmp_path):
    out = str(tmp_path / 'ml.nc')
    assert make_ic(out, config(ics['inputs'], vert='same'), task=0, ntasks=1, log=quiet) == 0
    ab = np.loadtxt(os.path.join(ics['inputs']['src_dir'], f'ERA5.ml.{DATE}.{HOUR}.ab.txt'))
    with nc.Dataset(out) as o:
        np.testing.assert_allclose(o['hyai'][:] * o['P0'][...], ab[:, 0])
        np.testing.assert_array_equal(o['hybi'][:], ab[:, 1])
        assert len(o.dimensions['lev']) == ab.shape[0] - 1
        assert nc.chartostring(o['check_status'][:]) == 'passed'


def test_pole_winds_turned_to_target_longitude():
    """--horiz none: a pole column whose longitude differs between the source
    and --topo gets its winds in the target's east/north basis; the other
    columns are left as they are."""
    from hiccup.ic import rotate_pole_winds
    lat = np.array([90.0, 10.0, -90.0])
    lon = np.array([90.0, 20.0, 0.0])
    slat, slon = lat.copy(), np.array([0.0, 20.0, 0.0])
    u = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
    v = np.array([[0.0, 1.0], [7.0, 8.0], [9.0, 10.0]])
    cols = dict(u=u.copy(), v=v.copy())
    rotate_pole_winds(cols, (slat, slon), lat, lon)
    # on the north pole, east for lon 0 is south for lon 90
    np.testing.assert_allclose(cols['u'][0], [0.0, 1.0], atol=1e-12)
    np.testing.assert_allclose(cols['v'][0], [-1.0, -2.0], atol=1e-12)
    np.testing.assert_array_equal(cols['u'][1:], u[1:])
    np.testing.assert_array_equal(cols['v'][1:], v[1:])
    # and back again
    rotate_pole_winds(cols, (lat, lon), slat, slon)
    np.testing.assert_allclose(cols['u'], u, atol=1e-12)
    np.testing.assert_allclose(cols['v'], v, atol=1e-12)
    rotate_pole_winds(cols, None, lat, lon)


def test_tke_is_a_tracer_and_packed_extras_are_carried(ics, tmp_path):
    from hiccup.sources.ic import ICColumns
    packed = str(tmp_path / 'packed.nc')
    with nc.Dataset(ics['extra']) as a, nc.Dataset(packed, 'w', format='NETCDF4') as b:
        for d in a.dimensions.values():
            b.createDimension(d.name, None if d.isunlimited() else len(d))
        b.setncatts({k: a.getncattr(k) for k in a.ncattrs()})
        for name, v in a.variables.items():
            if name == 'tke':
                w = b.createVariable(name, 'i2', v.dimensions)
                w.scale_factor, w.add_offset = 1.0e-3, 0.0
            else:
                w = b.createVariable(name, v.dtype, v.dimensions)
            w.setncatts({k: v.getncattr(k) for k in v.ncattrs() if k != '_FillValue'})
            w[:] = v[:]
    ic = ICColumns(packed)
    try:
        kinds = {e[0]: (e[2], e[3]) for e in ic.extras}
    finally:
        ic.close()
    assert kinds['tke'] == ('tracer', 'f4')
    out = str(tmp_path / 'out.nc')
    assert make_ic(out, ic_config(ics, packed), task=0, ntasks=1, log=quiet) == 0
    with nc.Dataset(out) as o:
        assert o['tke'].dtype == np.float32
        np.testing.assert_allclose(o['tke'][:], 0.5, rtol=1e-6)
