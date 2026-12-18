"""
Target grid coordinates: --topo-coords for topography files without lat_d,
lon_d, --cubed-sphere-map, and the z500 check of IC to IC runs that average
onto a coarser grid.
"""
import os
import shutil

import netCDF4 as nc
import numpy as np
import pytest

from hiccup import grid, unstructured
from hiccup.check import analysed_z500, averaged_z500, recomputed_z500, run_check
from hiccup.ic import make_config, make_ic

from synthetic import np4_grid
from test_ic import TEST_DATA, VERT, quiet
from test_ic_remap import np4_topo

ATM = os.path.join(TEST_DATA, 'HICCUP_TEST.ERA5.atm.low-res.nc')
SFC = os.path.join(TEST_DATA, 'HICCUP_TEST.ERA5.sfc.low-res.nc')
NE30 = os.path.join(TEST_DATA, 'USGS-topo_ne30-np4_smoothedx6t_20260403.nc')
PL = dict(date='2008-10-01', hour=0)


def element_local(ne):
    """lat, lon of the np4 nodes under cubed_sphere_map 2, written out from its
    definition (bilinear between element corners, projected to the sphere),
    in the order of synthetic.np4_grid."""
    gll = 0.5 * (1.0 + np.array([-1.0, -1.0 / np.sqrt(5.0), 1.0 / np.sqrt(5.0), 1.0]))
    edges = np.tan(np.linspace(-np.pi / 4, np.pi / 4, ne + 1))
    faces = [lambda a, b: (1, a, b), lambda a, b: (-a, 1, b), lambda a, b: (-1, -a, b),
             lambda a, b: (a, -1, b), lambda a, b: (-b, a, 1), lambda a, b: (b, a, -1)]
    pts = []
    for f in faces:
        corner = lambda i, j: (lambda p: p / np.linalg.norm(p))(np.array(f(edges[i], edges[j]),
                                                                          float))
        for j in range(ne):
            for i in range(ne):
                for t in gll:
                    for s in gll:
                        p = ((1 - s) * (1 - t) * corner(i, j) + s * (1 - t) * corner(i + 1, j)
                             + (1 - s) * t * corner(i, j + 1) + s * t * corner(i + 1, j + 1))
                        pts.append(p / np.linalg.norm(p))
    p = np.array(pts)
    _, first = np.unique(np.round(p, 10), axis=0, return_index=True)
    p = p[np.sort(first)]
    return (np.rad2deg(np.arcsin(np.clip(p[:, 2], -1, 1))),
            np.rad2deg(np.arctan2(p[:, 1], p[:, 0])) % 360.0)


def degrees_apart(la1, lo1, la2, lo2):
    p, q = unstructured.to_xyz(la1, lo1), unstructured.to_xyz(la2, lo2)
    return np.rad2deg(np.linalg.norm(p - q, axis=1))


def without_coords(src, dst):
    """A copy of topography file src with PHIS_d only."""
    with nc.Dataset(src) as a, nc.Dataset(dst, 'w') as b:
        b.createDimension('ncol_d', len(a.dimensions['ncol_d']))
        b.createVariable('PHIS_d', 'f8', ('ncol_d',))[:] = a['PHIS_d'][:]
    return dst


# --------------------------------------------------------------------------------------------------
# Cubed-sphere maps
@pytest.mark.parametrize('ne', [1, 2, 4, 7])
def test_maps_match_their_definitions_and_round_trip(ne):
    lat0, lon0 = np4_grid(ne)                       # equiangular: cubed_sphere_map 0
    lat2, lon2 = element_local(ne)
    la, lo, src = grid.to_cubed_sphere_map(lat0, lon0, ne, 2)
    assert src == 0 and degrees_apart(la, lo, lat2, lon2).max() < 1e-10
    back, lob, src = grid.to_cubed_sphere_map(la, lo, ne, 0)
    assert src == 2 and degrees_apart(back, lob, lat0, lon0).max() < 1e-10
    # already there: the values as given, bit for bit (a pole keeps its longitude)
    same = grid.to_cubed_sphere_map(lat0, lon0, ne, 0)
    np.testing.assert_array_equal(same[0], lat0)
    np.testing.assert_array_equal(same[1], lon0)


def test_map_difference_shrinks_with_resolution():
    d = []
    for ne in (4, 30):
        lat, lon = np4_grid(ne)
        la, lo, _ = grid.to_cubed_sphere_map(lat, lon, ne, 2)
        d.append(degrees_apart(lat, lon, la, lo).max())
    assert 0.45 < d[0] < 0.47 and 0.009 < d[1] < 0.01


def test_split_does_not_change_the_answer():
    lat, lon = np4_grid(6)
    whole = grid.to_cubed_sphere_map(lat, lon, 6, 2)
    parts = [grid.to_cubed_sphere_map(lat[a:a + 97], lon[a:a + 97], 6, 2)
             for a in range(0, lat.size, 97)]
    np.testing.assert_array_equal(whole[0], np.concatenate([p[0] for p in parts]))


def test_other_grids_refused():
    lat, lon = np4_grid(4)
    assert grid.grid_ne(lat.size) == 4 and grid.grid_ne(lat.size + 1) is None
    with pytest.raises(ValueError, match='not the np4 nodes'):
        grid.to_cubed_sphere_map(lat + 0.3, lon, 4, 2)


# --------------------------------------------------------------------------------------------------
# End to end
@pytest.fixture(scope='module')
def era5_pl(tmp_path_factory):
    d = tmp_path_factory.mktemp('grid')
    base = dict(source='era5-pl', atm=ATM, sfc=SFC, vert=VERT, ref=ATM, **PL)
    out = str(d / 'ne30.nc')
    assert make_ic(out, make_config(topo=NE30, **base), task=0, ntasks=1, log=quiet) == 0
    return dict(dir=d, base=base, ne30=out)


def test_topo_coords(era5_pl, tmp_path):
    bare = without_coords(NE30, str(tmp_path / 'bare.nc'))
    with pytest.raises(ValueError, match='--topo-coords'):
        make_ic(str(tmp_path / 'x.nc'), make_config(topo=bare, **era5_pl['base']), task=0,
                ntasks=1, log=quiet)
    out = str(tmp_path / 'ic.nc')
    cfg = make_config(topo=bare, topo_coords=era5_pl['ne30'], **era5_pl['base'])
    assert make_ic(out, cfg, task=0, ntasks=1, log=quiet) == 0
    with nc.Dataset(out) as a, nc.Dataset(era5_pl['ne30']) as b:
        for k in ('T_mid', 'U', 'qv', 'ps', 'lat', 'lon'):
            np.testing.assert_array_equal(a[k][:], b[k][:])
        assert era5_pl['ne30'] in a.input_files
    # a file of another grid
    with pytest.raises(ValueError, match='no lat, lon'):
        make_ic(str(tmp_path / 'y.nc'), make_config(topo=bare, topo_coords=np4_topo(
            str(tmp_path / 'ne4.nc'), 4), **era5_pl['base']), task=0, ntasks=1, log=quiet)


def test_src_topo_without_coords(era5_pl, tmp_path):
    """An IC with its own lat, lon needs no coordinates from --src-topo."""
    bare = without_coords(NE30, str(tmp_path / 'bare.nc'))
    cfg = make_config(source='ic', atm=era5_pl['ne30'], src_topo=bare, topo=NE30, vert=VERT,
                      horiz='none', **PL)
    assert make_ic(str(tmp_path / 'ic.nc'), cfg, task=0, ntasks=1, log=quiet) == 0


def test_cubed_sphere_map(era5_pl, tmp_path):
    out, logs = str(tmp_path / 'ic.nc'), []
    # the test topography is on cubed_sphere_map 2, as pg2 grids are
    cfg = make_config(topo=NE30, cubed_sphere_map=0, **era5_pl['base'])
    assert make_ic(out, cfg, task=0, ntasks=1, log=logs.append) == 0
    assert any('on cubed_sphere_map 2, moved to cubed_sphere_map 0' in s for s in logs)
    with nc.Dataset(out) as o, nc.Dataset(NE30) as t:
        lat, lon = grid.to_cubed_sphere_map(t['lat_d'][:], t['lon_d'][:], 30, 0)[:2]
        np.testing.assert_array_equal(o['lat'][:], lat)
        np.testing.assert_array_equal(o['lon'][:], lon)
        np.testing.assert_array_equal(o['phis'][0], t['PHIS_d'][:])
        assert nc.chartostring(o['check_status'][:]) == 'passed'
    with pytest.raises(ValueError, match='different settings'):
        make_ic(out, make_config(topo=NE30, cubed_sphere_map=2, **era5_pl['base']), task=0,
                ntasks=1, log=quiet)
    # a file from another surface adjustment method is not resumed
    old = str(tmp_path / 'old.nc')
    shutil.copy(out, old)
    with nc.Dataset(old, 'a') as o:
        o.surface_adjust_method = 'surface-adjust v1'
    with pytest.raises(ValueError, match='made with surface-adjust v1'):
        make_ic(old, cfg, task=0, ntasks=1, log=quiet)
    # --horiz none onto the other map's nodes is refused: they are other columns
    cfg = make_config(source='ic', atm=out, topo=NE30, vert=VERT, horiz='none', **PL)
    with pytest.raises(ValueError, match='not on the --topo grid: its nodes are the same under '
                                         'another cubed_sphere_map'):
        make_ic(str(tmp_path / 'x.nc'), cfg, task=0, ntasks=1, log=quiet)
    with pytest.raises(ValueError, match='54 ne'):
        make_ic(str(tmp_path / 'y.nc'), make_config(topo=_random_topo(tmp_path),
                                                    cubed_sphere_map=0, **era5_pl['base']),
                task=0, ntasks=1, log=quiet)



@pytest.fixture(scope='module')
def on_map0(era5_pl):
    """An IC moved to cubed_sphere_map 0 from the test topography (map 2)."""
    out = str(era5_pl['dir'] / 'map0.nc')
    cfg = make_config(topo=NE30, cubed_sphere_map=0, **era5_pl['base'])
    assert make_ic(out, cfg, task=0, ntasks=1, log=quiet) == 0
    return out


def test_src_topo_on_the_other_map_kdtree(on_map0, tmp_path):
    """The topography the IC was made from is accepted as --src-topo, though
    its nodes are on the other map; the IC's own nodes are the source grid."""
    ne4 = np4_topo(str(tmp_path / 'ne4.nc'), 4)
    cfg = make_config(source='ic', atm=on_map0, src_topo=NE30, topo=ne4, vert=VERT, **PL)
    assert make_ic(str(tmp_path / 'ne4_ic.nc'), cfg, task=0, ntasks=1, log=quiet) == 0
    # any other displacement of the nodes is still refused
    moved = str(tmp_path / 'moved.nc')
    shutil.copy(NE30, moved)
    with nc.Dataset(moved, 'a') as t:
        t['lat_d'][10] = t['lat_d'][10] + 0.01
    cfg = make_config(source='ic', atm=on_map0, src_topo=moved, topo=ne4, vert=VERT, **PL)
    with pytest.raises(ValueError, match="not the IC's grid"):
        make_ic(str(tmp_path / 'x.nc'), cfg, task=0, ntasks=1, log=quiet)


def test_src_topo_on_the_other_map_vertical_only(on_map0, tmp_path):
    """An IC on map 0 put on new levels, with its map 2 topography as
    --src-topo and as --topo moved to map 0: the columns are the same."""
    from test_targets_ic_source import L128
    out = str(tmp_path / 'l128.nc')
    cfg = make_config(source='ic', atm=on_map0, src_topo=NE30, topo=NE30, cubed_sphere_map=0,
                      vert=L128, horiz='none', **PL)
    assert make_ic(out, cfg, task=0, ntasks=1, log=quiet) == 0
    with nc.Dataset(out) as a, nc.Dataset(on_map0) as b:
        np.testing.assert_array_equal(a['lat'][:], b['lat'][:])
        np.testing.assert_allclose(a['ps'][:], b['ps'][:], rtol=0, atol=1e-6)
    # without lat, lon of its own the IC's columns are those of --src-topo, so
    # a target on the other map would put them in other places
    bare = str(tmp_path / 'bare.nc')
    shutil.copy(on_map0, bare)
    with nc.Dataset(bare, 'a') as t:
        for name in ('lat', 'lon', 'lat_d', 'lon_d'):
            if name in t.variables:
                t.renameVariable(name, name + '_x')
    cfg = make_config(source='ic', atm=bare, src_topo=NE30, topo=NE30, cubed_sphere_map=0,
                      vert=L128, horiz='none', **PL)
    with pytest.raises(ValueError, match='--src-topo is not on the --topo grid: its nodes are '
                                         'the same under another cubed_sphere_map, and the IC '
                                         'has no lat, lon'):
        make_ic(str(tmp_path / 'x.nc'), cfg, task=0, ntasks=1, log=quiet)


def _random_topo(tmp_path):
    from test_ic import make_topo
    return make_topo(str(tmp_path / 'random.nc'), ncol=500)


def test_z500_averaged_like_a_coarse_ic(era5_pl, tmp_path):
    """ne30 to ne4 by Gaussian average: the check compares with the analysis
    averaged by the same weights, which agrees far better than point values."""
    ne4 = np4_topo(str(tmp_path / 'ne4.nc'), 4)
    out, logs = str(tmp_path / 'ne4_ic.nc'), []
    cfg = make_config(source='ic', atm=era5_pl['ne30'], topo=ne4, vert=VERT, ref=ATM, **PL)
    assert make_ic(out, cfg, task=0, ntasks=1, log=logs.append) == 0
    assert any('analysis averaged like the IC in 866 columns' in s for s in logs)
    with nc.Dataset(out) as o:
        g = lambda k: np.asarray(o[k][0], np.float64)
        d = dict(t=g('T_mid'), qv=g('qv'), phis=g('phis'))
        lat, lon = np.asarray(o['lat'][:], np.float64), np.asarray(o['lon'][:], np.float64)
        pi = o['hyai'][:][None] * float(o['P0'][...]) + o['hybi'][:][None] * g('ps')[:, None]
    point = analysed_z500(ATM, lat, lon, **PL)
    ave, n = averaged_z500(dict(cfg, ref=ATM), lat, lon, point)
    z, deep = recomputed_z500(d, pi), pi[:, -1] > 7e4
    assert n == lat.size
    assert np.std((z - ave)[deep]) < 0.5 * np.std((z - point)[deep])
    # the source IC gone: point values again, and the report says so
    moved = str(tmp_path / 'gone.nc')
    shutil.copy(era5_pl['ne30'], moved)
    out2 = str(tmp_path / 'ne4_ic2.nc')
    cfg2 = make_config(source='ic', atm=moved, topo=ne4, vert=VERT, ref=ATM, **PL)
    make_ic(out2, cfg2, task=0, ntasks=1, check=False, log=quiet)
    os.remove(moved)
    ok, lines = run_check(out2, ref_pl=ATM)
    assert any('is gone' in s for s in lines)
