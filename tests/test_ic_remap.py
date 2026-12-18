"""
IC to IC horizontal remap (--source ic --horiz kdtree): the unstructured
weights, and end-to-end runs between np4 grids.
"""
import re
import shutil

import netCDF4 as nc
import numpy as np
import pytest

from hiccup.constants import G

from hiccup import unstructured
from hiccup.ic import make_config, make_ic
from hiccup.sources.ic import ICCache, ICColumns

from synthetic import make_era5_ml, np4_grid
from test_ic import DATE, HOUR, VERT, config, quiet, unreadable_by_eamxx
from test_targets_ic_source import L128

CORE = ('T_mid', 'U', 'V', 'qv', 'qc', 'qi', 'o3_volume_mix_ratio')


def np4_topo(path, ne):
    """Topography file on an ne x ne np4 grid, with the surface of test_ic.make_topo."""
    lat, lon = np4_grid(ne)
    phis = G * np.clip(2500 * np.exp(-((lat - 35) ** 2 + (lon - 85) ** 2) / 80.0)
                             + 800 * np.sin(np.deg2rad(3 * lon)) ** 2, 0, None)
    with nc.Dataset(path, 'w') as t:
        t.createDimension('ncol_d', lat.size)
        for name, x in [('lat_d', lat), ('lon_d', lon), ('PHIS_d', phis)]:
            t.createVariable(name, 'f8', ('ncol_d',))[:] = x
    return path


def remap_all(r, lat, lon, f, budget=2000, clip=False):
    """f [nsrc, nl] at the targets, and the number of Gaussian-average columns."""
    out = np.empty((lat.size, f.shape[1]))
    ncoarse = 0
    for a, b, ptr, col, w, n in r.blocks(lat, lon, budget):
        unstructured.apply_scalar(np.ascontiguousarray(f), ptr, col, w, clip, out[a:b])
        ncoarse += n
    return out, ncoarse


# --------------------------------------------------------------------------------------------------
# Weights
@pytest.mark.parametrize('sne, tne, coarse', [(8, 16, False), (16, 8, True), (24, 16, True)])
def test_weights_sum_to_one_and_method(sne, tne, coarse):
    sl, so = np4_grid(sne)
    tl, to = np4_grid(tne)
    r = unstructured.Remap(sl, so, tl, to)
    n = 0
    for a, b, ptr, col, w, nc_ in r.blocks(tl, to, 3000):
        np.testing.assert_allclose(np.add.reduceat(w, ptr[:-1]), 1.0, rtol=1e-12)
        n += nc_
        if coarse:
            assert (w > 0).all()
    # fine to coarse is (almost) all Gaussian average, coarse to fine none
    assert n > 0.99 * tl.size if coarse else n == 0


def test_same_grid_is_identity():
    lat, lon = np4_grid(8)
    r = unstructured.Remap(lat, lon, lat, lon)
    f = np.random.default_rng(0).standard_normal((lat.size, 3))
    out, ncoarse = remap_all(r, lat, lon, f)
    assert ncoarse == 0
    np.testing.assert_array_equal(out, f)


def test_same_grid_in_another_order_is_identity():
    """The spacing estimate depends on positions only, so a target grid that
    is the source grid in another column order still copies every node."""
    lat, lon = np4_grid(8)
    perm = np.random.default_rng(2).permutation(lat.size)
    r = unstructured.Remap(lat, lon, lat[perm], lon[perm])
    f = np.random.default_rng(0).standard_normal((lat.size, 3))
    out, ncoarse = remap_all(r, lat[perm], lon[perm], f)
    assert ncoarse == 0
    np.testing.assert_array_equal(out, f[perm])


def test_read_runs_bound_the_span():
    sparse = np.arange(1000) * 10000                  # every gap under 16384
    runs = ICColumns.runs(sparse)
    assert all(r[-1] - r[0] + 1 <= max(16384, 4 * r.size) for r in runs)
    np.testing.assert_array_equal(np.concatenate(runs), sparse)
    even = np.arange(8192) * 8                        # ties: bisect, not peel
    assert len(ICColumns.runs(even)) == 4
    dense = np.sort(np.random.default_rng(0).choice(10 ** 6, 5 * 10 ** 5, replace=False))
    assert len(ICColumns.runs(dense)) == 1


def test_linear_fit_second_order():
    """Error on a smooth field falls by about 4 when both grids double."""
    err = []
    for sne in (8, 16):
        sl, so = np4_grid(sne)
        tl, to = np4_grid(2 * sne)
        r = unstructured.Remap(sl, so, tl, to)
        g = lambda la, lo: np.cos(np.deg2rad(la)) ** 2 * np.sin(2 * np.deg2rad(lo))
        out, _ = remap_all(r, tl, to, g(sl, so)[:, None])
        err.append(np.abs(out[:, 0] - g(tl, to)).max())
    assert err[0] < 0.01 and 3.0 < err[0] / err[1] < 5.0


def test_tracer_limiter_and_block_independence():
    sl, so = np4_grid(8)
    tl, to = np4_grid(12)
    r = unstructured.Remap(sl, so, tl, to)
    q = np.random.default_rng(1).uniform(0, 1, (sl.size, 2)) ** 4      # rough, positive
    a, _ = remap_all(r, tl, to, q, budget=500, clip=True)
    b, _ = remap_all(r, tl, to, q, budget=10 ** 7, clip=True)
    np.testing.assert_array_equal(a, b)
    assert a.min() >= 0.0 and a.max() <= q.max()
    plain, _ = remap_all(r, tl, to, q)
    assert plain.min() < 0.0          # the fit alone overshoots; the limiter is doing work


def test_solid_body_wind():
    """u = U cos(lat), v = 0 is a rigid rotation, linear in xyz: the vector
    remap gets it to second order everywhere, poles included."""
    for sne, tne in [(8, 12), (16, 6)]:
        sl, so = np4_grid(sne)
        tl, to = np4_grid(tne)
        r = unstructured.Remap(sl, so, tl, to)
        u = 10.0 * np.cos(np.deg2rad(sl))[:, None]
        v = np.zeros_like(u)
        for a, b, ptr, col, w, _ in r.blocks(tl, to, 2000):
            uo, vo = np.empty((b - a, 1)), np.empty((b - a, 1))
            unstructured.apply_wind(u, v, sl, so, ptr, col, w, tl[a:b], to[a:b], uo, vo)
            np.testing.assert_allclose(uo[:, 0], 10.0 * np.cos(np.deg2rad(tl[a:b])), atol=0.05)
            np.testing.assert_allclose(vo[:, 0], 0.0, atol=0.05)


# --------------------------------------------------------------------------------------------------
# End to end
@pytest.fixture(scope='module')
def grids(tmp_path_factory):
    """An EAMxx IC on ne8 from synthetic ERA5 (with extra fields as a
    spun-up state would have), the direct ERA5 ICs on ne12 and ne4 for
    comparison, and the topography files."""
    d = tmp_path_factory.mktemp('remap')
    make_era5_ml(str(d / 'src'), DATE, HOUR, nlev=20, dlat=4.0)
    res = dict(dir=d)
    for ne in (4, 8, 12):
        res[ne] = np4_topo(str(d / f'ne{ne}.nc'), ne)
        out = str(d / f'era5_ne{ne}.nc')
        cfg = config(dict(src_dir=str(d / 'src'), topo=res[ne]), chunk=1000)
        assert make_ic(out, cfg, task=0, ntasks=1, log=quiet) == 0
        res[f'era5_{ne}'] = out
    res['ic'] = str(d / 'ne8_extra.nc')
    shutil.copy(res['era5_8'], res['ic'])
    with nc.Dataset(res['ic'], 'a') as f:
        shape = f['T_mid'].shape
        v = f.createVariable('nc', 'f4', ('time', 'ncol', 'lev'))
        v[:], v.units = np.random.default_rng(0).uniform(0, 1e8, shape), '1/kg'
        v = f.createVariable('tke', 'f4', ('time', 'ncol', 'lev'))
        v[:], v.units = 0.5, 'm2/s2'
        v = f.createVariable('w_int', 'f8', ('time', 'ncol', 'ilev'))
        v[:], v.units = 0.01, 'm/s'
    return res


def remap_config(grids, ne, **kw):
    args = dict(source='ic', atm=grids['ic'], topo=grids[ne], vert=VERT, date=DATE, hour=HOUR,
                chunk=700)
    args.update(kw)
    return make_config(**args)


def test_default_horiz_for_ic_is_kdtree(grids):
    assert remap_config(grids, 12)['horiz'] == 'kdtree'
    with pytest.raises(ValueError, match='kdtree is for --source ic'):
        make_config(source='era5-ml', atm='a', sfc='s', ab='b', topo='t', vert=VERT, date=DATE,
                    hour=HOUR, horiz='kdtree')
    with pytest.raises(ValueError, match='takes --horiz kdtree'):
        remap_config(grids, 12, horiz='bicubic')


@pytest.mark.parametrize('ne', [12, 4])
def test_remap_passes_check_and_carries_extras(grids, tmp_path, ne):
    out = str(tmp_path / f'ne{ne}.nc')
    logs = []
    assert make_ic(out, remap_config(grids, ne), task=0, ntasks=1, log=logs.append) == 0
    assert any('KD-tree over 3458 source columns' in s for s in logs)
    assert unreadable_by_eamxx(out) == []        # carried extras included
    with nc.Dataset(out) as o, nc.Dataset(grids[f'era5_{ne}']) as e, nc.Dataset(grids[ne]) as t:
        assert nc.chartostring(o['check_status'][:]) == 'passed'
        assert len(o.dimensions['ncol']) == len(t.dimensions['ncol_d'])
        np.testing.assert_array_equal(o['phis'][0], t['PHIS_d'][:])
        assert o.horizontal_interpolation == 'kdtree' and 'local linear fit' in o.method
        assert o['nc'].units == '1/kg' and o['w_int'].dimensions == ('time', 'ncol', 'ilev')
        assert float(o['nc'][:].min()) >= 0.0
        np.testing.assert_allclose(o['tke'][:], 0.5, rtol=1e-6)
        np.testing.assert_allclose(o['w_int'][:], 0.01, rtol=1e-6)
        # close to ERA5 interpolated straight to the target grid
        assert np.abs(o['ps'][:] - e['ps'][:]).max() < (300.0 if ne == 12 else 1500.0)
        assert np.abs(o['T_mid'][:] - e['T_mid'][:]).mean() < (0.5 if ne == 12 else 1.5)


def test_same_grid_matches_vertical_only(grids, tmp_path):
    """kdtree onto the source's own grid copies each column, so it matches
    --horiz none."""
    a, b = str(tmp_path / 'kd.nc'), str(tmp_path / 'none.nc')
    assert make_ic(a, remap_config(grids, 8, vert=L128), task=0, ntasks=1, log=quiet) == 0
    assert make_ic(b, remap_config(grids, 8, vert=L128, horiz='none'), task=0, ntasks=1,
                   log=quiet) == 0
    with nc.Dataset(a) as x, nc.Dataset(b) as y:
        for v in CORE + ('nc', 'tke', 'w_int', 'ps'):
            np.testing.assert_allclose(x[v][:], y[v][:], rtol=1e-12, atol=0, err_msg=v)


@pytest.mark.parametrize('ne', [12, 4])     # linear fit, Gaussian average
def test_chunking_and_tasks_do_not_change_answer(grids, tmp_path, ne):
    a, b = str(tmp_path / 'one.nc'), str(tmp_path / 'two.nc')
    assert make_ic(a, remap_config(grids, ne, chunk=5000), task=0, ntasks=1, log=quiet) == 0
    cfg = remap_config(grids, ne, chunk=97)
    assert make_ic(b, cfg, task=0, ntasks=2, log=quiet, wait=0.5) == 2     # task 1 not run yet
    assert make_ic(b, cfg, task=1, ntasks=2, log=quiet) == 0
    assert make_ic(b, cfg, task=0, ntasks=1, log=quiet) == 0
    with nc.Dataset(a) as x, nc.Dataset(b) as y:
        for v in CORE + ('nc', 'ps'):
            np.testing.assert_array_equal(x[v][:], y[v][:], err_msg=v)


def test_horizontal_only(grids, tmp_path):
    out = str(tmp_path / 'h.nc')
    assert make_ic(out, remap_config(grids, 12, vert='same'), task=0, ntasks=1, log=quiet) == 0
    with nc.Dataset(out) as o, nc.Dataset(grids['ic']) as s:
        np.testing.assert_array_equal(o['hybi'][:], s['hybi'][:])
        assert nc.chartostring(o['check_status'][:]) == 'passed'


def test_source_without_coordinates(grids, tmp_path):
    bare = str(tmp_path / 'bare.nc')
    with nc.Dataset(grids['ic']) as a, nc.Dataset(bare, 'w', format='NETCDF4') as b:
        for dim in a.dimensions.values():
            b.createDimension(dim.name, None if dim.isunlimited() else len(dim))
        b.setncatts({k: a.getncattr(k) for k in a.ncattrs()})
        for name, v in a.variables.items():
            if name not in ('lat', 'lon'):
                b.createVariable(name, v.dtype, v.dimensions)[:] = v[:]
    with pytest.raises(ValueError, match='no lat, lon'):
        make_ic(str(tmp_path / 'x.nc'), remap_config(grids, 12, atm=bare), task=0, ntasks=1,
                log=quiet)
    out = str(tmp_path / 'y.nc')
    cfg = remap_config(grids, 12, atm=bare, src_topo=grids[8])
    assert make_ic(out, cfg, task=0, ntasks=1, log=quiet) == 0
    # a --src-topo for another grid
    with pytest.raises(ValueError, match='columns'):
        make_ic(str(tmp_path / 'z.nc'), remap_config(grids, 12, src_topo=grids[4]), task=0,
                ntasks=1, log=quiet)


def test_winds_use_the_ic_longitudes_at_the_poles(grids, tmp_path):
    """At a pole the longitude sets the basis of U and V, so the IC's own
    longitude is used even where --src-topo gives another one there."""
    topo = str(tmp_path / 'topo_pole.nc')
    shutil.copy(grids[8], topo)
    with nc.Dataset(topo, 'a') as t:
        pole = np.where(np.abs(t['lat_d'][:]) > 89.9999)[0]
        assert pole.size == 2                         # ne8: a node on each pole
        t['lon_d'][pole] = (t['lon_d'][pole] + 90.0) % 360.0
    ic = ICColumns(grids['ic'], topo)
    try:
        lat, lon = ic.coords()
        with nc.Dataset(grids['ic']) as f:
            np.testing.assert_array_equal(lon, f['lon'][:])
        cols = ic.read_index(pole)
        np.testing.assert_array_equal(cols['lon'], lon[pole])
    finally:
        ic.close()


# --------------------------------------------------------------------------------------------------
# Source reads
def winds_ic(src, path):
    """A copy of an EAMxx IC with U and V as one horiz_winds (time, ncol, dim2, lev)
    variable, as EAMxx model output has them."""
    with nc.Dataset(src) as a, nc.Dataset(path, 'w', format='NETCDF4') as b:
        for d in a.dimensions.values():
            b.createDimension(d.name, None if d.isunlimited() else len(d))
        b.createDimension('dim2', 2)
        b.setncatts({k: a.getncattr(k) for k in a.ncattrs()})
        for name, v in a.variables.items():
            if name not in ('U', 'V'):
                b.createVariable(name, v.dtype, v.dimensions)[:] = v[:]
        w = b.createVariable('horiz_winds', 'f4', ('time', 'ncol', 'dim2', 'lev'))
        w[0] = np.stack([a['U'][0], a['V'][0]], axis=1)
    return path


@pytest.mark.parametrize('kind', ['eamxx', 'eam', 'winds', 'src_topo'])
def test_cache_matches_direct_reads(grids, tmp_path, kind):
    path, topo = grids['ic'], None
    if kind == 'eam':
        path = str(tmp_path / 'eam.nc')
        cfg = config(dict(src_dir=str(grids['dir'] / 'src'), topo=grids[8]), target='eam')
        assert make_ic(path, cfg, task=0, ntasks=1, log=quiet) == 0
    elif kind == 'winds':
        path = winds_ic(grids['ic'], str(tmp_path / 'winds.nc'))
    elif kind == 'src_topo':
        topo = grids[8]
    ic = ICColumns(path, topo)
    try:
        rng = np.random.default_rng(3)
        idx = np.sort(rng.choice(ic.ncol, 900, replace=False))
        sub = idx[::3]
        want = ic.read_index(sub)
        for gap, piece in [(1, 1), (4096, 65536), (64 << 20, 512 << 20)]:
            cache = ICCache(ic, idx, gap_bytes=gap, piece_bytes=piece)
            got = cache.gather(sub)
            assert sorted(got) == sorted(want)
            for k in want:
                np.testing.assert_array_equal(got[k], want[k], err_msg=f'{kind} {k} {gap}')
        assert ICCache(ic, idx, gap_bytes=1).reads > ICCache(ic, idx).reads
    finally:
        ic.close()


def test_cache_refuses_fill_values(grids, tmp_path):
    holes = str(tmp_path / 'holes.nc')
    shutil.copy(grids['ic'], holes)
    with nc.Dataset(holes, 'a') as f:
        f['tke'][0, 10, 3] = 9.96921e36
    ic = ICColumns(holes)
    try:
        ICCache(ic, np.arange(5))                     # column 10 not read
        with pytest.raises(ValueError, match='tke'):
            ICCache(ic, np.arange(5, 15))
    finally:
        ic.close()


def test_cache_packed_and_valid_range(grids, tmp_path):
    """A packed field (integer with scale_factor) keeps its decoded values,
    and values outside valid_range are refused, as direct reads do."""
    path = str(tmp_path / 'packed.nc')
    with nc.Dataset(grids['ic']) as a, nc.Dataset(path, 'w', format='NETCDF4') as b:
        for d in a.dimensions.values():
            b.createDimension(d.name, None if d.isunlimited() else len(d))
        b.setncatts({k: a.getncattr(k) for k in a.ncattrs()})
        for name, v in a.variables.items():
            if name == 'qv':
                w = b.createVariable(name, 'i4', v.dimensions)
                w.scale_factor, w.add_offset = 1.0e-9, 0.0
            else:
                w = b.createVariable(name, v.dtype, v.dimensions)
            w[:] = v[:]
        b['tke'].valid_range = np.array([0.0, 10.0], np.float32)
        b['tke'][0, 20, 2] = 50.0
    ic = ICColumns(path)
    try:
        idx = np.arange(0, 15)
        got = ICCache(ic, idx).gather(idx)['qv']
        np.testing.assert_array_equal(got, ic.read_index(idx)['qv'])
        assert got.max() > 1.0e-3
        with pytest.raises(ValueError, match='tke'):
            ICCache(ic, np.arange(15, 25))
        ICCache(ic, np.array([0, 40]), gap_bytes=1 << 30)    # reads through column 20: fine
        # budgets count the packed qv at its unpacked size
        plain = ICColumns(grids['ic'])
        try:
            nlev = len(ic.ds.dimensions['lev'])
            want = ICCache.column_bytes(plain) + (8 - plain.ds['qv'].dtype.itemsize) * nlev
            assert ICCache.column_bytes(ic) == want
        finally:
            plain.close()
    finally:
        ic.close()


def test_small_read_buffer_same_answer(grids, tmp_path):
    """A read buffer too small for one chunk's sources: each chunk is
    remapped in blocks that read only their own sources, the same file bit
    for bit."""
    a, b = str(tmp_path / 'big.nc'), str(tmp_path / 'small.nc')
    logs = []
    assert make_ic(a, remap_config(grids, 12), task=0, ntasks=1, log=quiet) == 0
    assert make_ic(b, remap_config(grids, 12), task=0, ntasks=1, log=logs.append,
                   buffer_gb=1e-6) == 0
    nchunk = -(-len(np4_grid(12)[0]) // 700)
    assert sum(bool(re.search(r'chunk \d+: .* remapped in about \d+ blocks', s))
               for s in logs) == nchunk
    assert not any(re.search(r'about 1 blocks', s) for s in logs)
    with nc.Dataset(a) as x, nc.Dataset(b) as y:
        for v in CORE + ('nc', 'tke', 'w_int', 'ps'):
            np.testing.assert_array_equal(x[v][:], y[v][:], err_msg=v)


def test_task_chunks_contiguous():
    from hiccup.ic import task_chunks
    for n, nt in [(72, 8), (10, 3), (2, 4)]:
        got = [task_chunks(n, t, nt, True) for t in range(nt)]
        assert sum(got, []) == list(range(n))
        assert sorted(sum([task_chunks(n, t, nt) for t in range(nt)], [])) == list(range(n))


def test_task_chunks_balanced_by_weight():
    from hiccup.ic import task_chunks
    w = [10, 10, 10, 10, 1, 1, 1, 1]
    got = [task_chunks(8, t, 2, True, w) for t in range(2)]
    assert got == [[0, 1], [2, 3, 4, 5, 6, 7]]
    for nt in (1, 3, 5, 9):
        got = [task_chunks(8, t, nt, True, w) for t in range(nt)]
        assert sum(got, []) == list(range(8))


def test_split_groups_has_no_small_tail():
    from hiccup.ic import split_groups
    fps = [np.arange(k * 1000, (k + 1) * 1000) for k in range(9)]
    colb = 1.0e3                                       # 1000 columns = 1 MB
    assert split_groups(fps, colb, 8.0e-3) == [list(range(9))]       # 9 MB within 1.25 x 8 MB
    assert split_groups(fps, colb, 4.0e-3) == [[0, 1, 2], [3, 4, 5], [6, 7, 8]]
    assert len(split_groups(fps, colb, 1.0e-6)) == 9
    sizes = [len(g) for g in split_groups(fps[:7], colb, 3.0e-3)]     # 7 into 3: no 1-chunk tail
    assert sum(sizes) == 7 and len(sizes) == 3 and min(sizes) == 2


@pytest.mark.parametrize('tne', [4, 12])
def test_chunk_weights_count_source_columns(tne):
    from hiccup.ic import chunk_ranges, chunk_weights
    sl, so = np4_grid(8)
    tl, to = np4_grid(tne)
    r = unstructured.Remap(sl, so, tl, to)
    w = chunk_weights(r, tl, to, chunk_ranges(tl.size, 300), sample=4)
    assert abs(w.sum() / sl.size - 1.0) < 0.2         # the chunks cover the globe once
