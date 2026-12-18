"""
The CDF5 header writer and the direct column writer against the netCDF
library: the same definitions give the same header bytes and data layout,
and data written column by column reads back the same.
"""
import os

import netCDF4 as nc
import numpy as np

from hiccup.writer import ColumnWriter, create_cdf5, read_layout

DIMS = [('time', 0), ('ncol', 1001), ('lev', 7), ('ilev', 8), ('nchunk', 3), ('slen', 5),
        ('one', 1)]
VARS = [('T', 'f4', ('time', 'ncol', 'lev'), dict(units='K', long_name='temperature')),
        ('ps', 'f8', ('time', 'ncol'), dict(units='Pa', long_name='')),
        ('Q', 'f4', ('time', 'ncol', 'one'), {}),
        ('lat', 'f8', ('ncol',), dict(units='degrees_north')),
        ('hyai', 'f8', ('ilev',), {}),
        ('P0', 'f8', (), dict(units='Pa')),
        ('date', 'i4', ('time',), dict(units='1')),
        ('chunk_done', 'i4', ('nchunk',), dict(chunk_size=np.int64(400))),
        ('status', 'S1', ('slen',), dict(units='1'))]
GATTS = dict(title='test file', empty='', depth=15000.0, flag=1, config='{"a": 1}')


# --------------------------------------------------------------------------------------------------
# Helpers
def netcdf_file(path):
    """The same definitions through the netCDF library (fill off), with one record."""
    o = nc.Dataset(path, 'w', format='NETCDF3_64BIT_DATA')
    o.set_fill_off()
    for name, n in DIMS:
        o.createDimension(name, n or None)
    for name, dt, dims, atts in VARS:
        x = o.createVariable(name, dt, dims)
        for k, v in atts.items():
            x.setncattr(k, v)
    for k, v in GATTS.items():
        o.setncattr(k, v)
    o['date'][0] = 20110519
    o.close()


# --------------------------------------------------------------------------------------------------
# Tests
def test_header_matches_netcdf(tmp_path):
    a, b = str(tmp_path / 'lib.nc'), str(tmp_path / 'direct.nc')
    netcdf_file(a)
    create_cdf5(b, DIMS, VARS, GATTS, numrecs=1)
    la, lb = read_layout(a), read_layout(b)
    assert la == lb
    hdr = min(v['begin'] for v in la[2].values())
    with open(a, 'rb') as fa, open(b, 'rb') as fb:
        assert fa.read(hdr) == fb.read(hdr)
    assert os.path.getsize(b) == max(v['begin'] + v['vsize'] for v in lb[2].values())
    with nc.Dataset(b) as o:
        assert o.depth == 15000.0 and o.flag == 1 and o.empty == ''
        assert o['chunk_done'].chunk_size == 400 and o['T'].shape == (1, 1001, 7)


def test_columns_read_back(tmp_path):
    path = str(tmp_path / 'direct.nc')
    create_cdf5(path, DIMS, VARS, GATTS, numrecs=1)
    rng = np.random.default_rng(0)
    T = rng.standard_normal((1001, 7))
    ps = rng.standard_normal(1001) * 1e5
    lat = rng.uniform(-90, 90, 1001)
    w = ColumnWriter(path)
    for c0 in range(0, 1001, 400):                  # chunks, out of order is fine
        c1 = min(c0 + 400, 1001)
        w.write_columns({'T': T[c0:c1], 'ps': ps[c0:c1], 'lat': lat[c0:c1],
                         'Q': T[c0:c1, :1]}, c0)
    w.write_var('hyai', np.linspace(0, 1, 8))
    w.write_var('P0', np.float64(1e5))
    w.write_var('date', np.array([20110519], np.int32))
    w.write_text('status', 'ok')
    w.set_flag('chunk_done', 1)
    idx = np.array([0, 5, 399, 400, 1000])
    np.testing.assert_array_equal(w.read_columns('T', idx), T[idx].astype(np.float32))
    np.testing.assert_array_equal(w.read_columns('lat', idx), lat[idx])
    np.testing.assert_array_equal(w.read_columns('Q', idx), T[idx, :1].astype(np.float32))
    w.drop_cache()
    w.close()
    with nc.Dataset(path) as o:
        np.testing.assert_array_equal(o['T'][0], T.astype(np.float32))
        np.testing.assert_array_equal(o['ps'][0], ps)
        np.testing.assert_array_equal(o['lat'][:], lat)
        np.testing.assert_array_equal(o['hyai'][:], np.linspace(0, 1, 8))
        assert float(o['P0'][...]) == 1e5 and o['date'][0] == 20110519
        assert list(o['chunk_done'][:]) == [0, 1, 0]
        assert nc.chartostring(o['status'][:]) == 'ok'


def test_failed_background_write_leaves_flag_unset(tmp_path):
    from hiccup.ic import ChunkWriter
    path = str(tmp_path / 'direct.nc')
    create_cdf5(path, DIMS, VARS, GATTS, numrecs=1)
    w = ColumnWriter(path)
    cw = ChunkWriter(w)
    cw.submit(0, 0, {'lat': np.zeros(400)})
    cw.submit(1, 400, {'nope': np.zeros(400)})
    try:
        cw.wait()
        raise AssertionError('expected KeyError')
    except KeyError:
        pass
    assert w.read_flags('chunk_done') == [1, 0, 0]
    w.close()


def test_byte_flags_of_older_files(tmp_path):
    """Files from HICCUP 2.0.0 have chunk_done as bytes; they still resume."""
    path = str(tmp_path / 'old.nc')
    create_cdf5(path, DIMS, [('chunk_done', 'i1', ('nchunk',), {}) if v[0] == 'chunk_done'
                             else v for v in VARS], GATTS, numrecs=1)
    w = ColumnWriter(path)
    w.set_flag('chunk_done', 2)
    assert w.read_flags('chunk_done') == [0, 0, 1]
    w.close()
    with nc.Dataset(path) as o:
        assert o['chunk_done'].dtype == np.int8 and list(o['chunk_done'][:]) == [0, 0, 1]
