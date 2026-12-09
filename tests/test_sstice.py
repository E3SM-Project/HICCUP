"""
hiccup sstice: conservative averaging, land fill, and the test data from
NOAA OISST and ERA5.
"""
import os

import netCDF4 as nc
import numpy as np

import pytest

from hiccup.cli import main
from hiccup.sstice import cell_edges, fill_land, overlap_lat, overlap_lon, remap

from test_ic import TEST_DATA

NOAA = dict(sst=os.path.join(TEST_DATA, 'HICCUP_TEST.NOAA.sst.nc'),
            ice=os.path.join(TEST_DATA, 'HICCUP_TEST.NOAA.ice.nc'))
ERA5_SFC = os.path.join(TEST_DATA, 'HICCUP_TEST.ERA5.sfc.low-res.nc')


# --------------------------------------------------------------------------------------------------
# Averaging
def test_area_mean_is_conserved():
    """All cells valid: the area integral over the sphere is unchanged, for a
    source with points on the poles (ERA5 style, north to south)."""
    slat, slon = np.linspace(90, -90, 73), np.arange(0, 360, 2.5)
    dlat, dlon = np.arange(-89.5, 90), np.arange(0.5, 360)
    wy = overlap_lat(cell_edges(slat, -90, 90), cell_edges(dlat, -90, 90))
    wx = overlap_lon(cell_edges(slon, 0, 360, True), cell_edges(dlon, 0, 360, True))
    f = np.random.default_rng(0).standard_normal((slat.size, slon.size))
    g = remap(f, np.ones(f.shape, bool), wy, wx)
    sa = np.diff(np.sin(np.deg2rad(np.clip(cell_edges(slat, -90, 90), -90, 90))))
    da = np.diff(np.sin(np.deg2rad(cell_edges(dlat, -90, 90))))
    np.testing.assert_allclose(np.abs(sa).sum(), 2.0)
    np.testing.assert_allclose((g * da[:, None]).sum() / 360, (f * np.abs(sa)[:, None]).sum() / 144)


def test_land_fill():
    a = np.full((4, 8), np.nan)
    a[1, [1, 5]] = [10.0, 20.0]
    a[2] = 5.0
    b = fill_land(a)
    np.testing.assert_allclose(b[1, 3], 15.0)
    np.testing.assert_allclose(b[1, 7], 15.0)                 # across the date line
    np.testing.assert_array_equal(b[0], b[1])
    np.testing.assert_array_equal(b[3], b[2])


# --------------------------------------------------------------------------------------------------
# End to end
def test_noaa_and_era5(tmp_path):
    a, b = str(tmp_path / 'noaa.nc'), str(tmp_path / 'era5.nc')
    for argv in (['sstice', '--source', 'noaa', '--sst', NOAA['sst'], '--ice', NOAA['ice'],
                  '--date', '2008-10-01', '--out', a],
                 ['sstice', '--source', 'era5', '--sfc', ERA5_SFC, '--date', '2008-10-01',
                  '--hour', '0', '--out', b]):
        try:
            main(argv)
        except SystemExit as e:
            assert e.code == 0
    with nc.Dataset(a) as x, nc.Dataset(b) as y:
        for o in (x, y):
            assert o['SST_cpl'].shape == (1, 180, 360) and o['SST_cpl'].units == 'deg_C'
            sst, ice = o['SST_cpl'][0], o['ice_cov'][0]
            assert np.isfinite(sst).all() and -2.5 < sst.min() and sst.max() < 36
            assert 0 <= ice.min() and ice.max() <= 1 and ice.max() > 0.9
            assert o['date'][0] == 20081001 and o['lat'][0] == -89.5 and o['lon'][0] == 0.5
        d = x['SST_cpl'][0] - y['SST_cpl'][0]
        assert abs(d.mean()) < 0.3 and d.std() < 1.5
        w = np.cos(np.deg2rad(x['lat'][:]))[:, None]
        ia, ib = (x['ice_cov'][0] * w).sum(), (y['ice_cov'][0] * w).sum()
        assert abs(ia / ib - 1) < 0.3


def test_leap_day_refused(tmp_path):
    from hiccup.sstice import make_sstice
    with pytest.raises(ValueError, match='February 29'):
        make_sstice(str(tmp_path / 'x.nc'), 'noaa', '2008-02-29', **NOAA)


def test_era5_needs_hour(tmp_path):
    from hiccup.sstice import make_sstice
    with pytest.raises(ValueError, match='--hour'):
        make_sstice(str(tmp_path / 'x.nc'), 'era5', '2008-10-01', sfc=ERA5_SFC)
