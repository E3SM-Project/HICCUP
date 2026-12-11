"""
ECMWF sources: ERA5 or the operational IFS analysis on model levels, and ERA5
on pressure levels.
"""
import netCDF4 as nc
import numpy as np

from hiccup.sources.common import check_grid, level_last, read_var, same_grid, time_index
from hiccup.sources.source import Source


# --------------------------------------------------------------------------------------------------
# Model levels
def read_ecmwf_ml(atm_file, sfc_file, ab_file, fields, hour, date=None):
    """ERA5 or IFS on model levels. atm_file: 3D fields with dims (time,)
    level, latitude, longitude; sfc_file: lnsp and z on model level 1;
    ab_file: half-level a [Pa] b, two columns, top->bottom (from GRIB pv)."""
    with nc.Dataset(atm_file) as a, nc.Dataset(sfc_file) as s:
        lat, lon = a['latitude'][:].data, a['longitude'][:].data
        lat, lon = check_grid(lat, lon)
        same_grid(s, lat, lon, sfc_file)
        ab = np.loadtxt(ab_file)
        ah, bh = ab[:, 0], ab[:, 1]
        lev = a['level'][:].data.astype(int)
        if not np.array_equal(lev, np.arange(1, ah.size)):
            raise ValueError(f'expected model levels 1..{ah.size - 1} to match {ab_file}')
        it, its = time_index(a, hour, date), time_index(s, hour, date)
        lnsp, zs = read_var(s, 'lnsp', its), read_var(s, 'z', its)
        while lnsp.ndim > 2:
            lnsp, zs = lnsp[0], zs[0]
        src = Source(lat=lat, lon=lon, is_ml=True,
                     a_full=0.5 * (ah[:-1] + ah[1:]), b_full=0.5 * (bh[:-1] + bh[1:]),
                     a_half=ah, b_half=bh,
                     lnps=lnsp[:, :, None].astype(np.float32), zs=zs[:, :, None].astype(np.float32),
                     files=[atm_file, sfc_file, ab_file])
        for f in fields:
            if f in a.variables:
                src.f3d[f] = level_last(read_var(a, f, it))
        return src


# --------------------------------------------------------------------------------------------------
# Pressure levels
def read_era5_pl(atm_file, sfc_file, fields, hour, date=None):
    """ERA5 on pressure levels (CDS netCDF). ECMWF fills underground levels
    with extrapolated values, so no masking is needed."""
    with nc.Dataset(atm_file) as a, nc.Dataset(sfc_file) as s:
        lat, lon = a['latitude'][:].data, a['longitude'][:].data
        lat, lon = check_grid(lat, lon)
        same_grid(s, lat, lon, sfc_file)
        plev = a['pressure_level'][:].data * 100.0
        order = np.argsort(plev)                     # top -> bottom
        plev = plev[order]
        it, its = time_index(a, hour, date), time_index(s, hour, date)
        src = Source(lat=lat, lon=lon, is_ml=False,
                     a_full=plev, b_full=np.zeros_like(plev),
                     a_half=np.zeros(plev.size + 1), b_half=np.zeros(plev.size + 1),
                     lnps=np.log(read_var(s, 'sp', its))[:, :, None].astype(np.float32),
                     zs=read_var(s, 'z', its)[:, :, None].astype(np.float32),
                     files=[atm_file, sfc_file])
        for f in fields:
            if f in a.variables:
                src.f3d[f] = level_last(read_var(a, f, it)[order])
        return src
