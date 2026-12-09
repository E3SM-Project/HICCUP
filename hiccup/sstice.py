"""
hiccup sstice: SST and sea-ice fraction on a regular lat-lon grid for the
data ocean (docn), at one date, from NOAA OISST v2 daily or ERA5.

Pure numpy, no map files:
  1. read SST and ice at the requested date (and hour, for ERA5), SST in deg C
     and ice as a fraction
  2. area-weighted average of the valid source cells overlapping each target
     cell (conservative for cells fully over ocean, as HICCUP 1.x's fv2fv map)
  3. fill SST over land: linear in longitude (periodic) along each latitude
     row, then rows with no ocean from the nearest row that has some
  4. ice: missing -> 0, clipped to [0, 1]

Output follows HICCUP 1.x: SST_cpl [deg_C], ice_cov [fraction], lat, lon,
time (one record), date, datesec, on a 180 x 360 grid with cell centres at
-89.5..89.5 and 0.5..359.5 for the default 1 degree spacing.
"""
import datetime

import netCDF4 as nc
import numpy as np

from hiccup import __version__
from hiccup.sources.common import time_index

T_ZERO = 273.15
SOURCES = ['noaa', 'era5']


# --------------------------------------------------------------------------------------------------
# Grids
def cell_edges(centres, lo, hi, periodic=False):
    """Edges of cells around uniform centres (either direction), clipped to
    [lo, hi]; for grids with points on the poles the end cells are half cells."""
    c = np.asarray(centres, np.float64)
    d = (c[-1] - c[0]) / (c.size - 1)
    e = np.concatenate([[c[0] - 0.5 * d], 0.5 * (c[:-1] + c[1:]), [c[-1] + 0.5 * d]])
    if periodic:
        return e
    return np.clip(e, min(lo, hi), max(lo, hi))


def overlap_lat(src_edges, dst_edges):
    """[ndst, nsrc] area weights (difference of sin(lat)) of the overlap of
    each target latitude band with each source band."""
    s = np.sin(np.deg2rad(src_edges))
    d = np.sin(np.deg2rad(dst_edges))
    slo, shi = np.minimum(s[:-1], s[1:]), np.maximum(s[:-1], s[1:])
    dlo, dhi = np.minimum(d[:-1], d[1:]), np.maximum(d[:-1], d[1:])
    return np.clip(np.minimum(dhi[:, None], shi[None]) - np.maximum(dlo[:, None], slo[None]),
                   0, None)


def overlap_lon(src_edges, dst_edges):
    """[ndst, nsrc] overlap in degrees of longitude, periodic."""
    w = np.zeros((dst_edges.size - 1, src_edges.size - 1))
    slo, shi = src_edges[:-1], src_edges[1:]
    for shift in (-360.0, 0.0, 360.0):
        w += np.clip(np.minimum(dst_edges[1:, None], shi[None] + shift)
                     - np.maximum(dst_edges[:-1, None], slo[None] + shift), 0, None)
    return w


def remap(field, valid, wy, wx):
    """Area-weighted mean of the valid source cells in each target cell; NaN
    where a target cell overlaps no valid cell. field, valid: [nlat, nlon]."""
    f = np.where(valid, field, 0.0)
    num = wy @ f @ wx.T
    den = wy @ valid.astype(np.float64) @ wx.T
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(den > 0, num / np.where(den > 0, den, 1.0), np.nan)


def fill_land(sst):
    """Fill NaN: linear in longitude (periodic) along each row, then empty
    rows from the nearest row with data (nearest in latitude index)."""
    out = sst.copy()
    nlon = sst.shape[1]
    x = np.arange(nlon, dtype=np.float64)
    has = np.isfinite(out).any(axis=1)
    if not has.any():
        raise ValueError('no valid SST anywhere')
    for j in np.where(has)[0]:
        ok = np.isfinite(out[j])
        if ok.all():
            continue
        xs = np.concatenate([x[ok] - nlon, x[ok], x[ok] + nlon])
        ys = np.tile(out[j, ok], 3)
        out[j, ~ok] = np.interp(x[~ok], xs, ys)
    rows = np.where(has)[0]
    for j in np.where(~has)[0]:
        out[j] = out[rows[np.argmin(np.abs(rows - j))]]
    return out


# --------------------------------------------------------------------------------------------------
# Reading
def _read_2d(path, names, date, hour):
    """(field, lat, lon, units) of the first of names in path at the date
    (and hour, if not None); masked or fill values -> NaN."""
    with nc.Dataset(path) as d:
        name = next((n for n in names if n in d.variables), None)
        if name is None:
            raise ValueError(f'{path}: none of {", ".join(names)}')
        v = d[name]
        v.set_auto_maskandscale(True)
        it = time_index_date(d, date, hour)
        a = np.ma.filled(np.ma.asarray(v[it]).astype(np.float64), np.nan)
        while a.ndim > 2:
            a = a[0]
        coord = lambda names: next(np.asarray(d[n][:], np.float64) for n in names
                                   if n in d.variables)
        lat, lon = coord(('lat', 'latitude')), coord(('lon', 'longitude'))
        units = getattr(v, 'units', '')
    a[np.abs(a) > 1.0e10] = np.nan
    return a, lat, lon, units


def time_index_date(ds, date, hour=None):
    """Record of ds at date (YYYY-MM-DD), and at hour if given; a daily file
    matches on the date alone."""
    if hour is not None:
        return time_index(ds, hour, date)
    tname = 'time' if 'time' in ds.variables else 'valid_time'
    t = ds[tname]
    times = nc.num2date(np.atleast_1d(t[:]), t.units, getattr(t, 'calendar', 'standard'))
    hit = [i for i, x in enumerate(times) if f'{x.year:04d}-{x.month:02d}-{x.day:02d}' == date]
    if not hit:
        raise ValueError(f'{date} not found in {ds.filepath()}')
    return hit[0]


def read_sstice(source, date, hour=None, sst=None, ice=None, sfc=None):
    """(sst [deg C], ice [fraction], lat, lon) from the source files."""
    if source == 'noaa':
        s, lat, lon, su = _read_2d(sst, ['sst'], date, None)
        i, ilat, ilon, _ = _read_2d(ice, ['icec'], date, None)
    elif source == 'era5':
        f = sfc or sst
        s, lat, lon, su = _read_2d(f, ['sst', 'SSTK'], date, hour)
        i, ilat, ilon, _ = _read_2d(ice or f, ['siconc', 'CI', 'ci'], date, hour)
    else:
        raise ValueError(f'unknown SST source {source}')
    if not (np.array_equal(lat, ilat) and np.array_equal(lon, ilon)):
        raise ValueError('SST and ice are on different grids')
    if su.strip() in ('K', 'degK', 'deg_K', 'degrees_K', 'Kelvin') or np.nanmedian(s) > 100:
        s = s - T_ZERO
    # NOAA labels icec as percent but stores fractions, so go by the values
    if np.nanmax(i) > 1.5:
        i = i / 100.0
    return s, i, lat, lon


# --------------------------------------------------------------------------------------------------
# Entry point
def make_sstice(out, source, date, hour=None, sst=None, ice=None, sfc=None, res=1.0, log=print):
    """Write the docn SST and ice file out. Returns 0."""
    if source == 'era5' and hour is None:
        raise ValueError('ERA5 needs --hour: the output time must be the hour that was read')
    if date[5:] == '02-29':
        raise ValueError('E3SM runs on a noleap calendar, which has no February 29')
    s, i, lat, lon = read_sstice(source, date, hour, sst, ice, sfc)
    nlat, nlon = int(round(180 / res)), int(round(360 / res))
    if abs(nlat * res - 180) > 1e-9 or abs(nlon * res - 360) > 1e-9:
        raise ValueError(f'--res {res} does not divide 180 and 360')
    dlat = -90 + res * (np.arange(nlat) + 0.5)
    dlon = res * (np.arange(nlon) + 0.5)
    wy = overlap_lat(cell_edges(lat, -90, 90), cell_edges(dlat, -90, 90))
    lon_e = cell_edges(lon, 0, 360, periodic=True)
    wx = overlap_lon(lon_e, cell_edges(dlon, 0, 360, periodic=True))

    s_valid = np.isfinite(s)
    sst_o = remap(s, s_valid, wy, wx)
    land = int(np.isnan(sst_o).sum())
    sst_o = fill_land(sst_o)
    i_valid = np.isfinite(i)
    ice_o = remap(i, i_valid, wy, wx)
    ice_o = np.clip(np.nan_to_num(ice_o, nan=0.0), 0.0, 1.0)
    log(f'{source} {date}: source {lat.size}x{lon.size} -> {nlat}x{nlon}; '
        f'{land} land cells filled; SST [{sst_o.min():.2f}, {sst_o.max():.2f}] deg C, '
        f'ice cover max {ice_o.max():.3f}')

    hh = int(hour or 0)
    t0 = datetime.datetime.strptime(date, '%Y-%m-%d')
    with nc.Dataset(out, 'w', format='NETCDF4') as o:
        o.createDimension('time', None)
        o.createDimension('lat', nlat)
        o.createDimension('lon', nlon)
        v = o.createVariable('time', 'f8', ('time',))
        v.units, v.calendar, v.long_name = f'days since {t0:%Y-%m-%d} 00:00:00', 'noleap', 'time'
        v[0] = hh / 24.0
        v = o.createVariable('lat', 'f8', ('lat',))
        v.long_name, v.units = 'latitude', 'degrees_north'
        v[:] = dlat
        v = o.createVariable('lon', 'f8', ('lon',))
        v.long_name, v.units = 'longitude', 'degrees_east'
        v[:] = dlon
        v = o.createVariable('date', 'i4', ('time',))
        v.long_name = 'current date (YYYYMMDD)'
        v[0] = int(f'{t0:%Y%m%d}')
        v = o.createVariable('datesec', 'i4', ('time',))
        v.long_name = 'current seconds of current date'
        v[0] = hh * 3600
        v = o.createVariable('SST_cpl', 'f4', ('time', 'lat', 'lon'))
        v.long_name, v.units = 'Sea Surface Temperature', 'deg_C'
        v[0] = sst_o
        v = o.createVariable('ice_cov', 'f4', ('time', 'lat', 'lon'))
        v.long_name, v.units = 'Sea Ice Fraction', 'fraction'
        v[0] = ice_o
        o.title = f'SST and sea ice for docn from {source}'
        o.source = f'{source} {date}' + (f' {hh:02d}Z' if hour is not None else '')
        o.input_files = ', '.join(f for f in (sst, ice, sfc) if f)
        o.method = ('area-weighted mean of valid source cells; SST over land filled linearly '
                    'in longitude, then from the nearest latitude row; ice missing -> 0, '
                    'clipped to [0, 1]')
        o.hiccup_version = __version__
    return 0
