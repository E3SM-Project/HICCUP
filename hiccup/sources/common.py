"""
Helpers shared by the source readers.
"""
import netCDF4 as nc
import numpy as np

from hiccup.constants import G, GAMMA_STD, RD


# --------------------------------------------------------------------------------------------------
# Grid and record checks
def check_grid(lat, lon):
    """Regular global lat-lon: uniform spacing, latitudes from pole to pole
    (either direction), longitudes covering 360 degrees. Returns float64
    (lat, lon) at their nominal spacing, so coordinates stored in float32
    (0.1 degree grids are not exact in float32) do not skew the stencil."""
    lat = np.asarray(lat, np.float64)
    lon = np.asarray(lon, np.float64)
    # stored coordinates are often float32: allow its rounding, not real irregularity
    tol = 1e-4
    if not (np.isclose(abs(lat[0]), 90, atol=tol) and np.isclose(lat[0], -lat[-1], atol=tol)):
        raise ValueError('latitudes must be uniform from pole to pole')
    lat0 = np.copysign(90.0, lat[0])
    dlat = -2.0 * lat0 / (lat.size - 1)
    lat_n = lat0 + dlat * np.arange(lat.size)
    if np.abs(lat - lat_n).max() > tol:
        raise ValueError('latitudes must be uniform from pole to pole')
    dlon = 360.0 / lon.size
    lon_n = lon[0] + dlon * np.arange(lon.size)
    if np.abs(lon - lon_n).max() > tol:
        raise ValueError('longitudes must be uniform, increasing and global')
    return lat_n, lon_n


def same_grid(ds, lat, lon, path):
    """The latitude, longitude of dataset ds must be the grid lat, lon
    (check_grid's), in the same order, so its fields line up point by point."""
    slat, slon = check_grid(ds['latitude'][:].data, ds['longitude'][:].data)
    if slat.shape != lat.shape or slon.shape != lon.shape \
            or np.abs(slat - lat).max() > 1e-4 or np.abs(slon - lon).max() > 1e-4:
        raise ValueError(f'{path} is not on the grid of the 3D file '
                         f'({slat.size}x{slon.size} from {slat[0]:g}, {slon[0]:g} vs '
                         f'{lat.size}x{lon.size} from {lat[0]:g}, {lon[0]:g})')


def level_last(a):
    """[nlev, nlat, nlon] -> contiguous float32 [nlat, nlon, nlev]"""
    return np.ascontiguousarray(np.moveaxis(np.asarray(a, dtype=np.float32), 0, -1))


def read_var(ds, name, it=0, allow_missing=False):
    """Read a variable at time index it as float64; masked -> NaN."""
    v = ds[name]
    v.set_auto_maskandscale(True)
    if v.dimensions and v.dimensions[0] in ('time', 'valid_time'):
        a = v[it]
    else:
        a = v[:]
    a = np.ma.filled(np.ma.asarray(a).astype(np.float64), np.nan)
    if not allow_missing and np.isnan(a).any():
        raise ValueError(f'missing values in {name}')
    return a


def time_index(ds, hour, date=None):
    """Index of the record at the requested hour (and date, if given), from
    the decoded time coordinate. A file holding one record must still be at
    the requested time, so a mislabeled IC cannot slip through."""
    tname = 'time' if 'time' in ds.variables else 'valid_time'
    t = ds[tname]
    times = nc.num2date(np.atleast_1d(t[:]), t.units, getattr(t, 'calendar', 'standard'))
    hit = [i for i, x in enumerate(times)
           if x.hour == int(hour) and x.minute == 0
           and (date is None or f'{x.year:04d}-{x.month:02d}-{x.day:02d}' == date)]
    if len(hit) != 1:
        want = f'{date} ' if date else ''
        have = ', '.join(f'{x:%Y-%m-%d %H:%M}' for x in times[:8])
        raise ValueError(f'{want}{int(hour):02d}Z not found in {ds.filepath()} (has {have})')
    return hit[0]


# --------------------------------------------------------------------------------------------------
# Pressure-level and hybrid-level helpers
def fill_below_ground(f, p, name):
    """Fill missing values below the lowest valid level of each column
    (pressure-level data that mask underground levels, e.g. MERRA-2):
    T by the standard lapse rate in pressure, other fields held constant.
    f: [nlev, nlat, nlon] top->bottom; p: [nlev] Pa."""
    valid = np.isfinite(f)
    if valid.all():
        return f
    if not valid[0].all():
        raise ValueError(f'{name}: missing values at the top level')
    out = f.copy()
    for k in range(1, f.shape[0]):
        miss = ~np.isfinite(out[k])
        if not miss.any():
            continue
        if name == 't':
            out[k][miss] = out[k - 1][miss] * (p[k] / p[k - 1]) ** (RD * GAMMA_STD / G)
        else:
            out[k][miss] = out[k - 1][miss]
    return out


def fit_hybrid(pk, ps):
    """Fit p = a + b*ps per level from many columns: pk [nlev, ncol], ps [ncol].
    Exact for hybrid sigma-pressure data; the residual is checked."""
    A = np.vstack([np.ones_like(ps), ps]).T
    coef, *_ = np.linalg.lstsq(A, pk.T, rcond=None)
    a, b = coef[0], coef[1]
    res = np.abs(pk - (a[:, None] + b[:, None] * ps[None, :])).max()
    if res > 0.5:                                     # Pa (float32 data)
        raise ValueError(f'levels are not hybrid sigma-pressure (residual {res:.2f} Pa)')
    b[np.abs(b) < 1e-7] = 0.0
    return a, b
