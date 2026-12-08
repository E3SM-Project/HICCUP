"""
Helpers shared by the source readers.
"""
import numpy as np

from hiccup.constants import G, GAMMA_STD, RD


# --------------------------------------------------------------------------------------------------
# Grid and record checks
def check_grid(lat, lon):
    """Regular global lat-lon: uniform spacing, latitudes from pole to pole
    (either direction), longitudes covering 360 degrees."""
    dlat, dlon = np.diff(lat), np.diff(lon)
    if not (np.allclose(dlat, dlat[0]) and np.isclose(abs(lat[0]), 90) and np.isclose(lat[0], -lat[-1])):
        raise ValueError('latitudes must be uniform from pole to pole')
    if not (np.allclose(dlon, dlon[0]) and dlon[0] > 0 and np.isclose(dlon[0] * lon.size, 360)):
        raise ValueError('longitudes must be uniform, increasing and global')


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


def time_index(ds, hour):
    """Index of the record at the requested hour (files holding one day)."""
    tname = 'time' if 'time' in ds.variables else 'valid_time'
    t = ds[tname]
    if t.size == 1:
        return 0
    units = t.units.split()[0]
    vals = np.asarray(t[:], np.float64) * {'minutes': 1 / 60, 'hours': 1, 'seconds': 1 / 3600}[units]
    hit = np.where(np.isclose(vals % 24, hour))[0]
    if hit.size != 1:
        raise ValueError(f'hour {hour} not found in {ds.filepath()}')
    return int(hit[0])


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
