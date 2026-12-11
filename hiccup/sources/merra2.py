"""
MERRA-2 sources: inst3_3d_asm_Nv (72 model levels) and inst3_3d_asm_Np (42
pressure levels).
"""
import netCDF4 as nc
import numpy as np

from hiccup.sources.common import (check_grid, fill_below_ground, fit_hybrid, level_last,
                                   read_var, time_index)
from hiccup.sources.source import Source

# --------------------------------------------------------------------------------------------------
# Variable names
MERRA2_NAMES = {'t': 'T', 'q': 'QV', 'u': 'U', 'v': 'V', 'clwc': 'QL', 'ciwc': 'QI', 'o3': 'O3'}


# --------------------------------------------------------------------------------------------------
# Model levels
def read_merra2_ml(atm_file, fields, hour, date=None):
    """MERRA-2 inst3_3d_asm_Nv: 72 hybrid levels (level 1 = top). DELP and
    PS give the level pressures; a and b are fitted from them (and from PL
    for full levels) rather than typed in."""
    with nc.Dataset(atm_file) as a:
        lat, lon = a['lat'][:].data, a['lon'][:].data
        lat, lon = check_grid(lat, lon)
        it = time_index(a, hour, date)
        ps = read_var(a, 'PS', it)
        delp = read_var(a, 'DELP', it)
        ptop = ps - delp.sum(0)
        if np.ptp(ptop) > 0.5:
            raise ValueError(f'model top pressure varies ({ptop.min():.2f}..{ptop.max():.2f} Pa)')
        ph = float(ptop.mean()) + np.concatenate([np.zeros((1,) + ps.shape), np.cumsum(delp, 0)])
        rng = np.random.default_rng(0)
        sel = rng.choice(ps.size, min(20000, ps.size), replace=False)
        psf = ps.ravel()[sel]
        ah, bh = fit_hybrid(ph.reshape(ph.shape[0], -1)[:, sel], psf)
        if 'PL' in a.variables:
            af, bf = fit_hybrid(read_var(a, 'PL', it).reshape(delp.shape[0], -1)[:, sel], psf)
        else:
            af, bf = 0.5 * (ah[:-1] + ah[1:]), 0.5 * (bh[:-1] + bh[1:])
        src = Source(lat=lat, lon=lon, is_ml=True, a_full=af, b_full=bf, a_half=ah, b_half=bh,
                     lnps=np.log(ps)[:, :, None].astype(np.float32),
                     zs=read_var(a, 'PHIS', it)[:, :, None].astype(np.float32),
                     files=[atm_file])
        for f in fields:
            if f in MERRA2_NAMES and MERRA2_NAMES[f] in a.variables:
                src.f3d[f] = level_last(read_var(a, MERRA2_NAMES[f], it))
        return src


# --------------------------------------------------------------------------------------------------
# Pressure levels
def read_merra2_pl(atm_file, fields, hour, date=None):
    """MERRA-2 inst3_3d_asm_Np: 42 pressure levels; underground levels are
    missing and are filled below the lowest valid level (_fill_below_ground)."""
    with nc.Dataset(atm_file) as a:
        lat, lon = a['lat'][:].data, a['lon'][:].data
        lat, lon = check_grid(lat, lon)
        it = time_index(a, hour, date)
        plev = a['lev'][:].data * 100.0
        order = np.argsort(plev)
        plev = plev[order]
        src = Source(lat=lat, lon=lon, is_ml=False,
                     a_full=plev, b_full=np.zeros_like(plev),
                     a_half=np.zeros(plev.size + 1), b_half=np.zeros(plev.size + 1),
                     lnps=np.log(read_var(a, 'PS', it))[:, :, None].astype(np.float32),
                     zs=read_var(a, 'PHIS', it)[:, :, None].astype(np.float32),
                     files=[atm_file])
        for f in fields:
            if f in MERRA2_NAMES and MERRA2_NAMES[f] in a.variables:
                x = read_var(a, MERRA2_NAMES[f], it, allow_missing=True)[order]
                src.f3d[f] = level_last(fill_below_ground(x, plev, f))
        return src
