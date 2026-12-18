"""
Sampled validation of an IC file: completeness, finite values, ranges,
positivity, saturation, agreement with the topography file, and hydrostatic
consistency (500 hPa height recomputed from ps, T, qv and PHIS_d against the
analysed 500 hPa height of the source, averaged like the IC where an IC to IC
run averaged onto a coarser grid).
"""
import json
import os

import netCDF4 as nc
import numpy as np

from hiccup import horiz, unstructured
from hiccup.constants import G, RD, ZVIR, qsat_liq
from hiccup.grid import TargetGrid
from hiccup.sources.common import check_grid, time_index
from hiccup.sources.ic import ICColumns
from hiccup.targets import get_target
from hiccup.writer import ColumnWriter


PAIRS = 8_000_000      # (target, source) pairs averaged at a time


# --------------------------------------------------------------------------------------------------
# Hydrostatic check
def recomputed_z500(d, pi):
    """500 hPa height [m] of the sampled columns, from ps, T, qv and phis."""
    Tv = d['t'] * (1 + ZVIR * d['qv'])
    phi_i = np.empty(pi.shape)
    phi_i[:, -1] = d['phis']
    for k in range(Tv.shape[1] - 1, -1, -1):
        phi_i[:, k] = phi_i[:, k + 1] + RD * Tv[:, k] * np.log(pi[:, k + 1] / pi[:, k])
    lnp = np.log(pi)
    return np.array([np.interp(np.log(5e4), lnp[c], phi_i[c]) for c in range(pi.shape[0])]) / G


def analysed_z500(ref_pl, lat, lon, hour, date=None):
    """Analysed 500 hPa height [m], bilinear at lat, lon [deg]. ref_pl:
    pressure-level file with ERA5 z (geopotential) or MERRA-2 H (height)."""
    return interp_z500(load_z500(ref_pl, hour, date), lat, lon)


def load_z500(ref_pl, hour, date=None):
    """(z500 [m] on the lat-lon grid, lat, lon) from a pressure-level file."""
    with nc.Dataset(ref_pl) as e:
        levname = 'pressure_level' if 'pressure_level' in e.variables else 'lev'
        latname = 'latitude' if 'latitude' in e.variables else 'lat'
        lonname = 'longitude' if 'longitude' in e.variables else 'lon'
        k500 = int(np.where(np.isclose(e[levname][:], 500))[0][0])
        it = time_index(e, hour, date)
        zname = 'z' if 'z' in e.variables else 'H'
        zf = np.ma.filled(np.ma.asarray(e[zname][it, k500]).astype(np.float64), np.nan)
        if zname == 'z':
            zf /= G                                       # geopotential -> height
        elat, elon = check_grid(e[latname][:].data, e[lonname][:].data)
    return zf, elat, elon


def interp_z500(z, lat, lon):
    """Bilinear interpolation of load_z500's field z to lat, lon [deg]."""
    zf, elat, elon = z
    jj, ii, wy, wx = horiz.horiz_stencil(lat, lon, float(elat[0]), float(elat[1] - elat[0]),
                                         elat.size, float(elon[0]), float(elon[1] - elon[0]),
                                         elon.size, False)
    ze = np.empty((lat.size, 1))
    horiz.interp_scalar(np.ascontiguousarray(zf[:, :, None].astype(np.float32)), jj, ii, wy, wx,
                        False, ze)
    return ze[:, 0]


def averaged_z500(cfg, lat, lon, ze):
    """Analysed 500 hPa height as an IC to IC run would have remapped it. Where
    the run took a Gaussian average of the source columns (a target coarser
    than the source), the IC holds an area mean, and a point value of the
    analysis differs from it by the detail that was averaged out (tens of m on
    ne4). There the analysis is taken at the source columns and averaged with
    the run's own weights. Other columns keep the point value ze. Returns
    (z500, number of averaged columns)."""
    ic = ICColumns(cfg['atm'], cfg.get('src_topo'))
    slat, slon = ic.coords()
    ic.close()
    grid = TargetGrid(cfg)
    tlat, tlon = grid.coords()
    grid.close()
    r = unstructured.Remap(slat, slon, tlat, tlon)
    h_s, h_t = r.spacing(unstructured.to_xyz(lat, lon))
    k = np.flatnonzero(h_t > unstructured.COARSE_RATIO * h_s)
    ze = ze.copy()
    zref = load_z500(cfg['ref'], cfg['hour'], cfg['date']) if k.size else None
    for a, b, ptr, col, w, _ in r.blocks(lat[k], lon[k], PAIRS):
        src, inv = np.unique(col, return_inverse=True)
        z = interp_z500(zref, slat[src], slon[src])
        ze[k[a:b]] = np.add.reduceat(w * z[inv], ptr[:-1])
    return ze, k.size


# --------------------------------------------------------------------------------------------------
# Check
def run_check(out, nsample=20000, ref_pl=None):
    """Check sampled columns of out. Returns (ok, report lines)."""
    lines = []
    with nc.Dataset(out) as o:
        cfg = json.loads(o.hiccup_config)
    target = get_target(cfg['target'], cfg['snow_to_ice'])
    names = target.names
    w = ColumnWriter(out, readonly=True)
    flags = np.array(w.read_flags('chunk_done'), bool)
    chunk = cfg['chunk']
    lines.append(f'chunks: {flags.sum()}/{flags.size} done')
    ok = bool(flags.all())
    if not ok:
        lines.append(f'  FAIL: missing chunks (first 10): {list(np.where(~flags)[0][:10])}')
    o = nc.Dataset(out)
    ncol = len(o.dimensions['ncol'])
    rng = np.random.default_rng(0)
    idx = np.sort(rng.choice(ncol, min(nsample, ncol), replace=False))
    idx = idx[flags[idx // chunk]]
    if idx.size == 0:
        lines.append('no finished columns to sample')
        o.close()
        w.close()
        return False, lines
    # one direct read per sampled column; going through the library costs
    # minutes on a parallel file system
    get = lambda n: np.asarray(w.read_columns(n, idx), np.float64)
    keys = ['t', 'u', 'v', 'qv', 'qc', 'qi', 'o3', 'ps', 'phis']
    d = {k: get(names[k]) for k in keys}
    d['lat'], d['lon'] = get('lat'), get('lon')
    lines.append(f'{idx.size} sampled columns')
    for k in keys[:-1]:
        x = d[k]
        fin = bool(np.isfinite(x).all())
        ok &= fin
        lines.append(f'  {names[k]:22s} min {np.nanmin(x):12.5g} max {np.nanmax(x):12.5g} finite {fin}')
    for k in ['t', 'ps']:
        if not (d[k] > 0).all():
            ok = False
            lines.append(f'  FAIL: nonpositive {names[k]}')
    for k in ['qv', 'qc', 'qi', 'o3']:
        if (d[k] < 0).any():
            ok = False
            lines.append(f'  FAIL: negative {names[k]}')
    # fields carried over from an IC source: finite values
    core = set(names.values()) | {'lat', 'lon'}
    extras = [n for n, v in o.variables.items() if n not in core and 'ncol' in v.dimensions
              and ({'lev', 'ilev'} & set(v.dimensions))]
    for n in extras:
        x = get(n)
        fin = bool(np.isfinite(x).all())
        ok &= fin
        lines.append(f'  {n:22s} min {np.nanmin(x):12.5g} max {np.nanmax(x):12.5g} finite {fin}')
    hyam, hybm = o['hyam'][:], o['hybm'][:]
    hyai, hybi = o['hyai'][:], o['hybi'][:]
    P0 = float(o['P0'][...])
    o.close()
    w.close()
    pm = hyam[None, :] * P0 + hybm[None, :] * d['ps'][:, None]
    pi = hyai[None, :] * P0 + hybi[None, :] * d['ps'][:, None]
    # only where T and p are usable: other points have already failed above,
    # and qsat_liq would divide by zero at T = 0
    good = np.isfinite(d['t']) & (d['t'] > 0) & np.isfinite(pm) & (pm > 0)
    qs = np.full(pm.shape, np.inf)
    qs[good] = np.vectorize(qsat_liq, otypes=[np.float64])(d['t'][good], pm[good])
    ss = int((d['qv'] > qs * (1 + 1e-5)).sum())
    lines.append(f'  supersaturated points (liquid): {ss}')
    ok &= ss == 0

    # topography consistency with the topography file
    grid = TargetGrid(cfg)
    phis_t, lat_t = grid.phis(idx), grid.coords(idx)[0]
    grid.close()
    dphis, dlat = np.abs(d['phis'] - phis_t).max(), np.abs(d['lat'] - lat_t).max()
    lines.append(f'  max |phis - PHIS_d| {dphis:.3g}, max |lat - lat_d| {dlat:.3g}')
    ok &= dphis == 0 and dlat == 0

    # hydrostatic check against the source's own analysed 500 hPa height, only
    # where 500 hPa is well above the surface (closer to the ground the
    # analysed z500 is itself extrapolated)
    if not ref_pl:
        lines.append('  z500: skipped (no pressure-level reference file)')
    else:
        with np.errstate(divide='ignore', invalid='ignore'):   # bad columns fail above
            ze = analysed_z500(ref_pl, d['lat'], d['lon'], cfg['hour'], cfg['date'])
            if cfg['horiz'] == 'kdtree':
                missing = [f for f in (cfg['atm'], cfg.get('src_topo'))
                           if f and not os.path.isfile(f)]
                if missing:
                    lines.append(f'  z500: {missing[0]} is gone, so the analysis is not averaged '
                                 'like the IC')
                else:
                    ze, nave = averaged_z500({**cfg, 'ref': ref_pl}, d['lat'], d['lon'], ze)
                    if nave:
                        lines.append(f'  z500: analysis averaged like the IC in {nave} columns')
            dz = recomputed_z500(d, pi) - ze
        eligible = pi[:, -1] > 7.0e4
        valid = eligible & np.isfinite(dz)
        nbad = int((eligible & ~valid).sum())
        if nbad:
            # MERRA-2 H is masked below ground, which reaches into the stencil
            # of a few columns next to the highest terrain; say how many
            lines.append(f'  z500: {nbad} columns with ps > 700 hPa have no finite reference')
        if not valid.any():
            lines.append('  z500: skipped (no sampled columns with ps > 700 hPa)' if not nbad
                         else '  z500: no finite reference value at any eligible column')
            ok &= nbad == 0
        else:
            lines.append(f'  z500 (recomputed - analysed): mean {dz[valid].mean():.2f} m, '
                         f'std {dz[valid].std():.2f} m, max |.| {np.abs(dz[valid]).max():.1f} m '
                         f'({valid.sum()} columns with ps > 700 hPa)')
            ok &= abs(dz[valid].mean()) < 5 and dz[valid].std() < 10
    lines.append('CHECK PASSED' if ok else 'CHECK FAILED')
    return bool(ok), lines
