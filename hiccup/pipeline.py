"""
One block of target columns, from a source in memory to generic output
fields: horizontal interpolation (hiccup.horiz), then the column pipeline
(hiccup.column). No file I/O happens here, so a script can call
process_chunk on any Source it has built.
"""
import netCDF4 as nc
import numpy as np

from hiccup import column, horiz, unstructured
from hiccup.constants import P0_DEFAULT
from hiccup.sources import FIELDS, SNOW, read_source

# source tracer -> generic output name, in the order column_kernel takes them
TRACERS = [('clwc', 'qc'), ('ciwc', 'qi'), ('o3', 'o3')]


# --------------------------------------------------------------------------------------------------
# Inputs
def load_source(kind, atm, sfc, ab, hour, snow_to_ice=True, log=print, date=None):
    """Read a source and check it has every field; add snow to cloud ice if asked."""
    fields = FIELDS + ([SNOW] if snow_to_ice else [])
    src = read_source(kind, atm, sfc, ab, fields, hour, date)
    missing = [f for f in FIELDS if f not in src.f3d]
    if missing:
        raise ValueError(f'missing source fields: {missing}')
    if snow_to_ice:
        if SNOW in src.f3d:
            src.f3d['ciwc'] = src.f3d['ciwc'] + src.f3d.pop(SNOW)
        else:
            log('note: no cswc in source; qi is cloud ice only')
    return src


def load_vert(path):
    """Target hybrid coefficients from a vertical grid file: hyam, hybm, hyai,
    hybi, P0, and for the output file lev, ilev and the coefficients' long
    names."""
    with nc.Dataset(path) as v:
        vert = {k: np.asarray(v[k][:], np.float64) for k in ['hyam', 'hybm', 'hyai', 'hybi']}
        vert['P0'] = float(v['P0'][...]) if 'P0' in v.variables else P0_DEFAULT
        vert['lev'] = (np.asarray(v['lev'][:], np.float64) if 'lev' in v.variables
                       else 1000.0 * (vert['hyam'] + vert['hybm']))
        vert['ilev'] = (np.asarray(v['ilev'][:], np.float64) if 'ilev' in v.variables
                        else 1000.0 * (vert['hyai'] + vert['hybi']))
        vert['names'] = {k: (v[k].long_name if 'long_name' in v[k].ncattrs() else k)
                         for k in ['hyam', 'hybm', 'hyai', 'hybi']}
    return vert


def vert_from_half(ah, bh, P0=P0_DEFAULT):
    """Target levels equal to a source's hybrid levels, from its interface a
    [Pa] and b (top to bottom); full levels are the interface means, as the
    model-level readers take them."""
    ah, bh = np.asarray(ah, np.float64), np.asarray(bh, np.float64)
    vert = dict(hyai=ah / P0, hybi=bh.copy(), hyam=0.5 * (ah[:-1] + ah[1:]) / P0,
                hybm=0.5 * (bh[:-1] + bh[1:]), P0=float(P0))
    vert['lev'] = 1000.0 * (vert['hyam'] + vert['hybm'])
    vert['ilev'] = 1000.0 * (vert['hyai'] + vert['hybi'])
    vert['names'] = {k: k for k in ['hyam', 'hybm', 'hyai', 'hybi']}
    return vert


def target_vert(cfg):
    """Target levels of a run: the vertical grid file, or with vert 'same'
    the source's own hybrid levels."""
    if cfg['vert'] != 'same':
        return load_vert(cfg['vert'])
    kind = cfg['source']
    if kind == 'ic':
        with nc.Dataset(cfg['atm']) as d:
            P0 = float(d['P0'][...]) if 'P0' in d.variables else P0_DEFAULT
            vert = {k: np.asarray(d[k][:], np.float64) for k in ['hyam', 'hybm', 'hyai', 'hybi']}
            vert['P0'] = P0
            vert['lev'] = (np.asarray(d['lev'][:], np.float64) if 'lev' in d.variables
                           else 1000.0 * (vert['hyam'] + vert['hybm']))
            vert['ilev'] = (np.asarray(d['ilev'][:], np.float64) if 'ilev' in d.variables
                            else 1000.0 * (vert['hyai'] + vert['hybi']))
            vert['names'] = {k: k for k in ['hyam', 'hybm', 'hyai', 'hybi']}
        return vert
    if kind in ('era5-ml', 'ifs-ml'):
        ab = np.loadtxt(cfg['ab'])
        return vert_from_half(ab[:, 0], ab[:, 1])
    if kind == 'merra2-ml':
        src = read_source(kind, cfg['atm'], None, None, [], cfg['hour'], cfg['date'])
        vert = vert_from_half(src.a_half, src.b_half)
        vert['hyam'], vert['hybm'] = src.a_full / P0_DEFAULT, src.b_full.copy()
        vert['lev'] = 1000.0 * (vert['hyam'] + vert['hybm'])
        return vert
    raise ValueError(f'--vert same needs a source on hybrid levels, not {kind}')


# --------------------------------------------------------------------------------------------------
# Processing
def process_chunk(src, vert, lat, lon, phis, cubic=True, wind_tf_depth=15000.0):
    """Interpolate src to target columns (lat, lon [deg], phis [m2/s2]) and
    remap to the levels in vert. Returns (out, diag, ps_src): out holds the
    generic fields t, u, v, qv, qc, qi, o3 [ncol, nlev] and ps [ncol]; diag
    is column_kernel's [ncol, 3] diagnostics; ps_src is the interpolated
    source surface pressure."""
    jj, ii, wy, wx = horiz.horiz_stencil(lat, lon, float(src.lat[0]), float(src.lat[1] - src.lat[0]),
                                         src.lat.size, float(src.lon[0]),
                                         float(src.lon[1] - src.lon[0]), src.lon.size, cubic)
    n = lat.size
    nsrc = src.a_full.size

    def scalar(f, clip):
        out = np.empty((n, f.shape[2]))
        horiz.interp_scalar(f, jj, ii, wy, wx, clip, out)
        return out

    ps_src = np.exp(scalar(src.lnps, False)[:, 0])
    zs_src = scalar(src.zs, False)[:, 0]
    T_s = scalar(src.f3d['t'], False)
    q_s = scalar(src.f3d['q'], True)
    u_s = np.empty((n, nsrc))
    v_s = np.empty((n, nsrc))
    horiz.interp_wind(src.f3d['u'], src.f3d['v'], src.lat.astype(np.float64),
                      src.lon.astype(np.float64), lat, lon, jj, ii, wy, wx, u_s, v_s)
    trc_s = np.empty((len(TRACERS), n, nsrc))
    for k, (f, _) in enumerate(TRACERS):
        horiz.interp_scalar(src.f3d[f], jj, ii, wy, wx, True, trc_s[k])

    return column_step(src.is_ml, src.a_full, src.b_full, src.a_half, src.b_half, ps_src, zs_src,
                       phis, T_s, q_s, u_s, v_s, trc_s, vert, wind_tf_depth)


def column_step(is_ml, a_full, b_full, a_half, b_half, ps_src, zs_src, phis, T_s, q_s, u_s, v_s,
                trc_s, vert, wind_tf_depth=15000.0):
    """The column pipeline on source columns already at the target nodes:
    surface adjustment, vertical remap, state adjustment. trc_s holds the
    tracers [ntr, ncol, nsrc], the first three in TRACERS order. Returns
    (out, diag, ps_src) as process_chunk does; tracers past the first three
    are in out['tracers'] [ntr-3, ncol, nlev]."""
    n = ps_src.size
    nt = vert['hyam'].size
    T_o = np.empty((n, nt))
    q_o = np.empty((n, nt))
    u_o = np.empty((n, nt))
    v_o = np.empty((n, nt))
    trc_o = np.empty((trc_s.shape[0], n, nt))
    ps_o = np.empty(n)
    diag = np.empty((n, 3))
    column.column_kernel(is_ml, a_full, b_full, a_half, b_half,
                         ps_src, zs_src, phis, T_s, q_s, u_s, v_s, trc_s,
                         vert['hyam'], vert['hybm'], vert['hyai'], vert['hybi'], vert['P0'],
                         wind_tf_depth, T_o, q_o, u_o, v_o, trc_o, ps_o, diag)
    out = {'t': T_o, 'u': u_o, 'v': v_o, 'qv': q_o, 'ps': ps_o}
    for k, (_, name) in enumerate(TRACERS):
        out[name] = trc_o[k]
    if trc_o.shape[0] > len(TRACERS):
        out['tracers'] = trc_o[len(TRACERS):]
    return out, diag, ps_src


# --------------------------------------------------------------------------------------------------
# IC columns
def process_ic_columns(ic, cols, vert, phis, wind_tf_depth=15000.0):
    """Remap columns read from an IC file (hiccup.sources.ic.ICColumns.read)
    that already sit at the target nodes. Returns (out, diag, ps_src) with the
    generic fields, plus the IC's extra fields by name: tracers through the
    mass-conserving remap with the core tracers, the rest linear in ln p
    (end values beyond the source levels)."""
    tracers = [e for e in ic.extras if e[2] == 'tracer' and e[1] == 'lev']
    trc_s = np.stack([cols[f] for f in ('qc', 'qi', 'o3')] + [cols[e[0]] for e in tracers])
    c = {k: np.ascontiguousarray(cols[k]) for k in ('t', 'qv', 'u', 'v')}
    out, diag, ps_src = column_step(True, ic.a_full, ic.b_full, ic.a_half, ic.b_half,
                                    cols['ps'], cols['phis'], phis, c['t'], c['qv'], c['u'],
                                    c['v'], np.ascontiguousarray(trc_s), vert, wind_tf_depth)
    for k, e in enumerate(tracers):
        out[e[0]] = out['tracers'][k]
    out.pop('tracers', None)
    for name, levdim, kind, *_ in ic.extras:
        if name in out:
            continue
        if levdim == 'lev':
            a_s, b_s, a_t, b_t = ic.a_full, ic.b_full, vert['hyam'] * vert['P0'], vert['hybm']
        else:
            a_s, b_s, a_t, b_t = ic.a_half, ic.b_half, vert['hyai'] * vert['P0'], vert['hybi']
        res = np.empty((cols['ps'].size, a_t.size))
        column.interp_state(a_s, b_s, cols['ps'], np.ascontiguousarray(cols[name]), a_t, b_t,
                            out['ps'], kind == 'tracer', res)
        out[name] = res
    return out, diag, ps_src


def interp_ic_columns(ic, src, ptr, col, w, lat, lon):
    """Source IC columns src (hiccup.sources.ic.ICColumns.read_index, rows
    indexed by col) at target columns lat, lon [deg], with CSR weights from
    hiccup.unstructured. Returns a dict shaped like ICColumns.read: tracers
    and the extra tracers limited to the range of their source nodes, winds
    as vectors, ps through ln ps, the rest plain."""
    n = ptr.size - 1

    def scalar(f, clip):
        f = np.ascontiguousarray(f.reshape(f.shape[0], -1))
        out = np.empty((n, f.shape[1]))
        unstructured.apply_scalar(f, ptr, col, w, clip, out)
        return out

    tracers = {'qv', 'qc', 'qi', 'o3'} | {e[0] for e in ic.extras if e[2] == 'tracer'}
    cols = {'ps': np.exp(scalar(np.log(src['ps']), False)[:, 0]),
            'phis': scalar(src['phis'], False)[:, 0]}
    cols['u'], cols['v'] = np.empty((n, src['u'].shape[1])), np.empty((n, src['v'].shape[1]))
    unstructured.apply_wind(src['u'], src['v'], src['lat'], src['lon'], ptr, col, w, lat, lon,
                            cols['u'], cols['v'])
    for k in ['t', 'qv', 'qc', 'qi', 'o3'] + [e[0] for e in ic.extras]:
        cols[k] = scalar(src[k], k in tracers)
    return cols


def process_ic_remap(ic, remap, vert, lat, lon, phis, wind_tf_depth=15000.0, budget=8_000_000,
                     log=None, reader=None):
    """IC columns remapped horizontally to target columns lat, lon [deg] with
    surface phis, then through the column pipeline (process_ic_columns).
    remap is a hiccup.unstructured.Remap over the IC's grid and the target
    grid. Targets go in blocks of about budget (target, source) pairs, and
    each block takes the source columns it needs from reader (default
    ic.read_index; hiccup ic passes ICCache.gather). Returns (out, diag,
    ps_src) as process_ic_columns does."""
    reader = ic.read_index if reader is None else reader
    outs, diags, pss = [], [], []
    for a, b, ptr, col, w, ncoarse in remap.blocks(lat, lon, budget):
        uniq, loc = np.unique(col, return_inverse=True)
        src = reader(uniq)
        cols = interp_ic_columns(ic, src, ptr, loc.astype(np.int64), w, lat[a:b], lon[a:b])
        del src
        o, d, p = process_ic_columns(ic, cols, vert, phis[a:b], wind_tf_depth)
        outs.append(o)
        diags.append(d)
        pss.append(p)
        if log is not None:
            log(f'  targets {a}:{b}: {uniq.size} source columns, {ncoarse} by Gaussian average')
    if len(outs) == 1:
        return outs[0], diags[0], pss[0]
    out = {k: np.concatenate([o[k] for o in outs]) for k in outs[0]}
    return out, np.concatenate(diags), np.concatenate(pss)
