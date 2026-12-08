"""
One block of target columns, from a source in memory to generic output
fields: horizontal interpolation (hiccup.horiz), then the column pipeline
(hiccup.column). No file I/O happens here, so a script can call
process_chunk on any Source it has built.
"""
import netCDF4 as nc
import numpy as np

from hiccup import column, horiz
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
    """Target hybrid coefficients from a vertical grid file."""
    with nc.Dataset(path) as v:
        vert = {k: np.asarray(v[k][:], np.float64) for k in ['hyam', 'hybm', 'hyai', 'hybi']}
        vert['P0'] = float(v['P0'][...]) if 'P0' in v.variables else P0_DEFAULT
    return vert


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

    nt = vert['hyam'].size
    T_o = np.empty((n, nt))
    q_o = np.empty((n, nt))
    u_o = np.empty((n, nt))
    v_o = np.empty((n, nt))
    trc_o = np.empty((len(TRACERS), n, nt))
    ps_o = np.empty(n)
    diag = np.empty((n, 3))
    column.column_kernel(src.is_ml, src.a_full, src.b_full, src.a_half, src.b_half,
                         ps_src, zs_src, phis, T_s, q_s, u_s, v_s, trc_s,
                         vert['hyam'], vert['hybm'], vert['hyai'], vert['hybi'], vert['P0'],
                         wind_tf_depth, T_o, q_o, u_o, v_o, trc_o, ps_o, diag)
    out = {'t': T_o, 'u': u_o, 'v': v_o, 'qv': q_o, 'ps': ps_o}
    for k, (_, name) in enumerate(TRACERS):
        out[name] = trc_o[k]
    return out, diag, ps_src
