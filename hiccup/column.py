"""
Column physics: rebuild the source column at each target node, move it onto
the model surface (hiccup.surface), remap it to the target hybrid levels and
adjust the state. Parallel over target columns (numba prange).
"""
import math

import numpy as np
from numba import njit, prange

from hiccup.constants import G, QV_MIN, qsat_liq
from hiccup.surface import (source_full_levels, source_interfaces, source_geopotential,
                            surface_pressure, temperature_profile, wind_lookup_pressure,
                            interp_lnp_any)


# --------------------------------------------------------------------------------------------------
# Mass-conserving vertical remap
@njit(cache=True)
def remap_plm(e, q, m, pt, out):
    """Mass-conserving remap of layer means q[0:m] on source interfaces
    e[0:m+1] (pressure, increasing downward) to target interfaces pt.
    Piecewise-linear reconstruction with slopes limited so each layer's edge
    values stay within the range of its neighbours' means: conserves the
    column integral, adds no new extrema, keeps non-negative fields
    non-negative. Target interfaces must lie within [e[0], e[m]]."""
    s = np.zeros(m)
    for i in range(1, m - 1):
        pcm = 0.5 * (e[i - 1] + e[i])
        pcp = 0.5 * (e[i + 1] + e[i + 2])
        dp = e[i + 1] - e[i]
        if pcp <= pcm or dp <= 0.0:
            continue
        sl = (q[i + 1] - q[i - 1]) / (pcp - pcm)
        qmax = max(max(q[i - 1], q[i]), q[i + 1])
        qmin = min(min(q[i - 1], q[i]), q[i + 1])
        lim = min(qmax - q[i], q[i] - qmin)
        if 0.5 * dp * abs(sl) > lim:
            sl = math.copysign(2.0 * lim / dp, sl)
        s[i] = sl
    C = np.empty(m + 1)
    C[0] = 0.0
    for i in range(m):
        C[i + 1] = C[i] + q[i] * (e[i + 1] - e[i])
    nt = pt.size - 1
    i = 0
    cprev = 0.0
    for kt in range(nt + 1):
        p = pt[kt]
        if p <= e[0]:
            cum = q[0] * (p - e[0])
        elif p >= e[m]:
            cum = C[m] + q[m - 1] * (p - e[m])
        else:
            while e[i + 1] < p:
                i += 1
            pc = 0.5 * (e[i] + e[i + 1])
            cum = (C[i] + q[i] * (p - e[i])
                   + 0.5 * s[i] * ((p - pc) ** 2 - (e[i] - pc) ** 2))
        if kt > 0:
            out[kt - 1] = (cum - cprev) / (pt[kt] - pt[kt - 1])
        cprev = cum


# --------------------------------------------------------------------------------------------------
# Per-column pipeline
@njit(parallel=True, cache=True)
def column_kernel(is_ml, a_full, b_full, a_half, b_half,
                  ps_e, zs_e, phis_m, T_s, q_s, u_s, v_s, trc_s,
                  hyam, hybm, hyai, hybi, P0, wind_tf_depth,
                  T_o, q_o, u_o, v_o, trc_o, ps_o, diag):
    """Per target column:
      - source column, its geopotential and the surface pressure on the model
        surface: surface-adjust v1 steps 1 to 4 (hiccup.surface)
      - remap to target levels p = hyam*P0 + hybm*ps_m:
          T linear in ln p, following the step 4 lapse rate below the source
          surface (step 5);
          u, v linear in ln p at terrain-following lookup pressures (step 6);
          q and tracers by mass-conserving PLM remap, constant below the
          source surface
      - remove supersaturation with respect to liquid (EAMxx's formula; ice
        supersaturation up to liquid saturation is allowed, as in P3), floor
        q at QV_MIN, clip tracers at 0
    diag[:,0] = source minus model surface height [m] (>0: model surface lower)
    diag[:,1] = water vapour removed by the supersaturation limit [kg/m2]
    diag[:,2] = number of source levels used
    """
    ncol = ps_e.size
    nsrc = a_full.size
    ntr = trc_s.shape[0]
    nt = hyam.size
    for c in prange(ncol):
        ps = ps_e[c]
        zs = zs_e[c]
        phm = phis_m[c]

        # source column (levels above the source surface) and its interfaces,
        # with one spare interface for the extension below the source surface
        p = np.empty(nsrc)
        n = source_full_levels(a_full, b_full, ps, p)
        e = np.empty(n + 2)
        source_interfaces(is_ml, a_half, b_half, p, n, ps, e)
        phi = np.empty(n)
        TvS, TS = source_geopotential(p, n, T_s[c], q_s[c], ps, zs, phi)

        # surface pressure on the model topography
        psm, rgam = surface_pressure(p, phi, n, ps, zs, phm, TvS)
        ps_o[c] = psm

        # target levels
        pm = np.empty(nt)
        pi = np.empty(nt + 1)
        for k in range(nt):
            pm[k] = hyam[k] * P0 + hybm[k] * psm
        for k in range(nt + 1):
            pi[k] = hyai[k] * P0 + hybi[k] * psm

        # temperature
        temperature_profile(p, n, T_s[c], ps, TS, rgam, pm, T_o[c])

        # winds: nodes are the source levels only, so below the lowest level
        # the lookup takes the bottom value
        plook = np.empty(nt)
        wind_lookup_pressure(pm, psm, ps, wind_tf_depth, plook)
        interp_lnp_any(p, u_s[c], n, plook, u_o[c])
        interp_lnp_any(p, v_s[c], n, plook, v_o[c])

        # mass-conserving remap of q and tracers
        tmp = np.empty(nt)
        m = n
        if psm > ps:                  # extend below the source surface
            e[n + 1] = psm
            m = n + 1
        qq = np.empty(m)
        for k in range(n):
            qq[k] = q_s[c, k]
        if m > n:
            qq[n] = q_s[c, n - 1]
        remap_plm(e, qq, m, pi, tmp)
        removed = 0.0
        for k in range(nt):
            qv = tmp[k]
            qs = qsat_liq(T_o[c, k], pm[k])
            if qv > qs:
                removed += (qv - qs) * (pi[k + 1] - pi[k]) / G
                qv = qs
            q_o[c, k] = max(qv, QV_MIN)
        for t in range(ntr):
            for k in range(n):
                qq[k] = trc_s[t, c, k]
            if m > n:
                qq[n] = trc_s[t, c, n - 1]
            remap_plm(e, qq, m, pi, tmp)
            for k in range(nt):
                trc_o[t, c, k] = max(tmp[k], 0.0)

        diag[c, 0] = (zs - phm) / G
        diag[c, 1] = removed
        diag[c, 2] = n


# --------------------------------------------------------------------------------------------------
# Other fields of an IC source
@njit(parallel=True, cache=True)
def interp_state(a_s, b_s, ps_s, f, a_t, b_t, ps_t, nonneg, out):
    """Fields carried over from an IC source that are not tracers on full
    levels: linear in ln p from source pressures a_s + b_s*ps_s to target
    pressures a_t + b_t*ps_t, end values beyond the source levels; clipped at
    0 if nonneg. Used for every field on interfaces and for non-tracer fields
    on full levels."""
    ncol = ps_s.size
    ns = a_s.size
    nt = a_t.size
    for c in prange(ncol):
        pn = np.empty(ns)
        pt = np.empty(nt)
        for k in range(ns):
            pn[k] = max(a_s[k] + b_s[k] * ps_s[c], 1.0e-3)   # model top interface can be 0
        for k in range(nt):
            pt[k] = max(a_t[k] + b_t[k] * ps_t[c], 1.0e-3)
        interp_lnp_any(pn, f[c], ns, pt, out[c])
        if nonneg:
            for k in range(nt):
                out[c, k] = max(out[c, k], 0.0)
