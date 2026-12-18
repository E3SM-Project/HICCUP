"""
Standardized surface adjustment: surface-adjust v2.

Moves a source column, already interpolated to a target node, onto the model
surface geopotential (PHIS_d of the topography file). Six steps, per column:

  1. Keep the source levels above the source surface. Compute virtual
     temperature on them, and the source surface Tv_s by extrapolating from
     the lowest level at 6.5 K/km.
  2. Integrate geopotential upward from the source surface geopotential with
     the hypsometric equation, using the mean Tv of each layer.
  3. Model surface above the source surface: interpolate ln p linearly in
     geopotential between the two source levels that bracket it. No lapse rate
     is assumed, because the real column is there.
  4. Model surface below the source surface: extrapolate down from Tv_s with
     6.5 K/km, reduced so Tv never exceeds 290.5 K (Trenberth et al. 1993), or
     isothermal if Tv_s is already warmer:
         ps_m = ps * (1 + gamma*dz/Tv_s)**(g/(Rd*gamma)),  dz = (Phi_s - Phi_m)/g
  5. T below the source surface follows the same gamma from the same surface
     value, so ps and T come from one profile.
  6. Winds near the ground are looked up at a terrain-following pressure (the
     same p/ps as the target level), blending to plain pressure matching over
     the lowest wind_tf_depth (150 hPa by default), deepened to twice the
     surface pressure difference in deep valleys. wind_tf_depth = 0 gives
     plain pressure matching.

Any change to these steps must bump SURFACE_ADJUST_METHOD, which every output
file records, and update the stored answers in tests/test_surface.py. v2 is v1
with E3SM's shared constants (G, RD, RV of hiccup.constants).

The numba helpers below are what column.column_kernel calls. adjust_columns and
adjust_column apply steps 1 to 5 to plain numpy arrays, for scripts that have a
source column in memory and want ps (and T) on a new surface.
"""
import math

import numpy as np
from numba import njit, prange

from hiccup.constants import G, GAMMA_STD, P0_DEFAULT, RD, T_WARM_CAP, ZVIR

SURFACE_ADJUST_METHOD = 'surface-adjust v2'


# --------------------------------------------------------------------------------------------------
# Step 1: source column geometry
@njit(cache=True)
def source_full_levels(a_full, b_full, ps, p):
    """Full-level pressures a + b*ps above the source surface, top to bottom,
    written into p. Returns how many levels are kept. For pressure-level
    sources a_full holds the levels and b_full is zero."""
    n = 0
    for k in range(a_full.size):
        pk = a_full[k] + b_full[k] * ps
        if pk < ps:
            p[n] = pk
            n += 1
        else:
            break
    return n


@njit(cache=True)
def source_interfaces(is_ml, a_half, b_half, p, n, ps, e):
    """Interface pressures e[0:n+1] bounding the n kept source levels:
    a_half + b_half*ps on model levels, level midpoints (top 0, bottom ps)
    on pressure levels."""
    if is_ml:
        for k in range(n + 1):
            e[k] = a_half[k] + b_half[k] * ps
    else:
        e[0] = 0.0
        for k in range(1, n):
            e[k] = 0.5 * (p[k - 1] + p[k])
        e[n] = ps


# --------------------------------------------------------------------------------------------------
# Step 2: geopotential of the source levels
@njit(cache=True)
def source_geopotential(p, n, T, q, ps, zs, phi):
    """Hypsometric integration upward from the source surface geopotential zs,
    with virtual temperature. Fills phi[0:n]; returns (TvS, TS), the virtual
    temperature and temperature at the source surface, extrapolated from the
    lowest kept level at the standard lapse rate."""
    rgam_std = RD * GAMMA_STD / G
    Tv = np.empty(n)
    for k in range(n):
        Tv[k] = T[k] * (1.0 + ZVIR * q[k])
    pL = p[n - 1]
    TvS = Tv[n - 1] * (ps / pL) ** rgam_std
    TS = T[n - 1] * (ps / pL) ** rgam_std
    phi[n - 1] = zs + RD * 0.5 * (TvS + Tv[n - 1]) * math.log(ps / pL)
    for k in range(n - 2, -1, -1):
        phi[k] = phi[k + 1] + RD * 0.5 * (Tv[k] + Tv[k + 1]) * math.log(p[k + 1] / p[k])
    return TvS, TS


# --------------------------------------------------------------------------------------------------
# Steps 3 and 4: surface pressure on the model surface
@njit(cache=True)
def surface_pressure(p, phi, n, ps, zs, phm, TvS):
    """Surface pressure on the model surface geopotential phm. Returns
    (psm, rgam), where rgam = Rd*gamma/g is the exponent of the T profile
    below the source surface (step 5)."""
    dz = (zs - phm) / G
    rgam = RD * GAMMA_STD / G
    if phm >= zs:
        plow = ps
        philow = zs
        psm = p[0]
        for k in range(n - 1, -1, -1):
            if phi[k] >= phm:
                f = (phm - philow) / (phi[k] - philow)
                psm = math.exp(math.log(plow) + f * (math.log(p[k]) - math.log(plow)))
                break
            plow = p[k]
            philow = phi[k]
    else:
        # Extrapolated virtual temperature Tv(z) = TvS + gam*(depth), capped at
        # T_WARM_CAP (or isothermal if already warmer). Unlike Trenberth's
        # sea-level-pressure recipe, Tstar is not averaged toward the cap: the
        # same profile is used for T below the source surface, so ps and the T
        # profile stay hydrostatically consistent.
        gam = GAMMA_STD
        Tstar = TvS
        if TvS + gam * dz > T_WARM_CAP:
            if TvS <= T_WARM_CAP:
                gam = (T_WARM_CAP - TvS) / dz
            else:
                gam = 0.0
        if gam > 0.0:
            psm = ps * (1.0 + gam * dz / Tstar) ** (G / (RD * gam))
        else:
            psm = ps * math.exp(G * dz / (RD * Tstar))
        rgam = RD * gam / G
    return psm, rgam


# --------------------------------------------------------------------------------------------------
# Interpolation in ln p (steps 5 and 6)
@njit(cache=True)
def interp_lnp(pn, fn, nn, pt, out, fbelow_lapse, Ts, ps, rgam):
    """Linear-in-ln(p) interpolation from nodes pn[0:nn] (increasing) with
    values fn to target pressures pt (increasing). Above the top node: the top
    value. Below the bottom node (= source surface): if fbelow_lapse, the
    lapse-rate profile Ts*(p/ps)**rgam, else the bottom value."""
    k = 0
    for kt in range(pt.size):
        p = pt[kt]
        if p <= pn[0]:
            out[kt] = fn[0]
        elif p > pn[nn - 1]:
            if fbelow_lapse:
                out[kt] = Ts * (p / ps) ** rgam
            else:
                out[kt] = fn[nn - 1]
        else:
            while pn[k + 1] < p:
                k += 1
            f = (math.log(p) - math.log(pn[k])) / (math.log(pn[k + 1]) - math.log(pn[k]))
            out[kt] = fn[k] + f * (fn[k + 1] - fn[k])


@njit(cache=True)
def interp_lnp_any(pn, fn, nn, pt, out):
    """Like interp_lnp without the lapse-rate option, for target pressures in
    any order (bisection per target). Outside [pn[0], pn[nn-1]]: end values."""
    for kt in range(pt.size):
        p = pt[kt]
        if p <= pn[0]:
            out[kt] = fn[0]
        elif p >= pn[nn - 1]:
            out[kt] = fn[nn - 1]
        else:
            lo, hi = 0, nn - 1
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if pn[mid] < p:
                    lo = mid
                else:
                    hi = mid
            f = (math.log(p) - math.log(pn[lo])) / (math.log(pn[hi]) - math.log(pn[lo]))
            out[kt] = fn[lo] + f * (fn[hi] - fn[lo])


# --------------------------------------------------------------------------------------------------
# Step 5: temperature on the target levels
@njit(cache=True)
def temperature_profile(p, n, T, ps, TS, rgam, pm, out):
    """T on target pressures pm (increasing), linear in ln p through the kept
    source levels and the source surface, and below it the lapse-rate profile
    TS*(p/ps)**rgam that also set the surface pressure."""
    pn = np.empty(n + 1)
    fn = np.empty(n + 1)
    for k in range(n):
        pn[k] = p[k]
        fn[k] = T[k]
    pn[n] = ps
    fn[n] = TS
    interp_lnp(pn, fn, n + 1, pm, out, True, TS, ps, rgam)


# --------------------------------------------------------------------------------------------------
# Step 6: terrain-following wind lookup
@njit(cache=True)
def wind_lookup_pressure(pm, psm, ps, wind_tf_depth, plook):
    """Source pressures at which to read the wind for target pressures pm:
        p_look = pm * (1 + w*(ps/psm - 1)),  w = max(0, 1 - (psm - pm)/depth)
    so the lowest model level takes the source wind at about the same p/ps,
    blending to pressure matching at depth above the model surface.

    depth = wind_tf_depth, or 2*(psm - ps) where that is larger. With a fixed
    depth D the lookup folds (stops being monotonic in height) once
    psm - ps > D*ps/psm (about 125 hPa for 150 hPa) and the whole layer takes
    the lowest source wind. Its slope is steepest at the surface, so it stays
    monotonic if D > (psm - ps)*psm/ps, which 2*(psm - ps) satisfies
    (psm/ps < 2). wind_tf_depth <= 0 gives plain pressure matching."""
    depth = wind_tf_depth
    if depth > 0.0 and psm > ps:
        depth = max(depth, 2.0 * (psm - ps))
    for k in range(pm.size):
        w = 0.0
        if depth > 0.0:
            w = max(0.0, 1.0 - (psm - pm[k]) / depth)
        plook[k] = pm[k] * (1.0 + w * (ps / psm - 1.0))


# --------------------------------------------------------------------------------------------------
# Public API on plain arrays
@njit(parallel=True, cache=True)
def _adjust_kernel(a_full, b_full, ps_src, phis_src, phis_model, T, q,
                   hyam, hybm, P0, with_T, ps_o, T_o):
    for c in prange(ps_src.size):
        ps = ps_src[c]
        p = np.empty(a_full.size)
        n = source_full_levels(a_full, b_full, ps, p)
        phi = np.empty(n)
        TvS, TS = source_geopotential(p, n, T[c], q[c], ps, phis_src[c], phi)
        psm, rgam = surface_pressure(p, phi, n, ps, phis_src[c], phis_model[c], TvS)
        ps_o[c] = psm
        if with_T:
            pm = np.empty(hyam.size)
            for k in range(hyam.size):
                pm[k] = hyam[k] * P0 + hybm[k] * psm
            temperature_profile(p, n, T[c], ps, TS, rgam, pm, T_o[c])


def adjust_columns(a_full, b_full, ps_src, phis_src, T, qv, phis_model,
                   hyam=None, hybm=None, P0=P0_DEFAULT):
    """Surface pressure on a new surface for many columns (steps 1 to 4), and
    optionally T on target hybrid levels (step 5).

    a_full, b_full: [nsrc] source full levels, top to bottom, p = a + b*ps [Pa]
        (pressure-level sources: a_full = levels, b_full = 0)
    ps_src, phis_src: [ncol] source surface pressure [Pa] and geopotential [m2/s2]
    T, qv: [ncol, nsrc] temperature [K] and specific humidity [kg/kg]
    phis_model: [ncol] model surface geopotential [m2/s2]
    hyam, hybm, P0: target levels, p = hyam*P0 + hybm*ps; give them to get T

    Returns ps_model [ncol], or (ps_model, T_model [ncol, nlev]) with target levels.
    """
    f64 = lambda x: np.ascontiguousarray(x, dtype=np.float64)
    a_full, b_full = f64(a_full), f64(b_full)
    ps_src, phis_src, phis_model = f64(ps_src), f64(phis_src), f64(phis_model)
    T, qv = f64(T), f64(qv)
    if T.shape != (ps_src.size, a_full.size) or qv.shape != T.shape:
        raise ValueError(f'T and qv must be [ncol, nsrc] = {(ps_src.size, a_full.size)}')
    with_T = hyam is not None
    if with_T:
        hyam, hybm = f64(hyam), f64(hybm)
    else:
        hyam = hybm = np.zeros(1)
    ps_o = np.empty(ps_src.size)
    T_o = np.empty((ps_src.size, hyam.size)) if with_T else np.empty((ps_src.size, 1))
    _adjust_kernel(a_full, b_full, ps_src, phis_src, phis_model, T, qv,
                   hyam, hybm, float(P0), with_T, ps_o, T_o)
    return (ps_o, T_o) if with_T else ps_o


def adjust_column(a_full, b_full, ps_src, phis_src, T, qv, phis_model,
                  hyam=None, hybm=None, P0=P0_DEFAULT):
    """adjust_columns for one column: scalars ps_src, phis_src, phis_model and
    [nsrc] profiles T, qv. Returns ps_model, or (ps_model, T_model [nlev])."""
    out = adjust_columns(a_full, b_full, [ps_src], [phis_src], np.atleast_2d(T),
                         np.atleast_2d(qv), [phis_model], hyam, hybm, P0)
    if hyam is None:
        return float(out[0])
    return float(out[0][0]), out[1][0]
