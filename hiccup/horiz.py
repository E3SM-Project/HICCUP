"""
Horizontal interpolation from a regular global lat-lon grid to target points.

Weights come straight from the source grid's spacing, so no map file is
needed. Every routine runs in parallel over target columns (numba prange) and
works along the source levels, which follow the terrain on model levels.
"""
import math

import numpy as np
from numba import njit, prange


# --------------------------------------------------------------------------------------------------
# Stencils
@njit(cache=True)
def _cubic_weights(t, w):
    """Keys (a=-0.5, Catmull-Rom) cubic convolution weights for points
    -1, 0, 1, 2 at fractional position t in [0,1]. C1-continuous, reproduces
    quadratics, weights sum to 1."""
    t2 = t * t
    t3 = t2 * t
    w[0] = 0.5 * (-t3 + 2.0 * t2 - t)
    w[1] = 0.5 * (3.0 * t3 - 5.0 * t2 + 2.0)
    w[2] = 0.5 * (-3.0 * t3 + 4.0 * t2 + t)
    w[3] = 0.5 * (t3 - t2)


@njit(parallel=True, cache=True)
def horiz_stencil(lat, lon, lat0, dlat, nlat, lon0, dlon, nlon, cubic):
    """4x4 stencil indices and separable weights on a regular lat-lon grid
    (latitudes lat0 + j*dlat, longitudes lon0 + i*dlon, global in longitude).
    Bilinear uses the inner 2x2 (outer weights zero). Rows beyond the poles
    are clamped to the pole row."""
    n = lat.size
    jj = np.empty((n, 4), np.int64)
    ii = np.empty((n, 4), np.int64)
    wy = np.zeros((n, 4))
    wx = np.zeros((n, 4))
    for c in prange(n):
        y = (lat[c] - lat0) / dlat
        j0 = int(math.floor(y))
        if j0 < 0:
            j0 = 0
        if j0 > nlat - 2:
            j0 = nlat - 2
        ty = y - j0
        x = ((lon[c] - lon0) % 360.0) / dlon
        i0 = int(math.floor(x))
        tx = x - i0
        if i0 >= nlon:
            i0 -= nlon
        for k in range(4):
            j = j0 - 1 + k
            jj[c, k] = min(max(j, 0), nlat - 1)
            ii[c, k] = (i0 - 1 + k + nlon) % nlon
        if cubic:
            _cubic_weights(ty, wy[c])
            _cubic_weights(tx, wx[c])
        else:
            wy[c, 1] = 1.0 - ty
            wy[c, 2] = ty
            wx[c, 1] = 1.0 - tx
            wx[c, 2] = tx
    return jj, ii, wy, wx


# --------------------------------------------------------------------------------------------------
# Scalars and tracers
@njit(parallel=True, cache=True)
def interp_scalar(f, jj, ii, wy, wx, clip, out):
    """Interpolate f[nlat, nlon, nl] to columns: out[ncol, nl].
    clip: limit to the range of the surrounding 2x2 source points, so the
    cubic cannot create new extrema (used for moisture, condensate, ozone)."""
    n = jj.shape[0]
    nl = f.shape[2]
    for c in prange(n):
        acc = np.zeros(nl)
        for a in range(4):
            if wy[c, a] == 0.0:
                continue
            for b in range(4):
                w = wy[c, a] * wx[c, b]
                if w == 0.0:
                    continue
                row = f[jj[c, a], ii[c, b]]
                for k in range(nl):
                    acc[k] += w * row[k]
        if clip:
            r11 = f[jj[c, 1], ii[c, 1]]
            r12 = f[jj[c, 1], ii[c, 2]]
            r21 = f[jj[c, 2], ii[c, 1]]
            r22 = f[jj[c, 2], ii[c, 2]]
            for k in range(nl):
                lo = min(min(r11[k], r12[k]), min(r21[k], r22[k]))
                hi = max(max(r11[k], r12[k]), max(r21[k], r22[k]))
                acc[k] = min(max(acc[k], lo), hi)
        for k in range(nl):
            out[c, k] = acc[k]


# --------------------------------------------------------------------------------------------------
# Winds
@njit(parallel=True, cache=True)
def interp_wind(u, v, slat, slon, dlat_pts, dlon_pts, jj, ii, wy, wx, uo, vo):
    """Interpolate horizontal wind as a 3D Cartesian vector: each source
    (u,v) is expressed as u*east + v*north at its own location, the vectors
    are interpolated, and the result is projected onto the local east/north
    unit vectors at the destination. Correct everywhere, including near and
    across the poles, unlike interpolating u and v as scalars."""
    n = jj.shape[0]
    nl = u.shape[2]
    d2r = math.pi / 180.0
    for c in prange(n):
        X = np.zeros(nl)
        Y = np.zeros(nl)
        Z = np.zeros(nl)
        for a in range(4):
            if wy[c, a] == 0.0:
                continue
            phi = slat[jj[c, a]] * d2r
            sphi = math.sin(phi)
            cphi = math.cos(phi)
            for b in range(4):
                w = wy[c, a] * wx[c, b]
                if w == 0.0:
                    continue
                lam = slon[ii[c, b]] * d2r
                slam = math.sin(lam)
                clam = math.cos(lam)
                ur = u[jj[c, a], ii[c, b]]
                vr = v[jj[c, a], ii[c, b]]
                for k in range(nl):
                    # east = (-slam, clam, 0); north = (-sphi*clam, -sphi*slam, cphi)
                    X[k] += w * (-slam * ur[k] - sphi * clam * vr[k])
                    Y[k] += w * (clam * ur[k] - sphi * slam * vr[k])
                    Z[k] += w * (cphi * vr[k])
        phi = dlat_pts[c] * d2r
        lam = dlon_pts[c] * d2r
        sphi = math.sin(phi)
        cphi = math.cos(phi)
        slam = math.sin(lam)
        clam = math.cos(lam)
        for k in range(nl):
            uo[c, k] = -slam * X[k] + clam * Y[k]
            vo[c, k] = -sphi * clam * X[k] - sphi * slam * Y[k] + cphi * Z[k]
