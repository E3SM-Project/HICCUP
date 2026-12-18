"""
Horizontal remap from an unstructured source grid (the GLL nodes of an np4
IC) to target columns, for IC to IC runs.

No element connectivity, grid file or map is used: the source nodes go into a
KD-tree on unit-sphere xyz, and each target column takes a weighted sum of
nearby source columns. Which weights depends on the local resolution:

  coarse to fine and same resolution
      local linear fit: weighted least squares of a + b x + c y over the
      K_FIT nearest source nodes, in the tangent plane at the target, with
      tricube weights. Exact for fields linear on the sphere; a target that
      sits on a source node takes that node's value exactly.
  fine to coarse (target spacing above COARSE_RATIO times the source spacing)
      Gaussian-weighted average of the source nodes within GAUSS_RADIUS target
      spacings, width GAUSS_SIGMA target spacings, so small-scale structure
      that the target cannot hold is averaged rather than aliased.

Spacing is sqrt(area per node), estimated the same way on both grids: from
the radius that holds the K_SPACING nearest nodes of a tree over about one
in SPACING_STRIDE nodes, so the estimate is smoothed over about 500 nodes
(the spacing of GLL nodes varies within an element). The subsample is
picked by a hash of each node's position, not its index, so two copies of a
grid in any column order give the same spacing, a ratio of exactly 1, and so
the linear fit, which copies a source node that a target sits on. (Where the
target is coarser, nodes they share are still averaged, as nested grids such
as ne16 to ne8 need.)

Weights come back in CSR form (ptr, col, w) for blocks of target columns,
sized so that the number of (target, source) pairs stays near a budget; the
apply kernels below then work on the source columns a block needs.
"""
import math

import numpy as np
from numba import njit, prange
from scipy.spatial import cKDTree

K_FIT = 8              # source neighbours in the local linear fit
K_SPACING = 128        # subsampled neighbours that set the local spacing of either grid
SPACING_STRIDE = 4     # the spacing trees hold every SPACING_STRIDE-th node
COARSE_RATIO = 1.3     # target / source spacing above which the Gaussian average is used
GAUSS_SIGMA = 0.5      # Gaussian width [target spacings]
GAUSS_RADIUS = 1.5     # Gaussian cutoff radius [target spacings]
SNAP = 1.0e-9          # chord distance [unit sphere, ~6 mm] under which a target copies its
                       #   nearest source node
METHOD = (f'local linear fit over {K_FIT} nearest source nodes (tricube weights); where the '
          f'target spacing exceeds {COARSE_RATIO:g}x the source spacing, Gaussian average '
          f'(sigma {GAUSS_SIGMA:g}, radius {GAUSS_RADIUS:g} target spacings)')


# --------------------------------------------------------------------------------------------------
# Geometry
def to_xyz(lat, lon):
    """Unit vectors [n, 3] of points at lat, lon [deg]."""
    phi = np.deg2rad(np.asarray(lat, np.float64))
    lam = np.deg2rad(np.asarray(lon, np.float64))
    c = np.cos(phi)
    return np.ascontiguousarray(np.stack([c * np.cos(lam), c * np.sin(lam), np.sin(phi)], axis=1))


@njit(parallel=True, cache=True)
def fit_weights(p, sxyz, idx, dist, w):
    """Local linear fit weights w[n, k] for targets p[n, 3] from source nodes
    sxyz[idx[n, k]] at chord distances dist[n, k] (ascending). The fit is
    a + b x + c y in the tangent plane at the target, with tricube weights out
    to 1.1 times the farthest neighbour, and w is the row of the least-squares
    operator that gives a. Falls back to the normalized tricube weights if the
    neighbours are close to collinear."""
    n, k = idx.shape
    for c in prange(n):
        if dist[c, 0] < SNAP:
            for j in range(k):
                w[c, j] = 0.0
            w[c, 0] = 1.0
            continue
        x, y, z = p[c, 0], p[c, 1], p[c, 2]
        rh = math.sqrt(x * x + y * y)
        if rh > 1.0e-14:
            ex, ey = -y / rh, x / rh
            nx, ny, nz = -z * x / rh, -z * y / rh, rh
        else:                                   # at a pole: the lon = 0 basis
            ex, ey = 0.0, 1.0
            nx, ny, nz = -z, 0.0, 0.0
        D = 1.1 * dist[c, k - 1]
        xs = np.empty(k)
        ys = np.empty(k)
        wt = np.empty(k)
        m00 = m01 = m02 = m11 = m12 = m22 = 0.0
        for j in range(k):
            s = idx[c, j]
            xs[j] = (sxyz[s, 0] * ex + sxyz[s, 1] * ey) / D
            ys[j] = (sxyz[s, 0] * nx + sxyz[s, 1] * ny + sxyz[s, 2] * nz) / D
            r = dist[c, j] / D
            t = 1.0 - r * r * r
            wt[j] = t * t * t
            m00 += wt[j]
            m01 += wt[j] * xs[j]
            m02 += wt[j] * ys[j]
            m11 += wt[j] * xs[j] * xs[j]
            m12 += wt[j] * xs[j] * ys[j]
            m22 += wt[j] * ys[j] * ys[j]
        det = m00 * (m11 * m22 - m12 * m12) - m01 * (m01 * m22 - m12 * m02) \
            + m02 * (m01 * m12 - m11 * m02)
        if det < 1.0e-8 * m00 * m00 * m00:
            for j in range(k):
                w[c, j] = wt[j] / m00
            continue
        c0 = (m11 * m22 - m12 * m12) / det
        c1 = -(m01 * m22 - m02 * m12) / det
        c2 = (m01 * m12 - m02 * m11) / det
        for j in range(k):
            w[c, j] = wt[j] * (c0 + c1 * xs[j] + c2 * ys[j])


def position_hash(xyz):
    """A 64-bit hash of each point's position (rounded to about 6 mm), the
    same whatever order the points come in."""
    q = np.round(xyz * 1.0e9).astype(np.int64).view(np.uint64)
    with np.errstate(over='ignore'):
        h = q[:, 0] * np.uint64(0x9E3779B97F4A7C15)
        h ^= q[:, 1] * np.uint64(0xC2B2AE3D27D4EB4F) + (h >> np.uint64(29))
        h ^= q[:, 2] * np.uint64(0x165667B19E3779F9) + (h >> np.uint64(31))
        h ^= h >> np.uint64(33)
        h *= np.uint64(0xFF51AFD7ED558CCD)
        h ^= h >> np.uint64(33)
    return h


# --------------------------------------------------------------------------------------------------
# Neighbour search
class Remap:
    """KD-trees over the source nodes, and over subsamples of the source
    and target nodes for their spacing. src_lat, src_lon and tgt_lat,
    tgt_lon [deg] are the whole grids."""

    def __init__(self, src_lat, src_lon, tgt_lat, tgt_lon):
        self.sxyz = to_xyz(src_lat, src_lon)
        self.nsrc = self.sxyz.shape[0]
        if self.nsrc < 3:
            raise ValueError('an unstructured source needs at least 3 columns')
        self._tree = None
        self.kfit = min(K_FIT, self.nsrc)
        ntgt = np.asarray(tgt_lat).size
        tlat, tlon = np.asarray(tgt_lat), np.asarray(tgt_lon)
        self.spc = [self._spacing_tree(lambda a, b: self.sxyz[a:b], self.nsrc),
                    self._spacing_tree(lambda a, b: to_xyz(tlat[a:b], tlon[a:b]), ntgt)]

    @property
    def tree(self):
        """KD-tree over every source node, built on first use (a check that
        averages no column never needs it)."""
        if self._tree is None:
            self._tree = cKDTree(self.sxyz, copy_data=False, balanced_tree=False,
                                 compact_nodes=False)
        return self._tree

    @staticmethod
    def _stride(n):
        return max(1, min(SPACING_STRIDE, n // (4 * K_SPACING)))

    def _spacing_tree(self, get, n, block=4_000_000):
        """(tree, k, stride) for the spacing of a grid of n nodes, over the
        nodes whose position hash falls in one of stride bins. get(a, b) gives
        the xyz of nodes a:b; the grid is hashed in blocks to bound memory."""
        stride = self._stride(n)
        if stride > 1:
            parts = []
            for a in range(0, n, block):
                x = get(a, min(a + block, n))
                parts.append(x[position_hash(x) % np.uint64(stride) == 0])
            xyz = np.concatenate(parts)
            stride = n / xyz.shape[0]           # the sample's actual thinning
        else:
            xyz = get(0, n)
        xyz = np.ascontiguousarray(xyz)
        return (cKDTree(xyz, balanced_tree=False, compact_nodes=False),
                min(K_SPACING, xyz.shape[0]), stride)

    def spacing(self, p):
        """(source spacing, target spacing) at points p [n, 3], in unit-sphere chord."""
        h = []
        for tree, k, stride in self.spc:
            d, _ = tree.query(p, k=k, workers=-1)
            d = d.reshape(p.shape[0], k)
            h.append(d[:, -1] * math.sqrt(math.pi / (k * stride)))
        return h[0], h[1]

    def blocks(self, lat, lon, budget):
        """Split target columns lat, lon [deg] into blocks of about budget
        (target, source) pairs and yield (a, b, ptr, col, w, ncoarse) for
        columns a:b: CSR weights over global source indices, and how many of
        the block's columns used the Gaussian average."""
        p = to_xyz(lat, lon)
        h_s, h_t = self.spacing(p)
        d, i = self.tree.query(p, k=self.kfit, workers=-1)
        d, i = d.reshape(p.shape[0], self.kfit), i.reshape(p.shape[0], self.kfit)
        coarse = h_t > COARSE_RATIO * h_s
        est = np.where(coarse, math.pi * (GAUSS_RADIUS * h_t / h_s) ** 2, self.kfit)
        cum = np.cumsum(est)
        a = 0
        n = p.shape[0]
        while a < n:
            b = int(np.searchsorted(cum, cum[a] - est[a] + budget, side='right'))
            b = min(max(b, a + 1), n)
            ptr, col, w = self._weights(p[a:b], d[a:b], i[a:b], coarse[a:b], h_t[a:b], h_s[a:b],
                                        budget)
            yield a, b, ptr, col, w, int(coarse[a:b].sum())
            a = b

    def footprint(self, lat, lon, budget):
        """Sorted unique source columns that targets lat, lon [deg] draw on."""
        parts = [np.unique(col) for *_, col, _, _ in self.blocks(lat, lon, budget)]
        return parts[0] if len(parts) == 1 else np.unique(np.concatenate(parts))

    def _weights(self, p, d, i, coarse, h_t, h_s, budget):
        n = p.shape[0]
        fit = np.where(~coarse)[0]
        gau = np.where(coarse)[0]
        counts = np.zeros(n, np.int64)
        counts[fit] = self.kfit
        if fit.size:
            wf = np.empty((fit.size, self.kfit))
            idx = np.ascontiguousarray(i[fit, :self.kfit])
            fit_weights(p[fit], self.sxyz, idx, np.ascontiguousarray(d[fit, :self.kfit]), wf)
        if gau.size:
            grow, gcol, gw = self._gauss(p[gau], h_t[gau], h_s[gau], budget)
            gcount = np.bincount(grow, minlength=gau.size)
            counts[gau] = gcount
        ptr = np.zeros(n + 1, np.int64)
        np.cumsum(counts, out=ptr[1:])
        col = np.empty(ptr[-1], np.int64)
        w = np.empty(ptr[-1])
        if fit.size:
            sel = (ptr[fit][:, None] + np.arange(self.kfit)[None, :]).ravel()
            col[sel] = idx.ravel()
            w[sel] = wf.ravel()
        if gau.size:
            gstart = np.zeros(gau.size, np.int64)
            np.cumsum(gcount[:-1], out=gstart[1:])
            sel = ptr[gau][grow] + np.arange(grow.size) - gstart[grow]
            col[sel] = gcol
            w[sel] = gw
        return ptr, col, w

    def _gauss(self, p, h_t, h_s, budget):
        """Gaussian weights for targets p from all source nodes within
        GAUSS_RADIUS * h_t, as flat (row, source index, weight) arrays sorted
        by row, then distance, then source index, so the sums do not depend
        on how rows were grouped. Rows are taken in order of
        radius, in groups whose query arrays stay near budget entries; rows
        that fill k are queried again with twice the k."""
        n = p.shape[0]
        R = GAUSS_RADIUS * h_t
        need = np.minimum(self.nsrc, np.ceil(1.5 * math.pi * (R / h_s) ** 2) + 8).astype(np.int64)
        order = np.argsort(R, kind='stable')
        rows_out, cols_out, d_out = [], [], []
        a = 0
        while a < n:
            kmax = np.maximum.accumulate(need[order[a:]])
            fits = np.arange(1, n - a + 1) * kmax <= budget
            b = a + max(1, int(np.searchsorted(~fits, True)))    # first group size that is too big
            rows, k = order[a:b], int(kmax[b - a - 1])
            while rows.size:
                dd, ii = self.tree.query(p[rows], k=k, distance_upper_bound=float(R[rows].max()),
                                         workers=-1)
                dd, ii = dd.reshape(rows.size, k), ii.reshape(rows.size, k)
                full = (dd[:, -1] <= R[rows]) & (k < self.nsrc)
                done = rows[~full]
                m = dd[~full] <= R[done][:, None]
                rr = np.broadcast_to(done[:, None], m.shape)[m]
                rows_out.append(rr)
                cols_out.append(ii[~full][m].astype(np.int64))
                d_out.append(dd[~full][m])
                empty = done[~m.any(axis=1)]                 # nothing within R: the nearest node
                if empty.size:
                    d0, i0 = self.tree.query(p[empty], k=1)
                    rows_out.append(empty)
                    cols_out.append(np.asarray(i0, np.int64))
                    d_out.append(np.zeros(empty.size))
                rows = rows[full]
                k = min(self.nsrc, 2 * k)
            a = b
        row, col, dist = np.concatenate(rows_out), np.concatenate(cols_out), np.concatenate(d_out)
        o = np.lexsort((col, dist, row))     # the tree's order of equal distances depends on k
        row, col, dist = row[o], col[o], dist[o]
        x = np.exp(-0.5 * (dist / (GAUSS_SIGMA * h_t[row])) ** 2)
        tot = np.bincount(row, weights=x, minlength=n)
        return row, col, x / tot[row]


# --------------------------------------------------------------------------------------------------
# Apply
@njit(parallel=True, cache=True)
def apply_scalar(f, ptr, col, w, clip, out):
    """out[n, nl] = sum over CSR row of w * f[col] for f[nsrc, nl] (col
    indexes the rows of f). clip: limit to the range of the row's source
    values, so negative fit weights cannot make new extrema (tracers)."""
    n = ptr.size - 1
    nl = f.shape[1]
    for c in prange(n):
        acc = np.zeros(nl)
        for j in range(ptr[c], ptr[c + 1]):
            s = col[j]
            for k in range(nl):
                acc[k] += w[j] * f[s, k]
        if clip:
            for k in range(nl):
                lo = f[col[ptr[c]], k]
                hi = lo
                for j in range(ptr[c] + 1, ptr[c + 1]):
                    x = f[col[j], k]
                    lo = min(lo, x)
                    hi = max(hi, x)
                acc[k] = min(max(acc[k], lo), hi)
        for k in range(nl):
            out[c, k] = acc[k]


@njit(parallel=True, cache=True)
def apply_wind(u, v, slat, slon, ptr, col, w, tlat, tlon, uo, vo):
    """Winds as 3D vectors, as hiccup.horiz.interp_wind does: each source
    (u, v) [nsrc, nl] at slat, slon [deg] is taken to Cartesian, the vectors
    are summed with the weights, and the sum is projected onto east and north
    at the target tlat, tlon."""
    n = ptr.size - 1
    nl = u.shape[1]
    d2r = math.pi / 180.0
    for c in prange(n):
        X = np.zeros(nl)
        Y = np.zeros(nl)
        Z = np.zeros(nl)
        for j in range(ptr[c], ptr[c + 1]):
            s = col[j]
            phi = slat[s] * d2r
            lam = slon[s] * d2r
            sphi, cphi = math.sin(phi), math.cos(phi)
            slam, clam = math.sin(lam), math.cos(lam)
            for k in range(nl):
                X[k] += w[j] * (-slam * u[s, k] - sphi * clam * v[s, k])
                Y[k] += w[j] * (clam * u[s, k] - sphi * slam * v[s, k])
                Z[k] += w[j] * (cphi * v[s, k])
        phi = tlat[c] * d2r
        lam = tlon[c] * d2r
        sphi, cphi = math.sin(phi), math.cos(phi)
        slam, clam = math.sin(lam), math.cos(lam)
        for k in range(nl):
            uo[c, k] = -slam * X[k] + clam * Y[k]
            vo[c, k] = -sphi * clam * X[k] - sphi * slam * Y[k] + cphi * Z[k]
