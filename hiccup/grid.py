"""
Target grid: PHIS_d of the topography file and the coordinates of its np4
nodes, in the file's ncol_d order.

The coordinates are the topography file's lat_d, lon_d. Two options change
where they come from:

  --topo-coords FILE         lat, lon (or lat_d, lon_d) of another file, such as
                             an existing IC, with the same nodes in the same
                             order. Many topography files have PHIS_d but no
                             coordinates for it.
  --cubed-sphere-map {0,2}   the exact GLL nodes of a uniform cubed sphere under
                             HOMME's cubed_sphere_map 0 (equiangular within an
                             element) or 2 (element-local: bilinear between the
                             element's corners, projected to the sphere). EAMxx
                             runs np4 grids with 0 and pg2 grids with 2. The two
                             share their element corners, but the other nodes
                             are up to 0.46 degrees apart on ne4 and 0.01 on
                             ne30. The column order is kept.
"""
import netCDF4 as nc
import numpy as np

GLL = 0.5 * (1.0 + np.array([-1.0, -1.0 / np.sqrt(5.0), 1.0 / np.sqrt(5.0), 1.0]))  # on [0, 1]
MAPS = (0, 2)              # HOMME cubed_sphere_map values
MATCH_TOL = 1.0e-4         # how far a node may be from its exact GLL position [deg]
SAME_TOL = 1.0e-9          # nodes closer than this to their new position stay as given [radian]
BLOCK = 4_000_000          # nodes handled at a time


# --------------------------------------------------------------------------------------------------
# Cubed sphere
def _face_to_xyz(face, a, b):
    """Unit vectors [n, 3] of equiangular coordinates a, b [radian] on cube faces 0-5."""
    ta, tb, one = np.tan(a), np.tan(b), np.ones_like(a)
    sides = [(one, ta, tb), (-ta, one, tb), (-one, -ta, tb), (ta, -one, tb),
             (-tb, ta, one), (tb, ta, -one)]
    p = np.empty((a.size, 3))
    for f, xyz in enumerate(sides):
        k = face == f
        for i in range(3):
            p[k, i] = xyz[i][k]
    return p / np.linalg.norm(p, axis=1)[:, None]


def _xyz_to_face(p):
    """(face, a, b) of unit vectors p [n, 3]: the inverse of _face_to_xyz."""
    x, y, z = p.T
    big = np.argmax(np.abs(p), axis=1)
    face = np.select([(big == 0) & (x > 0), (big == 1) & (y > 0), big == 0, big == 1,
                      z > 0], [0, 1, 2, 3, 4], 5)
    h = np.abs(p[np.arange(p.shape[0]), big])
    ta = np.choose(face, [y, -x, -y, x, y, y]) / h
    tb = np.choose(face, [z, z, z, z, -x, x]) / h
    return face, np.arctan(ta), np.arctan(tb)


def gll_positions(p, ne):
    """{map: xyz [n, 3]} of the GLL node each point p [n, 3] stands for on an
    ne x ne np4 cubed sphere, under both maps. Element edges are the same
    great circles in both, so either neighbour of a shared node will do."""
    face, a, b = _xyz_to_face(p)
    d = 0.5 * np.pi / ne
    ij, st = [], []
    for x in (a, b):
        r = (x + 0.25 * np.pi) / d
        e = np.clip(np.floor(r), 0, ne - 1)
        ij.append(e)
        st.append(GLL[np.argmin(np.abs((r - e)[:, None] - GLL[None, :]), axis=1)])
    at = lambda i, j: _face_to_xyz(face, i * d - 0.25 * np.pi, j * d - 0.25 * np.pi)
    (i, j), (s, t) = ij, st
    local = ((1 - s) * (1 - t))[:, None] * at(i, j) + (s * (1 - t))[:, None] * at(i + 1, j) \
        + ((1 - s) * t)[:, None] * at(i, j + 1) + (s * t)[:, None] * at(i + 1, j + 1)
    return {0: at(i + s, j + t), 2: local / np.linalg.norm(local, axis=1)[:, None]}


def grid_ne(n):
    """ne of a uniform np4 cubed sphere with n nodes, or None."""
    ne = int(round(np.sqrt(max(n - 2, 0) / 54.0)))
    return ne if ne >= 1 and 54 * ne * ne + 2 == n else None


def to_cubed_sphere_map(lat, lon, ne, csmap):
    """(lat, lon, from_map): np4 nodes lat, lon [deg] of a uniform ne x ne
    cubed sphere moved to their positions under cubed_sphere_map csmap, and
    the map most of them were on. Each node is handled on its own, so the
    answer does not depend on how the grid is split up. A node already
    there keeps the values given, so a pole keeps its longitude. Refuses
    nodes that are not within MATCH_TOL of a GLL node under either map."""
    from hiccup.unstructured import to_xyz
    if csmap not in MAPS:
        raise ValueError(f'cubed_sphere_map {csmap}: use 0 or 2')
    lat, lon = np.asarray(lat, np.float64), np.asarray(lon, np.float64)
    out_lat, out_lon, votes = lat.copy(), lon.copy(), np.zeros(len(MAPS), np.int64)
    for c in range(0, lat.size, BLOCK):
        s = slice(c, c + BLOCK)
        p = to_xyz(lat[s], lon[s])
        pos = gll_positions(p, ne)
        off = np.stack([np.linalg.norm(p - pos[m], axis=1) for m in MAPS])
        worst = float(np.rad2deg(off.min(axis=0).max()))
        if not worst <= MATCH_TOL:
            raise ValueError(f'--cubed-sphere-map: the target coordinates are not the np4 nodes '
                             f'of a uniform ne{ne} grid (off by up to {worst:.3g} degrees)')
        votes += np.bincount(off.argmin(axis=0), minlength=len(MAPS))
        q = pos[csmap]
        k = np.linalg.norm(p - q, axis=1) > SAME_TOL
        out_lat[s] = np.where(k, np.rad2deg(np.arcsin(np.clip(q[:, 2], -1, 1))), lat[s])
        out_lon[s] = np.where(k, np.rad2deg(np.arctan2(q[:, 1], q[:, 0])) % 360.0, lon[s])
    return out_lat, out_lon, MAPS[int(np.argmax(votes))]


def off_nodes(slat, slon, lat, lon, tol=MATCH_TOL):
    """Where nodes slat, slon [deg] are not at lat, lon (beyond tol, with
    longitudes free at the poles): a boolean mask."""
    dlon = np.abs((slon - lon + 180.0) % 360.0 - 180.0)
    return (np.abs(slat - lat) > tol) | ((dlon > tol) & (np.abs(lat) < 90.0 - tol))


def same_nodes_other_map(slat, slon, lat, lon, ncol):
    """Whether nodes slat, slon are nodes lat, lon, column by column, under
    another cubed_sphere_map of a uniform np4 grid of ncol columns (as a
    topography file is, next to an IC made from it with --cubed-sphere-map).
    False for any other grid."""
    ne = grid_ne(ncol)
    if ne is None:
        return False
    for m in MAPS:
        try:
            mlat, mlon, _ = to_cubed_sphere_map(slat, slon, ne, m)
        except ValueError:
            return False
        if not off_nodes(mlat, mlon, lat, lon).any():
            return True
    return False


# --------------------------------------------------------------------------------------------------
# Target grid
def coord_names(ds, ncol=None):
    """Names of the node coordinates of an open file: lat_d, lon_d, else lat,
    lon. With ncol, only a pair of that many columns counts. None if absent."""
    for pair in (('lat_d', 'lon_d'), ('lat', 'lon')):
        if all(k in ds.variables and (ncol is None or ds[k].size == ncol) for k in pair):
            return pair
    return None


class TargetGrid:
    """The target columns of a run configuration, read from the files piece
    by piece. With --cubed-sphere-map each piece is moved as it is read.
    Missing values come back as NaN."""

    SAMPLE = 1_000_000     # nodes checked when the grid is opened

    def __init__(self, cfg, log=None):
        self.ds = self.cds = None
        try:
            self._open(cfg, log)
        except BaseException:
            self.close()
            raise

    def _open(self, cfg, log):
        self.ds = nc.Dataset(cfg['topo'])
        self.ncol = len(self.ds.dimensions['ncol_d'])
        path = cfg.get('topo_coords')
        if path:
            self.cds = nc.Dataset(path)
            self.names = coord_names(self.cds, self.ncol)
            if self.names is None:
                raise ValueError(f'--topo-coords {path} has no lat, lon (or lat_d, lon_d) for the '
                                 f'{self.ncol} columns of --topo')
        else:
            self.names = ('lat_d', 'lon_d')
            if not all(k in self.ds.variables for k in self.names):
                raise ValueError(f'{cfg["topo"]} has no lat_d, lon_d: give a file with the same '
                                 'np4 nodes in the same order, such as an IC on this grid, with '
                                 '--topo-coords')
        self.csmap = cfg.get('cubed_sphere_map')
        if self.csmap is not None:
            self.ne = grid_ne(self.ncol)
            if self.ne is None:
                raise ValueError('--cubed-sphere-map needs a uniform np4 cubed sphere '
                                 f'(54 ne^2 + 2 columns); the target grid has {self.ncol}')
            # an early look at the first nodes; every piece is checked again as it is read
            lat, lon = self.coords(slice(0, self.SAMPLE), convert=False)
            ok = np.isfinite(lat) & np.isfinite(lon)
            src = to_cubed_sphere_map(lat[ok], lon[ok], self.ne, self.csmap)[2]
            if log:
                log(f'target nodes are on cubed_sphere_map {src}'
                    + ('' if src == self.csmap else f', moved to cubed_sphere_map {self.csmap}'))

    def coords(self, sel=slice(None), convert=True):
        """lat, lon [deg] of the columns sel (a slice or an index array)."""
        ds = self.cds if self.cds is not None else self.ds
        lat, lon = (self._read(ds[k], sel) for k in self.names)
        if convert and self.csmap is not None:
            ok = np.isfinite(lat) & np.isfinite(lon)       # non-finite: refused by the caller
            lat[ok], lon[ok], _ = to_cubed_sphere_map(lat[ok], lon[ok], self.ne, self.csmap)
        return lat, lon

    def phis(self, sel=slice(None)):
        return self._read(self.ds['PHIS_d'], sel)

    @staticmethod
    def _read(var, sel):
        key = tuple(0 if d == 'time' else sel for d in var.dimensions)
        return np.array(np.ma.filled(np.ma.asarray(var[key], np.float64), np.nan))

    def close(self):
        for d in (self.ds, self.cds):
            if d is not None:
                d.close()
        self.ds = self.cds = None
