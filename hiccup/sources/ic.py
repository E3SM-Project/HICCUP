"""
An existing np4 IC file (EAMxx or EAM) as a source.

The IC is already on hybrid model levels, so its columns go through the same
column pipeline as reanalysis columns: surface adjustment to the target
PHIS_d, vertical remap, state adjustment. Columns are read one chunk at a time
(the file can be far larger than memory), so unlike the lat-lon readers this
one does not return a Source; ICColumns.read gives the columns of a chunk
directly, and ICColumns.read_index the scattered columns that a block of
targets on another grid needs (--horiz kdtree, hiccup.unstructured).

Fields:
  core   T, U, V, qv, qc, qi, o3 (as mass mixing ratio), ps, under either
         model's names
  extra  every other (ncol, lev) or (ncol, ilev) field, such as P3 number
         concentrations, rime fields or TKE in a spun-up EAMxx state. Fields
         whose units are a mixing ratio or a number per mass (kg/kg, 1/kg,
         #/kg, mol/mol) are remapped like the tracers (limited, mass
         conserving, non-negative); the rest like T, linear in ln p. Extras
         are only carried when the source and target model are the same,
         since the two models' prognostics do not correspond.

Source surface: the surface geopotential the source run used. Taken from
--src-topo (PHIS_d) when given. Otherwise only from a file that HICCUP 2
wrote (it has a surface_adjust_method attribute), whose phis is PHIS_d; the
phis of a HICCUP 1.x IC is the remapped reanalysis surface, up to 2 km away
from PHIS_d, and would put the surface adjustment in the wrong place.
"""
import netCDF4 as nc
import numpy as np

from hiccup.constants import MWDRY, MWO3, P0_DEFAULT
from hiccup.grid import off_nodes, same_nodes_other_map

# --------------------------------------------------------------------------------------------------
# Names
CORE = {
    'eamxx': {'t': 'T_mid', 'u': 'U', 'v': 'V', 'qv': 'qv', 'qc': 'qc', 'qi': 'qi',
              'o3': 'o3_volume_mix_ratio', 'ps': 'ps', 'phis': 'phis'},
    'eam': {'t': 'T', 'u': 'U', 'v': 'V', 'qv': 'Q', 'qc': 'CLDLIQ', 'qi': 'CLDICE',
            'o3': 'O3', 'ps': 'PS', 'phis': 'PHIS'},
}
WINDS = 'horiz_winds'        # EAMxx model output: (ncol, dim2, lev), U then V

# fields describing the pressure or height of levels, which follow from the
# new ps and levels and are never carried over
DERIVED = {'p_mid', 'p_int', 'p_dry_mid', 'p_dry_int', 'pseudo_density', 'pseudo_density_dry',
           'dp', 'z_mid', 'z_int', 'dz', 'PMID', 'PINT', 'PDEL', 'Z3'}

TRACER_UNITS = {'kg/kg', 'kg kg-1', 'kg kg**-1', '1/kg', '#/kg', 'kg-1', '1 kg-1', 'mol/mol',
                'mol mol-1'}


def model_of(ds):
    """eamxx or eam, from the variable names of an open IC file."""
    v = ds.variables
    if 'T_mid' in v:
        return 'eamxx'
    if 'T' in v and 'PS' in v:
        return 'eam'
    raise ValueError(f'{ds.filepath()}: not an EAMxx (T_mid) or EAM (T, PS) IC file')


def _lev_dims(var):
    """(level dimension, level first) of a (time,) ncol x lev field, or None."""
    d = [x for x in var.dimensions if x != 'time']
    if len(d) != 2 or 'ncol' not in d:
        return None
    levdim = d[1] if d[0] == 'ncol' else d[0]
    if levdim not in ('lev', 'ilev'):
        return None
    return levdim, d[0] != 'ncol'


# advected in EAMxx and never negative, but not in tracer units
TRACER_NAMES = {'tke'}


def is_tracer(units, name=''):
    return (units or '').strip() in TRACER_UNITS or name in TRACER_NAMES


def is_packed(var):
    """An integer variable that netCDF4 unpacks to floating point."""
    return var.dtype.kind in 'iu' and ('scale_factor' in var.ncattrs()
                                       or 'add_offset' in var.ncattrs())


def decoded_itemsize(var):
    """Bytes per value once read: packed values unpack to float64 at most."""
    return 8 if is_packed(var) else var.dtype.itemsize


# --------------------------------------------------------------------------------------------------
# Reader
class ICColumns:
    """Column reader for an IC file. Attributes: model (eamxx or eam), ncol,
    the source hybrid coefficients (a_full, b_full, a_half, b_half in Pa and
    1, as the reanalysis Sources have them, plus hyam..hybi and P0 as in the
    file), extras [(name, levdim, kind, dtype, units, long_name)] with kind
    tracer or state."""

    def __init__(self, path, src_topo=None, carry_extras=True):
        self.path = path
        self.ds = nc.Dataset(path)
        ds = self.ds
        self.model = model_of(ds)
        self.names = CORE[self.model]
        self.ncol = len(ds.dimensions['ncol'])
        self.P0 = float(ds['P0'][...]) if 'P0' in ds.variables else P0_DEFAULT
        for k in ('hyam', 'hybm', 'hyai', 'hybi'):
            setattr(self, k, np.asarray(ds[k][:], np.float64))
        self.a_full, self.b_full = self.hyam * self.P0, self.hybm
        self.a_half, self.b_half = self.hyai * self.P0, self.hybi
        self.has_winds = WINDS in ds.variables and not ('U' in ds.variables and 'V' in ds.variables)
        need = [self.names[k] for k in ('t', 'qv', 'qc', 'qi', 'o3', 'ps')]
        need += [] if self.has_winds else ['U', 'V']
        missing = [n for n in need if n not in ds.variables]
        if missing:
            raise ValueError(f'{path}: missing {", ".join(missing)}')

        # source surface geopotential
        self.topo = None
        if src_topo:
            self.topo = nc.Dataset(src_topo)
            if len(self.topo.dimensions['ncol_d']) != self.ncol:
                n = len(self.topo.dimensions['ncol_d'])
                raise ValueError(f'--src-topo {src_topo} has {n} columns, the IC has {self.ncol}')
        elif 'surface_adjust_method' not in ds.ncattrs() or self.names['phis'] not in ds.variables:
            raise ValueError(f'{path} was not made by HICCUP 2, so its {self.names["phis"]} may '
                             'not be the surface the source run used: give that run\'s '
                             'topography file with --src-topo')

        # extra fields
        core = set(self.names.values()) | {WINDS}
        self.extras = []
        self.skipped = []
        for name, var in ds.variables.items():
            if name in core or name in DERIVED or 'ncol' not in var.dimensions:
                continue
            ld = _lev_dims(var)
            if ld is None or not carry_extras or not (var.dtype.kind == 'f' or is_packed(var)):
                if ld is not None or len(var.dimensions) > 2:
                    self.skipped.append(name)
                continue
            units = getattr(var, 'units', '')
            dtype = var.dtype.str[1:] if var.dtype.kind == 'f' else 'f4'   # packed: unpacked
            self.extras.append((name, ld[0], 'tracer' if is_tracer(units, name) else 'state',
                                dtype, units, getattr(var, 'long_name', name)))

    def close(self):
        self.ds.close()
        if self.topo is not None:
            self.topo.close()

    def _read(self, name, c0, c1):
        """Columns c0:c1 of a (time,) ncol [x lev] field as float64 [ncol(, lev)].
        Missing (masked or fill) values are refused."""
        var = self.ds[name]
        d = list(var.dimensions)
        sl = tuple(0 if x == 'time' else slice(c0, c1) if x == 'ncol' else slice(None) for x in d)
        a = self._values(var, sl, name, c0, c1)
        rest = [x for x in d if x != 'time']
        if rest[0] != 'ncol':
            a = a.T
        return np.ascontiguousarray(a)

    @staticmethod
    def _values(var, sl, name, c0, c1):
        a = var[sl]
        if np.ma.is_masked(a):
            raise ValueError(f'{name}: missing values in columns {c0}:{c1}')
        a = np.asarray(np.ma.getdata(a), np.float64)
        if not np.isfinite(a).all() or (np.abs(a) > 1.0e30).any():
            raise ValueError(f'{name}: non-finite or fill values in columns {c0}:{c1}')
        return a

    def _topo_has_coords(self):
        """Whether --src-topo has lat_d, lon_d (not every topography file does)."""
        return (self.topo is not None and 'lat_d' in self.topo.variables
                and 'lon_d' in self.topo.variables)

    def topo_lat_lon(self, c0, c1):
        """Coordinates of the --src-topo columns, if it was given and has them."""
        if self.topo is None or not self._topo_has_coords():
            return None, None
        return (np.asarray(self.topo['lat_d'][c0:c1], np.float64),
                np.asarray(self.topo['lon_d'][c0:c1], np.float64))

    def lat_lon(self, c0, c1):
        """Source column coordinates (degrees), when the file has them."""
        for la, lo in (('lat', 'lon'), ('lat_d', 'lon_d')):
            if la in self.ds.variables and lo in self.ds.variables:
                return self._read(la, c0, c1), self._read(lo, c0, c1)
        return None, None

    def has_coords(self):
        """Whether the IC or --src-topo gives the source columns' lat, lon."""
        v = self.ds.variables
        return (self._topo_has_coords() or ('lat' in v and 'lon' in v)
                or ('lat_d' in v and 'lon_d' in v))

    def coords(self):
        """Every source column's lat, lon [deg], for a horizontal remap: the
        IC's own, else those of --src-topo. Where both have them they must
        agree (longitudes except at the poles), or be the same nodes of a
        uniform cubed sphere under another cubed_sphere_map. The IC's come
        first because its longitudes define the east/north basis of its
        winds, which at a pole can differ from the topography file's."""
        ic = self.lat_lon(0, self.ncol)
        topo = self.topo_lat_lon(0, self.ncol)
        if ic[0] is None and topo[0] is None:
            raise ValueError(f'{self.path} has no lat, lon: give the source grid with --src-topo')
        if ic[0] is not None and topo[0] is not None:
            bad = off_nodes(ic[0], ic[1], topo[0], topo[1])
            # an IC made with --cubed-sphere-map from this topography has the
            # same nodes under the other map
            if bad.any() and not same_nodes_other_map(*topo, *ic, self.ncol):
                k = int(np.argmax(bad))
                raise ValueError(f'column {k} of {self.path} is at ({ic[0][k]:.6f}, '
                                 f'{ic[1][k]:.6f}), of --src-topo at ({topo[0][k]:.6f}, '
                                 f'{topo[1][k]:.6f}): --src-topo is not the IC\'s grid')
        return ic if ic[0] is not None else topo

    @staticmethod
    def runs(idx, gap=16384, overread=4):
        """Split sorted unique column indices into runs to read whole: no gap
        inside a run is over gap columns, and a run spans at most overread
        times its number of columns (or gap columns, if more), so scattered
        indices never turn into one huge read. Runs too wide are split at
        their largest gap, the one nearest the middle among equal gaps, so
        evenly spaced indices are bisected rather than peeled one at a time."""
        idx = np.asarray(idx, np.int64)
        todo = np.split(idx, np.where(np.diff(idx) > gap)[0] + 1)
        out = []
        while todo:
            run = todo.pop()
            if run[-1] - run[0] + 1 <= max(gap, overread * run.size):
                out.append(run)
                continue
            g = np.diff(run)
            cand = np.where(g == g.max())[0]
            k = int(cand[np.argmin(np.abs(cand - (run.size - 2) / 2))]) + 1
            todo += [run[k:], run[:k]]
        return sorted(out, key=lambda r: r[0])

    def read_index(self, idx, gap=16384):
        """Columns idx (sorted, unique) as read gives them, plus their lat,
        lon (as coords picks them). Columns are read in runs of nearby
        indices (see runs), since the columns one block of targets needs sit
        close together in a space-filling order."""
        parts = []
        for run in self.runs(idx, gap):
            c0, c1 = int(run[0]), int(run[-1]) + 1
            d = self.read(c0, c1)
            la, lo = self.lat_lon(c0, c1)
            if la is None:
                la, lo = self.topo_lat_lon(c0, c1)
            d['lat'], d['lon'] = la, lo
            sel = run - c0
            parts.append({k: np.ascontiguousarray(x[sel]) for k, x in d.items()})
        if len(parts) == 1:
            return parts[0]
        return {k: np.concatenate([q[k] for q in parts]) for k in parts[0]}

    def read(self, c0, c1):
        """Columns c0:c1: dict with generic t, u, v, qv, qc, qi, o3 [n, nlev]
        (o3 as mass mixing ratio), ps, phis [n], and the extras by name."""
        n = self.names
        out = {k: self._read(n[k], c0, c1) for k in ('t', 'qv', 'qc', 'qi', 'o3', 'ps')}
        if self.has_winds:
            var = self.ds[WINDS]
            sl = tuple(0 if x == 'time' else slice(c0, c1) if x == 'ncol' else slice(None)
                       for x in var.dimensions)
            w = self._values(var, sl, WINDS, c0, c1)
            dd = [x for x in var.dimensions if x != 'time']
            w = np.moveaxis(w, [dd.index('ncol'), dd.index('dim2')], [0, 1])
            out['u'], out['v'] = np.ascontiguousarray(w[:, 0]), np.ascontiguousarray(w[:, 1])
        else:
            out['u'], out['v'] = self._read('U', c0, c1), self._read('V', c0, c1)
        if self.model == 'eamxx':
            out['o3'] = out['o3'] * (MWO3 / MWDRY)        # volume -> mass mixing ratio
        if self.topo is not None:
            out['phis'] = self._values(self.topo['PHIS_d'], slice(c0, c1), 'PHIS_d', c0, c1)
        else:
            out['phis'] = self._read(n['phis'], c0, c1)
        for name, *_ in self.extras:
            out[name] = self._read(name, c0, c1)
        return out

    def check_time(self, date, hour):
        """Refuse a file whose date/datesec say it is not at the requested time."""
        v = self.ds.variables
        if 'date' not in v or 'datesec' not in v:
            return f'note: {self.path} has no date/datesec; taking it to be {date} {hour:02d}Z'
        d = int(np.atleast_1d(v['date'][:])[0])
        s = int(np.atleast_1d(v['datesec'][:])[0])
        want = int(date.replace('-', ''))
        if d != want or s != int(hour) * 3600:
            raise ValueError(f'{self.path} is at {d} {s} s, not {want} {int(hour) * 3600} s')
        return None


# --------------------------------------------------------------------------------------------------
# Source cache
class ICCache:
    """The source columns idx (sorted, unique) of an IC, read once and held
    in memory, for IC to IC runs. The columns that a task's targets need are
    scattered over the file in many short pieces, and on a parallel file
    system the number of reads, not the bytes, sets the time: so the pieces
    are merged across gaps up to gap_bytes (per variable), each variable is
    read in slabs of at most piece_bytes, and only the needed columns are
    kept, in the file's own precision. gather then serves any subset as
    ICColumns.read_index would, with the same values bit for bit."""

    def __init__(self, ic, idx, gap_bytes=64 << 20, piece_bytes=512 << 20):
        self.ic = ic
        self.idx = np.asarray(idx, np.int64)
        if self.idx.size == 0:
            raise ValueError('ICCache: no columns to read')
        self.reads = 0
        self.bytes_read = 0
        ds, topo = ic.ds, ic.topo
        n = ic.names
        fields = [(k, ds, n[k]) for k in ('t', 'qv', 'qc', 'qi', 'o3', 'ps')]
        fields += [('winds', ds, WINDS)] if ic.has_winds else [('u', ds, 'U'), ('v', ds, 'V')]
        fields += [('phis', topo, 'PHIS_d')] if topo is not None else [('phis', ds, n['phis'])]
        fields += [(e[0], ds, e[0]) for e in ic.extras]
        for la, lo in (('lat', 'lon'), ('lat_d', 'lon_d')):
            if la in ds.variables and lo in ds.variables:
                fields += [('lat', ds, la), ('lon', ds, lo)]
                break
        else:
            fields += [('lat', topo, 'lat_d'), ('lon', topo, 'lon_d')]
        self.data = {}
        for key, d, name in fields:
            self.data[key] = self._load(d[name], name, gap_bytes, piece_bytes)
        self.nbytes = sum(a.nbytes for a in self.data.values())

    @staticmethod
    def column_bytes(ic):
        """Bytes one source column takes in the cache (an estimate for budgets)."""
        total = 0
        for name, var in ic.ds.variables.items():
            if 'ncol' in var.dimensions and (var.dtype.kind == 'f' or is_packed(var)):
                total += decoded_itemsize(var) * int(np.prod([len(ic.ds.dimensions[x])
                                                           for x in var.dimensions
                                                           if x not in ('time', 'ncol')]))
        return total

    def _load(self, var, name, gap_bytes, piece_bytes):
        dims = list(var.dimensions)
        rest = [x for x in dims if x != 'time']
        col = 'ncol_d' if 'ncol_d' in rest else 'ncol'          # --src-topo: ncol_d
        other = [len(var.group().dimensions[x]) for x in rest if x != col]
        per_col = max(1, var.dtype.itemsize * int(np.prod(other)))       # in the file
        gap = max(1, gap_bytes // per_col)
        piece = max(1, piece_bytes // max(1, decoded_itemsize(var) * int(np.prod(other))))
        idx = self.idx
        cuts = np.where(np.diff(idx) > gap)[0] + 1
        out = None
        pos = 0
        lead = [col] + (['dim2'] if 'dim2' in rest else [])
        for run in np.split(idx, cuts):
            a = 0
            while a < run.size:
                c0 = int(run[a])
                b = int(np.searchsorted(run, c0 + piece, side='left'))
                c1 = int(run[b - 1]) + 1
                sl = tuple(0 if x == 'time' else slice(c0, c1) if x == col else slice(None)
                           for x in dims)
                # decoded and masked as netCDF4 gives them, as ICColumns._values reads them;
                # masked values in the read-through gaps are not looked at
                slab = np.ma.asarray(var[sl])
                self.reads += 1
                self.bytes_read += slab.nbytes
                # the layout read gives: ncol first, then dim2 (winds), then the rest
                slab = np.moveaxis(slab, [rest.index(x) for x in lead], range(len(lead)))
                sel = slab[run[a:b] - c0]
                if np.ma.is_masked(sel):
                    raise ValueError(f'{name}: missing values in columns {c0}:{c1}')
                sel = np.ma.getdata(sel)
                self._check(sel, name, c0, c1)
                if out is None:
                    out = np.empty((idx.size,) + sel.shape[1:], sel.dtype)
                out[pos:pos + b - a] = sel
                pos += b - a
                a = b
        return out

    @staticmethod
    def _check(a, name, c0, c1):
        if not np.isfinite(a).all() or (np.abs(a) > 1.0e30).any():
            raise ValueError(f'{name}: non-finite or fill values in columns {c0}:{c1}')

    def gather(self, uniq):
        """Columns uniq (sorted, a subset of idx) as ICColumns.read_index gives them."""
        loc = np.searchsorted(self.idx, uniq)
        if not np.array_equal(self.idx[np.minimum(loc, self.idx.size - 1)], uniq):
            raise ValueError('ICCache.gather: columns outside the cache')
        out = {}
        for key, a in self.data.items():
            x = np.asarray(a[loc], np.float64)
            if key == 'winds':
                out['u'] = np.ascontiguousarray(x[:, 0])
                out['v'] = np.ascontiguousarray(x[:, 1])
            else:
                out[key] = np.ascontiguousarray(x)
        if self.ic.model == 'eamxx':
            out['o3'] = out['o3'] * (MWO3 / MWDRY)        # volume -> mass mixing ratio
        return out
