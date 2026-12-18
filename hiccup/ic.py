"""
hiccup ic: make one IC file in one call, on one process or many.

Every task runs the same command. Task 0 creates the output (header only,
fill off) if it does not exist, with the run configuration in its global
attributes; the other tasks wait for it. Each task then fills its share of
column chunks, skipping chunks whose chunk_done flag is already set, so a
rerun resumes. When every chunk is done, task 0 checks sampled columns and
writes the result into the file (check_status, check_report) and the log.
"""
import datetime
import json
import os
import shutil
import subprocess
import threading
import time

import netCDF4 as nc
import numpy as np

from hiccup import __version__
from hiccup.check import run_check
from hiccup import unstructured
from hiccup.grid import MAPS, TargetGrid, off_nodes, same_nodes_other_map
from hiccup.pipeline import (load_source, process_chunk, process_ic_columns, process_ic_remap,
                             target_vert)
from hiccup.sources.ic import ICCache, ICColumns
from hiccup.surface import SURFACE_ADJUST_METHOD
from hiccup.targets import get_target
from hiccup.writer import ColumnWriter, create_cdf5

# settings that define the IC: a rerun must use the same values
CONFIG_KEYS = ['target', 'source', 'atm', 'sfc', 'ab', 'topo', 'vert', 'date', 'hour', 'horiz',
               'wind_tf_depth', 'snow_to_ice', 'chunk', 'src_topo', 'topo_coords',
               'cubed_sphere_map']
HYBRID_SOURCES = ['era5-ml', 'ifs-ml', 'merra2-ml', 'ic']
MODEL_NAME = {'eamxx': 'EAMxx', 'eam': 'EAM'}
STATUS_LEN = 16
REPORT_LEN = 8192
POLL = 2.0   # seconds between checks while waiting on other tasks
STRIPE_COUNT = 32   # Lustre OSTs for a new output file (0: directory default)
PAIRS_PER_COLUMN = 8   # IC to IC: (target, source) pairs per --chunk column in one block
READ_BUFFER_GB = 32.0   # IC to IC: source columns held in memory per task [GB]
READ_GAP_MB = 4.0       # IC to IC: source gaps read through rather than skipped [MB per variable]
READ_OVERFLOW = 1.25    # IC to IC: a task's sources stay in one group up to this x --read-buffer
BALANCE_SAMPLE = 32     # IC to IC: every n-th target sampled to estimate each chunk's sources


# --------------------------------------------------------------------------------------------------
# Configuration
def git_rev():
    """Short git revision of the package source, if it is a checkout."""
    d = os.path.dirname(os.path.abspath(__file__))
    try:
        rev = subprocess.run(['git', '-C', d, 'rev-parse', '--short', 'HEAD'],
                             capture_output=True, text=True).stdout.strip()
        if not rev:
            return 'none'
        dirty = subprocess.run(['git', '-C', d, 'status', '--porcelain', '.'],
                               capture_output=True, text=True).stdout.strip()
        return rev + ('-dirty' if dirty else '')
    except OSError:
        return 'none'


def make_config(target='eamxx', source=None, atm=None, sfc=None, ab=None, topo=None, vert=None,
                date=None, hour=None, horiz=None, wind_tf_depth=15000.0, snow_to_ice=True,
                chunk=1_000_000, ref=None, src_topo=None, topo_coords=None,
                cubed_sphere_map=None):
    """Run configuration with absolute paths, as stored in the output file.
    vert 'same' keeps the source's hybrid levels; horiz 'none' takes the
    source columns as they are (an IC on the target grid), 'kdtree' remaps an
    IC from another grid (the default for an IC source; bicubic for the
    rest). An IC source never adds snow to ice (its qi is the model's own)."""
    if horiz is None:
        horiz = 'kdtree' if source == 'ic' else 'bicubic'
    path = lambda f: os.path.abspath(f) if f else None
    cfg = dict(target=target, source=source, atm=path(atm), sfc=path(sfc), ab=path(ab),
               topo=path(topo), vert=vert if vert == 'same' else path(vert), date=date,
               hour=int(hour), horiz=horiz, wind_tf_depth=float(wind_tf_depth),
               snow_to_ice=bool(snow_to_ice) and source != 'ic', chunk=int(chunk), ref=path(ref))
    if src_topo:
        cfg['src_topo'] = path(src_topo)
    if topo_coords:
        cfg['topo_coords'] = path(topo_coords)
    if cubed_sphere_map is not None:
        cfg['cubed_sphere_map'] = int(cubed_sphere_map)
    validate_config(cfg)
    return cfg


def validate_config(cfg):
    """Refuse combinations of source, --horiz and --vert that make no sense, and
    February 29 (the output time is on E3SM's noleap calendar)."""
    if cfg['date'] and cfg['date'][5:] == '02-29':
        raise ValueError('E3SM runs on a noleap calendar, which has no February 29')
    src, horiz, vert = cfg['source'], cfg['horiz'], cfg['vert']
    if horiz == 'none' and vert == 'same':
        raise ValueError('--horiz none with --vert same would only copy the source')
    if horiz == 'none' and src != 'ic':
        raise ValueError('--horiz none needs --source ic (an IC file on the target grid)')
    if src == 'ic' and horiz not in ('none', 'kdtree'):
        raise ValueError('--source ic takes --horiz kdtree (an IC on another grid) or none '
                         '(an IC on the target grid)')
    if horiz == 'kdtree' and src != 'ic':
        raise ValueError('--horiz kdtree is for --source ic (an IC on another np4 grid)')
    if vert == 'same' and src not in HYBRID_SOURCES:
        raise ValueError('--vert same needs a source on hybrid levels '
                         f'({", ".join(HYBRID_SOURCES)})')
    if cfg.get('src_topo') and src != 'ic':
        raise ValueError('--src-topo is for --source ic')
    if cfg.get('cubed_sphere_map') not in (None, *MAPS):
        raise ValueError(f'cubed_sphere_map {cfg["cubed_sphere_map"]}: use 0 or 2')


def open_ic(cfg):
    """The IC source reader of a run. Extra fields are carried only when the
    source and target are the same model."""
    ic = ICColumns(cfg['atm'], cfg.get('src_topo'))
    if ic.model != cfg['target']:
        ic.skipped += [e[0] for e in ic.extras]
        ic.extras = []
    return ic


def method_text(cfg):
    """One-paragraph description of the method, for the method attribute."""
    if cfg['horiz'] == 'none':
        horiz = ('no horizontal interpolation (source IC columns on the target grid; fields '
                 'other than T, U, V, q, condensate, ozone carried over: mixing ratios and '
                 'number concentrations like the tracers, others like T)')
    elif cfg['horiz'] == 'kdtree':
        horiz = (f'horizontal remap from the source IC\'s nodes: {unstructured.METHOD}; '
                 'moisture/condensate/ozone and other mixing ratios limited to the range of '
                 'their source nodes; winds as 3D vectors; fields other than T, U, V, q, '
                 'condensate, ozone carried over, mixing ratios and number concentrations '
                 'like the tracers, others like T')
    else:
        horiz = (f'horizontal {cfg["horiz"]} along source levels (moisture/condensate/ozone '
                 'limited to local 2x2 range; winds as 3D vectors)')
    d = cfg['wind_tf_depth']
    wind = (f'at terrain-following lookup pressures blending to pressure matching over '
            f'{d / 100:g} hPa above the surface (or twice the depth of the model surface '
            f'below the source surface, if larger)' if d > 0 else 'by pressure matching')
    return (f'{horiz}; ps adjusted to PHIS_d by '
            'hypsometric interpolation within the source column (lapse-rate '
            f'extrapolation below the source surface); T linear in ln p; U,V linear in ln p '
            f'{wind}; q and tracers mass-conserving PLM remap; supersaturation (liquid, '
            'Murphy-Koop) removed')


def different_keys(a, b):
    return [k for k in CONFIG_KEYS if a.get(k) != b.get(k)]


def read_config(out):
    """(config, run_id) stored in an output file."""
    with nc.Dataset(out) as o:
        return json.loads(o.hiccup_config), getattr(o, 'hiccup_run_id', '')


def stored_method(out):
    """The surface adjustment method an output file was made with."""
    with nc.Dataset(out) as o:
        return getattr(o, 'surface_adjust_method', None)


def chunk_ranges(ncol, chunk):
    return [(c, min(c + chunk, ncol)) for c in range(0, ncol, chunk)]


# --------------------------------------------------------------------------------------------------
# Output file
def set_stripe(path, count, log=print):
    """Create path as an empty file striped over count Lustre OSTs (16 MiB
    stripes), so the tasks' writes spread over many servers. Does nothing
    when count is 0, and leaves the directory default when lfs is missing or
    the file system is not Lustre."""
    if count == 0 or not shutil.which('lfs'):
        return
    r = subprocess.run(['lfs', 'setstripe', '-c', str(count), '-S', '16M', path],
                       capture_output=True, text=True)
    if r.returncode != 0:
        log(f'note: lfs setstripe -c {count} failed, using the directory default striping '
            f'({r.stderr.strip()[:200]})')


def create_output(out, cfg, run_id='', stripe=STRIPE_COUNT, log=print):
    """Write the header and the small variables of a new output file. The
    header is written directly (hiccup.writer.create_cdf5) and no column data
    is written here: lat and lon go in with each chunk. The file is built
    under a temporary name and renamed, so other tasks never see a partial
    header."""
    target = get_target(cfg['target'], cfg['snow_to_ice'])
    grid = TargetGrid(cfg, log)         # refuses a grid without usable coordinates
    ncol = grid.ncol
    grid.close()
    vert = target_vert(cfg)
    nlev = vert['hyam'].size
    coords = {k: vert[k] for k in ['hyam', 'hybm', 'hyai', 'hybi', 'lev', 'ilev']}
    coord_names = vert['names']
    P0 = vert['P0']
    extras = []
    title, source = target.title, cfg['source']
    if cfg['source'] == 'ic':
        ic = open_ic(cfg)
        try:
            if cfg['horiz'] == 'none' and ic.ncol != ncol:
                raise ValueError(f'{cfg["atm"]} has {ic.ncol} columns, --topo has {ncol}')
            if cfg['horiz'] == 'kdtree' and not ic.has_coords():
                raise ValueError(f'{cfg["atm"]} has no lat, lon: give the source grid with '
                                 '--src-topo')
            note = ic.check_time(cfg['date'], cfg['hour'])
            if note:
                log(note)
            if ic.skipped:
                log(f'not carried over: {", ".join(ic.skipped)}')
            extras = ic.extras
            source = f'{MODEL_NAME[ic.model]} IC'
            title = target.title.replace('from reanalysis', f'remapped from an {source}')
        finally:
            ic.close()
    init_time = datetime.datetime.strptime(f'{cfg["date"]} {cfg["hour"]}', '%Y-%m-%d %H')
    nchunk = len(chunk_ranges(ncol, cfg['chunk']))
    created = datetime.datetime.now().isoformat(timespec='seconds')
    inputs = [f for f in (cfg['atm'], cfg['sfc'], cfg['ab'], cfg['topo'], cfg['vert'],
                          cfg.get('src_topo'), cfg.get('topo_coords')) if f and f != 'same']

    dims = [('time', 0), ('ncol', ncol), ('lev', nlev), ('ilev', nlev + 1), ('nchunk', nchunk),
            ('status_len', STATUS_LEN), ('report_len', REPORT_LEN)]
    variables = []

    def var(name, dt, vdims, units, long_name, **extra):
        variables.append((name, dt, vdims, dict(units=units, long_name=long_name, **extra)))

    for name in target.fields_3d():
        var(name, 'f4', target.dims('lev'), *target.meta[name])
    for name, levdim, _, dt, units, long_name in extras:
        var(name, dt, target.dims(levdim), units or '1', long_name)
    for key in ('ps', 'phis'):
        name = target.names[key]
        var(name, 'f8', ('time', 'ncol'), *target.meta[name])
    var('lat', 'f8', ('ncol',), 'degrees_north', 'latitude')
    var('lon', 'f8', ('ncol',), 'degrees_east', 'longitude')
    for name, dim in [('hyam', 'lev'), ('hybm', 'lev'), ('hyai', 'ilev'), ('hybi', 'ilev')]:
        var(name, 'f8', (dim,), '1', coord_names[name])
    var('lev', 'f8', ('lev',), 'level', 'hybrid level at midpoints')
    var('ilev', 'f8', ('ilev',), 'level', 'hybrid level at interfaces')
    var('P0', 'f8', (), 'Pa', 'reference pressure')
    var('time', 'f8', ('time',), f'days since {init_time:%Y-%m-%d %H:%M:%S}', 'time',
        calendar='noleap')
    var('date', 'i4', ('time',), '1', 'current date (YYYYMMDD)')
    var('datesec', 'i4', ('time',), 's', 'current seconds of current date')
    # i4, not i1: EAMxx refuses a file that holds any byte variable
    var('chunk_done', 'i4', ('nchunk',), '1',
        'restart flag: 1 once the chunk of columns is written', chunk_size=np.int64(cfg['chunk']))
    var('check_status', 'S1', ('status_len',), '1',
        'result of hiccup check: pending, passed, failed')
    var('check_report', 'S1', ('report_len',), '1', 'report of the last hiccup check')

    gatts = dict(
        title=title,
        source=f'{source} {init_time:%Y-%m-%d %HZ}',
        method=method_text(cfg),
        hiccup_version=__version__,
        surface_adjust_method=SURFACE_ADJUST_METHOD,
        horizontal_interpolation=cfg['horiz'],
        wind_tf_depth=float(cfg['wind_tf_depth']),
        snow_to_ice=int(cfg['snow_to_ice']),
        input_files=', '.join(inputs),
        tool=f'hiccup {__version__} rev {git_rev()}',
        hiccup_config=json.dumps(cfg),
        hiccup_run_id=run_id,
        history=f'{created}: created by hiccup ic',
    )

    tmp = out + '.partial'
    if os.path.exists(tmp):
        os.remove(tmp)
    set_stripe(tmp, stripe, log)
    create_cdf5(tmp, dims, variables, gatts, numrecs=1)
    w = ColumnWriter(tmp)
    for name, x in coords.items():
        w.write_var(name, x)
    w.write_var('P0', np.float64(P0))
    w.write_var('time', np.zeros(1))
    w.write_var('date', np.array([int(f'{init_time:%Y%m%d}')], np.int32))
    w.write_var('datesec', np.array([init_time.hour * 3600], np.int32))
    w.write_text('check_status', 'pending')
    w.write_text('check_report', '')
    w.close()
    os.replace(tmp, out)
    return ncol, nlev, nchunk


# --------------------------------------------------------------------------------------------------
# Tasks
def slurm_task():
    """(task, ntasks, run_id) from SLURM, or (0, 1, '') outside a job step.
    Without a rank (a batch script run outside srun) it is one task, whatever
    the allocation's SLURM_NTASKS; inside srun the step's own task count wins."""
    env = os.environ
    if 'SLURM_PROCID' not in env:
        return 0, 1, ''
    task = int(env['SLURM_PROCID'])
    ntasks = int(env.get('SLURM_STEP_NUM_TASKS') or env.get('SLURM_NTASKS') or 1)
    if not 0 <= task < ntasks:
        raise ValueError(f'SLURM_PROCID {task} is outside the {ntasks} tasks of this step')
    job, step = env.get('SLURM_JOB_ID'), env.get('SLURM_STEP_ID')
    return task, ntasks, (f'{job}.{step}' if job and step else '')


def check_not_input(out, cfg):
    """Refuse an output path that is one of the inputs, which --force (or
    the .partial file) would otherwise delete."""
    keys = ('atm', 'sfc', 'ab', 'topo', 'vert', 'src_topo', 'topo_coords', 'ref')
    real = (os.path.realpath(out), os.path.realpath(out + '.partial'))
    for k in keys:
        f = cfg.get(k)
        if f and f != 'same' and os.path.realpath(f) in real:
            raise ValueError(f'the output {out} is also the --{k.replace("_", "-")} input')


def prepare(out, cfg, task, ntasks, force, run_id, wait, log, stripe=STRIPE_COUNT):
    """Make sure out exists with this configuration: task 0 creates it, the
    others wait for it. Returns the stored configuration."""
    check_not_input(out, cfg)
    if force and ntasks > 1 and not run_id:
        raise ValueError('--force with several tasks needs a SLURM job step (to tell a new '
                         'file from the old one); delete the file instead, or run one task')
    if task == 0:
        if force and os.path.exists(out):
            os.remove(out)
        if not os.path.exists(out):
            t0 = time.time()
            ncol, nlev, nchunk = create_output(out, cfg, run_id, stripe, log)
            log(f'created {out}: ncol={ncol} nlev={nlev} chunks={nchunk} '
                f'in {time.time() - t0:.1f} s')
    t0 = time.time()
    while True:
        try:
            stored, rid = read_config(out)
        except FileNotFoundError:    # not there yet, or task 0 is replacing it (--force)
            stored = None
        if stored is not None:
            if not (force and rid != run_id):
                diff = different_keys(cfg, stored)
                if diff:
                    raise ValueError(f'{out} was made with different settings ({", ".join(diff)}); '
                                     'use the same arguments to resume, or --force to start over')
                method = stored_method(out)
                if method != SURFACE_ADJUST_METHOD:
                    raise ValueError(f'{out} was made with {method}, this version has '
                                     f'{SURFACE_ADJUST_METHOD}: use --force to start over')
                return stored
        if time.time() - t0 > wait:
            raise TimeoutError(f'task {task}: no output file from task 0 after {wait:.0f} s')
        time.sleep(POLL)


def rss_gb():
    """Resident memory of this process [GB], from /proc (0 where there is none)."""
    try:
        with open('/proc/self/statm') as f:
            return int(f.read().split()[1]) * os.sysconf('SC_PAGE_SIZE') / 1e9
    except (OSError, ValueError):
        return 0.0


class ChunkWriter:
    """Writes finished chunks in a background thread while the next chunk is
    computed. One chunk at most is in flight: submit waits for the previous
    one. For each chunk: write every variable, fsync, set its chunk_done
    flag, then drop the file's cached pages."""

    def __init__(self, w):
        self.w = w
        self.thread = None
        self.error = None
        self.seconds = 0.0

    def _run(self, i, c0, arrays):
        try:
            t0 = time.time()
            self.w.write_columns(arrays, c0)
            self.w.set_flag('chunk_done', i)
            self.w.drop_cache()
            self.seconds = time.time() - t0
        except BaseException as e:        # re-raised in the main thread by wait
            self.error = e

    def wait(self):
        """Wait for the chunk in flight. Returns (seconds waited, seconds its
        write took)."""
        t0 = time.time()
        if self.thread is not None:
            self.thread.join()
            self.thread = None
        if self.error is not None:
            e, self.error = self.error, None
            raise e
        return time.time() - t0, self.seconds

    def submit(self, i, c0, arrays):
        waited = self.wait()
        self.thread = threading.Thread(target=self._run, args=(i, c0, arrays), daemon=True)
        self.thread.start()
        return waited


def task_chunks(nchunk, task, ntasks, contiguous=False, weights=None):
    """Chunk numbers of a task: dealt round-robin, or with contiguous a
    contiguous range (IC to IC, so that a task's targets form a compact
    region and its source columns a compact set). With weights (one per
    chunk) the contiguous ranges split the total weight evenly instead of
    the chunk count."""
    if not contiguous:
        return list(range(task, nchunk, ntasks))
    if weights is None:
        return list(range(task * nchunk // ntasks, (task + 1) * nchunk // ntasks))
    cum = np.concatenate([[0.0], np.cumsum(np.asarray(weights, np.float64))])
    mid = 0.5 * (cum[:-1] + cum[1:])               # a chunk goes where its middle falls
    edges = cum[-1] * np.arange(ntasks + 1) / ntasks
    owner = np.minimum(np.searchsorted(edges, mid, side='right') - 1, ntasks - 1)
    return [int(i) for i in np.where(owner == task)[0]]


def chunk_weights(remap, tlat, tlon, chunks, sample=BALANCE_SAMPLE):
    """Estimated source columns each chunk draws on: the chunk's area in
    source nodes, sum of (target spacing / source spacing)^2 over every
    sample-th target, times sample. The same on every task (same inputs,
    same arithmetic)."""
    w = np.empty(len(chunks))
    for k, (c0, c1) in enumerate(chunks):
        p = unstructured.to_xyz(tlat[c0:c1:sample], tlon[c0:c1:sample])
        h_s, h_t = remap.spacing(p)
        w[k] = float(np.mean((h_t / h_s) ** 2)) * (c1 - c0)
    return w


def split_groups(fps, colb, buffer_gb, overflow=READ_OVERFLOW):
    """Split a task's chunks (their footprints fps, in order) into
    contiguous groups whose source columns fit in buffer_gb, of about equal
    size, so no group is a small leftover that reads as much as a big one.
    One group if everything fits in overflow x buffer_gb. Returns lists of
    positions in fps."""
    total = np.unique(np.concatenate(fps)).size if len(fps) > 1 else fps[0].size
    limit = buffer_gb * 1e9 / colb
    ngroup = 1 if total <= overflow * limit else int(np.ceil(total / limit))
    cap = overflow * limit if ngroup == 1 else limit
    groups, cur, union, done = [], [], None, 0
    for k, fp in enumerate(fps):
        new = fp if union is None else np.union1d(union, fp)
        if cur:
            # the target spreads what is left over the groups left, so early groups
            # rounding up cannot leave a small last one
            left = ngroup - len(groups)
            target = (total - done) / left if left > 1 else np.inf
            if new.size > cap or abs(new.size - target) > abs(union.size - target):
                groups.append(cur)
                done += union.size
                cur, new = [], fp
        cur.append(k)
        union = new
    groups.append(cur)
    return groups


def remap_groups(ic, remap, grid, todo, pairs, buffer_gb, task, log, gap_mb=READ_GAP_MB):
    """IC to IC: yield (i, (c0, c1), reader, budget) for the chunks todo, in
    groups whose source columns fit in buffer_gb (split_groups). For each
    group the source columns all its chunks draw on are read once
    (hiccup.sources.ic.ICCache) and reader serves them. A chunk whose own
    sources do not fit is remapped in smaller blocks of targets (budget
    pairs, against pairs for the others), each reading just its sources."""
    t0 = time.time()
    fps = []
    for i, (c0, c1) in todo:
        lat, lon = grid.coords(slice(c0, c1))
        fps.append(remap.footprint(lat, lon, pairs))
    colb = ICCache.column_bytes(ic)
    groups = split_groups(fps, colb, buffer_gb)
    log(f'task {task}: source columns of {len(todo)} chunks found in {time.time() - t0:.1f} s; '
        f'{len(groups)} read group(s)')
    cap = READ_OVERFLOW * buffer_gb * 1e9 / colb
    gap_bytes = int(gap_mb * 1e6)
    for g in groups:
        if len(g) == 1 and fps[g[0]].size > cap:
            # a group is at least one chunk: read this one block by block instead
            nblock = int(np.ceil(fps[g[0]].size / cap))
            log(f'task {task}: chunk {todo[g[0]][0]}: {fps[g[0]].size} source columns '
                f'({fps[g[0]].size * colb / 1e9:.1f} GB) exceed --read-buffer; remapped in '
                f'about {nblock} blocks, each reading its own sources')
            fps[g[0]] = None

            def reader(idx):
                return ICCache(ic, idx, gap_bytes=gap_bytes).gather(idx)

            yield todo[g[0]][0], todo[g[0]][1], reader, max(1, pairs // nblock)
            continue
        union = fps[g[0]] if len(g) == 1 else np.unique(np.concatenate([fps[k] for k in g]))
        for k in g:
            fps[k] = None
        t1 = time.time()
        cache = ICCache(ic, union, gap_bytes=gap_bytes)
        log(f'task {task}: chunks {todo[g[0]][0]}-{todo[g[-1]][0]}: {union.size} source columns '
            f'({cache.nbytes / 1e9:.1f} GB) read in {time.time() - t1:.1f} s ({cache.reads} reads, '
            f'{cache.bytes_read / 1e9:.1f} GB), rss {rss_gb():.1f} GB')
        del union
        for k in g:
            yield todo[k][0], todo[k][1], cache.gather, pairs
        del cache


def run_chunks(out, cfg, task, ntasks, log, buffer_gb=READ_BUFFER_GB, gap_mb=READ_GAP_MB):
    """Fill this task's chunks that are not yet done. Returns how many it wrote."""
    target = get_target(cfg['target'], cfg['snow_to_ice'])
    with nc.Dataset(cfg['topo']) as t:
        ncol = len(t.dimensions['ncol_d'])
    chunks = chunk_ranges(ncol, cfg['chunk'])
    w = ColumnWriter(out)
    done = w.read_flags('chunk_done')
    kd = cfg['source'] == 'ic' and cfg['horiz'] == 'kdtree'
    if kd and all(done):
        log(f'task {task}/{ntasks}: every chunk is done')
        w.close()
        return 0
    t0 = time.time()
    weights = None
    if kd:
        ic = open_ic(cfg)
        remap, tlat, tlon = build_remap(ic, cfg, task, log)
        t1 = time.time()
        weights = chunk_weights(remap, tlat, tlon, chunks)
        del tlat, tlon
        log(f'task {task}: chunks balanced by estimated source columns in {time.time() - t1:.1f} s')
    mine = [(i, chunks[i]) for i in task_chunks(len(chunks), task, ntasks, kd, weights)]
    todo = [(i, c) for i, c in mine if not done[i]]
    log(f'task {task}/{ntasks}: {len(mine)} chunks, {len(todo)} to do'
        + (f' (estimated {weights[[i for i, _ in mine]].sum() / 1e6:.2f} M of '
           f'{weights.sum() / 1e6:.2f} M source columns)' if kd else ''))
    if not todo:
        w.close()
        if kd:
            ic.close()
        return 0
    if kd:
        what = 'IC opened'
    elif cfg['source'] == 'ic':
        ic, remap = open_ic(cfg), None
        what = 'IC opened'
    else:
        ic = remap = None
        src = load_source(cfg['source'], cfg['atm'], cfg['sfc'], cfg['ab'], cfg['hour'],
                          cfg['snow_to_ice'], log, cfg['date'])
        what = 'source loaded'
    vert = target_vert(cfg)
    grid = TargetGrid(cfg)
    log(f'task {task}: {what} in {time.time() - t0:.0f} s, rss {rss_gb():.1f} GB')
    cw = ChunkWriter(w)
    prev = None
    if remap is not None:
        items = remap_groups(ic, remap, grid, todo, PAIRS_PER_COLUMN * cfg['chunk'], buffer_gb,
                             task, log, gap_mb)
    else:
        items = ((i, c, None, None) for i, c in todo)
    try:
        for i, (c0, c1), reader, budget in items:
            t1 = time.time()
            # missing (masked) values become NaN, so the finite test below catches them
            lat, lon = grid.coords(slice(c0, c1))
            phis = grid.phis(slice(c0, c1))
            if not (np.isfinite(lat).all() and np.isfinite(lon).all() and np.isfinite(phis).all()):
                raise ValueError(f'non-finite topography/coordinates in columns {c0}:{c1}')
            if ic is None:
                out_g, diag, ps_src = process_chunk(src, vert, lat, lon, phis,
                                                    cfg['horiz'] == 'bicubic', cfg['wind_tf_depth'])
            elif remap is not None:
                out_g, diag, ps_src = process_ic_remap(ic, remap, vert, lat, lon, phis,
                                                       cfg['wind_tf_depth'], budget,
                                                       reader=reader)
                reader = None
            else:
                basis = same_columns(ic, c0, c1, lat, lon)
                cols = ic.read(c0, c1)
                rotate_pole_winds(cols, basis, lat, lon)
                out_g, diag, ps_src = process_ic_columns(ic, cols, vert, phis, cfg['wind_tf_depth'])
                del cols
            for name, arr in out_g.items():
                if not np.isfinite(arr).all():
                    raise ValueError(f'non-finite {name} in columns {c0}:{c1}')
            out_g['phis'] = phis
            arrays = target.to_file(out_g)
            arrays['lat'], arrays['lon'] = lat, lon
            compute = time.time() - t1
            waited, wrote = cw.submit(i, c0, arrays)
            if prev is not None:
                log(f'task {task}: cols {prev[0]}:{prev[1]} written in {wrote:.1f} s')
            log(f'task {task}: cols {c0}:{c1} compute {compute:.1f} s, waited {waited:.1f} s for '
                f'the previous write, rss {rss_gb():.1f} GB; '
                f'dz [{diag[:, 0].min():.0f},{diag[:, 0].max():.0f}] m, '
                f'qv removed max {diag[:, 1].max():.3f} kg/m2, '
                f'max |ps - ps_src| {np.abs(out_g["ps"] - ps_src).max():.0f} Pa')
            prev = (c0, c1)
            del out_g, arrays, arr, diag, ps_src   # arr: last field, a view of the tracers
        waited, wrote = cw.wait()
        log(f'task {task}: cols {prev[0]}:{prev[1]} written in {wrote:.1f} s')
    finally:
        try:
            cw.wait()
        finally:
            grid.close()
            w.close()
            if ic is not None:
                ic.close()
    log(f'task {task}: done in {time.time() - t0:.0f} s')
    return len(todo)


def build_remap(ic, cfg, task, log):
    """KD-trees over the IC's columns and the target grid, with the time
    and memory they took in the log (the tree is the part of an IC to IC run
    that grows with the source)."""
    t0 = time.time()
    slat, slon = ic.coords()
    grid = TargetGrid(cfg)
    tlat, tlon = grid.coords()
    grid.close()
    if not (np.isfinite(tlat).all() and np.isfinite(tlon).all()):
        raise ValueError('non-finite topography/coordinates')
    t1 = time.time()
    remap = unstructured.Remap(slat, slon, tlat, tlon)
    remap.tree                          # built here, so the log times it
    del slat, slon
    log(f'task {task}: KD-tree over {remap.nsrc} source columns: coordinates read in '
        f'{t1 - t0:.0f} s, trees built in {time.time() - t1:.0f} s, rss {rss_gb():.1f} GB')
    return remap, tlat, tlon


def same_columns(ic, c0, c1, lat, lon, tol=1.0e-4):
    """With --horiz none the source columns must be the target columns: compare
    the IC's own coordinates, where it has them, and those of --src-topo, if
    given, with lat_d, lon_d. tol [deg] allows for coordinates stored in
    float32. Longitudes at the poles may differ. --src-topo may also have
    the same nodes under another cubed_sphere_map (an IC made from it with
    --cubed-sphere-map), but only when the IC has coordinates of its own and
    they match the target: without them nothing shows the columns were moved.
    Returns the source's own lat, lon (the IC's, else those of --src-topo,
    else None), whose longitudes define the east/north basis of its winds."""
    basis, ic_matched = None, False
    for what, (slat, slon) in (('the IC', ic.lat_lon(c0, c1)),
                               ('--src-topo', ic.topo_lat_lon(c0, c1))):
        if slat is None:
            continue
        if basis is None:
            basis = (slat, slon)
        bad = off_nodes(slat, slon, lat, lon, tol)
        if not bad.any():
            ic_matched = ic_matched or what == 'the IC'
            continue
        other = same_nodes_other_map(slat, slon, lat, lon, ic.ncol)
        if what == '--src-topo' and other and ic_matched:
            continue        # the same nodes under another cubed_sphere_map
        hint = ''
        if other and what == 'the IC':
            hint = (': its nodes are the same under another cubed_sphere_map, so give '
                    '--cubed-sphere-map for the map it is on, or use --horiz kdtree')
        elif other:
            hint = (': its nodes are the same under another cubed_sphere_map, and the IC has '
                    'no lat, lon of its own to show its columns were moved there')
        k = int(np.argmax(bad))
        raise ValueError(f'--horiz none: column {c0 + k} of {what} is at ({slat[k]:.6f}, '
                         f'{slon[k]:.6f}), the target at ({lat[k]:.6f}, {lon[k]:.6f}); '
                         f'{what} is not on the --topo grid{hint}')
    return basis


def rotate_pole_winds(cols, basis, lat, lon, tol=1.0e-4):
    """With --horiz none, a column on a pole can carry a different longitude
    in the source than in --topo, and its (u, v) are east/north for the
    source's longitude. Takes those winds to the target's basis, as 3D
    vectors; every other column is left untouched."""
    if basis is None:
        return
    slat, slon = basis
    dlon = np.abs((slon - lon + 180.0) % 360.0 - 180.0)
    k = np.flatnonzero(dlon > tol)
    if k.size == 0:
        return
    u = np.ascontiguousarray(cols['u'][k], np.float64)
    v = np.ascontiguousarray(cols['v'][k], np.float64)
    ptr = np.arange(k.size + 1, dtype=np.int64)
    col = np.arange(k.size, dtype=np.int64)
    uo, vo = np.empty_like(u), np.empty_like(v)
    unstructured.apply_wind(u, v, np.ascontiguousarray(slat[k]), np.ascontiguousarray(slon[k]),
                            ptr, col, np.ones(k.size), np.ascontiguousarray(lat[k]),
                            np.ascontiguousarray(lon[k]), uo, vo)
    cols['u'][k], cols['v'][k] = uo, vo


def wait_for_chunks(out, wait, log):
    """Wait until every chunk_done flag is set. Gives up after wait seconds
    without progress. Returns the number of chunks still missing."""
    w = ColumnWriter(out)
    last, t_last = -1, time.time()
    try:
        while True:
            flags = w.read_flags('chunk_done')
            missing = len(flags) - sum(1 for f in flags if f)
            if missing == 0:
                return 0
            if missing != last:
                last, t_last = missing, time.time()
                log(f'task 0: waiting for {missing} of {len(flags)} chunks')
            elif time.time() - t_last > wait:
                return missing
            time.sleep(POLL)
    finally:
        w.close()


# --------------------------------------------------------------------------------------------------
# Entry point
def make_ic(out, cfg, task=None, ntasks=None, force=False, wait=1800.0, check=True,
            nsample=20000, log=print, stripe=STRIPE_COUNT, buffer_gb=READ_BUFFER_GB,
            gap_mb=READ_GAP_MB):
    """Create, fill and check out. Returns 0 on success, 1 if the check
    failed, 2 if chunks are still missing when task 0 gives up waiting."""
    s_task, s_ntasks, run_id = slurm_task()
    task = s_task if task is None else task
    ntasks = s_ntasks if ntasks is None else ntasks
    ref = cfg.get('ref')
    cfg = prepare(out, cfg, task, ntasks, force, run_id, wait, log, stripe)
    ref = ref or cfg.get('ref')      # a reference given now wins over the stored one
    run_chunks(out, cfg, task, ntasks, log, buffer_gb, gap_mb)
    if task != 0:
        return 0
    missing = wait_for_chunks(out, wait, log)
    if missing:
        log(f'task 0: {missing} chunks still missing after waiting {wait:.0f} s; '
            'rerun the same command to finish them')
        return 2
    if not check:
        return 0
    ok, _ = check_and_record(out, nsample, ref, log)
    return 0 if ok else 1


def check_and_record(out, nsample=20000, ref=None, log=print):
    """Run the sampled check and store its result in the file."""
    ok, lines = run_check(out, nsample=nsample, ref_pl=ref)
    for line in lines:
        log(line)
    w = ColumnWriter(out)
    w.write_text('check_status', 'passed' if ok else 'failed')
    w.write_text('check_report', '\n'.join(lines))
    w.close()
    return ok, lines
