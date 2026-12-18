"""
Command line interface.

  hiccup ic     make an IC file: create, fill and check in one call. Run it the
                same way on one process or under srun with one task per node;
                rerun it to resume
  hiccup sstice SST and sea-ice file for the data ocean, from NOAA OISST or ERA5
  hiccup get    download ERA5 model-level analyses (CDS) or NOAA OISST
  hiccup check  check sampled columns of an IC file again
"""
import argparse
import os
import sys

from hiccup import __version__, sources
from hiccup.targets import TARGETS


# --------------------------------------------------------------------------------------------------
# hiccup ic
def cmd_ic(a, p):
    from hiccup.ic import make_config, make_ic
    if a.source == 'ic' and a.src_dir:
        p.error('--source ic takes the IC file with --atm, not --src-dir')
    found = sources.find_files(a.source, a.src_dir, a.date, a.hour) if a.src_dir else {}
    atm = a.atm or found.get('atm')
    sfc = a.sfc or found.get('sfc')
    ab = a.ab or found.get('ab')
    ref = a.ref_pl or found.get('ref')
    if not atm:
        p.error(f'no {a.source} file for {a.date} {a.hour:02d}Z in {a.src_dir}'
                if a.src_dir else 'give --src-dir or --atm')
    for opt in sources.needs(a.source):
        if not {'sfc': sfc, 'ab': ab}[opt]:
            p.error(f'--source {a.source} needs --{opt} (or a --src-dir that holds it)')
    for f in [atm, sfc, ab, ref, a.topo, a.vert, a.src_topo, a.topo_coords]:
        if f and f != 'same' and not os.path.isfile(f):
            p.error(f'missing input: {f}')
    try:
        cfg = make_config(target=a.target, source=a.source, atm=atm, sfc=sfc, ab=ab, topo=a.topo,
                          vert=a.vert, date=a.date, hour=a.hour, horiz=a.horiz,
                          wind_tf_depth=a.wind_tf_depth, snow_to_ice=a.snow_to_ice, chunk=a.chunk,
                          ref=ref, src_topo=a.src_topo, topo_coords=a.topo_coords,
                          cubed_sphere_map=a.cubed_sphere_map)
    except ValueError as e:
        p.error(str(e))
    log = lambda s: print(s, flush=True)
    return make_ic(a.out, cfg, task=a.task, ntasks=a.ntasks, force=a.force, wait=a.wait,
                   check=a.check, nsample=a.nsample, log=log, stripe=a.stripe_count,
                   buffer_gb=a.read_buffer, gap_mb=a.read_gap)


# --------------------------------------------------------------------------------------------------
# hiccup check
def cmd_check(a, p):
    import json

    import netCDF4 as nc

    from hiccup.ic import check_and_record
    if not os.path.isfile(a.out):
        p.error(f'no such file: {a.out}')
    ref = a.ref_pl
    if ref is None:
        with nc.Dataset(a.out) as o:
            ref = json.loads(o.hiccup_config).get('ref')
    ok, _ = check_and_record(a.out, a.nsample, ref, lambda s: print(s, flush=True))
    return 0 if ok else 1


# --------------------------------------------------------------------------------------------------
# hiccup sstice
def cmd_sstice(a, p):
    from hiccup.sstice import make_sstice
    if a.source == 'noaa' and not (a.sst and a.ice):
        p.error('--source noaa needs --sst and --ice')
    if a.source == 'era5' and not (a.sfc or a.sst):
        p.error('--source era5 needs --sfc (a file with sst and siconc)')
    if a.source == 'era5' and a.hour is None:
        p.error('--source era5 needs --hour')
    for f in (a.sst, a.ice, a.sfc):
        if f and not os.path.isfile(f):
            p.error(f'missing input: {f}')
    return make_sstice(a.out, a.source, a.date, a.hour, sst=a.sst, ice=a.ice, sfc=a.sfc,
                       res=a.res, log=lambda s: print(s, flush=True))


# --------------------------------------------------------------------------------------------------
# hiccup get
def cmd_get(a, p):
    import datetime

    from hiccup import get
    log = lambda s: print(s, flush=True)
    if a.what == 'noaa-oisst':
        get.noaa_oisst(a.dir, a.year, log)
        return 0
    if a.action == 'submit':
        if a.date is None or a.hour is None:
            p.error('submit needs --date and --hour')
        try:
            datetime.date.fromisoformat(a.date)
        except ValueError:
            p.error(f'--date {a.date}: use YYYY-MM-DD')
        if not 0 <= a.hour <= 23:
            p.error('--hour must be 0-23')
    return get.era5_ml(a.action, a.dir, a.date, a.hour, a.grid, log=log)


# --------------------------------------------------------------------------------------------------
# Parser
def parser():
    p = argparse.ArgumentParser(prog='hiccup', description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--version', action='version', version=f'hiccup {__version__}')
    sp = p.add_subparsers(dest='cmd', required=True)

    i = sp.add_parser('ic', help='make an IC file (create, fill, check; rerun to resume)')
    i.add_argument('--out', required=True, help='output IC file (CDF5)')
    i.add_argument('--source', choices=sources.SOURCES + ['ic'], required=True,
                   help='source and level type (model levels preferred); ic: an existing EAMxx '
                        'or EAM IC file (--atm), on any np4 grid (--horiz kdtree) or on the '
                        'target grid (--horiz none)')
    i.add_argument('--src-dir', help='directory with source files named as the download '
                   'scripts write them; --atm, --sfc, --ab, --ref-pl override single files')
    i.add_argument('--atm', help='3D fields (netCDF); MERRA-2: the whole file; ic: the IC file')
    i.add_argument('--sfc', help='era5/ifs-ml: lnsp and z on level 1; era5-pl: sp and z')
    i.add_argument('--ab', help='era5/ifs-ml: half-level a [Pa] b (text, from GRIB pv)')
    i.add_argument('--topo', required=True, help='topography file with PHIS_d and lat_d, lon_d '
                   '(or see --topo-coords); sets the target grid and column order')
    i.add_argument('--topo-coords', help='file with lat, lon (or lat_d, lon_d) of the --topo nodes '
                   'in the same column order, such as an IC on that grid, for a topography file '
                   'without lat_d, lon_d')
    i.add_argument('--cubed-sphere-map', type=int, choices=[0, 2],
                   help='put the nodes of a uniform np4 grid where HOMME\'s cubed_sphere_map 0 '
                        '(EAMxx np4 grids) or 2 (pg2 grids) has them (default: the coordinates '
                        'as given)')
    i.add_argument('--vert', required=True, help='vertical grid file (hyam, hybm, hyai, hybi, P0), '
                   'or "same" to keep the source\'s hybrid levels')
    i.add_argument('--src-topo', help='ic: topography file (PHIS_d) the source IC was made for; '
                   'required unless HICCUP 2 made the IC')
    i.add_argument('--date', required=True, help='YYYY-MM-DD')
    i.add_argument('--hour', required=True, type=int)
    i.add_argument('--target', choices=TARGETS, default='eamxx')
    i.add_argument('--horiz', choices=['bicubic', 'bilinear', 'kdtree', 'none'],
                   help='horizontal interpolation (default bicubic; kdtree for --source ic): '
                        'kdtree: local linear fit, or a Gaussian average where the target is '
                        'coarser, from an IC on another grid; none: the source is an IC on the '
                        'target grid')
    i.add_argument('--wind-tf-depth', type=float, default=15000.0,
                   help='U/V: depth [Pa] over which the vertical lookup blends from terrain-following '
                        '(at the surface) to pressure matching; 0 = pressure matching (default 15000). '
                        'Increased per column to twice the depth of the model surface below the source '
                        'surface where that is larger (deep valleys)')
    i.add_argument('--no-snow-to-ice', dest='snow_to_ice', action='store_false',
                   help='do not add snow (ERA5/IFS cswc) to cloud ice')
    i.add_argument('--chunk', type=int, default=1_000_000, help='columns per work unit')
    i.add_argument('--ref-pl', help='pressure-level file with z (ERA5) or H (MERRA-2) at 500 hPa, '
                   'for the hydrostatic check')
    i.add_argument('--task', type=int, help='this task (default: SLURM_PROCID or 0)')
    i.add_argument('--ntasks', type=int, help='number of tasks (default: SLURM_NTASKS or 1)')
    i.add_argument('--force', action='store_true', help='start over if the output exists')
    i.add_argument('--wait', type=float, default=1800.0,
                   help='seconds to wait for task 0 to create the file, and for task 0 to wait on '
                        'other tasks without progress (default 1800)')
    i.add_argument('--no-check', dest='check', action='store_false',
                   help='skip the check once every chunk is done')
    i.add_argument('--nsample', type=int, default=20000, help='columns to sample in the check')
    i.add_argument('--read-buffer', type=float, default=32.0,
                   help='--horiz kdtree: GB of source columns each task holds in memory; a '
                        'task reads the source columns its chunks need once per buffer-full '
                        '(default 32)')
    i.add_argument('--read-gap', type=float, default=4.0,
                   help='--horiz kdtree: MB (per variable) of unneeded source columns read through '
                        'rather than starting a new read; larger means fewer, bigger reads '
                        '(default 4)')
    i.add_argument('--stripe-count', type=int, default=32,
                   help='Lustre OSTs to stripe a new output file over, with 16 MiB stripes '
                        '(default 32; 0 keeps the directory default; ignored off Lustre)')
    i.set_defaults(func=cmd_ic)

    s = sp.add_parser('sstice', help='SST and sea-ice file for the data ocean (docn)')
    s.add_argument('--out', required=True, help='output file (netCDF4)')
    s.add_argument('--source', choices=['noaa', 'era5'], required=True,
                   help='noaa: OISST v2 daily (sst.day.mean.YYYY.nc, icec.day.mean.YYYY.nc); '
                        'era5: a surface file with sst and siconc')
    s.add_argument('--sst', help='noaa: the sst file')
    s.add_argument('--ice', help='noaa: the icec file')
    s.add_argument('--sfc', help='era5: file with sst and siconc')
    s.add_argument('--date', required=True, help='YYYY-MM-DD')
    s.add_argument('--hour', type=int, help='era5: analysis hour (NOAA is daily)')
    s.add_argument('--res', type=float, default=1.0, help='output grid spacing [deg] (default 1)')
    s.set_defaults(func=cmd_sstice)

    g = sp.add_parser('get', help='download source data (ERA5 model levels, NOAA OISST)',
                      description='Download source data, named as hiccup ic --src-dir and '
                                  'hiccup sstice expect.')
    gs = g.add_subparsers(dest='what', required=True)
    e = gs.add_parser('era5-ml', help='ERA5 on model levels from CDS (submit, then download)')
    e.add_argument('action', choices=['submit', 'status', 'download'],
                   help='submit a request; show the status of recorded requests; download '
                        'finished ones and convert them to netCDF')
    e.add_argument('--dir', required=True, help='download directory (holds cds_requests.json)')
    e.add_argument('--date', help='YYYY-MM-DD (submit)')
    e.add_argument('--hour', type=int, help='analysis hour, 0-23 (submit)')
    e.add_argument('--grid', default='0.25', help='grid spacing [deg] (default 0.25, native)')
    n = gs.add_parser('noaa-oisst', help='NOAA OISST v2 daily SST and ice for one year')
    n.add_argument('--dir', required=True)
    n.add_argument('--year', type=int, required=True)
    g.set_defaults(func=cmd_get)

    c = sp.add_parser('check', help='check sampled columns of an IC file')
    c.add_argument('--out', required=True)
    c.add_argument('--nsample', type=int, default=20000)
    c.add_argument('--ref-pl', help='pressure-level file with z (ERA5) or H (MERRA-2) at 500 hPa '
                   '(default: the one recorded when the file was made)')
    c.set_defaults(func=cmd_check)
    return p


def main(argv=None):
    p = parser()
    a = p.parse_args(argv)
    sys.exit(a.func(a, p))
