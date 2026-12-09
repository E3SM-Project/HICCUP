"""
hiccup get: download source data, named as hiccup ic --src-dir and hiccup
sstice expect.

  era5-ml     ERA5 analysis on its 137 model levels from the Copernicus CDS
              (reanalysis-era5-complete, served from MARS tape). Tape
              retrievals queue for minutes to days, so submitting and
              downloading are separate steps:
                hiccup get era5-ml submit   --dir DIR --date 2011-05-19 --hour 18
                hiccup get era5-ml status   --dir DIR
                hiccup get era5-ml download --dir DIR
              Request ids are kept in DIR/cds_requests.json, so several dates
              can share a directory. Each download is converted to the netCDF
              files and ab.txt that hiccup ic reads, when the ecCodes
              command-line tools are on the PATH (E3SM-Unified has them).
              Needs the ecmwf-datastores-client package and ~/.cdsapirc.
  noaa-oisst  NOAA OISST v2 daily SST and ice for one year, from NOAA PSL:
                hiccup get noaa-oisst --dir DIR --year 2011
"""
import datetime
import json
import os
import shutil
import subprocess
import tempfile
import urllib.request

OISST_URL = 'https://downloads.psl.noaa.gov/Datasets/noaa.oisst.v2.highres'
ECCODES_TOOLS = ['grib_to_netcdf', 'grib_get', 'grib_copy', 'grib_filter']


# --------------------------------------------------------------------------------------------------
# ERA5 model levels
def era5_ml_requests(date, hour, grid='0.25'):
    """{target file: CDS request} for one analysis time."""
    common = {
        'class': 'ea', 'expver': '1', 'stream': 'oper', 'type': 'an',
        'levtype': 'ml', 'date': date, 'time': f'{hour:02d}:00:00',
        # MARS interpolates to a regular lat-lon grid (90 -> -90, 0 -> 360-dx)
        'grid': f'{grid}/{grid}',
    }
    stem = f'ERA5.ml.{date}.{hour:02d}'
    return {
        # 3D fields on all 137 levels: crwc, cswc, t, u, v, q, o3, clwc, ciwc
        f'{stem}.3d.grib': {**common, 'levelist': '1/to/137',
                            'param': '75/76/130/131/132/133/203/246/247'},
        # lnsp and surface geopotential z, which are archived on model level 1
        f'{stem}.sfc.grib': {**common, 'levelist': '1', 'param': '129/152'},
    }


def cds_client():
    """CDS client with url and key from ~/.cdsapirc (the key is never printed)."""
    try:
        from ecmwf.datastores import Client
    except ImportError:
        raise SystemExit('hiccup get era5-ml needs the ecmwf-datastores-client package '
                         '(pip install ecmwf-datastores-client)')
    cfg = {}
    with open(os.path.expanduser('~/.cdsapirc')) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith('#') and ':' in line:
                k, v = line.split(':', 1)
                cfg[k.strip()] = v.strip()
    return Client(url=cfg['url'], key=cfg['key'])


def era5_ml(action, d, date=None, hour=None, grid='0.25', client=None, log=print):
    """submit, status or download (and convert) ERA5 model-level requests
    recorded in d/cds_requests.json. Returns 0, or 1 if nothing is recorded."""
    id_file = os.path.join(d, 'cds_requests.json')
    ids = {}
    if os.path.exists(id_file):
        with open(id_file) as f:
            ids = json.load(f)
    if action != 'submit' and not ids:
        log(f'no requests recorded in {id_file}')
        return 1
    os.makedirs(d, exist_ok=True)
    c = client or cds_client()
    if action == 'submit':
        for target, req in era5_ml_requests(date, hour, grid).items():
            if target in ids:
                log(f'{target}: already submitted ({ids[target]}), skipping')
                continue
            ids[target] = c.submit('reanalysis-era5-complete', req).request_id
            log(f'submitted {target}: {ids[target]}')
            with open(id_file, 'w') as f:                # record after each submit
                json.dump(ids, f, indent=2)
        return 0
    for target, rid in ids.items():
        r = c.get_remote(rid)
        log(f'{target}: {rid} {r.status}')
        path = os.path.join(d, target)
        if action == 'download' and r.status == 'successful' and not os.path.exists(path):
            r.download(path + '.part')
            os.replace(path + '.part', path)
            log(f'  -> {path}')
    if action == 'download':
        for target in ids:
            if target.endswith('.3d.grib'):
                prefix = os.path.join(d, target[:-len('.3d.grib')])
                if all(os.path.exists(f'{prefix}.{p}.grib') for p in ('3d', 'sfc')):
                    convert_grib(prefix, log)
    return 0


# --------------------------------------------------------------------------------------------------
# GRIB to netCDF
def convert_grib(prefix, log=print):
    """PREFIX.{3d,sfc}.grib -> PREFIX.{3d,sfc}.nc and PREFIX.ab.txt (half-level
    a [Pa] and b, top to bottom, from the GRIB pv array), as
    scripts/grib_to_nc.sh does. Skips files that exist; returns False when the
    ecCodes tools are missing."""
    missing = [t for t in ECCODES_TOOLS if not shutil.which(t)]
    if missing:
        log(f'{prefix}: ecCodes tools not found ({", ".join(missing)}); convert later with '
            f'scripts/grib_to_nc.sh {prefix}')
        return False
    run = lambda *cmd: subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
    grid = run('grib_get', '-w', 'count=1', '-p', 'gridType', f'{prefix}.3d.grib').strip()
    if grid != 'regular_ll':
        raise ValueError(f'{prefix}.3d.grib: gridType {grid}; request a regular lat-lon grid')
    for part in ('3d', 'sfc'):
        nc_file = f'{prefix}.{part}.nc'
        if not os.path.exists(nc_file):
            # -D NC_FLOAT: no packing (packed shorts lose precision); -k 3: netCDF-4.
            # Written under a temporary name, so a failed run leaves nothing to skip.
            tmp = nc_file + '.part'
            if os.path.exists(tmp):
                os.remove(tmp)
            run('grib_to_netcdf', '-D', 'NC_FLOAT', '-k', '3', '-o', tmp, f'{prefix}.{part}.grib')
            os.replace(tmp, nc_file)
            log(f'  -> {nc_file}')
    ab_file = f'{prefix}.ab.txt'
    if not os.path.exists(ab_file):
        with tempfile.TemporaryDirectory() as tmp:
            rules, first = os.path.join(tmp, 'rules'), os.path.join(tmp, 'first.grib')
            with open(rules, 'w') as f:
                f.write('print "[pv%.15g!1]";\n')
            run('grib_copy', '-w', 'count=1', f'{prefix}.3d.grib', first)
            pv = [float(x) for x in run('grib_filter', rules, first).split()]
        write_ab(pv, ab_file + '.part')
        os.replace(ab_file + '.part', ab_file)
        log(f'  -> {ab_file} ({len(pv) // 2 - 1} levels)')
    return True


def write_ab(pv, path):
    """Write the GRIB pv array (all a values, then all b values) as two columns."""
    if len(pv) % 2 or len(pv) <= 2:
        raise ValueError(f'unexpected pv length {len(pv)}')
    n = len(pv) // 2
    with open(path, 'w') as f:
        for a, b in zip(pv[:n], pv[n:]):
            f.write(f'{a:.15g}\t{b:.15g}\n')


# --------------------------------------------------------------------------------------------------
# NOAA OISST
def noaa_oisst(d, year, log=print, opener=urllib.request.urlopen):
    """sst.day.mean.YEAR.nc and icec.day.mean.YEAR.nc into d (skips files that
    exist; downloads to a .part file first)."""
    if not 1981 <= int(year) <= datetime.date.today().year:
        raise ValueError(f'no OISST v2 data for {year}')
    os.makedirs(d, exist_ok=True)
    paths = []
    for var in ('sst', 'icec'):
        name = f'{var}.day.mean.{int(year)}.nc'
        path = os.path.join(d, name)
        paths.append(path)
        if os.path.exists(path):
            log(f'{path} exists, skipping')
            continue
        log(f'downloading {OISST_URL}/{name}')
        with opener(f'{OISST_URL}/{name}') as r, open(path + '.part', 'wb') as f:
            shutil.copyfileobj(r, f, 16 << 20)
        os.replace(path + '.part', path)
        log(f'  -> {path}')
    return paths
