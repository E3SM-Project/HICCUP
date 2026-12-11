"""
Source data readers. Every reader returns a Source (hiccup.sources.source).

  era5-ml, ifs-ml  ERA5 or IFS analysis on model levels (any number of levels),
                   MARS/CDS GRIB converted to netCDF (scripts/grib_to_nc.sh)
  era5-pl          ERA5 on pressure levels (CDS netCDF)
  merra2-ml        MERRA-2 inst3_3d_asm_Nv (72 model levels)
  merra2-pl        MERRA-2 inst3_3d_asm_Np (42 pressure levels)

To use another analysis, build a Source from it in memory and pass it to
hiccup.pipeline.process_chunk.
"""
import glob
import os

from hiccup.sources.ecmwf import read_ecmwf_ml, read_era5_pl
from hiccup.sources.merra2 import read_merra2_ml, read_merra2_pl
from hiccup.sources.source import Source

SOURCES = ['era5-ml', 'ifs-ml', 'era5-pl', 'merra2-ml', 'merra2-pl']

# fields every source must provide, and the optional snow field
FIELDS = ['t', 'q', 'u', 'v', 'clwc', 'ciwc', 'o3']
SNOW = 'cswc'


# --------------------------------------------------------------------------------------------------
# Reading
def read_source(kind, atm, sfc, ab, fields, hour, date=None):
    """Read one source analysis at the given hour (and date, YYYY-MM-DD, if given)."""
    if kind in ('era5-ml', 'ifs-ml'):
        return read_ecmwf_ml(atm, sfc, ab, fields, hour, date)
    if kind == 'era5-pl':
        return read_era5_pl(atm, sfc, fields, hour, date)
    if kind == 'merra2-ml':
        return read_merra2_ml(atm, fields, hour, date)
    if kind == 'merra2-pl':
        return read_merra2_pl(atm, fields, hour, date)
    raise ValueError(f'unknown source {kind}')


def needs(kind):
    """Which of --sfc and --ab a source needs, besides --atm."""
    return {'era5-ml': ('sfc', 'ab'), 'ifs-ml': ('sfc', 'ab'), 'era5-pl': ('sfc',)}.get(kind, ())


# --------------------------------------------------------------------------------------------------
# File names in a source directory
def find_files(kind, src_dir, date, hour):
    """Source files in src_dir, named as the download scripts write them:
      era5-ml, ifs-ml  {ERA5,IFS}.ml.<date>.<hh>.{3d.nc,sfc.nc,ab.txt}
      era5-pl          ERA5.{atm,sfc}.<date>.<hh>.nc
      merra2-ml        MERRA2_*.inst3_3d_asm_Nv.<yyyymmdd>.nc4
      merra2-pl        MERRA2_*.inst3_3d_asm_Np.<yyyymmdd>.nc4
    Returns dict(atm, sfc, ab, ref), with None where a file does not apply or
    is not there. ref is a pressure-level file with z500 (ERA5 z, MERRA-2 H)
    for the hydrostatic check, when one is present."""
    hh = f'{int(hour):02d}'
    ymd = date.replace('-', '')

    def first(pattern):
        hits = sorted(glob.glob(os.path.join(src_dir, pattern)))
        return hits[0] if hits else None

    def exists(name):
        path = os.path.join(src_dir, name)
        return path if os.path.isfile(path) else None

    era5_pl = exists(f'ERA5.atm.{date}.{hh}.nc')
    if kind in ('era5-ml', 'ifs-ml'):
        stem = f'{"ERA5" if kind == "era5-ml" else "IFS"}.ml.{date}.{hh}'
        return dict(atm=exists(f'{stem}.3d.nc'), sfc=exists(f'{stem}.sfc.nc'),
                    ab=exists(f'{stem}.ab.txt'), ref=era5_pl)
    if kind == 'era5-pl':
        return dict(atm=era5_pl, sfc=exists(f'ERA5.sfc.{date}.{hh}.nc'), ab=None, ref=era5_pl)
    if kind == 'merra2-ml':
        return dict(atm=first(f'MERRA2_*.inst3_3d_asm_Nv.{ymd}.nc4'), sfc=None, ab=None,
                    ref=first(f'MERRA2_*.inst3_3d_asm_Np.{ymd}.nc4'))
    if kind == 'merra2-pl':
        atm = first(f'MERRA2_*.inst3_3d_asm_Np.{ymd}.nc4')
        return dict(atm=atm, sfc=None, ab=None, ref=atm)
    raise ValueError(f'unknown source {kind}')
