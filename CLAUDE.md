# HICCUP - Claude Code Guide

## Project Overview

**HICCUP 2.0** (Hindcast Initial Condition Creation Utility/Processor) makes E3SM atmosphere initial conditions (EAMxx or EAM) from reanalysis (ERA5, IFS, MERRA-2) or an existing IC in one pass over blocks of columns: horizontal interpolation from the regular lat-lon source grid (or, for an IC on another np4 grid, a KD-tree local linear fit or Gaussian average), the standardized surface adjustment (`surface-adjust v1`), vertical remap, state adjustment, and a direct write into one CDF5 file. It is built on Ben Hillman's eamxx-reanalysis-ic. HICCUP 1.x lives at tag `v1.1.0` and branch `maint/v1`.

## Directory Structure

```
hiccup/
  cli.py          # `hiccup ic`, `hiccup sstice`, `hiccup get`, `hiccup check` (hiccup.cli:main)
  ic.py           # driver: create output, fill chunks, restart flags, check
  pipeline.py     # one chunk: load source, horizontal + column kernels, no I/O
  sources/        # readers returning a Source (ecmwf.py, merra2.py, common.py, source.py);
                  #   ic.py reads an existing IC chunk by chunk, or the columns a block needs
  horiz.py        # stencils, scalar/tracer/wind interpolation from lat-lon grids (numba)
  unstructured.py # IC to IC: KD-tree weights (scipy) and apply kernels (numba)
  surface.py      # surface-adjust v1: numba helpers + adjust_columns public API
  column.py       # column_kernel: surface adjust, vertical remap, state adjustment
  targets.py      # output names/units/layout per target model (EAMxx, EAM)
  writer.py       # lock-free CDF5 column writer, chunk_done flags
  check.py        # sampled validation
  constants.py    # EAMxx constants and Murphy-Koop saturation (drift test: tests/test_constants.py)
  sstice.py       # SST and sea ice for docn (pure numpy)
  get.py          # downloads: ERA5 model levels from CDS, NOAA OISST
scripts/          # download and GRIB conversion scripts, sbatch wrapper
docs/method.md    # one-page method description; keep it in step with surface.py and column.py
CHANGELOG.md      # release notes
tests/            # pytest: kernels, surface regression, end to end
files_vert/       # vertical coordinate files
test_data/        # low-res ERA5 pressure-level data, ne30 topography, NOAA SST/ice
```

## Install and test

```bash
pip install -e './[test]'
python -m pytest -q
```

## Coding Conventions

- **Indentation:** 4 spaces
- **Naming:** snake_case functions and variables; constants ALL_CAPS
- **Section separators:** a dashed comment line on its own, ending at column 100 for major sections (`# ` + 98 dashes) or column 80 for minor ones (`# ` + 78 dashes), with the description on the next line. Never put text inside the separator line.
- **Kernels:** numba `@njit(cache=True)`, parallel over columns with `prange`. Keep arithmetic order when refactoring; outputs are checked bit for bit against Ben's code.
- **Surface adjustment:** any change to its numbers must bump `SURFACE_ADJUST_METHOD` in `hiccup/surface.py` and the stored answers in `tests/test_surface.py`.
- **Restart state** lives in the output file (`chunk_done`); do not add side files.

## Repositories

Work happens on the fork whannah1/HICCUP. Upstream E3SM-Project/HICCUP tags and branches are made by hand by Walter.
