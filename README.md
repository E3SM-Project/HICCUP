# HICCUP 2.0

HICCUP (Hindcast Initial Condition Creation Utility/Processor) makes E3SM atmosphere initial conditions from reanalysis.

HICCUP 1.x built each IC as a chain of whole-file steps: a precomputed map file, then one temporary file per variable, rewritten at every stage. On the CONUS RRM grids that took most of a day on one node, wrote several times the size of the final file to disk, and could not restart. Version 2.0 is a rewrite around Ben Hillman's [eamxx-reanalysis-ic](https://github.com/brhillman/eamxx-reanalysis-ic). It reads the source once, then interpolates, adjusts and writes each block of columns in one pass, so there are no map files, no NCO or TempestRemap, and no temporary files. Ben's numerical kernels are used as they stand, and his comparison of the method with HICCUP 1.x is in his repository's `docs/`.

HICCUP 1.x stays available at the `v1.1.0` tag and on the `maint/v1` branch, which is also where nudging data, CAMS chemistry and perturbed ensembles live.

This branch is phase 2 of the rewrite: EAMxx output from ERA5, IFS or MERRA-2. EAM output, horizontal-only and vertical-only runs, SST and sea ice, downloads through `hiccup get`, and IC-to-IC remapping are still to come.

## Install

```bash
pip install ./            # numpy, numba, netCDF4
```

On Perlmutter, E3SM-Unified already has all three dependencies, so `pip install --user ./` on top of it is enough.

## Make an IC

One command makes one IC file. Run it on a laptop for ne30, or under `srun` with one task per node for a large RRM grid. Rerunning the same command resumes.

```bash
# small grid, one process
hiccup ic --source era5-ml --src-dir $SRC --date 2011-05-19 --hour 18 \
          --topo topo.nc --vert files_vert/L128_for_E3SMv4_c20260820.nc --out IC.nc

# large RRM grid: the same arguments, one task per node
srun -N 8 --ntasks-per-node=1 -c 256 hiccup ic <same arguments>
```

`scripts/run_hiccup_ic.sh` wraps the `srun` call in an sbatch script for Perlmutter CPU nodes.

What each task does:

1. Task 0 creates the output if it does not exist, with the run settings in its global attributes. It writes the CDF5 header itself and sizes the file without writing any data, so this takes well under a second on any grid. On Lustre the new file is striped over 32 OSTs (`--stripe-count`). The other tasks wait for it. A rerun with different settings is refused unless `--force` is given.
2. Each task reads the source into memory, then fills its share of column chunks (`--chunk`, 1M columns by default), skipping chunks already done. Each chunk is written straight into its byte range of the file by a background thread while the next chunk is computed, and then its flag in the `chunk_done` variable is set. Restart state lives in the output file, so there is nothing else to clean up.
3. Once every chunk is done, task 0 checks sampled columns and writes the result into `check_status` and `check_report`, as well as the log. `hiccup check --out IC.nc` runs the check again.

The check covers completeness, finite values and ranges, non-negative moisture and ozone, supersaturation, agreement of `phis` with the topography file, and hydrostatic consistency: the 500 hPa height recomputed from ps, T, qv and `PHIS_d`, against the source's analysed 500 hPa height. The last one needs a pressure-level file with ERA5 `z` or MERRA-2 `H` (`--ref-pl`, or found in `--src-dir`).

### Inputs

| `--source` | Data | Files (`--src-dir` finds them by these names) | How to get them |
|---|---|---|---|
| `era5-ml` | ERA5, 137 hybrid levels | `ERA5.ml.<date>.<hh>.{3d.nc,sfc.nc,ab.txt}` | `scripts/request_era5_ml.py`, then `scripts/grib_to_nc.sh` |
| `ifs-ml` | IFS operational analysis, 91 or 137 levels | `IFS.ml.<date>.<hh>.{3d.nc,sfc.nc,ab.txt}` | `scripts/request_ifs_ml.py` (MARS access), then `scripts/grib_to_nc.sh` |
| `merra2-ml` | MERRA-2 `inst3_3d_asm_Nv`, 72 levels | `MERRA2_*.inst3_3d_asm_Nv.<yyyymmdd>.nc4` | `scripts/download_merra2_nv.sh` |
| `era5-pl` | ERA5, 37 pressure levels | `ERA5.{atm,sfc}.<date>.<hh>.nc` | CDS |
| `merra2-pl` | MERRA-2 `inst3_3d_asm_Np`, 42 pressure levels | `MERRA2_*.inst3_3d_asm_Np.<yyyymmdd>.nc4` | GES DISC |

`--atm`, `--sfc` and `--ab` name files directly instead. Use model levels when you can. With pressure-level input, levels that are underground at neighbouring source points leak into the horizontal interpolation near steep terrain, and the source column is already tens of meters off its own analysed 500 hPa height over the big mountain ranges before any adjustment.

The target grid comes from a topography file with `lat_d`, `lon_d` and `PHIS_d`, and the output columns follow its `ncol_d` order. The target levels come from a vertical grid file with `hyam`, `hybm`, `hyai`, `hybi` (and optionally `P0`), such as those in `files_vert/`.

## Method

1. **Horizontal**, from the regular lat-lon source grid to each target node, along the source levels. Bicubic (Keys) by default, bilinear with `--horiz bilinear`. Moisture, condensate and ozone are limited to the range of the surrounding 2x2 source points, so no new extremes or negative values appear. Winds are interpolated as 3D Cartesian vectors and projected back onto east and north, which stays correct near and across the poles.
2. **Surface adjustment** to the model topography, the standardized `surface-adjust v1` (`hiccup/surface.py`). Where the model surface is above the source surface, ln p is interpolated in geopotential within the source column. Where it is below, ps comes from extrapolating the source surface virtual temperature at 6.5 K/km, capped at 290.5 K (Trenberth et al. 1993), and T below the source surface follows the same profile, so ps and T stay hydrostatically consistent. Near the ground the winds are looked up at a terrain-following pressure, blending to plain pressure matching over the lowest 150 hPa (`--wind-tf-depth`, 0 for pressure matching).
3. **Vertical remap** to the target hybrid levels: T and winds linear in ln p; qv, condensate and ozone by a mass-conserving, slope-limited piecewise-linear remap.
4. **State adjustment**: supersaturation over liquid removed with EAMxx's Murphy-Koop formula, qv floored at 1e-12, ozone converted to volume mixing ratio, and snow (ERA5/IFS `cswc`) added to cloud ice unless `--no-snow-to-ice`.

Every output records `hiccup_version`, `surface_adjust_method`, the interpolation and wind settings, the input files and the full run configuration in its global attributes. Any change to the surface adjustment bumps the method name, not just the package version.

The surface adjustment can also be called on arrays a script already has in memory:

```python
from hiccup.surface import adjust_columns
ps_model, T_model = adjust_columns(a_full, b_full, ps_src, phis_src, T, qv, phis_model, hyam, hybm)
```

## Tests

```bash
pip install './[test]'
python -m pytest -q
```

The tests include Ben's analytic kernel tests, a regression test that pins the surface adjustment on a fixed set of columns, and end-to-end runs on synthetic model-level data and on the low-resolution ERA5 pressure-level data in `test_data/`.

## Credits

The method and the numerical kernels are Ben Hillman's ([eamxx-reanalysis-ic](https://github.com/brhillman/eamxx-reanalysis-ic)). HICCUP 1.x and the packaging are Walter Hannah's.
