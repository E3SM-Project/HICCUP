# HICCUP 2.0

HICCUP (Hindcast Initial Condition Creation Utility/Processor) makes E3SM atmosphere initial conditions, for EAMxx or EAM, from reanalysis or from an existing IC, plus the SST and sea-ice file for the data ocean.

HICCUP 1.x built each IC as a chain of whole-file steps: a precomputed map file, then one temporary file per variable, rewritten at every stage. On the CONUS RRM grids that took most of a day on one node, wrote several times the size of the final file to disk, and could not restart. Version 2.0 is a rewrite around Ben Hillman's [eamxx-reanalysis-ic](https://github.com/brhillman/eamxx-reanalysis-ic). It reads the source once, then interpolates, adjusts and writes each block of columns in one pass, so there are no map files, no NCO or TempestRemap, and no temporary files. Ben's numerical kernels are used as they stand, and his comparison of the method with HICCUP 1.x is in his repository's `docs/`.

HICCUP 1.x stays available at the `v1.1.0` tag and on the `maint/v1` branch, which is also where nudging data, CAMS chemistry and perturbed ensembles live.

[docs/method.md](docs/method.md) describes on one page what an IC file from HICCUP 2.0 contains and why. [CHANGELOG.md](CHANGELOG.md) lists what changed from 1.x.

## Install

```bash
pip install git+https://github.com/E3SM-Project/HICCUP@v2.0.0   # numpy, numba, netCDF4, scipy
pip install ./                                                  # or from a clone
```

On Perlmutter, E3SM-Unified already has all four dependencies, so `pip install --user ./` on top of it is enough.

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

The check covers completeness, finite values and ranges, non-negative moisture and ozone, supersaturation, agreement of `phis` with the topography file, and hydrostatic consistency: the 500 hPa height recomputed from ps, T, qv and `PHIS_d`, against the source's analysed 500 hPa height. The last one needs a pressure-level file with ERA5 `z` or MERRA-2 `H` (`--ref-pl`, or found in `--src-dir`). Where an IC to IC run averaged onto a coarser grid, the IC holds area means, so there the analysed height is averaged with the run's own weights before the comparison (with point values, an ne4 IC averaged from ne30 is off by a 17 m standard deviation, against 3 m averaged).

### Inputs

| `--source` | Data | Files (`--src-dir` finds them by these names) | How to get them |
|---|---|---|---|
| `era5-ml` | ERA5, 137 hybrid levels | `ERA5.ml.<date>.<hh>.{3d.nc,sfc.nc,ab.txt}` | `hiccup get era5-ml` |
| `ifs-ml` | IFS operational analysis, 91 or 137 levels | `IFS.ml.<date>.<hh>.{3d.nc,sfc.nc,ab.txt}` | `scripts/request_ifs_ml.py` (MARS access), then `scripts/grib_to_nc.sh` |
| `merra2-ml` | MERRA-2 `inst3_3d_asm_Nv`, 72 levels | `MERRA2_*.inst3_3d_asm_Nv.<yyyymmdd>.nc4` | `scripts/download_merra2_nv.sh` |
| `era5-pl` | ERA5, 37 pressure levels | `ERA5.{atm,sfc}.<date>.<hh>.nc` | CDS |
| `merra2-pl` | MERRA-2 `inst3_3d_asm_Np`, 42 pressure levels | `MERRA2_*.inst3_3d_asm_Np.<yyyymmdd>.nc4` | GES DISC |

`--atm`, `--sfc` and `--ab` name files directly instead. Use model levels when you can. With pressure-level input, levels that are underground at neighbouring source points leak into the horizontal interpolation near steep terrain, and the source column is already tens of meters off its own analysed 500 hPa height over the big mountain ranges before any adjustment.

The target grid comes from a topography file with `lat_d`, `lon_d` and `PHIS_d`, and the output columns follow its `ncol_d` order. Many E3SM topography files have `PHIS_d` but no `lat_d`, `lon_d`: then `--topo-coords` names a file with the same nodes in the same order, such as an existing IC on that grid, and its `lat`, `lon` (or `lat_d`, `lon_d`) are used.

On a uniform cubed sphere the np4 nodes sit in different places depending on HOMME's `cubed_sphere_map`: 0 (equiangular within an element), which EAMxx uses for np4 grids, or 2 (element-local), which it uses for pg2 grids. The element corners are shared, but other nodes are up to 0.46 degrees apart on ne4, 0.13 on ne8 and 0.01 on ne30. Coordinate files exist for both, so an IC made on one set of nodes and run on the other is off by that much. `--cubed-sphere-map 0` or `2` moves the nodes, whichever map they are on, to that map's exact positions, keeping the column order. The target levels come from a vertical grid file with `hyam`, `hybm`, `hyai`, `hybi` (and optionally `P0`), such as those in `files_vert/`.

### EAM output

`--target eam` writes an EAM v3 IC: `T`, `U`, `V`, `Q`, `CLDLIQ`, `CLDICE`, `O3` (mass mixing ratio), `PS` and `PHIS`, laid out `(time, lev, ncol)`. It has no surface fields (`TS`, `TS1`-`TS4`, `ICEFRAC`, `SNOWHICE`), since EAM's IC readers never read them; the surface state comes from the coupler. `PHIS` is not read by EAM either, which takes it from the topography file, but it records the surface the IC was built for. The numbers are the same as for EAMxx: only the names, the layout and the ozone units differ.

### Vertical-only and horizontal-only runs

No mode flag is needed. `--horiz` and `--vert` each say what changes, and either can say "nothing":

| Run | `--horiz` | `--vert` | Typical use |
|---|---|---|---|
| Full remap | `bicubic` (default) or `bilinear` | levels file | Reanalysis to a model IC |
| Horizontal only | `bicubic` or `bilinear` | `same` | Reanalysis on its own model levels |
| Vertical only | `none` | levels file | An IC moved from L80 to L128 on the same grid |
| IC to IC | `kdtree` (default for `--source ic`) | levels file or `same` | A spun-up IC moved to another np4 grid |

A vertical-only run reads an existing EAMxx or EAM IC (`--source ic --atm IC.nc`) that is on the `--topo` grid. The surface adjustment still runs: with `--src-topo` the same file as `--topo`, ps is unchanged to round-off (about 1e-10 Pa, so not bit for bit), and with a different smoothing of the same grid, ps moves to the new surface. `--src-topo` is the topography file the source IC was made for; it can be left out only for ICs that HICCUP 2 made, whose `phis` is `PHIS_d`. (A HICCUP 1.x IC's `phis` is the remapped reanalysis surface, up to 2 km off.)

```bash
hiccup ic --source ic --atm IC_L80.nc --src-topo topo.nc --topo topo.nc \
          --horiz none --vert files_vert/L128_for_E3SMv4_c20260820.nc \
          --date 2011-05-19 --hour 18 --out IC_L128.nc
```

Fields beyond T, U, V, q, condensate and ozone, such as P3 number concentrations, rime or TKE in a spun-up EAMxx state, are carried over when the source and target are the same model: every `(ncol, lev)` and `(ncol, ilev)` field, mixing ratios and number concentrations (units kg/kg, 1/kg, #/kg, mol/mol) through the mass-conserving remap, everything else linear in ln p. Fields that describe the levels themselves (`p_mid`, `pseudo_density`, `z_int` and the like) are dropped, since they follow from the new ps and levels. The date in the IC (`date`, `datesec`) must match `--date` and `--hour`.

`--vert same` keeps the source's hybrid levels (ERA5/IFS model levels, MERRA-2 model levels, or an IC's). `--horiz none --vert same` is refused, since it would only copy the file.

### IC to IC

`--source ic --horiz kdtree` moves an existing IC to another np4 grid, such as an ne1024 state onto a CONUS RRM. The source nodes go into a KD-tree (scipy) on the unit sphere, so no grid file, map or element connectivity is needed: only the source's coordinates (its own `lat`, `lon`, or `lat_d`, `lon_d` from `--src-topo`) and the target topography. Each target column is a weighted sum of nearby source columns:

- Where the target is about as fine as the source or finer, a local linear fit: weighted least squares of a + bx + cy over the 8 nearest source nodes in the tangent plane at the target. It is second-order accurate, and a target that sits on a source node copies it, so remapping onto the source's own grid gives the same answer as `--horiz none`.
- Where the target spacing is more than 1.3 times the source spacing, a Gaussian-weighted average of the source nodes within 1.5 target spacings (width 0.5 target spacings), so detail the target cannot hold is averaged out rather than aliased. The spacing of each grid is estimated locally, so an RRM source or target switches method where its resolution changes.

Mixing ratios and number concentrations are limited to the range of their source nodes, winds go as 3D vectors, and ps as ln ps. After that the columns go through the same surface adjustment, vertical remap and carried-over fields as a vertical-only run, so `--src-topo` has the same role and the same rule (required unless HICCUP 2 made the IC).

```bash
hiccup ic --source ic --atm ne1024_IC.nc --src-topo ne1024_topo.nc --topo conus_1024x2_topo.nc \
          --vert files_vert/L128_for_E3SMv4_c20260820.nc --date 2011-05-19 --hour 18 \
          --out conus_1024x2_IC.nc
```

Every task builds the tree over the whole source (on Perlmutter, 23 s and 4.5 GB for an ne1024 source). For an IC to IC run each task takes a contiguous range of chunks, so its targets form a compact region, with the ranges sized so that each task needs about the same number of source columns (estimated from the local grid spacings, since a chunk of a coarse RRM region covers far more of the source than a chunk of its fine region), and reads the source columns that region needs once, before it starts on those chunks: each variable in a few large reads, reading through gaps of up to `--read-gap` MB (default 4) rather than starting a new read, and keeping only the needed columns, in the file's precision. Reading the columns each block needed as it went turned out to be bound by the number of reads on Perlmutter's file systems. If the needed columns do not fit in 1.25 x `--read-buffer` GB per task (default 32), the task's chunks are taken in groups of about equal size that each fit in `--read-buffer`. The log reports the time to find each task's source columns and, for each group, how many it needed, the time to read them, the number of reads and the bytes read; a chunk's `compute` time no longer includes reads.

## SST and sea ice

`hiccup sstice` writes the SST and sea-ice file for the data ocean on a 1 degree grid (`--res` for another spacing), with `SST_cpl` [deg C] and `ice_cov` [fraction] as HICCUP 1.x did. It is pure numpy: each target cell is the area-weighted mean of the valid source cells it overlaps, SST over land is filled linearly in longitude and then from the nearest latitude row, and missing ice is set to 0.

```bash
hiccup sstice --source noaa --sst sst.day.mean.2011.nc --ice icec.day.mean.2011.nc \
              --date 2011-05-19 --out sstice.2011-05-19.nc
hiccup sstice --source era5 --sfc ERA5.sfc.2011-05-19.18.nc --date 2011-05-19 --hour 18 \
              --out sstice.2011-05-19.nc
```

## Getting the data

```bash
# ERA5 model levels from CDS: tape retrievals queue, so submit and download separately
hiccup get era5-ml submit   --dir $SRC --date 2011-05-19 --hour 18
hiccup get era5-ml status   --dir $SRC
hiccup get era5-ml download --dir $SRC      # also converts to netCDF if ecCodes is on the PATH

# NOAA OISST v2 daily SST and ice for a year
hiccup get noaa-oisst --dir $SST --year 2011
```

`hiccup get era5-ml` needs `pip install './[get]'` (the `ecmwf-datastores-client` package) and a CDS key in `~/.cdsapirc`. The GRIB to netCDF conversion uses the ecCodes command-line tools, which E3SM-Unified provides; without them, `scripts/grib_to_nc.sh` does the same step later. IFS analyses need MARS access through `scripts/request_ifs_ml.py`.

## Method

In short, per target column (the full description is in [docs/method.md](docs/method.md)):

1. **Horizontal**, from the regular lat-lon source grid to each target node, along the source levels. Bicubic (Keys) by default, bilinear with `--horiz bilinear`. Moisture, condensate and ozone are limited to the range of the surrounding 2x2 source points, so no new extremes or negative values appear. Winds are interpolated as 3D Cartesian vectors and projected back onto east and north, which stays correct near and across the poles.
2. **Surface adjustment** to the model topography, the standardized `surface-adjust v2` (`hiccup/surface.py`). Where the model surface is above the source surface, ln p is interpolated in geopotential within the source column. Where it is below, ps comes from extrapolating the source surface virtual temperature at 6.5 K/km, capped at 290.5 K (Trenberth et al. 1993), and T below the source surface follows the same profile, so ps and T stay hydrostatically consistent. Near the ground the winds are looked up at a terrain-following pressure, blending to plain pressure matching over the lowest 150 hPa (`--wind-tf-depth`, 0 for pressure matching).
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

The tests include Ben's analytic kernel tests, a regression test that pins the surface adjustment on a fixed set of columns, and end-to-end runs on synthetic model-level data and on the low-resolution ERA5 pressure-level data in `test_data/`. A drift test compares the physical constants and the saturation formula with EAMxx's own source (from E3SM master on GitHub, or a local checkout named by `E3SM_ROOT`; it skips when neither is reachable).

## Credits

The method and the numerical kernels are Ben Hillman's ([eamxx-reanalysis-ic](https://github.com/brhillman/eamxx-reanalysis-ic)). HICCUP 1.x and the packaging are Walter Hannah's.
