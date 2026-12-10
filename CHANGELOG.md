# Changelog

## 2.0.0 (unreleased)

HICCUP 2.0 is a rewrite. It makes the same kind of file as 1.x, an E3SM atmosphere IC from reanalysis plus an SST and sea-ice file for the data ocean, but it shares no code with 1.x. It is built around Ben Hillman's [eamxx-reanalysis-ic](https://github.com/brhillman/eamxx-reanalysis-ic), whose numerical kernels it uses as they stand. HICCUP 1.x stays available at tag `v1.1.0` and on branch `maint/v1`.

The reason for the rewrite was the CONUS RRM grids. HICCUP 1.x built an IC as a chain of whole-file steps, one variable per file, with a precomputed map for the horizontal step. On the larger CONUS grids that took most of a day on one node plus a separate multi-node job for the map, wrote several times the final file size to disk, and could not restart. Most of that time went into steps that only rewrote files.

### What changed

- **One command, one pass.** `hiccup ic` reads the source once, then interpolates, adjusts and writes each block of columns in memory. There are no map files, no temporary files, and no dependence on NCO or TempestRemap. The dependencies are numpy, numba, netCDF4 and scipy.
- **Scales across nodes and restarts.** Under `srun` with one task per node, each task fills its own share of the file directly. Restart state lives in the output file, so rerunning the same command resumes. On Perlmutter, the CONUS 1024x4 grid (300M columns) takes about 6 minutes on 8 CPU nodes.
- **Model-level input by default.** ERA5 and IFS on 137 levels and MERRA-2 on 72, with pressure-level input still supported. This is where most of the gain in hydrostatic consistency comes from.
- **No map file for the horizontal step.** Bicubic interpolation by default, bilinear as an option, with weights from the source grid spacing. The conservative map that 1.x used by default, which imprinted the reanalysis grid onto fine target grids, is gone.
- **A standardized surface adjustment**, `surface-adjust v1`, recorded in every output file and callable on plain arrays (`hiccup.surface.adjust_columns`). It keeps ps and T below the reanalysis surface on one hydrostatic profile, and it looks up near-surface winds at a terrain-following pressure. See [docs/method.md](docs/method.md).
- **Built-in check.** Every output is checked on sampled columns, including the 500 hPa height against the reanalysis, and the result is stored in the file.
- **IC to IC remapping** between any two np4 grids (`--source ic`), carrying every prognostic field of a spun-up state, and vertical-only or horizontal-only runs (`--horiz none`, `--vert same`).
- **EAM v3 output** (`--target eam`) alongside EAMxx.
- **`hiccup sstice`** for the data-ocean SST and sea-ice file (NOAA OISST or ERA5), and **`hiccup get`** for ERA5 model-level and NOAA OISST downloads.

### Differences a 1.x user will notice

- The interface is a command line, not a Python script calling class methods. The template scripts are gone.
- EAM output has no surface fields (`TS`, `TS1`-`TS4`, `ICEFRAC`, `SNOWHICE`), since EAM's IC readers never read them.
- ERA5 and IFS snow is added to cloud ice by default (`--no-snow-to-ice` to turn it off). This gives a short burst of precipitation in the first model step.
- An IC made by 1.x stores the remapped reanalysis surface as `phis`, not the model topography. Using one as a source with `--source ic` therefore needs `--src-topo`.
- ICs from 2.0 differ from 1.x ICs for the same date, most near steep terrain and in the top few levels. Runs started from 1.x ICs are not directly comparable with new ones.

### What stays in 1.x

Nudging data, CAMS chemistry, perturbed ensembles, the FV and CESM paths, and the NCO/TempestRemap workflow are only in `maint/v1`.

### Validation

- Bit-identical to Ben's tool on ne30 and the 128x2 CONUS grid from ERA5 model and pressure levels, and on 1024x2 from model levels (Perlmutter, December 2026).
- An EAM v3 ne30 IC and a `hiccup sstice` file ran 5 days in E3SM; an L80 to L128 vertical-only IC passed the check.
- An ne1024 IC moved to 1024x2 with `--source ic` passed the check, with surface pressure close to an IC made directly from ERA5.
- Ben's uniform-grid EAMxx tests (ne30, ne120, ne256) are in his repository's `docs/comparison_with_hiccup.md`.
- CONUS 1024x2 spin-up, 6 h EAMxx runs from a HICCUP 1.x bilinear IC and a 2.0 IC: *results to be added before the tag.*

### Credits

The method and the numerical kernels are Ben Hillman's. HICCUP 1.x and the packaging are Walter Hannah's.
