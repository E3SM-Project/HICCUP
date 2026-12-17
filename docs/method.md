# How HICCUP 2.0 makes an initial condition

This page describes what is in an IC file made by HICCUP 2.0, in the order the steps happen. It is meant for anyone who needs to know what a file contains without reading the code, and for anyone deciding whether to trust it. The method and the numerical kernels are Ben Hillman's, from [eamxx-reanalysis-ic](https://github.com/brhillman/eamxx-reanalysis-ic). His comparison with HICCUP 1.x, which is the evidence behind most of the choices below, is in that repository's `docs/`.

## The problem

A reanalysis column sits on a surface that is smooth on scales of tens of kilometers. The model column at the same place sits on the model's own topography, which at the CONUS RRM resolutions can be more than 2 km higher or lower. Every step below exists to move the source state onto that surface and onto the model's hybrid levels without creating an imbalance that the model then spends its first hours removing. The most visible symptom of such an imbalance is a burst of surface pressure tendency, gravity waves radiating from the steep terrain.

HICCUP 1.x did these steps as a chain of whole-file operations, one variable per file, with a precomputed map for the horizontal step. HICCUP 2.0 does all of them for a block of columns in memory and writes the block once. Most of the difference between the two versions is in the shape of the work, but the surface adjustment and the use of model-level input also change the numbers, and in measurable ways.

## Input

The preferred input is reanalysis on its own model levels (ERA5 or IFS on 137 levels, MERRA-2 on 72). On model levels every level follows the terrain, so neighbouring source points are always above ground and the source column carries the reanalysis's own boundary layer and upper levels. Pressure-level input still works, but levels that are underground at neighbouring source points leak into the horizontal interpolation near steep terrain, and the top levels of L128 lie above the highest pressure level and have to be extrapolated. Ben's comparison found that most of the gain in hydrostatic consistency comes from this choice of input alone.

An existing IC on any np4 grid can also be the source, for example a spun-up EAMxx state moved to another grid. In that case the source surface is the topography file the source run used, not the `phis` stored in the IC.

## Steps, per target column

**1. Horizontal interpolation.** Each source field is interpolated to the target node along the source levels. From a regular lat-lon grid the default is bicubic (Keys) interpolation, with bilinear as an option; weights come from the grid spacing, so no map file is needed. Moisture, condensate and ozone are limited to the range of the surrounding 2x2 source points, so no negative values or new extremes appear. Winds go as 3D Cartesian vectors and are projected back onto east and north, which stays correct near the poles. From an unstructured np4 source the step is a KD-tree local linear fit over the 8 nearest source nodes, or a Gaussian-weighted average where the target is much coarser than the source, so that detail the target cannot hold is averaged out rather than aliased.

**2. Source column geometry.** The source levels above the source surface are kept. Virtual temperature is computed on them, the surface value is extrapolated from the lowest level at 6.5 K/km, and geopotential is integrated upward from the source surface with the hypsometric equation.

**3. Surface pressure on the model surface.** Where the model surface is above the source surface, the real column is there, so ln p is interpolated linearly in geopotential between the two source levels that bracket it, with no lapse rate assumed. Where the model surface is below the source surface, the column is extended downward from the source surface virtual temperature $T_{v,s}$ at $\gamma$ = 6.5 K/km:

$$p_{s,m} = p_s \left(1 + \frac{\gamma\,\Delta z}{T_{v,s}}\right)^{g/(R_d\gamma)}, \qquad \Delta z = \frac{\Phi_s - \Phi_m}{g}$$

with $\gamma$ reduced so that the extrapolated $T_v$ never exceeds 290.5 K (Trenberth et al. 1993), or set to zero if $T_{v,s}$ is already warmer.

**4. Temperature.** T on the target levels is linear in ln p through the source levels. Below the source surface it follows the same lapse rate from the same surface value that set the surface pressure in step 3, so ps and T come from one profile and are hydrostatically consistent. Above the highest source level T takes the top value; on model-level input this only matters above the source's model top.

**5. Winds.** Near the ground the wind is looked up at a terrain-following pressure, the same p/ps as the target level, blending to plain pressure matching over the lowest 150 hPa (deepened in deep valleys so the lookup stays monotonic). Without this, a model ridge that stands above the reanalysis surface would get free-atmosphere wind and a valley would get the reanalysis's lowest wind, so the lowest-level wind would map the difference between two terrains. With it, the lowest model level starts from the reanalysis's near-surface wind everywhere. The cost is a near-surface wind with almost no terrain structure, which the model has to develop in its first hour or so. `--wind-tf-depth 0` gives plain pressure matching, as in HICCUP 1.x.

**6. Moisture and tracers.** Specific humidity, condensate, ozone and any other mixing ratio go through a mass-conserving remap with a slope-limited piecewise-linear reconstruction. It conserves the column integral, adds no new extrema and keeps non-negative fields non-negative. Below the source surface the lowest source value is held constant.

**7. State adjustment.** Supersaturation with respect to liquid is removed using EAMxx's Murphy-Koop formula (supersaturation over ice up to liquid saturation is allowed, as in P3), qv is floored at 1e-12, and for EAMxx ozone is converted to volume mixing ratio (EAM keeps it as a mass mixing ratio). For ERA5 and IFS, snow is added to cloud ice unless `--no-snow-to-ice` is given. This produces a short burst of precipitation in the first model step and no lasting difference in Ben's test runs.

Steps 2 to 5 are the standardized surface adjustment, named `surface-adjust v1`. Steps 2 to 4 (surface pressure, and optionally T, on the new surface) can be called on plain arrays as `hiccup.surface.adjust_columns`; the wind lookup of step 5 runs only inside `hiccup ic`. Any change to its numbers changes the name, not just the package version, and a regression test pins its answers on a fixed set of columns.

## What the file records

Every output carries `hiccup_version`, `surface_adjust_method`, the interpolation and wind settings, the input files and the full run configuration in its global attributes. After the last block is written, a check samples columns for completeness, finite values and ranges, non-negative moisture, supersaturation, agreement of `phis` with the topography file, and hydrostatic consistency: the 500 hPa height recomputed from ps, T, qv and the model surface, against the reanalysis's own analysed 500 hPa height, averaged with the run's own weights where an IC to IC run averaged onto a coarser grid. That last check needs a pressure-level file with the analysed height (`--ref-pl`, or found in `--src-dir`); without one it is skipped and says so in the report, and the file can still pass the other checks. The result is stored in the file (`check_status`, `check_report`). `--no-check` turns the check off.

## Evidence and limits

On uniform ne30 to ne256 grids, Ben found the model-level ICs hydrostatically much tighter than HICCUP 1.x ICs, and EAMxx starting from them with a smaller surface pressure tendency, especially over high terrain. The gap was larger at higher resolution. Forecast errors from all the ICs converged within 6 to 12 hours, so the benefit is in the first hours of a run, not in forecast skill. Where model and reanalysis surfaces differ by more than a few hundred meters, the old surface adjustment left a systematic error in the 500 hPa height that the new one removes.

These results come from one date (2011-05-19 18Z). Real-data runs so far have used ERA5; the IFS and MERRA-2 readers have seen much less use.
