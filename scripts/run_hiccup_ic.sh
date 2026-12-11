#!/bin/bash
#SBATCH --qos=regular
#SBATCH --time=01:00:00
#SBATCH --nodes=8
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=256
#SBATCH --constraint=cpu
#SBATCH --job-name=hiccup_ic
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.out
#
# Make an IC with hiccup ic, one task per node (numba threads within the node).
# Task 0 creates the output, every task fills its chunks, and task 0 checks
# the result. Resubmitting resumes: finished chunks are skipped.
# The #SBATCH lines are for Perlmutter CPU nodes; pass --account (and any
# other changes) on the sbatch command line.
#
# Inputs come from the environment. Required:
#   SOURCE    era5-ml, ifs-ml, merra2-ml (model levels, preferred), era5-pl, merra2-pl
#   DATE      YYYY-MM-DD
#   HOUR      analysis hour (0-23)
#   TOPO      topography file with lat_d, lon_d, PHIS_d (sets the target grid)
#   VERT      vertical grid file with hyam, hybm, hyai, hybi (P0)
#   SRC_DIR   directory with the source files, named as the download scripts write them
#   WORK      output directory
# Optional:
#   GRID      grid label for the output name (default: TOPO basename)
#   HORIZ     bicubic (default) or bilinear
#   TARGET    eamxx (default) or eam
#   TAG       output name suffix (default: today, YYYYMMDD)
#   OUT       full output path (overrides WORK/GRID/TAG naming)
#   IC_ARGS   extra hiccup ic options, e.g. "--no-snow-to-ice --wind-tf-depth 0 --ref-pl FILE"
#   ENV_SETUP script to source for a python with hiccup installed
#             (default: E3SM-Unified on Perlmutter; set empty to skip)
#
# Example:
#   SOURCE=era5-ml DATE=2011-05-19 HOUR=18 TOPO=topo.nc VERT=L128.nc \
#     WORK=$SCRATCH/ic SRC_DIR=$SCRATCH/era5_ml sbatch --account=XXX run_hiccup_ic.sh
set -e

need() { [[ -n ${!1} ]] || { echo "error: $1 is not set (see the header of run_hiccup_ic.sh)"; exit 1; }; }
for v in SOURCE DATE HOUR TOPO VERT SRC_DIR WORK; do need $v; done

hour=$(printf %02d $((10#${HOUR})))
horiz=${HORIZ:-bicubic}
target=${TARGET:-eamxx}
grid=${GRID:-$(basename ${TOPO} .nc)}
tag=${TAG:-$(date +%Y%m%d)}
out=${OUT:-${WORK}/${target}_ic.${SOURCE}.${DATE}.${hour}.${grid}.$(basename ${VERT} .nc).${horiz}.${tag}.nc}

env_setup=${ENV_SETUP-/global/common/software/e3sm/anaconda_envs/load_latest_e3sm_unified_pm-cpu.sh}
[[ -n ${env_setup} ]] && source ${env_setup}
export NUMBA_NUM_THREADS=${NUMBA_NUM_THREADS:-128}
export HDF5_USE_FILE_LOCKING=FALSE
command -v hiccup >/dev/null || { echo "error: hiccup not found (pip install it into this python)"; exit 1; }
echo "hiccup: $(hiccup --version)  python: $(which python)"
echo "out:    ${out}"

mkdir -p $(dirname ${out})
# hiccup ic stripes the new output over 32 Lustre OSTs itself (--stripe-count in IC_ARGS)

time srun --cpu-bind=none hiccup ic --out ${out} --source ${SOURCE} --src-dir ${SRC_DIR} \
    --topo ${TOPO} --vert ${VERT} --date ${DATE} --hour ${hour} --horiz ${horiz} \
    --target ${target} ${IC_ARGS}
