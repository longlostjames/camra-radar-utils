#!/bin/bash
# Produce DYMECS CAMRa v1.2.0 for the whole campaign, one array task per day.
#
# v1.2.0 corrects the antenna angles.  v1.1.0 shifted them back by
# (0.5*ray_duration + duration_offset) * scan_rate, which assumes the raw
# angle is stamped at the end of the dwell.  It is not: DYMECS raw angles
# are already at the centre of the dwell, so v1.1.0 applied a centring the
# data already had.  v1.2.0 drops the half-ray term and applies only the
# small residual offset, -0.0076 s on the elevation axis and -0.0096 s on
# the azimuth axis.
#
# Measured 2026-12-08 from ground clutter over the whole campaign, both
# axes, by converting each opposite-direction pair to an implied timing
# residual and regressing it against the dwell.  A fixed readout lag gives
# slope 0, a spurious half-ray term slope 0.5, a start/end convention flip
# slope 1:
#
#   DYMECS RHI   908 pairs, 58 days   slope +0.498 +/- 0.034
#   DYMECS PPI   203 pairs, 47 days   slope +0.483 +/- 0.032
#   same-direction control, 460 pairs slope  0.00  +/- 0.02
#   WOEST RHI 20230621/22             slope +0.004 +/- 0.054
#
# The WOEST day is what makes this DYMECS-specific rather than a bug in the
# correction itself: it runs 0.219 s and 0.422 s dwells at one scan rate on
# one day and its residual does not move with dwell, so the half-ray term
# is right there and wrong here.
#
# The error reaches 0.04 deg on the long-dwell days and is near zero at
# 0.115 s, which is why v1.1.0's five verification days - all 0.115 s -
# passed.  It tracks the dwell, not the date; several days mix dwells
# internally, so the fix keys off ray_duration per ray.
#
# Only the angles change.  The ray timestamps keep v1.1.0's handling: the
# clutter test is purely angular and says nothing about the raw time
# convention, so changing that too would be a guess.
#
# Noise levels are borrowed from v1.1.0 rather than re-estimated, so the
# only difference between the two products is the geometry.  On the four
# days where v1.1.0 itself borrowed from v1.0.0 and wrote none of its own,
# the search falls through to the v1.0.0 tree; see NOISE_REUSE.
#
# Input, exclusions and the 89-day date list are as camra_dymecs_v110_all.sh
# describes; the dates file is named for v1.1.0 but is just the campaign's
# day list and is not version specific.
#
# Output goes to <processing>/dymecs/L1_v1.2.0/<date>/.  v1.0.0 under
# dymecs/L1 and v1.1.0 under dymecs/L1_v1.1.0 are both left untouched, and
# only ever read.  Roughly 25,200 scans and ~90 GB.
#
#   sbatch camra_dymecs_v120_all.sh                  # every day
#   sbatch --array=1-3 camra_dymecs_v120_all.sh      # just the first three

#SBATCH --account=woest
#SBATCH --partition=standard
#SBATCH --qos=standard
#SBATCH --job-name=camra_dymecs_v120
#SBATCH -o slurm_logs/%A_%a.out
#SBATCH -e slurm_logs/%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --mem=128G
#SBATCH --array=1-89%20

set -u

REPO=/home/users/cjwalden/git/camra-radar-utils
DATES=${DYMECS_DATES:-$REPO/dymecs_v1.1.0_all_dates.txt}
RAW=/gws/pw/j07/ncas_obs_vol2/cao/raw_data/ncas-radar-camra-1/data/campaign/dymecs/raw/recovered
VERSION=1.2.0

source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate cao_3_11

mkdir -p $REPO/slurm_logs

DATESTR=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $DATES)
if [ -z "$DATESTR" ]; then
    echo "No date for array index ${SLURM_ARRAY_TASK_ID} in $DATES"
    exit 1
fi

INDIR=$RAW/$DATESTR
if [ ! -d "$INDIR" ]; then
    echo "No raw directory $INDIR"
    exit 1
fi

echo "=== DYMECS v${VERSION}: ${DATESTR} ($(ls $INDIR | grep -cE '_(ppi|rhi)-raw\.nc$') scans) ==="

time python $REPO/proc_camra2ncas_dymecs.py -d "${DATESTR}" -i "${INDIR}" -v "${VERSION}"
status=$?

echo "=== done ${DATESTR} (exit ${status}) ==="
exit $status
