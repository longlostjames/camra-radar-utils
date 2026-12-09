#!/bin/bash
# Produce DYMECS CAMRa v1.1.0 for the whole campaign, one array task per day.
#
# This is camra_dymecs_v110.sh widened from the five days used to settle the
# geometry to every day DYMECS recorded.  The angle and time handling is
# unchanged: v1.1.0 moves both the ray timestamps and the antenna angles to
# the centre of the dwell, applying duration_offset=-0.072 (RHI) and
# duration_offset_ppi=-0.066 from raw, which are the 72 ms and 66 ms readout
# lags measured from ground clutter on the 2012 days.  Those are consistent
# with each other and with the ~60-70 ms measured for PICASSO and WOEST, so
# they are applied to the 2011 days too - but note that nothing has been
# measured on a 2011 day, and the assumption is that the readout lag is a
# property of the acquisition system rather than of the season.
#
# Input is raw/recovered/<date>, not raw/<date>.  The five day directories
# directly under raw/ are copies of recovered ones and the recovered tree is
# the complete archive: 115 dated directories, 89 of which hold scans.  The
# other 26 are empty and are left out of the dates file.
#
# Left out as well are 23 "<date>_felix2" and "<date>_test" directories.
# Every one of them duplicates a plain date that is being processed, mostly
# scan for scan.  Four hold a handful of scans the plain copy does not
# (20120615 +12, 20120626 +2, 20120627 +1, 20120801 +1) and three hold far
# fewer (20120704, 20120830, 20120706), so they look like partial second
# passes rather than a separate observing record.  Folding the extras in
# would need the duplicate timestamps resolved first, which is a job of its
# own.
#
# Noise: only the original five days have a v1.0.0 product to borrow noise
# levels from.  The rest measure their own, and their low PPIs - which
# cannot, having no gate as high as the 14 km the estimator samples at -
# pool what the RHIs of the same day wrote.  Watch the logs for
# "NOISE SUBTRACTION NOT APPLIED", which is what a day with nothing to
# borrow and nothing to measure would print.
#
# Output goes to <processing>/dymecs/L1_v1.1.0/<date>/ and nothing is
# archived.  v1.0.0 under dymecs/L1 is left untouched, and only ever read.
# Roughly 25,200 scans and ~90 GB.
#
#   sbatch camra_dymecs_v110_all.sh              # every day in the dates file
#   sbatch --array=1-5 camra_dymecs_v110_all.sh  # just the first five

#SBATCH --account=woest
#SBATCH --partition=standard
#SBATCH --qos=standard
#SBATCH --job-name=camra_dymecs_all
#SBATCH -o slurm_logs/%A_%a.out
#SBATCH -e slurm_logs/%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --mem=128G
#SBATCH --array=1-89%20

set -u

REPO=/home/users/cjwalden/git/camra-radar-utils
DATES=$REPO/dymecs_v1.1.0_all_dates.txt
RAW=/gws/pw/j07/ncas_obs_vol2/cao/raw_data/ncas-radar-camra-1/data/campaign/dymecs/raw/recovered
VERSION=1.1.0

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
