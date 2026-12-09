#!/bin/bash
# Produce DYMECS CAMRa v1.1.0 from raw, one array task per observing day.
#
# v1.1.0 moves both the ray timestamps and the antenna angles to the centre
# of the dwell.  v1.0.0 moved the angles but left the times at the end of
# the ray, and it moved the angles using the WOEST constants (-0.050 for
# RHI, -0.118 for PPI) rather than anything measured for DYMECS.
#
# Clutter measurements on the v1.0.0 files give residuals of +22 ms on the
# elevation axis and -52 ms on the azimuth axis.  Added to what v1.0.0 had
# already applied those are a 72 ms and 66 ms readout lag - consistent with
# each other, and with the ~60-70 ms measured for PICASSO and WOEST, so the
# opposite-signed residuals were an artefact of the two different offsets
# and not of the two axes disagreeing.  v1.1.0 therefore applies
# duration_offset=-0.072 and duration_offset_ppi=-0.066 from raw.
#
# Everything else is held fixed so the only change is the geometry: the
# noise levels are reused from the matching v1.0.0 files rather than
# re-estimated, and the moments are thresholded and speckle filtered as
# v1.0.0 did instead of being left unmasked with QC_* flags.  Verified on
# 20120403: all 75 RHIs reproduce v1.0.0 with zero mask difference and
# values equal to within float32 round-off.
#
# Output goes to <processing>/dymecs/L1_v1.1.0/<date>/ and nothing is
# archived.  v1.0.0 under dymecs/L1 is left untouched, and only ever read.
#
#   sbatch camra_dymecs_v110.sh                # all days in the dates file
#   sbatch --array=1 camra_dymecs_v110.sh      # just the first
#
# Note 20120410 has raw data but no v1.0.0 product, so there is no noise to
# borrow; its RHIs measure their own and its PPIs - which cannot, having no
# gate as high as the 14 km the estimator samples at - fall back to pooling
# what the RHIs of the same day wrote.

#SBATCH --account=woest
#SBATCH --partition=standard
#SBATCH --qos=standard
#SBATCH --job-name=camra_dymecs_v110
#SBATCH -o slurm_logs/%A_%a.out
#SBATCH -e slurm_logs/%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --mem=128G
#SBATCH --array=1-3

set -u

REPO=/home/users/cjwalden/git/camra-radar-utils
DATES=$REPO/dymecs_v1.1.0_dates.txt
VERSION=1.1.0

source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate cao_3_11

mkdir -p $REPO/slurm_logs

DATESTR=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $DATES)
if [ -z "$DATESTR" ]; then
    echo "No date for array index ${SLURM_ARRAY_TASK_ID} in $DATES"
    exit 1
fi

echo "=== DYMECS v${VERSION}: ${DATESTR} ==="

time python $REPO/proc_camra2ncas_dymecs.py -d "${DATESTR}" -v "${VERSION}"
status=$?

echo "=== done ${DATESTR} (exit ${status}) ==="
exit $status
