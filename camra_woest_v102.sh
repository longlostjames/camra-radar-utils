#!/bin/bash
# Produce WOEST CAMRa v1.0.2 from raw, one array task per observing day.
#
# v1.0.2 moves both the ray timestamps and the antenna angles to the centre
# of the dwell, which is what CfRadial asks for and what v1.0.0/v1.0.1 did
# not do (angles were moved, times were left at the end of the ray, and the
# angle shift was 12 ms too large).  See ANGLE_TIMING in camra_utils.py and
# the reference table in pointing_check.py.
#
# Everything else is held fixed so the only change is the timing: the noise
# levels are reused from the matching v1.0.1 .noise.csv rather than being
# re-estimated (re-estimating would shift them slightly, because the noise
# gates are chosen by height and v1.0.2 moves the elevation), and the moments
# are thresholded and speckle filtered exactly as v1.0.0/v1.0.1 did instead
# of being left unmasked with QC_* flags.  Verified on 20230602 against the
# archived product: identical masks in all 12 fields, values equal to within
# float32 round-off.
#
# Output goes to <processing>/woest/L1_v1.0.2/<period>/<date>/ and nothing
# is archived.  v1.0.0 and v1.0.1 under woest/L1 are left untouched, and are
# only ever read.
#
#   sbatch camra_woest_v102.sh                 # all 32 days
#   sbatch --array=1-3 camra_woest_v102.sh     # first three, to try it out
#
# Check afterwards with, for a day holding alternating up/down RHIs:
#   python pointing_check.py rhi --rate 0.5 \
#       --path <processing>/woest/L1_v1.0.2
# which should now return a difference consistent with zero.

#SBATCH --account=woest
#SBATCH --partition=standard
#SBATCH --qos=standard
#SBATCH --job-name=camra_woest_v102
#SBATCH -o slurm_logs/%A_%a.out
#SBATCH -e slurm_logs/%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --mem=128G
#SBATCH --array=1-32

set -u

REPO=/home/users/cjwalden/git/camra-radar-utils
DATES=$REPO/woest_v1.0.2_dates.txt
VERSION=1.0.2

source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate cao_3_11

mkdir -p $REPO/slurm_logs

DATESTR=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $DATES)
if [ -z "$DATESTR" ]; then
    echo "No date for array index ${SLURM_ARRAY_TASK_ID} in $DATES"
    exit 1
fi

echo "=== WOEST v${VERSION}: ${DATESTR} ==="

# Each period driver finds nothing and returns quietly when that period was
# not run on the day, so all three are attempted for every date.  They are
# run separately rather than &&-chained so one failing period does not hide
# the others.
status=0
for period in iop sop other; do
    echo "--- ${DATESTR} ${period} ---"
    time python $REPO/proc_camra2ncas_woest_${period}.py \
        -d "${DATESTR}" -v "${VERSION}"
    rc=$?
    if [ $rc -ne 0 ]; then
        echo "FAILED: ${DATESTR} ${period} (exit ${rc})"
        status=$rc
    fi
done

echo "=== done ${DATESTR} (exit ${status}) ==="
exit $status
