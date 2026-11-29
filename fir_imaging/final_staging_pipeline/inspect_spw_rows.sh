#!/bin/bash
#SBATCH --time=08:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=2
#SBATCH --job-name=inspect_spw_rows
#SBATCH --output=inspect_spw_rows-%J.out
#SBATCH --mail-user=ekoch@ualberta.ca
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

# Row / flag statistics per (observation, SPW) of an MS tar (see inspect_spw_rows.py).
# The whole tar is extracted into a per-job scratch dir and removed afterwards, so allow scratch for
# one tar at a time (oh1665 ABCD is ~290 GB).
#
# Staged tars (run on the ORIGINAL tar, before job 2 replaces it):
#   sbatch inspect_spw_rows.sh                                  # m33_A+B+C+D_oh1665
#   INSPECT_TARS="m33_A+B+C+D_oh1667" sbatch inspect_spw_rows.sh
#   INSPECT_TARS="m33_A+B+C+D_oh1665,m33_A+B+C+D_oh1667,m33_C+D_oh1667" sbatch --time=24:00:00 inspect_spw_rows.sh
#
# Per-track pipeline split tars (<SB>.<EB>.<MJD>.speclines.ms.split.tar; HI + all OH SPWs, the line
# band is chosen per SPW). Give EB ids: each is matched as *<id>*.tar in INSPECT_STAGED_DIR.
#   INSPECT_STAGED_DIR=/home/ekoch/nearline/rrg-eros-ab/ekoch/calibrated/M33 \
#   INSPECT_TARS="eb34603795,eb34512512" sbatch inspect_spw_rows.sh
#
# Nearline: restore the tars from tape first, on a login node, and wait until they are online:
#   cd /home/ekoch/nearline/rrg-eros-ab/ekoch/calibrated/M33
#   lfs hsm_restore M33_B_17B-162.*eb34603795*.speclines.ms.split.tar
#   lfs hsm_state   M33_B_17B-162.*eb34603795*.speclines.ms.split.tar    # must not say "released"
# The script stops with a message if a tar is still released. If nearline is not mounted on the
# compute nodes, copy the restored tars to scratch and point INSPECT_STAGED_DIR there instead.
#
# --time is a guess (extract + one pass over FLAG/WEIGHT per tar): check the log of the first run.
# Other env vars: INSPECT_OUTDIR (CSV + HISTORY dump per tar; default: the submit dir),
# INSPECT_LINE_MHZ, INSPECT_HALFWIDTH_KMS, INSPECT_KEEP_MS.

set -e
CASA_EXECUTABLE="/home/ekoch/casa-6.7.6-14-py3.12.el9/bin/casa"
SCRIPT="/home/ekoch/lglbs_hi_scripts/fir_imaging/final_staging_pipeline/inspect_spw_rows.py"

module load StdEnv
module load qt
source /home/ekoch/.bashrc
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$HOME/usr/
export CASALD_LIBRARY_PATH=$LD_LIBRARY_PATH

if [ -n "$INSPECT_STAGED_DIR" ] && [ ! -d "$INSPECT_STAGED_DIR" ]; then
    echo "INSPECT_STAGED_DIR=$INSPECT_STAGED_DIR is not visible from $(hostname)" \
         "(nearline may not be mounted on compute nodes: copy the tars to scratch)" >&2
    exit 1
fi

export INSPECT_WORKDIR=/home/ekoch/scratch/VLAXL_imaging/inspect_spw_rows_${SLURM_JOB_ID}
export INSPECT_OUTDIR=${INSPECT_OUTDIR:-$SLURM_SUBMIT_DIR}
mkdir -p $INSPECT_WORKDIR
cd $INSPECT_WORKDIR
echo "Work dir: $INSPECT_WORKDIR"

xvfb-run -a $CASA_EXECUTABLE --nologger --nogui --log2term -c $SCRIPT

seff $SLURM_JOB_ID || true
