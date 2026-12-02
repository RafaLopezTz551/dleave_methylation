#!/bin/bash
# ==============================================================================
# 04_TEs.slurm
# Purpose : Launches scripts/04_TEs.R. No analysis happens here: it sets the R library path and a scratch
#           folder, then calls Rscript.
# Run     : sbatch 04_TEs/jobs/04_TEs.slurm from the repository root (the folder logs/ must exist), or bash
#           run_all.slurm.
# Requests: 2 CPUs, 48G memory, 12:00:00 wall time, partition defq.
# Needs   : R 4.4.1.
# Paths   : lines marked "cluster path" are specific to the Fenix cluster.
# ==============================================================================
#SBATCH --job-name=04_TEs
#SBATCH --partition=defq
#SBATCH --exclude=node09,node06  # /scratch on these nodes is local xfs, not BeeGFS
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=12:00:00     # a time limit makes the job backfillable
#SBATCH --output=logs/%x_%j.log

# Set the R library path here, so that package resolution does not depend on an R_LIBS export in
# the submitting user's ~/.bashrc.
export R_LIBS="/mnt/data/alfredvar/rlopezt/rlib:/mnt/data/alfredvar/jmiranda/80-scripts/88-R-packages"  # cluster path: edit to run elsewhere
set -uo pipefail   # no -e: /scratch is node-local (absent or unwritable on some nodes), and a
                   # failed scratch setup must fall back to local /tmp, not stop the job.
# This step uses scratch only for TMPDIR (it reads cached objects and the TE table),
# so a local fallback is safe and keeps the job independent of the node.
SCRATCH_JOB="/scratch/groups/alfredvar/$USER/job_$SLURM_JOB_ID"  # cluster path: edit to run elsewhere
if mkdir -p "$SCRATCH_JOB/tmp" 2>/dev/null; then
  export TMPDIR="$SCRATCH_JOB/tmp"
else
  SCRATCH_JOB="/tmp/${USER}_job_${SLURM_JOB_ID}"
  mkdir -p "$SCRATCH_JOB/tmp"; export TMPDIR="$SCRATCH_JOB/tmp"
  echo "[04_TEs] /scratch unavailable on $(hostname); local TMPDIR=$TMPDIR"
fi
export METH_PIPE="${METH_PIPE:-$SLURM_SUBMIT_DIR}"; cd "$METH_PIPE/04_TEs"
/opt/apps/r/4.4.1-studio/bin/Rscript scripts/04_TEs.R; rc=$?  # cluster path: edit to run elsewhere
cd /; rm -rf "$SCRATCH_JOB"
exit $rc
