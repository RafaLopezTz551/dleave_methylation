#!/bin/bash
# ==============================================================================
# 05_differential.slurm
# Purpose : Launches scripts/05_differential.R. No analysis happens here: it sets the R library path and a
#           scratch folder, then calls Rscript.
# Run     : sbatch 05_differential/jobs/05_differential.slurm from the repository root (the folder logs/
#           must exist), or bash run_all.slurm.
# Requests: 2 CPUs, 128G memory, 48:00:00 wall time, partition defq.
# Needs   : R 4.4.1.
# Paths   : lines marked "cluster path" are specific to the Fenix cluster.
# ==============================================================================
#SBATCH --job-name=05_differential
#SBATCH --partition=defq
#SBATCH --exclude=node09,node06  # /scratch on these nodes is local xfs, not BeeGFS
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=128G   # for the first, uncached run of the [2b] label-swap DMLtests (see below)
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.log

# Set the R library path here, so that package resolution does not depend on an R_LIBS export in
# the submitting user's ~/.bashrc.
export R_LIBS="/mnt/data/alfredvar/rlopezt/rlib:/mnt/data/alfredvar/jmiranda/80-scripts/88-R-packages"  # cluster path: edit to run elsewhere
# Memory: 128G is required the first time the [2b] label-swap DMLtests run (uncached, about 40G peak
#   each). Once objects/dmltest_swap{A,B}_chrmt*.rds exist, every run only loads the caches
#   (MaxRSS about 12-14G) and 32G would suffice. Keep 128G unless the swap caches are known to exist.
set -uo pipefail   # no -e: /scratch is node-local (absent on some nodes), and a failed scratch
                   # setup must fall back, not stop the job before Rscript.
# This step uses scratch only for TMPDIR,
# so a local fallback is safe and keeps the job independent of the node.
SCRATCH_JOB="/scratch/groups/alfredvar/$USER/job_$SLURM_JOB_ID"  # cluster path: edit to run elsewhere
if mkdir -p "$SCRATCH_JOB/tmp" 2>/dev/null; then
  export TMPDIR="$SCRATCH_JOB/tmp"
else
  SCRATCH_JOB="/tmp/${USER}_job_${SLURM_JOB_ID}"
  mkdir -p "$SCRATCH_JOB/tmp"; export TMPDIR="$SCRATCH_JOB/tmp"
  echo "[05_differential] /scratch unavailable on $(hostname); local TMPDIR=$TMPDIR"
fi
export METH_PIPE="${METH_PIPE:-$SLURM_SUBMIT_DIR}"; cd "$METH_PIPE/05_differential"
/opt/apps/r/4.4.1-studio/bin/Rscript scripts/05_differential.R; rc=$?  # cluster path: edit to run elsewhere
cd /; rm -rf "$SCRATCH_JOB"
exit $rc
