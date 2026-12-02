#!/bin/bash
# ==============================================================================
# 03_promoters.slurm
# Purpose : Launches scripts/03_promoters.R. No analysis happens here: it sets the R library path and a
#           scratch folder, then calls Rscript.
# Run     : sbatch 03_promoters/jobs/03_promoters.slurm from the repository root (the folder logs/ must
#           exist), or bash run_all.slurm.
# Requests: 2 CPUs, 64G memory, 12:00:00 wall time, partition defq.
# Needs   : R 4.4.1.
# Paths   : lines marked "cluster path" are specific to the Fenix cluster.
# ==============================================================================
#SBATCH --job-name=03_promoters
#SBATCH --partition=defq
#SBATCH --exclude=node09,node06  # /scratch on these nodes is local xfs, not BeeGFS
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=12:00:00     # a time limit makes the job backfillable
#SBATCH --output=logs/%x_%j.log

# Set the R library path here, so that package resolution does not depend on an R_LIBS export in
# the submitting user's ~/.bashrc.
export R_LIBS="/mnt/data/alfredvar/rlopezt/rlib:/mnt/data/alfredvar/jmiranda/80-scripts/88-R-packages"  # cluster path: edit to run elsewhere
set -euo pipefail
# This step does no heavy I/O (it reads RDS files and classifies), so scratch is optional here.
# Some nodes have no /scratch mount, and a plain `mkdir -p` under `set -e` would stop the job before
# R runs. If the scratch folder cannot be created, fall back to the node-local temporary folder.
export SCRATCH_JOB="/scratch/groups/alfredvar/$USER/job_$SLURM_JOB_ID"  # cluster path: edit to run elsewhere
if mkdir -p "$SCRATCH_JOB/tmp" 2>/dev/null; then export TMPDIR="$SCRATCH_JOB/tmp"
else SCRATCH_JOB=""; export TMPDIR="${TMPDIR:-/tmp}"; echo "no scratch on $(hostname); TMPDIR=$TMPDIR"; fi
export METH_PIPE="${METH_PIPE:-$SLURM_SUBMIT_DIR}"; cd "$METH_PIPE/03_promoters"
/opt/apps/r/4.4.1-studio/bin/Rscript scripts/03_promoters.R  # cluster path: edit to run elsewhere
# An if block, not `[ -n ... ] && rm`: the short form would end the script with status 1 when no
# scratch folder is in use, and SLURM would mark a successful job as FAILED.
cd /; if [ -n "$SCRATCH_JOB" ]; then rm -rf "$SCRATCH_JOB"; fi
