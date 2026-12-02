#!/bin/bash
# ==============================================================================
# 06_decoupling.slurm
# Purpose : Launches scripts/06_decoupling.R. No analysis happens here: it sets the R library path and a
#           scratch folder, then calls Rscript.
# Run     : sbatch 06_decoupling/jobs/06_decoupling.slurm from the repository root (the folder logs/ must
#           exist), or bash run_all.slurm.
# Requests: 2 CPUs, 48G memory, 24:00:00 wall time, partition defq.
# Needs   : R 4.4.1.
# Paths   : lines marked "cluster path" are specific to the Fenix cluster.
# ==============================================================================
#SBATCH --job-name=06_decoupling
#SBATCH --partition=defq
#SBATCH --exclude=node09,node06  # /scratch on these nodes is local xfs, not BeeGFS
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%j.log

# Set the R library path here, so that package resolution does not depend on an R_LIBS export in
# the submitting user's ~/.bashrc.
export R_LIBS="/mnt/data/alfredvar/rlopezt/rlib:/mnt/data/alfredvar/jmiranda/80-scripts/88-R-packages"  # cluster path: edit to run elsewhere
set -euo pipefail
export SCRATCH_JOB="/scratch/groups/alfredvar/$USER/job_$SLURM_JOB_ID"  # cluster path: edit to run elsewhere
mkdir -p "$SCRATCH_JOB/tmp"; export TMPDIR="$SCRATCH_JOB/tmp"
export METH_PIPE="${METH_PIPE:-$SLURM_SUBMIT_DIR}"; cd "$METH_PIPE/06_decoupling"
/opt/apps/r/4.4.1-studio/bin/Rscript scripts/06_decoupling.R  # cluster path: edit to run elsewhere
cd /; rm -rf "$SCRATCH_JOB"
