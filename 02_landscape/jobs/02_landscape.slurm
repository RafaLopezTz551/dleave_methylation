#!/bin/bash
# ==============================================================================
# 02_landscape.slurm
# Purpose : Launches scripts/02_landscape.R. No analysis happens here: it sets the R library path and a
#           scratch folder, then calls Rscript.
# Run     : sbatch 02_landscape/jobs/02_landscape.slurm from the repository root (the folder logs/ must
#           exist), or bash run_all.slurm.
# Requests: 4 CPUs, 96G memory, 12:00:00 wall time, partition defq.
# Needs   : R 4.4.1.
# Paths   : lines marked "cluster path" are specific to the Fenix cluster.
# ==============================================================================
#SBATCH --job-name=02_landscape
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=12:00:00     # covers an uncached bsseq build and parsing the two HiFi bed files;
                            #   a time limit makes the job backfillable
#SBATCH --exclude=node09,node06  # node09's /scratch is local xfs, not BeeGFS
#SBATCH --output=logs/%x_%j.log

# Set the R library path here, so that package resolution does not depend on an R_LIBS export in
# the submitting user's ~/.bashrc.
export R_LIBS="/mnt/data/alfredvar/rlopezt/rlib:/mnt/data/alfredvar/jmiranda/80-scripts/88-R-packages"  # cluster path: edit to run elsewhere
# No modules are loaded: the step runs in R only (it builds the bsseq object from the 4 CpG reports
# and reads the HiFi pileups).
set -euo pipefail
export SCRATCH_JOB="/scratch/groups/alfredvar/$USER/job_$SLURM_JOB_ID"  # cluster path: edit to run elsewhere
mkdir -p "$SCRATCH_JOB/tmp"; export TMPDIR="$SCRATCH_JOB/tmp"
export METH_PIPE="${METH_PIPE:-$SLURM_SUBMIT_DIR}"; cd "$METH_PIPE/02_landscape"
/opt/apps/r/4.4.1-studio/bin/Rscript scripts/02_landscape.R  # cluster path: edit to run elsewhere
cd /; rm -rf "$SCRATCH_JOB"
