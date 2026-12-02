#!/bin/bash
# ==============================================================================
# 01_genome_toolkit.slurm
# Purpose : Launches scripts/01_genome_toolkit.R. No analysis happens here: it sets
#           the R library path and a scratch folder, then calls Rscript.
# Run     : sbatch 01_genome_toolkit/jobs/01_genome_toolkit.slurm from the repository root (the folder logs/
#           must exist), or bash run_all.slurm.
# Requests: 8 CPUs, 96G memory, 16:00:00 wall time, partition defq.
# Needs   : R 4.4.1; modules diamond/2.1.0 mafft/7.299 trimal/1.2 iqtree3/3.0.1.
# Paths   : lines marked "cluster path" are specific to the Fenix cluster.
# ==============================================================================
#SBATCH --job-name=01_genome_toolkit
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G           # generous: the heaviest parts are the genome RDS and the gene DE.
                            #   Kept at 96G to avoid nodes with about 61G, too small for a
                            #   batch that loads the genome RDS.
#SBATCH --time=16:00:00     # about 1 h without the TF-annotation section, about 3 h for that
                            #   section, plus margin; a time limit makes the job backfillable
#SBATCH --exclude=node09,node06  # node09's /scratch is local xfs, not BeeGFS
#SBATCH --output=logs/%x_%j.log

# Tools for the TF-annotation section of 01_genome_toolkit.R: DIAMOND, MAFFT, trimAl, IQ-TREE.
# HMMER is not loaded as a module: the R code calls a local copy (HMMER_BIN in 01_genome_toolkit.R).
module load diamond/2.1.0 mafft/7.299 trimal/1.2 iqtree3/3.0.1

# Set the R library path here, so that package resolution does not depend on an R_LIBS export in
# the submitting user's ~/.bashrc.
export R_LIBS="/mnt/data/alfredvar/rlopezt/rlib:/mnt/data/alfredvar/jmiranda/80-scripts/88-R-packages"  # cluster path: edit to run elsewhere

set -euo pipefail

# Per-job scratch folder (cluster policy: heavy I/O stays off /mnt/data).
export SCRATCH_JOB="/scratch/groups/alfredvar/$USER/job_$SLURM_JOB_ID"  # cluster path: edit to run elsewhere
mkdir -p "$SCRATCH_JOB/tmp"
export TMPDIR="$SCRATCH_JOB/tmp"
# Stop if /scratch on this node is not BeeGFS (reported by stat as fhgfs).
[ "$(stat -f -c %T /scratch)" = "fhgfs" ] || { echo "FATAL: /scratch is not BeeGFS on $(hostname)"; exit 1; }

export METH_PIPE="${METH_PIPE:-$SLURM_SUBMIT_DIR}"; cd "$METH_PIPE/01_genome_toolkit"
/opt/apps/r/4.4.1-studio/bin/Rscript scripts/01_genome_toolkit.R  # cluster path: edit to run elsewhere

# Remove the scratch folder; the results are in objects/, data/ and figures/.
cd /
rm -rf "$SCRATCH_JOB"
