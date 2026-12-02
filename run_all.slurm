#!/bin/bash
# ==============================================================================
# run_all.slurm
# Purpose : Master launcher. Submits the eight step jobs in order; each one starts only when the previous
#           one has finished without error (SLURM dependency afterok). No analysis happens here.
# Run     : from the repository root, on the login node:
#             bash run_all.slurm                    all steps, 01 to 08
#             bash run_all.slurm 05_differential    from this step onward
# Requests: nothing for itself; each step job requests what its own launcher states.
# ==============================================================================
set -euo pipefail

ROOT="$PWD"
[ -d "$ROOT/01_genome_toolkit/scripts" ] || { echo "run this from the repository root"; exit 1; }
export METH_PIPE="$ROOT"          # the R scripts read the repository root from this variable
mkdir -p logs                     # every step job writes logs/<job name>_<job id>.log

STEPS=(01_genome_toolkit 02_landscape 03_promoters 04_TEs 05_differential 06_decoupling 07_wgcna 08_motifs)
FROM="${1:-01_genome_toolkit}"

prev=""; started=0
for s in "${STEPS[@]}"; do
  [ "$s" = "$FROM" ] && started=1
  [ "$started" = 1 ] || continue
  if [ -n "$prev" ]; then
    jid=$(sbatch --parsable --dependency=afterok:"$prev" "$s/jobs/$s.slurm")
  else
    jid=$(sbatch --parsable "$s/jobs/$s.slurm")
  fi
  jid="${jid%%;*}"                # --parsable prints "jobid" or "jobid;cluster"
  echo "$s: job $jid${prev:+ (starts after job $prev)}"
  prev="$jid"
done
[ "$started" = 1 ] || { echo "unknown step: $FROM"; exit 1; }
