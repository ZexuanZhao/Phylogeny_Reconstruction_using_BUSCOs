#!/usr/bin/env bash
## Sensitivity runs on the astral topology, each changing one setting of the baseline (run_mcmc.sh):
##   sens_clock3     autocorrelated-rates clock (clock = 3)
##   sens_rgene_half rgene_gamma mean 2/30 = 0.067 (baseline 0.13)
##   sens_rgene_dbl  rgene_gamma mean 2/7.5 = 0.27
##   sens_cauchy05   fossil minima L(min, 0.1, 0.5) instead of L(min, 0.1, 1) (tree.astral.c05.tre); changes
##                   the time prior, so it gets its own prior run
## Two posterior chains each, all in parallel. Usage: bash run_sensitivity.sh
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
mkdir -p logs
launch() {
  local set=$1 run=$2
  shift 2
  env SET="$set" "$@" bash run_mcmc.sh astral "$run" > "logs/mcmc_astral_${set}_$run.log" 2>&1 &
}
for r in post1 post2; do
  launch sens_clock3 "$r" CLOCK=3
  launch sens_rgene_half "$r" RGENE="2 30 1"
  launch sens_rgene_dbl "$r" RGENE="2 7.5 1"
  launch sens_cauchy05 "$r" TREE=tree.astral.c05.tre
done
launch sens_cauchy05 prior TREE=tree.astral.c05.tre
echo "$(date) launched"
wait
echo "$(date) done"
