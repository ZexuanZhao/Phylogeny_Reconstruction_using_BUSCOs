#!/usr/bin/env bash
## Marginal likelihood of the independent-rates (clock 2) and autocorrelated-rates (clock 3) models on
## the astral topology by thermodynamic integration: one power-posterior chain per Gauss-Legendre point
## of beta_gl16.tsv (make_beta_gl.R), shorter than the main chains (20,000 burn-in + 10,000 samples
## every 20 iterations). Runs go to astral/ml_clock<c>/b<point>; all chains in parallel.
## Summarize on the Mac with summarize_ml.R. Usage: bash run_ml.sh [beta table, default beta_gl16.tsv]
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
betaf=${1:-beta_gl16.tsv}
mkdir -p logs
for c in 2 3; do
  ## read from a redirect, not a pipe, so the chains are children of this shell and `wait` waits for them
  while read -r point beta weight; do
    env SET="ml_clock$c" CLOCK="$c" BFBETA="$beta" BURNIN=20000 SAMPFREQ=20 NSAMPLE=10000 \
      bash run_mcmc.sh astral "b$point" > "logs/mcmc_astral_ml_clock${c}_b$point.log" 2>&1 &
  done < <(tail -n +2 "$betaf")
done
echo "$(date) launched"
wait
echo "$(date) done"
