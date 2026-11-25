#!/usr/bin/env bash
## Full dating run for both topologies: IQ-TREE gradients and Hessians (4 partitions each, in parallel),
## in.BV, then a prior run and two posterior chains per topology (in parallel).
## Partitions already done (a non-empty p<k>.mcmctree.hessian) are not rerun.
## Usage: bash run_all.sh [threads per Hessian job, default 2]
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
threads=${1:-2}
cd "$here"
mkdir -p logs

echo "$(date) Hessians"
for t in astral cruaud; do
  for k in 1 2 3 4; do
    [ -s "$t/hessian_iqtree/p$k/p$k.mcmctree.hessian" ] && continue
    bash run_hessian_iqtree.sh "$t" run "$threads" "$k" > "logs/hessian_${t}_p$k.log" 2>&1 &
  done
done
wait
for t in astral cruaud; do bash run_hessian_iqtree.sh "$t" collect; done

echo "$(date) MCMC"
for t in astral cruaud; do
  for r in prior post1 post2; do
    bash run_mcmc.sh "$t" "$r" > "logs/mcmc_${t}_$r.log" 2>&1 &
  done
done
wait
echo "$(date) done"
