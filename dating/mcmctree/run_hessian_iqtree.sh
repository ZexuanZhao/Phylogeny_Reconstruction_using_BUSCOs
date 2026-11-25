#!/usr/bin/env bash
## Gradient and Hessian for MCMCTree approximate likelihood with IQ-TREE (--dating mcmctree), LG+G4 on
## the fixed rooted topology. Faster alternative to run_hessian.sh (codeml); same output format (in.BV).
## IQ-TREE writes its tree starting from the first sequence of the alignment, so its branch order matches
## MCMCTree only when the input tree starts with that sequence (true for astral, not for cruaud).
## Always check with reorder_bv.R (needs R + ape; run on the Mac) against mcmctree's tmp0001.trees from
## `run_hessian.sh <topology> prepare` before running MCMCTree; MCMCTree does not check the order itself.
## Usage: bash run_hessian_iqtree.sh <topology: astral|cruaud> run <threads> <partition> [partition ...]
##        bash run_hessian_iqtree.sh <topology> collect
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
topo=$1
step=$2
shift 2
iqtree=$HOME/miniforge3/envs/tetrimmer/bin/iqtree3
dir=$here/$topo/hessian_iqtree
mkdir -p "$dir"

case $step in
run)
  threads=$1
  shift
  for k in "$@"; do
    mkdir -p "$dir/p$k"
    cd "$dir/p$k"
    ## rooted topology with PAML tip names; calibration labels removed (one copy per partition,
    ## so partitions can run in parallel)
    sed -n 2p "$here/tree.$topo.tre" | sed "s/'[^']*'//g" > tree.nwk
    ## partition k = the k-th "<ntaxa> <nsites>" block of the PAML alignment
    awk -v k="$k" '/^[0-9]+ [0-9]+$/ {b++} b == k && NF' "$here/alignment.aa.phy" > "p$k.phy"
    /usr/bin/time -v "$iqtree" -s "p$k.phy" -m LG+G4 -te tree.nwk --dating mcmctree \
      -T "$threads" --prefix "p$k" -redo > iqtree.stdout 2> time.log
  done
  ;;
collect)
  cd "$dir"
  : > in.BV
  for k in $(ls -d p* | sed 's/^p//' | sort -n); do
    cat "p$k/p$k.mcmctree.hessian" >> in.BV
    printf '\n\n' >> in.BV
  done
  echo "Wrote $dir/in.BV"
  ;;
esac
