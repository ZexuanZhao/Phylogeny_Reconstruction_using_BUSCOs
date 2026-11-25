#!/usr/bin/env bash
## Gradient and Hessian for MCMCTree approximate likelihood (usedata = 3), amino acids under LG+G4.
## mcmctree writes one codeml control file per partition; a dummy codeml stops it from running them,
## so each partition can run in its own directory (codeml always writes rst2 to the working directory).
## Usage: bash run_hessian.sh <topology: astral|cruaud> prepare
##        bash run_hessian.sh <topology> run <partition> [partition ...]
##        bash run_hessian.sh <topology> collect
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
topo=$1
step=$2
shift 2
paml=$HOME/miniforge3/envs/paml
dir=$here/$topo/hessian

case $step in
prepare)
  mkdir -p "$dir"
  cd "$dir"
  cp "$here/alignment.aa.phy" "$here/tree.$topo.tre" .
  cat > mcmctree.ctl <<CTL
seed = 20261124
seqfile = alignment.aa.phy
treefile = tree.$topo.tre
outfile = out.txt
ndata = 4
seqtype = 2
usedata = 3
clock = 2
model = 0
alpha = 0.5
ncatG = 4
cleandata = 0
BDparas = 1 1 0.1 m
kappa_gamma = 6 2
alpha_gamma = 1 1
rgene_gamma = 2 20 1
sigma2_gamma = 1 10 1
print = 1
burnin = 0
sampfreq = 1
nsample = 1
CTL
  mkdir -p fakebin
  printf '#!/bin/sh\nexit 0\n' > fakebin/codeml
  chmod +x fakebin/codeml
  PATH=$dir/fakebin:$paml/bin:$PATH mcmctree mcmctree.ctl > mcmctree_prepare.log 2>&1 || true
  shopt -s nullglob
  ctls=(tmp000*.ctl)
  if [ ${#ctls[@]} -eq 0 ]; then
    tail -5 mcmctree_prepare.log
    echo "mcmctree wrote no tmp000*.ctl" >&2
    exit 1
  fi
  for ctl in "${ctls[@]}"; do
    k=$(basename "$ctl" .ctl | sed 's/^tmp0*//')
    mkdir -p "p$k"
    cp "${ctl%.ctl}".* "p$k/"
    sed -i -e 's/^ *model = .*/model = 2/' \
      -e "s#^ *aaRatefile = .*#aaRatefile = $paml/dat/lg.dat#" \
      -e 's/^ *fix_alpha = .*/fix_alpha = 0/' \
      -e 's/^ *alpha = .*/alpha = 0.5/' \
      -e 's/^ *ncatG = .*/ncatG = 4/' "p$k/$(basename "$ctl")"
    grep -q '^ *aaRatefile' "p$k/$(basename "$ctl")" || echo "aaRatefile = $paml/dat/lg.dat" >> "p$k/$(basename "$ctl")"
  done
  ls -d p*
  ;;
run)
  for k in "$@"; do
    cd "$dir/p$k"
    ctl=$(ls tmp000*.ctl)
    /usr/bin/time -v "$paml/bin/codeml" "$ctl" > codeml.log 2> time.log
  done
  ;;
collect)
  cd "$dir"
  : > in.BV
  for k in $(ls -d p* | sed 's/^p//' | sort -n); do
    cat "p$k/rst2" >> in.BV
    printf '\n\n' >> in.BV
  done
  echo "Wrote $dir/in.BV"
  ;;
esac
