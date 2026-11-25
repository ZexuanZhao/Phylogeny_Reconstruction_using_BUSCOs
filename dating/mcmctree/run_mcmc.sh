#!/usr/bin/env bash
## MCMCTree runs on a fixed topology: one run without data (prior) and posterior chains with the
## approximate likelihood (in.BV from run_hessian.sh). Independent-rates clock, 4 partitions.
## rgene_gamma mean 2/15 = 0.13 substitutions per site per 100 Myr: mean root-to-tip depth of the
## CASTLES-2 branch lengths (0.32) divided by a root age of 2.36 (Peters et al. 2017 mean, 100 Myr units).
## Usage: bash run_mcmc.sh <topology: astral|cruaud> <run: prior|post1|post2|...> [hessian dir]
## The hessian dir (under <topology>/) defaults to hessian_iqtree (run_hessian_iqtree.sh); pass
## hessian for the codeml in.BV (run_hessian.sh). Runs other than prior/post<N> need a name ending in a number.
## Sensitivity settings via environment variables (defaults = baseline):
##   SET    subdirectory name under <topology>/ (runs go to <topology>/<SET>/<run>; empty = baseline)
##   CLOCK  2 independent rates, 3 autocorrelated rates
##   RGENE  rgene_gamma line, default "2 15 1"
##   TREE   calibrated tree file in this directory, default tree.<topology>.tre
##   BFBETA power-posterior beta for marginal likelihoods (BayesFactorBeta; unset = ordinary posterior)
##   BURNIN, SAMPFREQ, NSAMPLE  chain length, defaults 50000, 50, 20000
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
topo=$1
run=$2
hess=${3:-hessian_iqtree}
paml=$HOME/miniforge3/envs/paml
set_name=${SET:-}
clock=${CLOCK:-2}
rgene=${RGENE:-2 15 1}
treefile=${TREE:-tree.$topo.tre}
burnin=${BURNIN:-50000}
sampfreq=${SAMPFREQ:-50}
nsample=${NSAMPLE:-20000}
bf_line=${BFBETA:+BayesFactorBeta = $BFBETA}
dir=$here/$topo/${set_name:+$set_name/}$run
bv=$here/$topo/$hess/in.BV

if [ "$run" = prior ]; then
  usedata=0
  seed=20261100
else
  usedata=2
  seed=$((20261100 + ${run##*[!0-9]}))
  [ -s "$bv" ] || { echo "Missing $bv" >&2; exit 1; }
fi

mkdir -p "$dir"
cd "$dir"
cp "$here/alignment.aa.phy" "$here/$treefile" .
## PAML 4.10 reads the in.BV file name from the usedata line
usedata_line=$usedata
if [ "$usedata" = 2 ]; then cp "$bv" .; usedata_line="2 in.BV"; fi
cat > mcmctree.ctl <<CTL
seed = $seed
seqfile = alignment.aa.phy
treefile = $treefile
mcmcfile = mcmc.txt
outfile = out.txt
ndata = 4
seqtype = 2
usedata = $usedata_line
clock = $clock
model = 0
alpha = 0.5
ncatG = 4
cleandata = 0
BDparas = 1 1 0.1 m
kappa_gamma = 6 2
alpha_gamma = 1 1
rgene_gamma = $rgene
sigma2_gamma = 1 10 1
print = 1
burnin = $burnin
sampfreq = $sampfreq
nsample = $nsample
$bf_line
CTL
/usr/bin/time -v "$paml/bin/mcmctree" mcmctree.ctl > mcmctree.log 2> time.log
