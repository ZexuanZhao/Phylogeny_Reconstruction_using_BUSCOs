#!/usr/bin/env Rscript
## Make the chalcid-focused dating tree from the ASTRAL species tree.
## Roots on Tribolium + Urophora, then drops the outgroups, sawflies and Ichneumonoidea, whose placement
## conflicts with Peters et al. 2017. Gasteruption + Aculeata stay as the outgroup of Proctotrupomorpha.
## Usage: Rscript prune_tree.R <species_tree.nwk> <out.nwk>

suppressPackageStartupMessages(library(ape))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript prune_tree.R <species_tree.nwk> <out.nwk>")

tr <- read.tree(args[1])
outgroup <- grep("^(Tribolium|Urophora)_", tr$tip.label, value = TRUE)
tr <- root(tr, outgroup = outgroup, resolve.root = TRUE, edgelabel = TRUE)

drop <- grep("^(Tribolium|Urophora|Athalia|Neodiprion|Cotesia|Microplitis|Venturia|Pimpla)_", tr$tip.label, value = TRUE)
if (length(drop) != 8) stop("Expected 8 tips to drop, found ", length(drop))
pruned <- drop.tip(tr, drop)

## The new root splits Proctotrupomorpha from Gasteruption + Aculeata; the root edge has no support value
aculeata <- grep("^(Gasteruption|Chrysis|Tiphia|Vespula|Ooceraea|Myrmica|Linepithema|Ampulex|Megachile|Apis|Bombus)_", pruned$tip.label, value = TRUE)
root_kids <- pruned$edge[pruned$edge[, 1] == Ntip(pruned) + 1, 2]
kid_sets <- lapply(root_kids, function(k) if (k <= Ntip(pruned)) pruned$tip.label[k] else extract.clade(pruned, k)$tip.label)
if (!any(vapply(kid_sets, function(s) setequal(s, aculeata), logical(1)))) stop("Root does not separate Gasteruption + Aculeata")
pruned$node.label[1] <- ""

cat("Dropped:", drop, sep = "\n  ")
cat("Tips left:", Ntip(pruned), " rooted:", is.rooted(pruned), "\n")
write.tree(pruned, args[2])
