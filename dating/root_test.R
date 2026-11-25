## For gene trees with an outgroup, ask which Hymenoptera group is sister to all other Hymenoptera
suppressPackageStartupMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
trees <- read.tree(args[1])
groups <- list(
  sawflies = "^(Athalia|Neodiprion)_",
  ichneumonoids = "^(Cotesia|Microplitis|Venturia|Pimpla)_",
  aculeata_evanioidea = "^(Gasteruption|Chrysis|Tiphia|Vespula|Ooceraea|Myrmica|Linepithema|Ampulex|Megachile|Apis|Bombus)_",
  proctotrupomorpha = "^(Dryocosmus|Leptopilina|Platygaster|Quadrastichus|Baryscapus|Trichogramma|Aenasius|Encarsia|Eretmocerus|Aphelinus|Torymus|Sycophila|Chalcis|Sycobia|Hemadas|Ormyrus|Theocolax|Megastigmus|Sycophaga|Idarnes|Gastracanthus|Philotrypesis|Apocrypta|Cecidostiba|Muscidifurax|Pteromalus|Trichomalopsis|Nasonia|Tetrapus|Kradibia|Ceratosolen|Pleistodontes|Dolichoris|Valisia|Wiebesia|Platyscapa|Eupristina|Pegoscapus)_"
)
res <- character(0)
n_out <- 0
for (tr in trees) {
  tips <- tr$tip.label
  out <- grep("^(Tribolium|Urophora)_", tips, value = TRUE)
  if (length(out) == 0) next
  have <- sapply(groups, function(g) any(grepl(g, tips)))
  if (!all(have)) next
  n_out <- n_out + 1
  if (!is.monophyletic(tr, out, reroot = TRUE)) { res <- c(res, "outgroup_not_monophyletic"); next }
  rt <- root(tr, outgroup = out, resolve.root = TRUE)
  hym <- setdiff(tips, out)
  ## children of the Hymenoptera MRCA
  m <- getMRCA(rt, hym)
  kids <- rt$edge[rt$edge[, 1] == m, 2]
  kid_tips <- lapply(kids, function(k) if (k <= Ntip(rt)) rt$tip.label[k] else extract.clade(rt, k)$tip.label)
  smallest <- kid_tips[[which.min(lengths(kid_tips))]]
  lab <- names(groups)[sapply(groups, function(g) all(grepl(g, smallest)))]
  res <- c(res, if (length(lab) == 1) paste0(lab, "_sister_to_rest") else "mixed")
}
cat("Gene trees with outgroup and all 4 groups:", n_out, "\n")
print(sort(table(res), decreasing = TRUE))
