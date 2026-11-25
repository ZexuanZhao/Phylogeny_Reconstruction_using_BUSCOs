#!/usr/bin/env Rscript
## Inputs for MCMCTree on the 72-tip chalcid-focused tree, for two fixed topologies:
##   astral: the pruned ASTRAL-IV tree
##   cruaud: the same tree with the Chalcidoidea backbone rearranged as in Fig. 4a of Cruaud et al. 2024
##           (https://doi.org/10.1111/cla.12561): Tiny wasps, Gall clade, Torymidae, Cerocephalidae,
##           Pteromalidae s.s., then the Weird clade (Megastigmidae, (Agaonidae, (Chalcididae + Eurytomidae)))
## Clock-like genes are chosen from the IQ-TREE gene trees and concatenated into partitions by rate.
## Usage: Rscript make_mcmctree_inputs.R <results_dir> <out_dir>

suppressPackageStartupMessages(library(ape))
options(warn = 1)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript make_mcmctree_inputs.R <results_dir> <out_dir>")
res_dir <- args[1]
out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

target_sites <- 50000   # concatenated amino-acid sites to keep
n_partitions <- 4       # partitions by gene tree length (rate)
min_taxa <- 65          # of 72
max_rf <- 0.3           # normalized RF distance between gene tree and species tree
outgroup_regex <- "^(Gasteruption|Chrysis|Tiphia|Vespula|Ooceraea|Myrmica|Linepithema|Ampulex|Megachile|Apis|Bombus)_"
skip_calibrations <- c("C03", "C04")  # minima made redundant by C05 below them

## ---- Topologies ----
sp <- read.tree("species_tree.chalcid_focus.nwk")
sp$node.label <- NULL
tips <- sp$tip.label
pick <- function(regex) grep(regex, tips, value = TRUE, perl = TRUE)
clade_newick <- function(regex) {
  tt <- pick(regex)
  if (length(tt) == 1) return(tt)
  sub(";$", "", write.tree(keep.tip(sp, tt)))
}
strip_lengths <- function(nwk) gsub(":[0-9.eE+-]+", "", nwk)

parts <- list(
  outgroup = clade_newick(outgroup_regex),
  cynipoidea = clade_newick("^(Dryocosmus|Leptopilina)_"),
  platygaster = clade_newick("^Platygaster_"),
  tiny = clade_newick("^(Quadrastichus|Baryscapus|Trichogramma|Aenasius|Encarsia|Eretmocerus|Aphelinus)_"),
  gall = clade_newick("^(Sycobia|Hemadas|Ormyrus)_"),
  torymus = clade_newick("^Torymus_"),
  theocolax = clade_newick("^Theocolax_"),
  ptero_ss = clade_newick("^(Sycophaga|Idarnes|Gastracanthus|Philotrypesis|Apocrypta|Cecidostiba|Muscidifurax|Pteromalus|Trichomalopsis|Nasonia)_"),
  megastigmus = clade_newick("^Megastigmus_"),
  agaonidae = clade_newick("^(Tetrapus|Kradibia|Ceratosolen|Pleistodontes|Dolichoris|Valisia|Wiebesia|Platyscapa|Eupristina|Pegoscapus)_"),
  chalc_eury = clade_newick("^(Chalcis|Sycophila)_")
)
p <- lapply(parts, strip_lengths)
cruaud_nwk <- sprintf("(%s,(%s,(%s,(%s,(%s,(%s,(%s,(%s,(%s,(%s,%s))))))))));",
  p$outgroup, p$cynipoidea, p$platygaster, p$tiny, p$gall, p$torymus, p$theocolax, p$ptero_ss,
  p$megastigmus, p$agaonidae, p$chalc_eury)
cruaud <- read.tree(text = cruaud_nwk)
stopifnot(setequal(cruaud$tip.label, tips), is.binary(cruaud), is.rooted(cruaud))
astral <- sp
astral$edge.length <- NULL
trees <- list(astral = astral, cruaud = cruaud)
cat("RF distance astral vs cruaud:", dist.topo(unroot(astral), unroot(cruaud)), "\n")

## ---- Short names for PAML (names must stay short) ----
short <- sub("_(GC[AF]_|genome_assembly|Rong_|GAO_|ex_Ficus).*", "", tips)
stopifnot(!anyDuplicated(short), all(nchar(short) <= 40))
name_map <- data.frame(tip = tips, paml_name = short)
write.table(name_map, file.path(out_dir, "name_map.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## ---- Calibrated trees ----
calib <- read.delim("calibrations.chalcid_focus.tsv", stringsAsFactors = FALSE, check.names = FALSE)
calib <- calib[!calib$id %in% skip_calibrations, ]
calib$prior <- ifelse(!is.na(calib$max_ma), sprintf("B(%.4f,%.4f)", calib$min_ma / 100, calib$max_ma / 100),
  sprintf("L(%.4f)", calib$min_ma / 100))
calib$prior[calib$id != "R01"] <- sprintf("L(%.4f)", calib$min_ma[calib$id != "R01"] / 100)

calib_log <- list()
for (name in names(trees)) {
  tr <- trees[[name]]
  lab <- rep("", tr$Nnode)
  for (i in seq_len(nrow(calib))) {
    cl <- grep(calib$clade_regex[i], tr$tip.label, value = TRUE, perl = TRUE)
    mrca <- if (length(cl) == 1) match(cl, tr$tip.label) else getMRCA(tr, cl)
    if (length(cl) > 1 && !is.monophyletic(tr, cl)) stop(calib$id[i], " not monophyletic in ", name)
    node <- if (calib$use[i] == "stem") tr$edge[tr$edge[, 2] == mrca, 1] else mrca
    if (lab[node - Ntip(tr)] != "") stop(calib$id[i], " shares a node in ", name)
    lab[node - Ntip(tr)] <- paste0("CALIB", i, "X")
    calib_log[[length(calib_log) + 1]] <- data.frame(tree = name, id = calib$id[i], prior = calib$prior[i],
      node_tips = length(extract.clade(tr, node)$tip.label))
  }
  tr$node.label <- lab
  tr$tip.label <- name_map$paml_name[match(tr$tip.label, name_map$tip)]
  nwk <- write.tree(tr)
  ## write.tree changes brackets in labels, so the priors replace placeholders afterwards
  for (i in seq_len(nrow(calib))) nwk <- sub(paste0("CALIB", i, "X"), paste0("'", calib$prior[i], "'"), nwk, fixed = TRUE)
  stopifnot(!grepl("CALIB", nwk))
  writeLines(c(sprintf("%d 1", Ntip(tr)), nwk), file.path(out_dir, sprintf("tree.%s.tre", name)))
  write.tree(trees[[name]], file.path(out_dir, sprintf("topology.%s.nwk", name)))
}
write.table(do.call(rbind, calib_log), file.path(out_dir, "calibrations_used.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## ---- Gene selection ----
summ <- read.delim(file.path(res_dir, "gene_summary.tsv"), stringsAsFactors = FALSE)
sp_unrooted <- unroot(astral)
stats <- lapply(summ$gene, function(g) {
  f <- file.path(res_dir, "gene_trees", paste0(g, ".treefile"))
  if (!file.exists(f)) return(NULL)
  gt <- read.tree(f)
  gt <- keep.tip(gt, intersect(gt$tip.label, tips))
  if (Ntip(gt) < min_taxa) return(NULL)
  og <- grep(outgroup_regex, gt$tip.label, value = TRUE)
  ingroup <- setdiff(gt$tip.label, og)
  if (length(og) < 4 || !is.monophyletic(gt, og, reroot = TRUE)) return(NULL)
  rt <- root(gt, outgroup = og, resolve.root = TRUE)
  d <- node.depth.edgelength(rt)[match(ingroup, rt$tip.label)]
  rf <- dist.topo(unroot(gt), unroot(keep.tip(sp_unrooted, gt$tip.label))) / (2 * (Ntip(gt) - 3))
  data.frame(gene = g, n_taxa = Ntip(gt), root_tip_cv = sd(d) / mean(d), tree_length = sum(gt$edge.length), rf = rf)
})
stats <- do.call(rbind, stats)
stats <- merge(stats, summ[, c("gene", "trimmed_sites")], by = "gene")
cand <- stats[stats$rf <= max_rf, ]
cand <- cand[order(cand$root_tip_cv), ]
cand$cum_sites <- cumsum(cand$trimmed_sites)
sel <- cand[seq_len(which(cand$cum_sites >= target_sites)[1]), ]
sel$partition <- cut(rank(sel$tree_length, ties.method = "first"), n_partitions, labels = FALSE)
write.table(stats, file.path(out_dir, "gene_stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sel, file.path(out_dir, "genes_selected.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("Genes passing filters:", nrow(stats), " with rf <=", max_rf, ":", nrow(cand), " selected:", nrow(sel), "\n")

## ---- Concatenated alignment, one PAML block per partition ----
read_fasta <- function(f) {
  x <- readLines(f)
  h <- grep("^>", x)
  seqs <- vapply(seq_along(h), function(i) {
    end <- if (i < length(h)) h[i + 1] - 1 else length(x)
    paste(x[(h[i] + 1):end], collapse = "")
  }, "")
  setNames(seqs, sub("^>", "", x[h]))
}
blocks <- character(0)
for (k in seq_len(n_partitions)) {
  genes <- sel$gene[sel$partition == k]
  cat_seq <- setNames(rep("", length(tips)), tips)
  for (g in genes) {
    s <- read_fasta(file.path(res_dir, "filtered", paste0(g, ".fasta")))
    len <- unique(nchar(s))
    stopifnot(length(len) == 1)
    for (t in tips) cat_seq[t] <- paste0(cat_seq[t], if (t %in% names(s)) s[[t]] else strrep("-", len))
  }
  L <- nchar(cat_seq[1])
  pad <- max(nchar(name_map$paml_name)) + 2
  lines <- sprintf("%-*s%s", pad, name_map$paml_name[match(tips, name_map$tip)], cat_seq)
  blocks <- c(blocks, sprintf("%d %d", length(tips), L), lines, "")
  cat("Partition", k, ":", length(genes), "genes,", L, "sites\n")
}
writeLines(blocks, file.path(out_dir, "alignment.aa.phy"))
