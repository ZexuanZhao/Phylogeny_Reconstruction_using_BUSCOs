#!/usr/bin/env Rscript
## Check that each fossil calibration in calibrations.tsv can be placed on a species tree.
## The tree is rooted on the outgroup (default Tribolium + Urophora). For each calibration, the clade given
## by clade_regex must be monophyletic; "crown" puts the minimum age on the MRCA of the clade, "stem" on its parent.
## Usage: Rscript check_calibrations.R <tree.nwk> <calibrations.tsv> <out.tsv> [outgroup_regex]

suppressPackageStartupMessages(library(ape))

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(3, 4)) stop("Usage: Rscript check_calibrations.R <tree.nwk> <calibrations.tsv> <out.tsv> [outgroup_regex]")
tree_file <- args[1]
calib_file <- args[2]
out_file <- args[3]

outgroup_regex <- if (length(args) == 4) args[4] else "^(Tribolium|Urophora)_"
short_name <- function(x) sub("_(GC[AF]_|genome_assembly|Rong_|GAO_|ex_Ficus).*", "", x)

tr <- read.tree(tree_file)
outgroup <- grep(outgroup_regex, tr$tip.label, value = TRUE)
if (!is.monophyletic(tr, outgroup, reroot = TRUE)) stop("Outgroup is not monophyletic")
tr <- root(tr, outgroup = outgroup, resolve.root = TRUE, edgelabel = TRUE)
n_tip <- Ntip(tr)
support <- suppressWarnings(as.numeric(tr$node.label))

calib <- read.delim(calib_file, stringsAsFactors = FALSE, check.names = FALSE)
node_tips <- function(node) if (node <= n_tip) tr$tip.label[node] else extract.clade(tr, node)$tip.label
parent_of <- function(node) tr$edge[tr$edge[, 2] == node, 1]

rows <- lapply(seq_len(nrow(calib)), function(i) {
  cal <- calib[i, ]
  tips <- grep(cal$clade_regex, tr$tip.label, value = TRUE, perl = TRUE)
  status <- "ok"
  node <- NA
  if (length(tips) == 0) {
    status <- "no matching tips"
  } else {
    mrca <- if (length(tips) == 1) match(tips, tr$tip.label) else getMRCA(tr, tips)
    if (length(tips) > 1 && !is.monophyletic(tr, tips)) {
      intruders <- setdiff(node_tips(mrca), tips)
      status <- paste0("clade not monophyletic; MRCA also contains: ", paste(short_name(intruders), collapse = ", "))
    }
    node <- if (cal$use == "stem") parent_of(mrca) else mrca
  }
  if (!is.na(node) && length(node) == 1 && node > n_tip) {
    kids <- tr$edge[tr$edge[, 1] == node, 2]
    children <- vapply(kids, function(k) paste(unique(sub("_.*", "", short_name(node_tips(k)))), collapse = "+"), "")
    data.frame(
      id = cal$id, calibrated_node = cal$calibrated_node, use = cal$use, min_ma = cal$min_ma,
      n_clade_tips = length(tips), status = status, node = node,
      node_tips = length(node_tips(node)), local_pp = support[node - n_tip],
      children = paste(children, collapse = " | "), stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      id = cal$id, calibrated_node = cal$calibrated_node, use = cal$use, min_ma = cal$min_ma,
      n_clade_tips = length(tips), status = status, node = NA, node_tips = NA, local_pp = NA,
      children = NA, stringsAsFactors = FALSE
    )
  }
})
res <- do.call(rbind, rows)

## A minimum on a node is redundant when a descendant node has an equal or older minimum
res$redundant_with <- ""
placed <- which(!is.na(res$node))
for (i in placed) {
  desc_tips <- node_tips(res$node[i])
  for (j in placed) {
    if (i == j || res$node[i] == res$node[j]) next
    if (all(node_tips(res$node[j]) %in% desc_tips) && res$min_ma[j] >= res$min_ma[i]) {
      res$redundant_with[i] <- paste(c(res$redundant_with[i][res$redundant_with[i] != ""], res$id[j]), collapse = ",")
    }
  }
  same <- placed[res$node[placed] == res$node[i] & placed != i]
  if (length(same) > 0) res$status[i] <- paste0(res$status[i], "; same node as ", paste(res$id[same], collapse = ","))
}

write.table(res, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
print(res[, c("id", "calibrated_node", "use", "min_ma", "status", "node_tips", "local_pp", "redundant_with")], row.names = FALSE)
