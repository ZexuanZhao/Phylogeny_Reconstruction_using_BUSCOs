#!/usr/bin/env Rscript
## Put the branches of an IQ-TREE in.BV (--dating mcmctree) in the order MCMCTree expects.
## MCMCTree reads the MLEs, gradient and Hessian of in.BV by position, in the branch order of its own
## unrooted tree (the tree mcmctree writes to tmp000k.trees with usedata = 3). IQ-TREE writes the tree
## starting from the first sequence of the alignment, so when the input tree starts elsewhere the
## branch order differs. Branches are matched by bipartition and the values permuted (tokens are
## copied verbatim). The tree line of each block is replaced by the target tree with the MLE lengths.
## Usage: Rscript reorder_bv.R <in.BV from IQ-TREE> <tmp0001.trees from mcmctree> <out in.BV>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: Rscript reorder_bv.R <in.BV> <mcmctree tmp0001.trees> <out in.BV>")

## Branches in MCMCTree order: preorder from the root (parent branch before its children, children in
## newick order), which is the order of ape's cladewise edge matrix. Each branch is keyed by the
## bipartition side that excludes a fixed reference tip.
suppressPackageStartupMessages(library(ape))
newick_branches <- function(nwk) {
  tr <- read.tree(text = gsub("[[:space:]]", "", nwk))
  tr$node.label <- NULL
  tips <- tr$tip.label
  ref <- sort(tips)[1]
  desc <- prop.part(tr)  # tip sets of internal nodes, node Ntip+1 first
  key <- vapply(tr$edge[, 2], function(child) {
    cl <- if (child <= Ntip(tr)) tips[child] else tips[desc[[child - Ntip(tr)]]]
    side <- if (ref %in% cl) setdiff(tips, cl) else cl
    paste(sort(side), collapse = ",")
  }, "")
  list(key = key, len = if (is.null(tr$edge.length)) rep(NA_real_, nrow(tr$edge)) else tr$edge.length,
    tree = tr, tips = tips)
}

target_line <- grep("\\(", readLines(args[2]), value = TRUE)[1]
target <- newick_branches(target_line)
nb <- length(target$key)
if (anyDuplicated(target$key)) stop("target tree has duplicated bipartitions (root not collapsed?)")

x <- readLines(args[1])
tree_idx <- grep("\\(", x)
next_nonblank <- function(i) { j <- i + 1; while (!nzchar(trimws(x[j]))) j <- j + 1; j }
toks <- function(line) strsplit(trimws(line), "[[:space:]]+")[[1]]

out <- x
for (b in seq_along(tree_idx)) {
  ti <- tree_idx[b]
  iq <- newick_branches(x[ti])
  if (!setequal(iq$tips, target$tips)) stop("block ", b, ": tip sets differ")
  if (length(iq$key) != nb) stop("block ", b, ": ", length(iq$key), " branches, target has ", nb)
  perm <- match(target$key, iq$key)
  if (anyNA(perm)) stop("block ", b, ": ", sum(is.na(perm)), " target branches not found (different topology)")
  mi <- next_nonblank(ti)
  gi <- next_nonblank(mi)
  hi <- next_nonblank(gi)
  if (trimws(x[hi]) != "Hessian") stop("block ", b, ": expected 'Hessian' at line ", hi)
  mle <- toks(x[mi])
  ## the MLE line must equal the branch lengths of the tree line, in preorder
  if (max(abs(as.numeric(mle) - iq$len) / pmax(iq$len, 1e-8)) > 1e-4) stop("block ", b, ": MLE line does not follow the tree's branch order")
  grad <- toks(x[gi])
  rows <- lapply(x[hi + seq_len(nb)], toks)
  stopifnot(length(mle) == nb, length(grad) == nb, all(lengths(rows) == nb))
  out[mi] <- paste(mle[perm], collapse = "  ")
  out[gi] <- paste(grad[perm], collapse = "  ")
  out[hi + seq_len(nb)] <- vapply(perm, function(r) paste(rows[[r]][perm], collapse = "  "), "")
  ## target tree with the permuted MLE lengths
  tt <- target$tree
  tt$edge.length <- as.numeric(mle[perm])
  out[ti] <- write.tree(tt, digits = 10)
  cat(sprintf("block %d: %d branches, %d moved\n", b, nb, sum(perm != seq_len(nb))))
}
writeLines(out, args[3])
