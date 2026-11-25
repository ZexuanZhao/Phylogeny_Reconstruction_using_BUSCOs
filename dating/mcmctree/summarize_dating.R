#!/usr/bin/env Rscript
## Summarize the MCMCTree runs copied to results/<topology>/<run>/: convergence of the two posterior
## chains (node-age means, ESS), prior vs posterior ages (Ma) for calibrated and focal nodes, and a
## comparison of the two topologies.
## Usage (from mcmctree/): Rscript summarize_dating.R [results_dir]

suppressPackageStartupMessages({
  library(ape)
  library(coda)
})

args <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args)) args[1] else "results"
topologies <- c("astral", "cruaud")
posteriors <- c("post1", "post2")
unit_ma <- 100  # MCMCTree time unit = 100 Myr

focal <- list(
  "Chalcidoidea crown" = "^(Quadrastichus|Baryscapus|Trichogramma|Aenasius|Encarsia|Eretmocerus|Aphelinus|Sycobia|Hemadas|Ormyrus|Torymus|Theocolax|Sycophaga|Idarnes|Gastracanthus|Philotrypesis|Apocrypta|Cecidostiba|Muscidifurax|Pteromalus|Trichomalopsis|Nasonia|Megastigmus|Tetrapus|Kradibia|Ceratosolen|Pleistodontes|Dolichoris|Valisia|Wiebesia|Platyscapa|Eupristina|Pegoscapus|Chalcis|Sycophila)_",
  "Agaonidae crown" = "^(Tetrapus|Kradibia|Ceratosolen|Pleistodontes|Dolichoris|Valisia|Wiebesia|Platyscapa|Eupristina|Pegoscapus)_",
  "Agaonidae stem" = "STEM:^(Tetrapus|Kradibia|Ceratosolen|Pleistodontes|Dolichoris|Valisia|Wiebesia|Platyscapa|Eupristina|Pegoscapus)_",
  "Agaonidae without Tetrapus" = "^(Kradibia|Ceratosolen|Pleistodontes|Dolichoris|Valisia|Wiebesia|Platyscapa|Eupristina|Pegoscapus)_",
  "Pegoscapus crown" = "^Pegoscapus_",
  "Sycophaginae crown" = "^(Sycophaga|Idarnes)_"
)

## ---- MCMCTree node ids: the numbered tree printed in out.txt ----
mcmctree_node_tree <- function(out_file) {
  x <- readLines(out_file)
  i <- grep("^Species tree for FigTree", x)[1]
  nwk <- gsub(" ", "", x[i + 1])
  tr <- read.tree(text = nwk)
  tr$tip.label <- sub("^[0-9]+_", "", tr$tip.label)
  tr
}

## ---- Calibration priors on the input tree (quoted labels hold commas, so swap them first) ----
calibrated_tree <- function(tre_file) {
  nwk <- readLines(tre_file)[2]
  priors <- regmatches(nwk, gregexpr("'[^']*'", nwk))[[1]]
  for (i in seq_along(priors)) nwk <- sub(priors[i], paste0("CAL", i), nwk, fixed = TRUE)
  tr <- read.tree(text = nwk)
  lab <- tr$node.label
  idx <- suppressWarnings(as.integer(sub("^CAL", "", lab)))
  tr$node.label <- ifelse(is.na(idx), "", gsub("'", "", priors[idx]))
  tr
}

clade_key <- function(tr, node) paste(sort(extract.clade(tr, node)$tip.label), collapse = ",")

read_mcmc <- function(f) {
  m <- read.delim(f, check.names = FALSE)
  m[, grep("^t_n", names(m)), drop = FALSE] * unit_ma
}

hpd <- function(x) HPDinterval(as.mcmc(x), prob = 0.95)[1, ]

summ <- list()
conv <- list()
for (topo in topologies) {
  node_tree <- mcmctree_node_tree(file.path(res_dir, topo, "post1", "out.txt"))
  cal_tree <- calibrated_tree(sprintf("tree.%s.tre", topo))
  nt <- Ntip(node_tree)
  ## node id -> clade, calibration
  ids <- node_tree$node.label
  keys <- vapply(nt + seq_len(node_tree$Nnode), function(n) clade_key(node_tree, n), "")
  cal_keys <- vapply(Ntip(cal_tree) + seq_len(cal_tree$Nnode), function(n) clade_key(cal_tree, n), "")
  calib <- cal_tree$node.label[match(keys, cal_keys)]
  ntips <- vapply(nt + seq_len(node_tree$Nnode), function(n) length(extract.clade(node_tree, n)$tip.label), 0L)

  ## focal node ids
  focal_id <- vapply(names(focal), function(nm) {
    re <- focal[[nm]]
    stem <- startsWith(re, "STEM:")
    re <- sub("^STEM:", "", re)
    tt <- grep(re, node_tree$tip.label, value = TRUE, perl = TRUE)
    if (!is.monophyletic(node_tree, tt)) return(NA_character_)
    n <- getMRCA(node_tree, tt)
    if (stem) n <- node_tree$edge[node_tree$edge[, 2] == n, 1]
    ids[n - nt]
  }, "")

  prior <- read_mcmc(file.path(res_dir, topo, "prior", "mcmc.txt"))
  post <- lapply(posteriors, function(r) read_mcmc(file.path(res_dir, topo, r, "mcmc.txt")))
  names(post) <- posteriors
  cols <- paste0("t_n", ids)
  stopifnot(all(cols %in% names(prior)), all(cols %in% names(post$post1)))
  both <- rbind(post$post1, post$post2)

  ess <- sapply(post, function(m) effectiveSize(as.mcmc(as.matrix(m[, cols]))))
  m1 <- colMeans(post$post1[, cols])
  m2 <- colMeans(post$post2[, cols])
  conv[[topo]] <- data.frame(topology = topo, n_nodes = length(cols), min_ess_post1 = round(min(ess[, 1])),
    min_ess_post2 = round(min(ess[, 2])), max_abs_diff_ma = round(max(abs(m1 - m2)), 2),
    max_rel_diff = round(max(abs(m1 - m2) / ((m1 + m2) / 2)), 4), cor_means = round(cor(m1, m2), 6))

  name <- rep("", length(ids))
  name[match(focal_id, ids)] <- names(focal)
  name[ntips == nt] <- "root"
  out <- data.frame(topology = topo, node = ids, name = name, n_tips = ntips,
    calibration = ifelse(is.na(calib), "", calib), clade = keys)
  ph <- t(sapply(cols, function(cl) hpd(prior[[cl]])))
  qh <- t(sapply(cols, function(cl) hpd(both[[cl]])))
  out$prior_mean <- round(colMeans(prior[, cols]), 1)
  out$prior_hpd_low <- round(ph[, 1], 1)
  out$prior_hpd_high <- round(ph[, 2], 1)
  out$post_mean <- round(colMeans(both[, cols]), 1)
  out$post_hpd_low <- round(qh[, 1], 1)
  out$post_hpd_high <- round(qh[, 2], 1)
  out$post1_mean <- round(m1, 1)
  out$post2_mean <- round(m2, 1)
  out$min_ess <- round(apply(ess, 1, min))
  summ[[topo]] <- out

  png(file.path(res_dir, sprintf("convergence.%s.png", topo)), width = 1600, height = 800, res = 200)
  par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
  plot(m1, m2, xlab = "post1 mean age (Ma)", ylab = "post2 mean age (Ma)", main = topo, pch = 16, cex = 0.6)
  abline(0, 1, col = "grey50")
  plot(out$prior_mean, out$post_mean, xlab = "prior mean age (Ma)", ylab = "posterior mean age (Ma)",
    main = "prior vs posterior", pch = 16, cex = 0.6, col = ifelse(out$calibration != "", "red", "black"))
  abline(0, 1, col = "grey50")
  legend("topleft", c("calibrated", "other"), col = c("red", "black"), pch = 16, bty = "n", cex = 0.8)
  dev.off()
}

summary_all <- do.call(rbind, summ)
write.table(summary_all, file.path(res_dir, "node_ages.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
conv_all <- do.call(rbind, conv)
write.table(conv_all, file.path(res_dir, "convergence.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## same clades in both topologies
a <- summ$astral
b <- summ$cruaud
shared <- merge(a[, c("clade", "name", "n_tips", "calibration", "post_mean", "post_hpd_low", "post_hpd_high")],
  b[, c("clade", "post_mean", "post_hpd_low", "post_hpd_high")], by = "clade", suffixes = c("_astral", "_cruaud"))
shared$diff_ma <- shared$post_mean_cruaud - shared$post_mean_astral
shared <- shared[order(-shared$n_tips), setdiff(names(shared), "clade")]
write.table(shared, file.path(res_dir, "topology_comparison.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

print(conv_all, row.names = FALSE)
cat("\nClades in both topologies:", nrow(shared), "of", nrow(a), "\n")
show <- summary_all[summary_all$name != "" | summary_all$calibration != "",
  c("topology", "node", "name", "n_tips", "calibration", "prior_mean", "prior_hpd_low", "prior_hpd_high",
    "post_mean", "post_hpd_low", "post_hpd_high", "min_ess")]
print(show[order(show$topology, -show$n_tips), ], row.names = FALSE)
cat("\nLargest topology differences (shared clades):\n")
print(head(shared[order(-abs(shared$diff_ma)), ], 10), row.names = FALSE)
