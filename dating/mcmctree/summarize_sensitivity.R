#!/usr/bin/env Rscript
## Compare the sensitivity runs (results/astral/sens_*/, from run_sensitivity.sh) with the baseline
## (results/astral/post1, post2): convergence of each pair of chains and posterior ages (Ma) of focal and
## calibrated nodes, plus the largest change over all nodes.
## Usage (from mcmctree/): Rscript summarize_sensitivity.R [results_dir]

suppressPackageStartupMessages({
  library(ape)
  library(coda)
})

args <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args)) args[1] else "results"
topo <- "astral"
unit_ma <- 100

base <- read.delim(file.path(res_dir, "node_ages.tsv"), stringsAsFactors = FALSE)
base <- base[base$topology == topo, ]
nodes <- base$node
cols <- paste0("t_n", nodes)

read_ages <- function(f) {
  m <- read.delim(f, check.names = FALSE)
  as.matrix(m[, cols]) * unit_ma
}
run_dirs <- c(baseline = file.path(res_dir, topo),
  setNames(file.path(res_dir, topo, list.files(file.path(res_dir, topo), pattern = "^sens_")),
    list.files(file.path(res_dir, topo), pattern = "^sens_")))

summ <- list()
conv <- list()
for (s in names(run_dirs)) {
  p <- lapply(c("post1", "post2"), function(r) read_ages(file.path(run_dirs[[s]], r, "mcmc.txt")))
  both <- rbind(p[[1]], p[[2]])
  ess <- sapply(p, function(m) effectiveSize(as.mcmc(m)))
  m1 <- colMeans(p[[1]])
  m2 <- colMeans(p[[2]])
  conv[[s]] <- data.frame(setting = s, min_ess_post1 = round(min(ess[, 1])), min_ess_post2 = round(min(ess[, 2])),
    max_abs_diff_ma = round(max(abs(m1 - m2)), 2))
  h <- HPDinterval(as.mcmc(both), prob = 0.95)
  summ[[s]] <- data.frame(setting = s, node = nodes, mean = round(colMeans(both), 1),
    hpd_low = round(h[, 1], 1), hpd_high = round(h[, 2], 1))
}
long <- do.call(rbind, summ)
long <- merge(base[, c("node", "name", "n_tips", "calibration")], long, by = "node")
long$label <- sprintf("%.0f (%.0f-%.0f)", long$mean, long$hpd_low, long$hpd_high)

## prior for the changed calibration densities
prior_dirs <- list.files(file.path(res_dir, topo), pattern = "^sens_", full.names = TRUE)
prior_dirs <- prior_dirs[file.exists(file.path(prior_dirs, "prior", "mcmc.txt"))]
prior_tab <- do.call(rbind, lapply(prior_dirs, function(d) {
  m <- read_ages(file.path(d, "prior", "mcmc.txt"))
  h <- HPDinterval(as.mcmc(m), prob = 0.95)
  data.frame(setting = basename(d), node = nodes, prior_mean = round(colMeans(m), 1),
    prior_hpd = sprintf("%.0f-%.0f", h[, 1], h[, 2]))
}))

wide <- reshape(long[, c("node", "name", "n_tips", "calibration", "setting", "label")],
  idvar = c("node", "name", "n_tips", "calibration"), timevar = "setting", direction = "wide")
names(wide) <- sub("^label\\.", "", names(wide))
wide <- wide[order(-wide$n_tips), ]
write.table(long, file.path(res_dir, "sensitivity_node_ages.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(wide, file.path(res_dir, "sensitivity_table.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (!is.null(prior_tab)) write.table(prior_tab, file.path(res_dir, "sensitivity_priors.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat("Convergence:\n")
print(do.call(rbind, conv), row.names = FALSE)
cat("\nFocal and calibrated nodes, posterior mean (95% HPD) in Ma:\n")
show <- wide[wide$name != "" | wide$calibration != "", ]
print(show, row.names = FALSE)

## change relative to baseline over all nodes
b <- long[long$setting == "baseline", c("node", "mean")]
chg <- merge(long[long$setting != "baseline", ], b, by = "node", suffixes = c("", "_base"))
chg$rel <- (chg$mean - chg$mean_base) / chg$mean_base
cat("\nChange of posterior mean vs baseline over all", length(nodes), "nodes:\n")
print(do.call(rbind, lapply(split(chg, chg$setting), function(d) data.frame(setting = d$setting[1],
  median_rel_change = round(median(d$rel), 3), max_abs_rel_change = round(max(abs(d$rel)), 3),
  max_abs_change_ma = round(max(abs(d$mean - d$mean_base)), 1)))), row.names = FALSE)
if (!is.null(prior_tab)) {
  cat("\nPrior with the changed calibration densities (focal and calibrated nodes):\n")
  pt <- merge(base[base$name != "" | base$calibration != "", c("node", "name", "calibration", "prior_mean")],
    prior_tab, by = "node", suffixes = c("_baseline", ""))
  print(pt[order(-pt$prior_mean_baseline), ], row.names = FALSE)
}
