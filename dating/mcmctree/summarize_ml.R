#!/usr/bin/env Rscript
## Log marginal likelihood of each clock model from the power-posterior chains of run_ml.sh
## (results/astral/ml_clock<c>/b<point>/mcmc.txt, copied from kremer), by Gauss-Legendre quadrature:
## log Z = sum_i w_i / 2 * mean(lnL_i); SE from the per-point variance over the effective sample size.
## Writes results/marginal_likelihood.tsv and results/marginal_likelihood_points.tsv.
## Usage (from mcmctree/): Rscript summarize_ml.R [results_dir] [beta table]
suppressPackageStartupMessages(library(coda))

args <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args) >= 1) args[1] else "results"
betaf <- if (length(args) >= 2) args[2] else "beta_gl16.tsv"
bt <- read.delim(betaf)

sets <- sort(list.files(file.path(res_dir, "astral"), pattern = "^ml_clock"))
pts <- do.call(rbind, lapply(sets, function(s) {
  do.call(rbind, lapply(seq_len(nrow(bt)), function(i) {
    f <- file.path(res_dir, "astral", s, paste0("b", bt$point[i]), "mcmc.txt")
    l <- read.delim(f)$lnL
    data.frame(model = s, point = bt$point[i], beta = bt$beta[i], weight = bt$weight[i], n = length(l),
      mean_lnL = mean(l), sd_lnL = sd(l), ess = unname(effectiveSize(as.mcmc(l))))
  }))
}))
ml <- do.call(rbind, lapply(split(pts, pts$model), function(d) {
  data.frame(model = d$model[1], log_ml = sum(d$weight / 2 * d$mean_lnL),
    se = sqrt(sum((d$weight / 2)^2 * d$sd_lnL^2 / d$ess)), min_ess = round(min(d$ess)))
}))
ml$delta_vs_best <- ml$log_ml - max(ml$log_ml)
ml$posterior_prob <- exp(ml$delta_vs_best) / sum(exp(ml$delta_vs_best))
write.table(pts, file.path(res_dir, "marginal_likelihood_points.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(ml, file.path(res_dir, "marginal_likelihood.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat("Mean lnL per beta point:\n")
print(reshape(pts[, c("model", "point", "beta", "mean_lnL")], idvar = c("point", "beta"), timevar = "model",
  direction = "wide"), row.names = FALSE)
cat("\nLog marginal likelihood (equal prior model probabilities):\n")
print(ml, row.names = FALSE, digits = 6)
if (nrow(ml) == 2) {
  cat(sprintf("\nlog Bayes factor %s vs %s: %.2f (SE %.2f)\n", ml$model[2], ml$model[1],
    ml$log_ml[2] - ml$log_ml[1], sqrt(sum(ml$se^2))))
}
