#!/usr/bin/env Rscript
## Gauss-Legendre quadrature points for the marginal likelihood by thermodynamic integration:
## log Z = integral over beta in [0, 1] of E_beta[lnL] ~ sum_i w_i / 2 * mean(lnL at beta_i), with
## beta_i = (x_i + 1) / 2 and (x_i, w_i) the Gauss-Legendre nodes and weights on [-1, 1] (Golub-Welsch).
## Usage (from mcmctree/): Rscript make_beta_gl.R <n points> <output tsv>
args <- commandArgs(trailingOnly = TRUE)
n <- as.integer(args[1])
k <- seq_len(n - 1)
J <- matrix(0, n, n)
J[cbind(k, k + 1)] <- J[cbind(k + 1, k)] <- k / sqrt(4 * k^2 - 1)
e <- eigen(J, symmetric = TRUE)
o <- order(e$values)
x <- e$values[o]
w <- 2 * e$vectors[1, o]^2
out <- data.frame(point = seq_len(n), beta = sprintf("%.10f", (x + 1) / 2), weight = sprintf("%.10f", w))
write.table(out, args[2], sep = "\t", quote = FALSE, row.names = FALSE)
cat("sum of weights:", sum(w), "\n")
