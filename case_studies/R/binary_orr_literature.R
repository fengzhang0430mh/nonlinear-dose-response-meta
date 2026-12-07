## ORR case study (Section 5.2) with additional literature data: anti-PD-(L)1 monotherapy only
## Data: case_studies/data/binary_feed_literature.csv (one row per study x PD-L1 interval; 'derivation' documents each count)
## Likelihood: exact binomial form y ~ Binomial(n, mean(plogis(f(x)))) over truncated Beta(0.258, 0.731) draws, M = 500.
## Expected results (Python re-implementation, same likelihood):
##   A  5 RCTs in current data                 : loglik -35.93, slope 2.8, ORR 0.13 / 0.20 / 0.34 / 0.45 / 0.52 at <=10 / 50 / 75 / 90 / 100%
##   B  A + EMPOWER-Lung 1 + KEYNOTE-001 (1L)  : loglik -55.85, slope 2.3, ORR 0.13 / 0.23 / 0.37 / 0.47 / 0.54
##   C  B + Aguilar 2019, Edahiro 2019, Miyazaki 2026 (MAIN): loglik -89.24, slope 2.8 (95% profile CI ~1.7 to ~6), ED50 CI ~0.63 to 1.0,
##                                               ORR 0.16 / 0.23 / 0.38 / 0.50 / 0.57
##   D  C with Ricciuti 2024 instead of Aguilar : loglik -87.67, slope 2.5
##   E  C + KEYNOTE-042 China (overlaps global) : loglik -95.34, slope 2.9
## Run from the repository root, e.g.  Rscript case_studies/R/binary_orr_literature.R
four_para_logistic <- function(x, theta) theta[1] + (theta[2] - theta[1]) / (1 + exp(theta[3] * (log(x) - log(theta[4]))))
BETA_A <- 0.258; BETA_B <- 0.731
sample_beta_truncated <- function(n, m, start, end) {
  lo <- pbeta(start, BETA_A, BETA_B); hi <- pbeta(end, BETA_A, BETA_B)
  matrix(qbeta(runif(n * m, lo, hi), BETA_A, BETA_B), nrow = m)
}
lit <- read.csv("case_studies/data/binary_feed_literature.csv")
fit_set <- function(dat, M = 500) {
  X <- lapply(seq_len(nrow(dat)), function(i) { set.seed(12345); sample_beta_truncated(dat$n[i], M, dat$start[i] / 100, dat$end[i] / 100) })
  loglik <- function(q) {
    th <- c(q[1], q[2], exp(q[3]), exp(q[4]))
    pbar <- sapply(X, function(x) mean(plogis(four_para_logistic(x, th))))
    sum(dbinom(dat$responders, dat$n, pbar, log = TRUE))
  }
  starts <- list(c(1, -1.9, log(3), log(0.8)), c(0.5, -1.9, log(10), log(0.7)), c(2, -1.9, log(2), log(0.95)),
                 c(0, -1.8, log(5), log(0.5)), c(1.5, -2, log(1), log(0.3)), c(0.3, -1.7, log(2), log(0.6)))
  fits <- lapply(starts, function(s) optim(s, loglik, method = "L-BFGS-B", lower = c(-5, -5, log(0.05), log(0.001)),
                                           upper = c(5, 5, log(1e4), 0), control = list(fnscale = -1)))
  best <- fits[[which.max(sapply(fits, `[[`, "value"))]]
  th <- c(best$par[1:2], exp(best$par[3:4]))
  cat(sprintf("loglik %.2f | convergence %d | slope %.2f | ED50 %.1f%% | ORR at 10/50/75/90/100%%: %s\n", best$value, best$convergence,
              th[3], 100 * th[4], paste(round(plogis(four_para_logistic(c(0.1, 0.5, 0.75, 0.9, 1), th)), 3), collapse = " / ")))
  invisible(list(fit = best, loglik = loglik))
}
sets <- list(
  A = lit$role == "core",
  B = lit$role %in% c("core", "new"),
  C = lit$role %in% c("core", "new", "new_rw"),
  D = lit$role %in% c("core", "new", "sens_ricciuti") | (lit$role == "new_rw" & lit$study != "Aguilar 2019"),
  E = lit$role %in% c("core", "new", "new_rw", "sens_china"))
res <- lapply(names(sets), function(k) { cat("Variant", k, ": "); fit_set(lit[sets[[k]], ]) })
