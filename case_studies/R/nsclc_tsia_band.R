## NSCLC TSIA (RDSO) — Figure 4 with pointwise 95% confidence band
## RDSO fit with truncated Beta(0.258, 0.731) sampling of PD-L1 within intervals,
## plus delta-method pointwise 95% band and the estimates/CIs reported in Section 5.1.
## Expected output (verified with an exact re-implementation, same seeds):
##   min 1.308, max 4.581, slope -0.612, ED50 7.43%, sigma (Step 2) 16.82
##   dRMST at 1%  = 2.05 (0.95, 3.15);  at 50% = 3.80 (3.21, 4.40)
##   ED50 Wald CI on log scale: 0.03% to about 1800% (reported as "0.03% to beyond 100%")

library(dplyr); library(matrixStats); library(ggplot2)
## Run from the repository root, e.g.  Rscript case_studies/R/nsclc_tsia_band.R
source("case_studies/R/Functions_TSIA_2.R")

BETA_A <- 0.258; BETA_B <- 0.731
sample_beta_truncated <- function(n, m, start_pct, end_pct) {
  lo <- pbeta(start_pct / 100, BETA_A, BETA_B); hi <- pbeta(end_pct / 100, BETA_A, BETA_B)
  if (lo >= hi) return(matrix(rep((start_pct + end_pct) / 2, n * m), nrow = m))
  u <- runif(n * m, lo, hi)
  matrix(qbeta(u, BETA_A, BETA_B) * 100, nrow = m)
}
one_interval_mean_est <- function(para, func, dataa, m = 500) {
  set.seed(12345)
  theta <- para[1:(length(para) - 1)]; theta[4] <- exp(theta[4]); sig <- exp(tail(para, n = 1))
  x <- sample_beta_truncated(dataa$n, m, dataa$start, dataa$end)
  y_mu <- func(x, theta)
  sd_mean <- sqrt((apply(y_mu, 1, var) + sig^2) / dataa$n)
  logSumExp(dnorm(dataa$mean, mean = apply(y_mu, 1, mean), sd = sd_mean, log = TRUE)) - log(m)
}
one_interval_sd <- function(para, func, estimates, dataa, m = 500) {
  set.seed(12345)
  x <- sample_beta_truncated(dataa$n, m, dataa$start, dataa$end)
  v <- apply(func(x, estimates), 1, var)
  (dataa$sd - sqrt(mean(v + exp(para[1])^2)))^2
}

nsclc_raw <- read.csv("case_studies/data/NSCLC_feed.csv")
interval_map <- data.frame(PDL1 = c("0%-1%", "1%-5%", "5%-10%", "10%-50%", "50%-80%", "80%-100%"),
                           start = c(0.01, 1, 5, 10, 50, 80), end = c(1, 5, 10, 50, 80, 100))
N_EFF <- 50L
dataa <- nsclc_raw %>% filter(se > 0) %>% left_join(interval_map, by = "PDL1") %>% arrange(start) %>%
  mutate(exp_point = 0.5 * (start + end), mean = est, sd = se * sqrt(N_EFF), n = N_EFF)

para_ini <- c(1.0, 4.5, -1.5, log(10), log(1.5))
set.seed(12345)
fit <- whole_estimate(para_ini, dataa)
H   <- fit[[6]]                                   # Hessian of Step 1 log-likelihood (5 x 5)
## H is evaluated at the Step 1 optimum; f depends only on the first four parameters
step1_par <- c(fit[[1]], fit[[2]], fit[[3]], log(fit[[4]]))
V <- solve(-H)                                    # covariance of (min, max, slope, logED50, logsigma)

curve_fun <- function(p4, x) four_para_logistic(x, c(p4[1:3], exp(p4[4])))
delta_band <- function(x) {
  g <- sapply(1:4, function(k) { e <- rep(0, 4); e[k] <- 1e-6
    (curve_fun(step1_par + e, x) - curve_fun(step1_par - e, x)) / 2e-6 })
  g <- cbind(matrix(g, ncol = 4), 0)              # derivative w.r.t. log sigma is 0
  se <- sqrt(rowSums((g %*% V) * g))
  f  <- curve_fun(step1_par, x)
  data.frame(pdl1_pct = x, rmst_diff = f, lo = f - 1.96 * se, hi = f + 1.96 * se)
}
cat("\n=== Estimates and 95% CIs (Section 5.1) ===\n")
print(round(delta_band(c(1, 50)), 2))
se_par <- sqrt(diag(V))
cat("ED50 =", round(fit[[4]], 2), "%; Wald 95% CI (log scale):",
    signif(exp(step1_par[4] + c(-1, 1) * 1.96 * se_par[4]), 3), "%\n")

## ---- Figure 4 (linear x-axis, as in the manuscript) with band -------------------------
curve_df <- delta_band(seq(0.1, 100, length.out = 500))
obs <- dataa %>% mutate(precision = 1 / sd, exp_point = pmax(exp_point, 0.11))
set.seed(2025)
x_sim <- pmax(rbeta(300, BETA_A, BETA_B) * 100, 0.1)
y_sim <- four_para_logistic(x_sim, c(fit[[1]], fit[[2]], fit[[3]], fit[[4]])) + rnorm(300, 0, fit[[5]])
sim_df <- data.frame(pdl1_pct = x_sim, rmst_diff = y_sim)

p <- ggplot() +
  geom_point(data = sim_df, aes(pdl1_pct, rmst_diff), color = "gray60", size = 1.5, alpha = 0.35, shape = 16) +
  geom_ribbon(data = curve_df, aes(x = pdl1_pct, ymin = pmax(lo, 0), ymax = pmin(hi, 5)), fill = "red", alpha = 0.15) +
  geom_line(data = curve_df, aes(pdl1_pct, rmst_diff), color = "red", linewidth = 1.2) +
  geom_point(data = obs, aes(exp_point, mean, color = trial, size = precision), alpha = 0.9) +
  annotate("text", x = 98, y = 0.15, label = "Note: gray dots are simulated data\nfor illustration purposes only",
           hjust = 1, vjust = 0, size = 3.2, color = "gray40", fontface = "italic") +
  scale_x_continuous(breaks = seq(0, 100, 25), labels = function(x) paste0(x, "%"), limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 5), breaks = 0:5) +
  scale_size_continuous(name = "1/se") +
  scale_color_manual(name = "Trial", values = c("Checkmate 017" = "#E41A1C", "Checkmate 057" = "#377EB8",
    "JAVELIN Lung 200" = "#4DAF4A", "Keynote 189" = "#984EA3", "OAK" = "#FF7F00", "POPLAR" = "#A65628")) +
  labs(title = "NSCLC: RMST Difference by PD-L1 Expression (TSIA, Beta-distributed PD-L1)",
       x = "PD-L1 Expression Level (%)", y = "Difference in RMST (months)") +
  theme_minimal(base_size = 13) + theme(legend.position = "right", plot.title = element_text(size = 12, face = "bold"))
ggsave("case_studies/results/Figure4_NSCLC_band.png", p, width = 9, height = 5.5, dpi = 150)
ggsave("case_studies/results/Figure4_NSCLC_band.pdf", p, width = 9, height = 5.5)
