## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")
library(matuncert)

## ----interval-----------------------------------------------------------------
pr <- get_builtin_prior("pathway_dee2_recount3")
iv <- propagate_interval(
  estimate = c(0.85, -0.42, 0.15),
  se_samp = c(0.10, 0.12, 0.08),
  prior = pr,
  feature = c("HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_MYC_TARGETS_V1"),
  method = "conformal"
)
iv[, c("feature", "estimate", "tau_mat", "muf", "lower", "upper")]

## ----threshold----------------------------------------------------------------
pr_gene <- get_builtin_prior("gene_seqc_log2")
th <- propagate_threshold(
  estimate = c(-1.15, -0.88, -0.62),
  se_samp = c(0.08, 0.10, 0.10),
  cutoff = log2(1.5),
  prior = pr_gene,
  feature = c("MT-ND3", "MT-ND4", "MT-ND1"),
  direction = "negative"
)
th[, c("feature", "estimate", "naive_call", "mrsp", "robust_call", "tipping_shift")]

## ----meta-plan----------------------------------------------------------------
mt <- propagate_meta(
  yi = c(0.18, 0.22, 0.40, 0.36),
  vi = rep(0.01, 4),
  matrix_source = c("recount3", "recount3", "DEE2", "DEE2"),
  ref_source = "recount3",
  tau2_mat = pr$tau2_global
)
c(std_est = mt$standard$estimate, mupi_est = mt$mupi$estimate, ci_inflation = mt$ci_inflation)

pl <- propagate_planning(delta_obs = 10.31, sd_obs = 5.72, tau_delta = 0.28, tau_sd = 0.15, rho = 0.85)
c(n_nominal = pl$n_nominal, n_robust_95 = pl$n_robust_95)
head(pl$power_curve, 5)

