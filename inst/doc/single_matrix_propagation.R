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
  method = "empirical_loso"
)
iv[, c("feature", "estimate", "tau_mat", "muf", "lower", "upper", "target")]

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

