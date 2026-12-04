## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")
library(matuncert)

## ----audit-demo---------------------------------------------------------------
set.seed(2026)
n_donors <- 40
n_pathways <- 10
mat_a <- matrix(rnorm(n_pathways * n_donors, mean = 0.5, sd = 0.4),
                nrow = n_pathways,
                dimnames = list(paste0("HALLMARK_", seq_len(n_pathways)),
                                paste0("Donor_", seq_len(n_donors))))
# Simulate small source shifts (0.05 SD) plus one large discrepancy (0.35 SD)
shifts <- c(rep(0.05, n_pathways - 1), 0.35)
mat_b <- mat_a + shifts + matrix(rnorm(n_pathways * n_donors, 0, 0.15),
                                 nrow = n_pathways, dimnames = dimnames(mat_a))

res_sim <- audit_matched_matrices(mat_a, mat_b, margin = 0.20, rule = "simultaneous_bonf")
res_iut <- audit_matched_matrices(mat_a, mat_b, margin = 0.20, rule = "iut")

res_sim[, c("feature", "gap", "lower", "upper", "decision")]
table(Simultaneous = res_sim$decision, IUT = res_iut$decision)

## ----box2---------------------------------------------------------------------
rep_lines <- export_box2_report(
  meta_info = list(
    sources = "DEE2 vs recount3 (matched libraries)",
    units = "Hallmark reference SD",
    decision = "Equivalence within +/-0.20 SD"
  ),
  audit_res = res_sim
)
cat(rep_lines, sep = "\n")

