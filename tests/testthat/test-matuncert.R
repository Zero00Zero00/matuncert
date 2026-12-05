test_that("prior fitting and propagation v0.3.0 fixes hold", {
  set.seed(1)
  tr <- data.frame(
    study = rep(paste0("S", 1:5), each = 10),
    feature = rep(paste0("P", 1:10), times = 5),
    gap = rnorm(50, 0, 0.15),
    se_gap = rep(0.05, 50)
  )
  pr <- fit_matrix_prior(tr)
  expect_s3_class(pr, "matuncert_prior")
  expect_true(pr$tau2_global > 0)
  expect_true(pr$q_loso > 1)

  pr1 <- fit_matrix_prior(tr[tr$study == "S1", ])
  expect_true(is.na(pr1$q_loso))
  expect_error(propagate_interval(0.5, 0.1, pr1, method = "empirical_loso"))

  iv95 <- propagate_interval(c(0.8, -0.4), c(0.1, 0.1), pr, feature = c("P1", "P2"), alpha = 0.05)
  iv80 <- propagate_interval(c(0.8, -0.4), c(0.1, 0.1), pr, feature = c("P1", "P2"), alpha = 0.20)
  expect_true(all((iv80$upper - iv80$lower) < (iv95$upper - iv95$lower)))

  th_bad <- propagate_threshold(c(0.0, -0.85), c(10.0, 0.05), cutoff = 1.0,
                                prior = pr, direction = "two_sided")
  expect_false(th_bad$robust_call[1])
  expect_true(th_bad$mrsp[1] < 0.5)

  th_neg <- propagate_threshold(c(-0.8, -0.58), c(0.05, 0.05), cutoff = log2(1.5),
                                prior = pr, feature = c("P1", "P2"), direction = "negative", mrsp_cutoff = 0.85)
  expect_true(th_neg$mrsp[1] > th_neg$mrsp[2])
  rep_txt <- export_box2_report(list(mode = "single_matrix_prediction", sources = "A", units = "log2", decision = "cutoff"), th_neg)
  expect_true(any(grepl("0.85", rep_txt)))

  A <- matrix(rnorm(80), nrow = 4, dimnames = list(paste0("P", 1:4), paste0("D", 1:20)))
  B <- A + matrix(rnorm(80, 0.01, 0.03), nrow = 4, dimnames = dimnames(A))
  au_miss <- audit_matched_matrices(A, B, margin = 0.20, rule = "iut", protected_family = paste0("P", 1:5))
  expect_equal(au_miss$study_summary$n_unavailable, 1L)
  expect_equal(au_miss$study_summary$study_decision, "indeterminate")

  mt <- propagate_meta(c(0.5, 0.6, 0.55, 0.48), c(0.02, 0.02, 0.02, 0.02),
                       matrix_source = c("recount3", "DEE2", "recount3", "DEE2"),
                       ref_source = "recount3", tau2_mat = pr$tau2_global, method = "reml_hksj")
  expect_equal(mt$method, "reml_hksj")
  expect_true(mt$ci_inflation >= 1)

  expect_error(propagate_planning(delta_obs = -1, sd_obs = 2, tau_delta = 0.1))
  pl <- propagate_planning(delta_obs = 10.3, sd_obs = 5.7, tau_delta = 0.28, tau_sd = 0.15, rho = 0.8)
  expect_true(pl$n_robust_95 >= pl$n_nominal)
})
