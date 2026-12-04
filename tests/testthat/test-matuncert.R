test_that("prior fitting and propagation work cleanly", {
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
  expect_true(pr$q_conformal > 1)

  iv <- propagate_interval(c(0.8, -0.4), c(0.1, 0.1), pr, feature = c("P1", "P2"))
  expect_equal(nrow(iv), 2)
  expect_true(all(iv$upper > iv$lower))

  th <- propagate_threshold(c(-0.8, -0.58), c(0.05, 0.05), cutoff = log2(1.5),
                            prior = pr, feature = c("P1", "P2"), direction = "negative")
  expect_true(th$mrsp[1] > th$mrsp[2])

  mt <- propagate_meta(c(0.5, 0.6, 0.55), c(0.02, 0.02, 0.02),
                       matrix_source = c("recount3", "DEE2", "recount3"),
                       ref_source = "recount3", tau2_mat = pr$tau2_global)
  expect_true(mt$ci_inflation >= 1)

  pl <- propagate_planning(delta_obs = 10.3, sd_obs = 5.7, tau_delta = 0.28, tau_sd = 0.15, rho = 0.8)
  expect_true(pl$n_robust_95 >= pl$n_nominal)
})
