#' @keywords internal
.lookup_tau2 <- function(prior, feature = NULL) {
  if (is.null(feature) || is.null(prior$feature_table) || nrow(prior$feature_table) == 0) {
    return(prior$tau2_global)
  }
  ft <- prior$feature_table
  idx <- match(feature, ft$feature)
  out <- ifelse(is.na(idx), prior$tau2_global, ft$tau2_eb[idx])
  as.numeric(out)
}

#' Propagate Matrix Uncertainty into Single-Matrix Effect-Size Intervals
#'
#' Combines single-matrix sampling standard errors with empirical-Bayes or
#' conformal-calibrated matrix uncertainty priors to construct matrix-aware
#' confidence/prediction intervals.
#'
#' @param estimate Numeric vector of observed single-matrix effect estimates.
#' @param se_samp Numeric scalar or vector of single-matrix sampling standard errors.
#' @param prior A \code{matuncert_prior} object.
#' @param feature Optional character vector of feature or pathway identifiers.
#' @param method One of \code{"conformal"}, \code{"eb_normal"}, \code{"eb_t"}, or \code{"conformal_study"}.
#' @param alpha Significance level (default \code{0.05}).
#' @return A data frame containing propagated intervals and the Matrix Uncertainty Fraction (\code{muf}).
#' @examples
#' pr <- get_builtin_prior("pathway_dee2_recount3")
#' propagate_interval(c(0.8, -0.4), c(0.1, 0.1), pr, method = "conformal")
#' @export
propagate_interval <- function(estimate, se_samp, prior, feature = NULL,
                               method = c("conformal", "eb_normal", "eb_t", "conformal_study"),
                               alpha = 0.05) {
  method <- match.arg(method)
  n <- length(estimate)
  if (length(se_samp) == 1L) se_samp <- rep(se_samp, n)
  tau2 <- if (is.null(feature)) rep(prior$tau2_global, n) else .lookup_tau2(prior, feature)
  se_tot <- sqrt(se_samp^2 + tau2)

  mult <- switch(
    method,
    eb_normal = stats::qnorm(1 - alpha / 2),
    eb_t = stats::qt(1 - alpha / 2, df = prior$df_t) * sqrt((prior$df_t - 2) / prior$df_t),
    conformal = prior$q_conformal,
    conformal_study = prior$q_conformal_study
  )

  hw <- mult * se_tot
  muf <- tau2 / pmax(se_samp^2 + tau2, 1e-12)
  data.frame(
    feature = if (is.null(feature)) paste0("F", seq_len(n)) else feature,
    estimate = estimate,
    se_samp = se_samp,
    tau_mat = sqrt(tau2),
    se_total = se_tot,
    muf = muf,
    multiplier = mult,
    lower = estimate - hw,
    upper = estimate + hw,
    method = method,
    stringsAsFactors = FALSE
  )
}

#' Matrix-Robust Threshold Selection Probability (MRSP) and Tipping Point
#'
#' Computes the posterior probability that an effect size remains beyond a
#' target decision cutoff after propagating both sampling error and matrix uncertainty.
#'
#' @param estimate Numeric vector of observed single-matrix effect estimates.
#' @param se_samp Numeric scalar or vector of sampling standard errors.
#' @param cutoff Positive magnitude threshold (e.g., \code{log2(1.5)} or \code{1.0}).
#' @param prior A \code{matuncert_prior} object.
#' @param feature Optional character vector of feature identifiers.
#' @param direction One of \code{"two_sided"}, \code{"negative"}, or \code{"positive"}.
#' @param scale_mode One of \code{"eb_normal"} or \code{"conformal"}.
#' @param mrsp_cutoff Posterior probability threshold for robust calls (default \code{0.80}).
#' @return Data frame with \code{naive_call}, \code{mrsp}, \code{robust_call}, and \code{tipping_shift}.
#' @examples
#' pr <- get_builtin_prior("gene_seqc_log2")
#' propagate_threshold(c(-1.1, -0.62), c(0.08, 0.09), log2(1.5), pr, direction = "negative")
#' @export
propagate_threshold <- function(estimate, se_samp, cutoff, prior, feature = NULL,
                                direction = c("two_sided", "negative", "positive"),
                                scale_mode = c("eb_normal", "conformal"),
                                mrsp_cutoff = 0.80) {
  direction <- match.arg(direction)
  scale_mode <- match.arg(scale_mode)
  n <- length(estimate)
  if (length(se_samp) == 1L) se_samp <- rep(se_samp, n)
  tau2 <- if (is.null(feature)) rep(prior$tau2_global, n) else .lookup_tau2(prior, feature)
  infl <- if (scale_mode == "conformal") (prior$q_conformal / stats::qnorm(1 - prior$alpha / 2)) else 1.0
  sd_tot <- sqrt(se_samp^2 + (infl^2) * tau2)

  mrsp <- switch(
    direction,
    two_sided = 1 - (stats::pnorm((cutoff - estimate) / sd_tot) - stats::pnorm((-cutoff - estimate) / sd_tot)),
    negative  = stats::pnorm((-cutoff - estimate) / sd_tot),
    positive  = 1 - stats::pnorm((cutoff - estimate) / sd_tot)
  )
  naive_call <- switch(
    direction,
    two_sided = abs(estimate) >= cutoff,
    negative  = estimate <= -cutoff,
    positive  = estimate >= cutoff
  )
  tipping_shift <- switch(
    direction,
    two_sided = pmax(0, abs(estimate) - cutoff),
    negative  = pmax(0, -estimate - cutoff),
    positive  = pmax(0, estimate - cutoff)
  )
  data.frame(
    feature = if (is.null(feature)) paste0("F", seq_len(n)) else feature,
    estimate = estimate,
    se_samp = se_samp,
    tau_mat = sqrt(tau2),
    sd_total = sd_tot,
    cutoff = cutoff,
    naive_call = naive_call,
    mrsp = mrsp,
    robust_call = mrsp >= mrsp_cutoff,
    tipping_shift = tipping_shift,
    stringsAsFactors = FALSE
  )
}

#' Matrix-Aware Random-Effects Meta-Analysis (DerSimonian-Laird)
#'
#' Propagates matrix uncertainty and reference-scale estimation variance into
#' random-effects meta-analysis when pooling studies from heterogeneous public matrices.
#' Most impactful in low-to-moderate biological heterogeneity regimes.
#'
#' @param yi Numeric vector of study-level effect estimates.
#' @param vi Numeric vector of study-level sampling variances.
#' @param matrix_source Optional character vector naming each study's matrix source.
#' @param ref_source Optional reference matrix source receiving zero added matrix variance.
#' @param tau2_mat Numeric scalar or vector of matrix uncertainty variances.
#' @param tau2_ref Numeric scalar or vector of reference-scale estimation variances (default \code{0}).
#' @param propagate_all Logical; if \code{TRUE}, add \code{tau2_mat} to all studies.
#' @param alpha Significance level (default \code{0.05}).
#' @return List comparing \code{standard} DerSimonian-Laird and \code{mupi} matrix-aware fits.
#' @examples
#' propagate_meta(c(0.2, 0.25, 0.42, 0.39), rep(0.01, 4),
#'                matrix_source = c("r3", "r3", "DEE2", "DEE2"),
#'                ref_source = "r3", tau2_mat = 0.18^2)
#' @export
propagate_meta <- function(yi, vi, matrix_source = NULL, ref_source = NULL,
                           tau2_mat = 0, tau2_ref = 0, propagate_all = FALSE, alpha = 0.05) {
  k <- length(yi)
  if (length(tau2_mat) == 1L) tau2_mat <- rep(tau2_mat, k)
  if (length(tau2_ref) == 1L) tau2_ref <- rep(tau2_ref, k)

  .dl_fit <- function(y, v) {
    w0 <- 1 / pmax(v, 1e-12)
    mu0 <- sum(w0 * y) / sum(w0)
    Q <- sum(w0 * (y - mu0)^2)
    C <- sum(w0) - sum(w0^2) / sum(w0)
    tau2_bio <- if (length(y) > 1 && C > 0) max(0, (Q - (length(y) - 1)) / C) else 0
    w <- 1 / pmax(v + tau2_bio, 1e-12)
    mu <- sum(w * y) / sum(w)
    se <- sqrt(1 / sum(w))
    z <- stats::qnorm(1 - alpha / 2)
    list(estimate = mu, se = se, lower = mu - z * se, upper = mu + z * se,
         tau2_bio = tau2_bio, Q = Q, weights = w / sum(w))
  }

  std_fit <- .dl_fit(yi, vi)
  if (propagate_all || is.null(matrix_source) || is.null(ref_source)) {
    add_mat <- tau2_mat
  } else {
    add_mat <- ifelse(matrix_source == ref_source, 0, tau2_mat)
  }
  v_adj <- vi + add_mat + tau2_ref
  mupi_fit <- .dl_fit(yi, v_adj)

  list(
    standard = std_fit,
    mupi = mupi_fit,
    ci_inflation = (mupi_fit$upper - mupi_fit$lower) / pmax(std_fit$upper - std_fit$lower, 1e-12),
    v_adjusted = v_adj
  )
}

#' Matrix-Aware Paired Sample-Size Planning and Power Tipping-Point
#'
#' Propagates matrix uncertainty jointly into the paired mean change and paired
#' standard deviation, accounting for their correlation \code{rho}, and computes
#' a power tipping-point curve across attenuation levels.
#'
#' @param delta_obs Observed paired mean change (positive magnitude).
#' @param sd_obs Observed standard deviation of within-donor paired changes.
#' @param tau_delta Matrix uncertainty SD for the paired mean change.
#' @param tau_sd Matrix uncertainty SD for the paired SD (default \code{0}).
#' @param rho Correlation between matrix shifts in mean and paired SD (default \code{0}).
#' @param power Target statistical power (default \code{0.80}).
#' @param alpha Two-sided significance level (default \code{0.05}).
#' @param n_sim Number of Monte Carlo draws (default \code{10000}).
#' @param seed Random seed (default \code{20261202}).
#' @return List containing \code{n_nominal}, \code{n_robust_90}, \code{n_robust_95}, and \code{power_curve}.
#' @examples
#' propagate_planning(delta_obs = 10.31, sd_obs = 5.72, tau_delta = 0.28, tau_sd = 0.15, rho = 0.85)
#' @export
propagate_planning <- function(delta_obs, sd_obs, tau_delta, tau_sd = 0, rho = 0,
                               power = 0.80, alpha = 0.05, n_sim = 10000, seed = 20261202) {
  z_a <- stats::qnorm(1 - alpha / 2)
  z_b <- stats::qnorm(power)
  n_nom <- ((z_a + z_b)^2) * (sd_obs^2) / (delta_obs^2)

  set.seed(seed)
  u1 <- stats::rnorm(n_sim)
  u2 <- rho * u1 + sqrt(max(0, 1 - rho^2)) * stats::rnorm(n_sim)
  d_sim <- abs(delta_obs) + tau_delta * u1
  s_sim <- pmax(sd_obs + tau_sd * u2, 0.1 * sd_obs)
  valid <- d_sim > 0.05 * abs(delta_obs)
  n_sim_vec <- rep(Inf, n_sim)
  n_sim_vec[valid] <- ((z_a + z_b)^2) * (s_sim[valid]^2) / (d_sim[valid]^2)

  atten_grid <- seq(0, 0.50, by = 0.05)
  power_curve <- data.frame(
    attenuation_frac = atten_grid,
    attenuated_delta = abs(delta_obs) * (1 - atten_grid),
    achieved_power = stats::pnorm(sqrt(n_nom) * abs(delta_obs) * (1 - atten_grid) / sd_obs - z_a)
  )

  list(
    n_nominal = ceiling(n_nom),
    n_nominal_cont = n_nom,
    n_ratio_q90 = stats::quantile(n_sim_vec / n_nom, probs = 0.90, names = FALSE),
    n_ratio_q95 = stats::quantile(n_sim_vec / n_nom, probs = 0.95, names = FALSE),
    n_robust_90 = ceiling(stats::quantile(n_sim_vec, probs = 0.90, names = FALSE)),
    n_robust_95 = ceiling(stats::quantile(n_sim_vec, probs = 0.95, names = FALSE)),
    power_curve = power_curve
  )
}
