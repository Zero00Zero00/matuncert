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

#' Propagate Matrix Uncertainty into Single-Matrix Prediction or Effect Intervals
#'
#' Combines single-matrix sampling standard errors with empirical-Bayes or
#' study-held-out (\code{empirical_loso}) calibrated discrepancy multipliers.
#'
#' @param estimate Numeric vector of observed single-matrix effect estimates.
#' @param se_samp Numeric scalar or vector of sampling standard errors (or gap SE for substitution).
#' @param prior A \code{matuncert_prior} object.
#' @param feature Optional character vector of feature or pathway identifiers.
#' @param method One of \code{"empirical_loso"} (alias \code{"conformal"}),
#'   \code{"eb_normal"}, \code{"eb_t"}, or \code{"empirical_loso_study"}.
#' @param target Estimand label: \code{"observed_substitution"} (predicting matched
#'   alternative-matrix observation) or \code{"latent_effect"} (model-based target effect).
#' @param alpha Significance level (default \code{0.05}).
#' @param source_pair Optional source-pair label checked against \code{prior$source_pair}.
#' @return A data frame containing intervals, estimand target, and Matrix Uncertainty Fraction (\code{muf}).
#' @examples
#' pr <- get_builtin_prior("pathway_dee2_recount3")
#' propagate_interval(c(0.8, -0.4), c(0.1, 0.1), pr, method = "empirical_loso")
#' @export
propagate_interval <- function(estimate, se_samp, prior, feature = NULL,
                               method = c("empirical_loso", "eb_normal", "eb_t",
                                          "empirical_loso_study", "conformal", "conformal_study"),
                               target = c("observed_substitution", "latent_effect"),
                               alpha = 0.05, source_pair = NULL) {
  method <- match.arg(method)
  target <- match.arg(target)
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1) {
    stop("alpha must be strictly between 0 and 1.")
  }
  if (!is.null(source_pair) && !is.null(prior$source_pair) &&
      prior$source_pair != "custom" && source_pair != prior$source_pair) {
    warning("Requested source_pair (", source_pair, ") does not match prior (",
            prior$source_pair, "); out-of-distribution coverage may degrade.")
  }
  if (method == "conformal") method <- "empirical_loso"
  if (method == "conformal_study") method <- "empirical_loso_study"

  n <- length(estimate)
  if (length(se_samp) == 1L) se_samp <- rep(se_samp, n)
  if (any(!is.finite(se_samp) | se_samp < 0)) stop("se_samp must be finite and non-negative.")

  tau2 <- if (is.null(feature)) rep(prior$tau2_global, n) else .lookup_tau2(prior, feature)
  se_tot <- sqrt(se_samp^2 + tau2)

  if (method %in% c("empirical_loso", "empirical_loso_study")) {
    if (is.null(prior$n_studies) || prior$n_studies < 2L || is.na(prior$q_loso)) {
      stop("empirical_loso requires a prior fitted on >= 2 independent studies.")
    }
    if (abs(alpha - prior$alpha) > 1e-8) {
      if (method == "empirical_loso" && !is.null(prior$loso_scores) && length(prior$loso_scores) > 0L) {
        n_sc <- length(prior$loso_scores)
        q_lvl <- min(ceiling((n_sc + 1) * (1 - alpha)) / n_sc, 1.0)
        mult <- as.numeric(stats::quantile(prior$loso_scores, probs = q_lvl, names = FALSE, type = 1))
      } else {
        stop("Requested alpha (", alpha, ") differs from prior$alpha (", prior$alpha,
             ") and stored scores cannot re-calibrate ", method, ".")
      }
    } else {
      mult <- if (method == "empirical_loso") prior$q_loso else prior$q_loso_study
    }
  } else if (method == "eb_normal") {
    mult <- stats::qnorm(1 - alpha / 2)
  } else {
    mult <- stats::qt(1 - alpha / 2, df = prior$df_t) * sqrt((prior$df_t - 2) / prior$df_t)
  }

  hw <- mult * se_tot
  muf <- tau2 / pmax(se_samp^2 + tau2, 1e-12)
  data.frame(
    feature = if (is.null(feature)) paste0("F", seq_len(n)) else feature,
    estimate = estimate,
    se_samp = se_samp,
    tau_mat = sqrt(tau2),
    se_total = se_tot,
    muf = muf,
    alpha = alpha,
    multiplier = mult,
    lower = estimate - hw,
    upper = estimate + hw,
    method = method,
    target = target,
    stringsAsFactors = FALSE
  )
}

#' Model-Based Signed Threshold Retention Score (MRSP) and Tipping Point
#'
#' Computes a model-based signed retention score estimating the probability that
#' a single-matrix effect retains its direction and exceeds \code{cutoff} under
#' combined sampling error and matrix discrepancy variance.
#'
#' @param estimate Numeric vector of observed single-matrix effect estimates.
#' @param se_samp Numeric scalar or vector of sampling standard errors.
#' @param cutoff Positive magnitude threshold.
#' @param prior A \code{matuncert_prior} object.
#' @param feature Optional character vector of feature identifiers.
#' @param direction One of \code{"two_sided"} (same-sign retention beyond \code{cutoff}),
#'   \code{"negative"}, or \code{"positive"}.
#' @param scale_mode One of \code{"eb_normal"} or \code{"empirical_loso"}.
#' @param mrsp_cutoff Threshold on retention score for \code{robust_call} (default \code{0.80}).
#' @return Data frame with \code{naive_call}, \code{mrsp}, \code{robust_call}, and \code{tipping_shift}.
#' @examples
#' pr <- get_builtin_prior("gene_seqc_log2")
#' propagate_threshold(c(-1.1, 0.0), c(0.08, 10.0), log2(1.5), pr, direction = "two_sided")
#' @export
propagate_threshold <- function(estimate, se_samp, cutoff, prior, feature = NULL,
                                direction = c("two_sided", "negative", "positive"),
                                scale_mode = c("eb_normal", "empirical_loso", "conformal"),
                                mrsp_cutoff = 0.80) {
  direction <- match.arg(direction)
  scale_mode <- match.arg(scale_mode)
  if (scale_mode == "conformal") scale_mode <- "empirical_loso"
  if (!is.numeric(cutoff) || length(cutoff) != 1L || cutoff <= 0) stop("cutoff must be > 0.")

  n <- length(estimate)
  if (length(se_samp) == 1L) se_samp <- rep(se_samp, n)
  if (any(!is.finite(se_samp) | se_samp < 0)) stop("se_samp must be finite and non-negative.")

  tau2 <- if (is.null(feature)) rep(prior$tau2_global, n) else .lookup_tau2(prior, feature)
  if (scale_mode == "empirical_loso") {
    if (is.na(prior$q_loso)) stop("empirical_loso requires prior fitted on >= 2 studies.")
    infl <- prior$q_loso / stats::qnorm(1 - prior$alpha / 2)
  } else {
    infl <- 1.0
  }
  sd_tot <- pmax(sqrt(se_samp^2 + (infl^2) * tau2), 1e-12)

  mrsp <- switch(
    direction,
    two_sided = stats::pnorm((abs(estimate) - cutoff) / sd_tot),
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
  out <- data.frame(
    feature = if (is.null(feature)) paste0("F", seq_len(n)) else feature,
    estimate = estimate,
    se_samp = se_samp,
    tau_mat = sqrt(tau2),
    sd_total = sd_tot,
    cutoff = cutoff,
    naive_call = naive_call,
    mrsp = mrsp,
    mrsp_cutoff = mrsp_cutoff,
    robust_call = naive_call & (mrsp >= mrsp_cutoff),
    tipping_shift = tipping_shift,
    stringsAsFactors = FALSE
  )
  attr(out, "mrsp_cutoff") <- mrsp_cutoff
  out
}

#' Experimental Sensitivity Tool for Mixed-Matrix Random-Effects Meta-Analysis
#'
#' Compares standard pooling against variance-propagated pooling under either
#' \code{reml_hksj} (REML + modified Hartung-Knapp-Sidik-Jonkman) or \code{dl_z}.
#' Marked experimental: diagonal variance inflation does not remove shared
#' source-level mean bias.
#'
#' @param yi Numeric vector of study-level effect estimates.
#' @param vi Numeric vector of study-level sampling variances.
#' @param matrix_source Optional character vector naming each study's matrix source.
#' @param ref_source Optional reference matrix source receiving zero added matrix variance.
#' @param tau2_mat Numeric scalar or vector of matrix discrepancy variances.
#' @param tau2_ref Numeric scalar or vector of reference-scale estimation variances (default \code{0}).
#' @param propagate_all Logical; if \code{TRUE}, add \code{tau2_mat} to all studies.
#' @param method Pooling/CI method: \code{"reml_hksj"} (default) or \code{"dl_z"}.
#' @param alpha Significance level (default \code{0.05}).
#' @return List comparing \code{standard} and \code{mupi} fits.
#' @examples
#' propagate_meta(c(0.2, 0.25, 0.42, 0.39), rep(0.01, 4),
#'                matrix_source = c("r3", "r3", "DEE2", "DEE2"),
#'                ref_source = "r3", tau2_mat = 0.18^2)
#' @export
propagate_meta <- function(yi, vi, matrix_source = NULL, ref_source = NULL,
                           tau2_mat = 0, tau2_ref = 0, propagate_all = FALSE,
                           method = c("reml_hksj", "dl_z"), alpha = 0.05) {
  method <- match.arg(method)
  k <- length(yi)
  if (length(tau2_mat) == 1L) tau2_mat <- rep(tau2_mat, k)
  if (length(tau2_ref) == 1L) tau2_ref <- rep(tau2_ref, k)

  .fit_pool <- function(y, v, use_reml_hksj) {
    kk <- length(y)
    if (!use_reml_hksj || kk <= 2L) {
      w0 <- 1 / pmax(v, 1e-12)
      mu0 <- sum(w0 * y) / sum(w0)
      Q <- sum(w0 * (y - mu0)^2)
      C <- sum(w0) - sum(w0^2) / sum(w0)
      tau2_resid <- if (kk > 1L && C > 0) max(0, (Q - (kk - 1L)) / C) else 0
      w <- 1 / pmax(v + tau2_resid, 1e-12)
      mu <- sum(w * y) / sum(w)
      se <- sqrt(1 / sum(w))
      crit <- stats::qnorm(1 - alpha / 2)
    } else {
      reml_nll <- function(t2) {
        wt <- 1 / pmax(v + t2, 1e-12)
        sw <- sum(wt)
        mu_t <- sum(wt * y) / sw
        0.5 * (sum(log(pmax(v + t2, 1e-12))) + log(sw) + sum(wt * (y - mu_t)^2))
      }
      ub <- max(10 * stats::var(y), 10 * max(v), 1)
      opt <- stats::optimize(reml_nll, interval = c(0, ub))
      tau2_resid <- opt$minimum
      w <- 1 / pmax(v + tau2_resid, 1e-12)
      mu <- sum(w * y) / sum(w)
      q_hk <- sum(w * (y - mu)^2) / (kk - 1L)
      se <- sqrt(max(1, q_hk) / sum(w))
      crit <- stats::qt(1 - alpha / 2, df = kk - 1L)
    }
    list(estimate = mu, se = se, lower = mu - crit * se, upper = mu + crit * se,
         tau2_resid = tau2_resid, tau2_bio = tau2_resid, weights = w / sum(w))
  }

  use_hk <- (method == "reml_hksj")
  std_fit <- .fit_pool(yi, vi, use_hk)
  if (propagate_all || is.null(matrix_source) || is.null(ref_source)) {
    add_mat <- tau2_mat
  } else {
    add_mat <- ifelse(matrix_source == ref_source, 0, tau2_mat)
  }
  v_adj <- vi + add_mat + tau2_ref
  mupi_fit <- .fit_pool(yi, v_adj, use_hk)

  list(
    method = method,
    experimental = TRUE,
    standard = std_fit,
    mupi = mupi_fit,
    ci_inflation = (mupi_fit$upper - mupi_fit$lower) / pmax(std_fit$upper - std_fit$lower, 1e-12),
    v_adjusted = v_adj
  )
}

#' Scenario and Tipping-Point Simulator for Paired Sample-Size Planning
#'
#' Explores sensitivity of projected paired sample size to user-supplied
#' hypothetical shifts in the paired mean (\code{tau_delta}) and paired SD
#' (\code{tau_sd}, correlation \code{rho}). Intended as a scenario simulator.
#'
#' @param delta_obs Observed paired mean change (positive magnitude).
#' @param sd_obs Observed standard deviation of within-donor paired changes.
#' @param tau_delta Hypothetical shift SD for the paired mean change.
#' @param tau_sd Hypothetical shift SD for the paired SD (default \code{0}).
#' @param rho Correlation between mean and paired-SD shifts in \code{[-1, 1]} (default \code{0}).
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
  if (delta_obs <= 0 || sd_obs <= 0 || tau_delta < 0 || tau_sd < 0) {
    stop("delta_obs and sd_obs must be positive; tau_delta and tau_sd non-negative.")
  }
  if (abs(rho) > 1) stop("rho must lie in [-1, 1].")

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
    scenario_simulator = TRUE,
    n_nominal = ceiling(n_nom),
    n_nominal_cont = n_nom,
    n_ratio_q90 = stats::quantile(n_sim_vec / n_nom, probs = 0.90, names = FALSE),
    n_ratio_q95 = stats::quantile(n_sim_vec / n_nom, probs = 0.95, names = FALSE),
    n_robust_90 = ceiling(stats::quantile(n_sim_vec, probs = 0.90, names = FALSE)),
    n_robust_95 = ceiling(stats::quantile(n_sim_vec, probs = 0.95, names = FALSE)),
    power_curve = power_curve
  )
}
