#' Fit Empirical-Bayes and Study-Held-Out Matrix Discrepancy Prior
#'
#' Estimates global and feature-specific matrix discrepancy second moments
#' (and signed mean bias / residual variance) using moment denoising
#' \code{max(mean(gap^2 - se_gap^2), 1e-8)}, empirical-Bayes shrinkage, and
#' leave-one-study-out (LOSO) empirical calibration.
#'
#' @param train_df Data frame with columns \code{study}, \code{feature}, \code{gap},
#'   and optionally \code{se_gap}.
#' @param alpha Nominal miscoverage level (default \code{0.05}).
#' @param kappa0 Empirical-Bayes prior pseudo-count for shrinkage (default \code{5}).
#' @param df_t Degrees of freedom for heavy-tail Student-t prior (default \code{4}).
#' @param source_pair Character label naming the matrix source pair.
#' @param se_missing Strategy when \code{se_gap} is missing or non-finite:
#'   \code{"warn_zero"} (default) or \code{"error"}.
#' @return An object of class \code{matuncert_prior}.
#' @examples
#' set.seed(1)
#' tr <- data.frame(
#'   study = rep(paste0("S", 1:4), each = 10),
#'   feature = rep(paste0("P", 1:10), times = 4),
#'   gap = stats::rnorm(40, 0, 0.15),
#'   se_gap = rep(0.05, 40)
#' )
#' pr <- fit_matrix_prior(tr)
#' pr$tau_global
#' @export
fit_matrix_prior <- function(train_df, alpha = 0.05, kappa0 = 5, df_t = 4,
                             source_pair = "custom",
                             se_missing = c("warn_zero", "error")) {
  se_missing <- match.arg(se_missing)
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1) {
    stop("alpha must be a scalar strictly between 0 and 1.")
  }
  req <- c("study", "feature", "gap")
  if (!all(req %in% names(train_df))) {
    stop("train_df must contain columns: ", paste(req, collapse = ", "))
  }
  df <- train_df[is.finite(train_df$gap), , drop = FALSE]
  if (nrow(df) == 0L) stop("No finite gap values in train_df.")

  if (!("se_gap" %in% names(df))) {
    if (se_missing == "error") stop("se_gap column is missing.")
    warning("se_gap not provided; treating sampling SE of gap as 0.")
    df$se_gap <- 0
  } else if (any(!is.finite(df$se_gap) | df$se_gap < 0)) {
    if (se_missing == "error") stop("Non-finite or negative se_gap values present.")
    warning("Replacing non-finite or negative se_gap values with 0.")
    df$se_gap[!is.finite(df$se_gap) | df$se_gap < 0] <- 0
  }

  mean_bias_global <- mean(df$gap)
  tau2_global <- max(mean(df$gap^2 - df$se_gap^2), 1e-8)
  var_resid_global <- max(mean((df$gap - mean_bias_global)^2 - df$se_gap^2), 1e-8)
  rms_global <- sqrt(mean(df$gap^2))

  studies <- unique(as.character(df$study))
  study_rms <- sapply(studies, function(s) sqrt(mean(df$gap[df$study == s]^2)))

  feats <- unique(as.character(df$feature))
  feat_tab <- do.call(rbind, lapply(feats, function(f) {
    sub <- df[df$feature == f, , drop = FALSE]
    k_f <- nrow(sub)
    bias_f <- mean(sub$gap)
    tau2_raw <- max(mean(sub$gap^2 - sub$se_gap^2), 0)
    w_f <- k_f / (k_f + kappa0)
    tau2_eb <- max(w_f * tau2_raw + (1 - w_f) * tau2_global, 1e-8)
    data.frame(
      feature = f,
      k_train = k_f,
      mean_bias = bias_f,
      rms_raw = sqrt(mean(sub$gap^2)),
      tau2_raw = tau2_raw,
      tau2_eb = tau2_eb,
      tau_eb = sqrt(tau2_eb),
      stringsAsFactors = FALSE
    )
  }))
  rownames(feat_tab) <- feat_tab$feature

  loso_scores <- numeric(0)
  loso_study_q <- numeric(0)
  if (length(studies) >= 2L) {
    loso_study_q <- numeric(length(studies))
    names(loso_study_q) <- studies
    for (s in studies) {
      tr <- df[df$study != s, , drop = FALSE]
      te <- df[df$study == s, , drop = FALSE]
      t2_g <- max(mean(tr$gap^2 - tr$se_gap^2), 1e-8)
      t2_map <- tapply(tr$gap^2 - tr$se_gap^2, tr$feature, function(x) max(mean(x), 0))
      k_map <- tapply(tr$gap, tr$feature, length)
      t2_te <- sapply(as.character(te$feature), function(f) {
        if (f %in% names(t2_map)) {
          kf <- k_map[[f]]
          max((kf / (kf + kappa0)) * t2_map[[f]] + (kappa0 / (kf + kappa0)) * t2_g, 1e-8)
        } else {
          t2_g
        }
      })
      denom <- sqrt(te$se_gap^2 + t2_te)
      sc <- abs(te$gap) / pmax(denom, 1e-8)
      loso_scores <- c(loso_scores, sc)
      loso_study_q[s] <- stats::quantile(sc, probs = 1 - alpha, names = FALSE)
    }
    n_sc <- length(loso_scores)
    q_level <- min(ceiling((n_sc + 1) * (1 - alpha)) / n_sc, 1.0)
    q_loso <- as.numeric(stats::quantile(loso_scores, probs = q_level, names = FALSE, type = 1))
    q_loso_study <- as.numeric(stats::quantile(loso_study_q, probs = 0.80, names = FALSE))
  } else {
    q_loso <- NA_real_
    q_loso_study <- NA_real_
  }

  structure(
    list(
      source_pair = source_pair,
      alpha = alpha,
      kappa0 = kappa0,
      df_t = df_t,
      n_studies = length(studies),
      n_obs = nrow(df),
      studies = studies,
      mean_bias_global = mean_bias_global,
      var_resid_global = var_resid_global,
      discrepancy_moment2 = tau2_global,
      tau2_global = tau2_global,
      tau_global = sqrt(tau2_global),
      rms_global = rms_global,
      study_rms = study_rms,
      feature_table = feat_tab,
      loso_scores = loso_scores,
      q_loso = q_loso,
      q_loso_study = q_loso_study,
      q_conformal = q_loso,
      q_conformal_study = q_loso_study,
      loso_study_q = loso_study_q
    ),
    class = "matuncert_prior"
  )
}

#' Retrieve a Built-in Source-Pair Stratified Matrix Discrepancy Prior
#'
#' Returns one of the pre-calibrated empirical matrix discrepancy priors bundled
#' with \pkg{matuncert}, stratified by public resource pair and effect scale.
#'
#' @param name Character name of built-in prior. One of
#'   \code{"pathway_dee2_recount3"}, \code{"pathway_ncbi_ood"},
#'   \code{"gene_deseq2_lfc"}, or \code{"gene_seqc_log2"}.
#' @return A \code{matuncert_prior} object.
#' @examples
#' pr <- get_builtin_prior("pathway_dee2_recount3")
#' pr$tau_global
#' @export
get_builtin_prior <- function(name = c("pathway_dee2_recount3", "pathway_ncbi_ood",
                                       "gene_deseq2_lfc", "gene_seqc_log2")) {
  name <- match.arg(name)
  env <- new.env(parent = emptyenv())
  utils::data("matuncert_priors", package = "matuncert", envir = env)
  env$matuncert_priors[[name]]
}

#' Built-in Empirical Matrix Discrepancy Priors
#'
#' A named list of four pre-calibrated \code{matuncert_prior} objects derived
#' from matched-library clinical and SEQC reference cohorts.
#' @format A named list of 4 \code{matuncert_prior} objects.
#' @source Matched-library RNA-seq benchmark analyses (GEO, DEE2, recount3, NCBI, SEQC).
"matuncert_priors"
