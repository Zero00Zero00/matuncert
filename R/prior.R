#' Fit Empirical-Bayes and Conformal Matrix Uncertainty Prior
#'
#' Estimates global and feature-specific matrix uncertainty variance using
#' DerSimonian-Laird style moment denoising, empirical-Bayes shrinkage, and
#' leave-one-study-out (LOSO) conformal calibration.
#'
#' @param train_df Data frame with columns \code{study}, \code{feature}, \code{gap},
#'   and optionally \code{se_gap}.
#' @param alpha Nominal miscoverage level (default \code{0.05}).
#' @param kappa0 Empirical-Bayes prior pseudo-count for shrinkage (default \code{5}).
#' @param df_t Degrees of freedom for heavy-tail Student-t prior (default \code{4}).
#' @param source_pair Optional character label naming the matrix source pair.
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
                             source_pair = "custom") {
  req <- c("study", "feature", "gap")
  if (!all(req %in% names(train_df))) {
    stop("train_df must contain columns: ", paste(req, collapse = ", "))
  }
  df <- train_df[is.finite(train_df$gap), , drop = FALSE]
  if (!("se_gap" %in% names(df))) {
    df$se_gap <- 0
  } else {
    df$se_gap[!is.finite(df$se_gap)] <- 0
  }

  raw_sq <- df$gap^2
  samp_sq <- df$se_gap^2
  tau2_global <- max(mean(pmax(raw_sq - samp_sq, 0)), 1e-8)
  rms_global <- sqrt(mean(raw_sq))

  studies <- unique(df$study)
  study_rms <- sapply(studies, function(s) sqrt(mean(df$gap[df$study == s]^2)))

  feats <- unique(df$feature)
  feat_tab <- do.call(rbind, lapply(feats, function(f) {
    sub <- df[df$feature == f, , drop = FALSE]
    k_f <- nrow(sub)
    tau2_raw <- mean(pmax(sub$gap^2 - sub$se_gap^2, 0))
    w_f <- k_f / (k_f + kappa0)
    tau2_eb <- w_f * tau2_raw + (1 - w_f) * tau2_global
    data.frame(
      feature = f,
      k_train = k_f,
      rms_raw = sqrt(mean(sub$gap^2)),
      tau2_raw = tau2_raw,
      tau2_eb = tau2_eb,
      tau_eb = sqrt(tau2_eb),
      stringsAsFactors = FALSE
    )
  }))
  rownames(feat_tab) <- feat_tab$feature

  loso_scores <- numeric(0)
  loso_study_q <- numeric(length(studies))
  names(loso_study_q) <- studies
  if (length(studies) >= 2) {
    for (s in studies) {
      tr <- df[df$study != s, , drop = FALSE]
      te <- df[df$study == s, , drop = FALSE]
      t2_g <- max(mean(pmax(tr$gap^2 - tr$se_gap^2, 0)), 1e-8)
      t2_map <- tapply(pmax(tr$gap^2 - tr$se_gap^2, 0), tr$feature, mean)
      k_map <- tapply(tr$gap, tr$feature, length)
      t2_te <- sapply(te$feature, function(f) {
        if (f %in% names(t2_map)) {
          kf <- k_map[[f]]
          (kf / (kf + kappa0)) * t2_map[[f]] + (kappa0 / (kf + kappa0)) * t2_g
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
    q_conformal <- stats::quantile(loso_scores, probs = q_level, names = FALSE, type = 1)
    q_conformal_study <- stats::quantile(loso_study_q, probs = 0.80, names = FALSE)
  } else {
    q_conformal <- stats::qnorm(1 - alpha / 2)
    q_conformal_study <- q_conformal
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
      tau2_global = tau2_global,
      tau_global = sqrt(tau2_global),
      rms_global = rms_global,
      study_rms = study_rms,
      feature_table = feat_tab,
      q_conformal = as.numeric(q_conformal),
      q_conformal_study = as.numeric(q_conformal_study),
      loso_study_q = loso_study_q
    ),
    class = "matuncert_prior"
  )
}

#' Retrieve a Built-in Source-Pair Stratified Matrix Uncertainty Prior
#'
#' Returns one of the pre-calibrated empirical matrix uncertainty priors bundled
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

#' Built-in Empirical Matrix Uncertainty Priors
#'
#' A named list of four pre-calibrated \code{matuncert_prior} objects derived
#' from matched-library clinical and SEQC reference cohorts:
#' \describe{
#'   \item{pathway_dee2_recount3}{Hallmark pathway reference-SD prior fitted on 6 historical DEE2 vs recount3 clinical cohorts (299 pathway gaps).}
#'   \item{pathway_ncbi_ood}{Hallmark pathway reference-SD prior fitted on NCBI-involved external cohorts (GSE89408, GSE142025).}
#'   \item{gene_deseq2_lfc}{Gene-level DESeq2 log2 fold-change matrix uncertainty prior calibrated across 4 clinical cohorts (GSE63979, GSE89408, GSE109142, GSE95587).}
#'   \item{gene_seqc_log2}{Gene-level log2 ratio matrix uncertainty prior grounded in SEQC preparation-block holdouts (tau = 0.16 log2 units).}
#' }
#' @format A named list of 4 \code{matuncert_prior} objects.
#' @source Matched-library RNA-seq benchmark analyses (GEO, DEE2, recount3, NCBI, SEQC).
"matuncert_priors"
