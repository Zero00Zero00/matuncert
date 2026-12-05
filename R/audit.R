#' Audit Matched-Library Donor-Level Paired Effects
#'
#' Evaluates paired source gaps (\code{mat_b - mat_a}) from matched donor-level
#' contrasts (each column is an independent donor contrast), handles prespecified
#' \code{protected_family} unavailable endpoints, and cleanly separates
#' Bonferroni simultaneous family intervals from global IUT equivalence testing.
#'
#' @param mat_a Numeric matrix (features x independent donor contrasts) from source A.
#' @param mat_b Numeric matrix (features x independent donor contrasts) from source B.
#' @param margin Operational equivalence margin (default \code{0.20}).
#' @param alpha Familywise or marginal alpha (default \code{0.05}).
#' @param rule One of \code{"simultaneous_bonf"} or \code{"iut"}.
#' @param protected_family Optional character vector of all prespecified features.
#' @return A list with \code{endpoints} (data frame) and \code{study_summary} (list).
#' @examples
#' set.seed(1)
#' A <- matrix(stats::rnorm(100), nrow = 5, dimnames = list(paste0("P", 1:5), paste0("D", 1:20)))
#' B <- A + matrix(stats::rnorm(100, 0.02, 0.05), nrow = 5, dimnames = dimnames(A))
#' res <- audit_matched_matrices(A, B, margin = 0.20, rule = "simultaneous_bonf",
#'                               protected_family = paste0("P", 1:6))
#' res$study_summary
#' @export
audit_matched_matrices <- function(mat_a, mat_b, margin = 0.20, alpha = 0.05,
                                   rule = c("simultaneous_bonf", "iut"),
                                   protected_family = NULL) {
  rule <- match.arg(rule)
  if (anyDuplicated(rownames(mat_a)) || anyDuplicated(rownames(mat_b)) ||
      anyDuplicated(colnames(mat_a)) || anyDuplicated(colnames(mat_b))) {
    stop("Duplicate row or column names are not permitted.")
  }
  common_r <- intersect(rownames(mat_a), rownames(mat_b))
  common_c <- intersect(colnames(mat_a), colnames(mat_b))
  if (length(common_r) == 0L || length(common_c) < 3L) {
    stop("Insufficient matched features or donor columns (need >= 3 donors).")
  }
  A <- mat_a[common_r, common_c, drop = FALSE]
  B <- mat_b[common_r, common_c, drop = FALSE]
  D <- B - A

  if (!is.null(protected_family)) {
    target_feats <- unique(as.character(protected_family))
    m_fam <- length(target_feats)
  } else {
    target_feats <- common_r
    m_fam <- length(common_r)
  }

  n_all <- ncol(D)
  means <- rowMeans(D, na.rm = TRUE)
  ses <- apply(D, 1, stats::sd, na.rm = TRUE) / sqrt(n_all)
  valid_r <- common_r[is.finite(means) & is.finite(ses)]

  crit_bonf <- stats::qt(1 - alpha / (2 * m_fam), df = n_all - 1L)
  crit_iut  <- stats::qt(1 - alpha, df = n_all - 1L)

  ep <- data.frame(
    feature = target_feats,
    gap = NA_real_,
    se = NA_real_,
    lower_bonf = NA_real_,
    upper_bonf = NA_real_,
    lower_iut = NA_real_,
    upper_iut = NA_real_,
    decision_bonf = "unavailable",
    iut_inside = FALSE,
    stringsAsFactors = FALSE
  )
  idx <- match(valid_r, ep$feature)
  ep$gap[idx] <- means[valid_r]
  ep$se[idx]  <- ses[valid_r]
  ep$lower_bonf[idx] <- means[valid_r] - crit_bonf * ses[valid_r]
  ep$upper_bonf[idx] <- means[valid_r] + crit_bonf * ses[valid_r]
  ep$lower_iut[idx]  <- means[valid_r] - crit_iut  * ses[valid_r]
  ep$upper_iut[idx]  <- means[valid_r] + crit_iut  * ses[valid_r]

  ep$decision_bonf[idx] <- ifelse(
    ep$lower_bonf[idx] > -margin & ep$upper_bonf[idx] < margin, "inside",
    ifelse(ep$lower_bonf[idx] > margin | ep$upper_bonf[idx] < -margin, "outside", "indeterminate")
  )
  ep$iut_inside[idx] <- (ep$lower_iut[idx] > -margin & ep$upper_iut[idx] < margin)

  n_unavail <- sum(ep$decision_bonf == "unavailable")
  n_out     <- sum(ep$decision_bonf == "outside")
  all_inside <- if (rule == "simultaneous_bonf") {
    n_unavail == 0L && all(ep$decision_bonf == "inside")
  } else {
    n_unavail == 0L && all(ep$iut_inside)
  }
  study_call <- if (n_out > 0L) "outside" else if (all_inside) "inside" else "indeterminate"

  list(
    endpoints = ep,
    study_summary = list(
      rule = rule,
      margin = margin,
      alpha = alpha,
      n_donors = n_all,
      m_family = m_fam,
      n_inside_bonf = sum(ep$decision_bonf == "inside"),
      n_outside_bonf = n_out,
      n_indeterminate_bonf = sum(ep$decision_bonf == "indeterminate"),
      n_unavailable = n_unavail,
      iut_all_inside = (n_unavail == 0L && all(ep$iut_inside)),
      study_decision = study_call
    )
  )
}

#' Export Standardized Matrix Uncertainty Reporting Summary
#'
#' Generates a Markdown reporting block aligned with available metadata and
#' \code{matuncert} outputs, distinguishing matched-library audits from
#' single-matrix empirical predictions and dynamically reading \code{mrsp_cutoff}.
#'
#' @param meta_info Named list with optional fields: \code{mode}, \code{sources},
#'   \code{releases}, \code{units}, \code{reference_mode}, \code{decision}, \code{tolerance}.
#' @param audit_res Output from \code{propagate_*()} or \code{audit_matched_matrices()}.
#' @return Character vector of Markdown lines.
#' @examples
#' pr <- get_builtin_prior("gene_seqc_log2")
#' res <- propagate_threshold(c(-1.0, -0.6), c(0.08, 0.09), log2(1.5), pr,
#'                            direction = "negative", mrsp_cutoff = 0.85)
#' info <- list(mode = "single_matrix_prediction", sources = "Deposited vs SEQC",
#'              units = "log2FC", decision = "1.5-fold cutoff")
#' cat(export_box2_report(info, res), sep = "\n")
#' @export
export_box2_report <- function(meta_info, audit_res) {
  .field <- function(x, default = "Not specified") {
    if (is.null(x) || identical(x, "")) default else as.character(x)
  }
  lines <- c(
    "## Box 2 Matrix Uncertainty Audit Report",
    paste0("- **Analysis mode**: ", .field(meta_info$mode, "unspecified")),
    paste0("- **Source matrices / releases**: ", .field(meta_info$sources),
           if (!is.null(meta_info$releases)) paste0(" (", meta_info$releases, ")") else ""),
    paste0("- **Units & reference mode**: ", .field(meta_info$units),
           if (!is.null(meta_info$reference_mode)) paste0(" [", meta_info$reference_mode, "]") else ""),
    paste0("- **Reuse decision & tolerance**: ", .field(meta_info$decision),
           if (!is.null(meta_info$tolerance)) paste0(" (margin: ", meta_info$tolerance, ")") else "")
  )

  if (is.list(audit_res) && !is.data.frame(audit_res) && !is.null(audit_res$study_summary)) {
    ss <- audit_res$study_summary
    lines <- c(
      lines,
      paste0("- **Protected family size**: ", ss$m_family, " (unavailable: ", ss$n_unavailable, ")"),
      paste0("- **Bonferroni familywise counts**: inside=", ss$n_inside_bonf,
             ", outside=", ss$n_outside_bonf, ", indeterminate=", ss$n_indeterminate_bonf),
      paste0("- **Study decision (", ss$rule, ")**: ", ss$study_decision)
    )
  } else if (is.data.frame(audit_res)) {
    lines <- c(lines, paste0("- **Features evaluated**: ", nrow(audit_res)))
    if ("target" %in% names(audit_res)) {
      lines <- c(lines, paste0("- **Interval target**: ", unique(audit_res$target)[1]))
    }
    if ("mrsp" %in% names(audit_res)) {
      mc <- if ("mrsp_cutoff" %in% names(audit_res)) audit_res$mrsp_cutoff[1] else attr(audit_res, "mrsp_cutoff")
      if (is.null(mc)) mc <- NA_real_
      lines <- c(lines, paste0("- **Robust retention calls (MRSP >= ", mc, ")**: ",
                               sum(audit_res$robust_call, na.rm = TRUE), " / ", nrow(audit_res)))
    }
  }
  lines
}
