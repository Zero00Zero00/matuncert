#' Audit Matched-Library Matrices with Simultaneous and IUT Equivalence Rules
#'
#' Evaluates paired source gaps across matched libraries and classifies each
#' feature as \code{"inside"}, \code{"outside"}, or \code{"indeterminate"}
#' relative to an operational equivalence margin.
#'
#' @param mat_a Numeric matrix (features x samples) from source A.
#' @param mat_b Numeric matrix (features x samples) from source B.
#' @param margin Operational equivalence margin (default \code{0.20}).
#' @param alpha Familywise or marginal alpha (default \code{0.05}).
#' @param rule One of \code{"simultaneous_bonf"} or \code{"iut"}.
#' @return Data frame of per-feature gaps, intervals, and equivalence decisions.
#' @examples
#' set.seed(1)
#' A <- matrix(stats::rnorm(100), nrow = 5, dimnames = list(paste0("P", 1:5), paste0("S", 1:20)))
#' B <- A + matrix(stats::rnorm(100, 0.02, 0.05), nrow = 5, dimnames = dimnames(A))
#' audit_matched_matrices(A, B, margin = 0.20, rule = "iut")
#' @export
audit_matched_matrices <- function(mat_a, mat_b, margin = 0.20, alpha = 0.05,
                                   rule = c("simultaneous_bonf", "iut")) {
  rule <- match.arg(rule)
  common_r <- intersect(rownames(mat_a), rownames(mat_b))
  common_c <- intersect(colnames(mat_a), colnames(mat_b))
  if (length(common_r) == 0 || length(common_c) < 3) {
    stop("Insufficient matched features or samples.")
  }
  A <- mat_a[common_r, common_c, drop = FALSE]
  B <- mat_b[common_r, common_c, drop = FALSE]
  D <- B - A
  n <- ncol(D)
  m <- nrow(D)
  means <- rowMeans(D)
  ses <- apply(D, 1, stats::sd) / sqrt(n)
  crit <- if (rule == "simultaneous_bonf") {
    stats::qt(1 - alpha / (2 * m), df = n - 1)
  } else {
    stats::qt(1 - alpha, df = n - 1)
  }
  lo <- means - crit * ses
  hi <- means + crit * ses
  decision <- ifelse(lo > -margin & hi < margin, "inside",
                     ifelse(lo > margin | hi < -margin, "outside", "indeterminate"))
  data.frame(
    feature = common_r,
    gap = means,
    se = ses,
    lower = lo,
    upper = hi,
    decision = decision,
    rule = rule,
    stringsAsFactors = FALSE
  )
}

#' Export Box 2 Standardized Matrix Uncertainty Reporting Summary
#'
#' Generates a standardized Markdown reporting block following Box 2 guidelines
#' for transparent disclosure of matrix uncertainty when borrowing RNA-seq effects.
#'
#' @param meta_info Named list containing \code{sources}, \code{units}, and \code{decision}.
#' @param audit_res Output data frame from \code{propagate_*} or \code{audit_matched_matrices}.
#' @return Character vector of Markdown lines.
#' @examples
#' pr <- get_builtin_prior("gene_seqc_log2")
#' res <- propagate_threshold(c(-1.0, -0.6), c(0.08, 0.09), log2(1.5), pr, direction = "negative")
#' info <- list(sources = "Deposited vs SEQC", units = "log2FC", decision = "1.5-fold")
#' cat(export_box2_report(info, res), sep = "\n")
#' @export
export_box2_report <- function(meta_info, audit_res) {
  lines <- c(
    "## Box 2 Matrix Uncertainty Audit Report",
    paste0("- **Source matrices**: ", meta_info$sources),
    paste0("- **Units & reference**: ", meta_info$units),
    paste0("- **Reuse decision**: ", meta_info$decision),
    paste0("- **Features evaluated**: ", nrow(audit_res))
  )
  if ("decision" %in% names(audit_res)) {
    tab <- table(audit_res$decision)
    lines <- c(lines, paste0("- **Decision counts**: ",
                             paste(names(tab), as.integer(tab), sep = "=", collapse = ", ")))
  }
  if ("mrsp" %in% names(audit_res)) {
    lines <- c(lines, paste0("- **Robust calls (MRSP >= 0.80)**: ",
                             sum(audit_res$robust_call, na.rm = TRUE), " / ", nrow(audit_res)))
  }
  lines
}
