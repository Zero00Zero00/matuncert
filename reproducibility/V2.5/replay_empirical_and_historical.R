suppressPackageStartupMessages({
  library(matuncert)
})

root <- Sys.getenv("GB_BENCHMARK_ROOT", "/home/h3021/RNASeq_Selection_Benchmark_20261107/05_results")
out_dir <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "gb_replay"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 1. Assemble all 17 DEE2-recount3 cohorts (6 historical + 2 targeted + 9 blind)
# ==============================================================================
frozen <- Sys.getenv("GB_G2_FROZEN_INPUTS")
if (nzchar(frozen)) {
  df17 <- read.delim(frozen, stringsAsFactors=FALSE)
} else {
hist_raw <- read.delim(file.path(root, "v7r14_ad_uc/hallmark_effects.tsv"), stringsAsFactors = FALSE)
hist_df  <- subset(hist_raw, mode == "common_CPM" & study != "GSE203206" & is.finite(gap))
hist_df$se_gap <- (hist_df$high95 - hist_df$low95) / (2 * qnorm(0.975))
hist_df$se_r3  <- (hist_df$recount3_effect_high95 - hist_df$recount3_effect_low95) / (2 * qnorm(0.975))

ext2 <- read.delim(file.path(root, "v7r12_external_two/pathways.tsv"), stringsAsFactors = FALSE)
g63 <- subset(ext2, study == "GSE63979" & mode == "common_CPM" & is.finite(gap))
g63 <- g63[!duplicated(g63$hallmark), ]
g63$se_gap <- (g63$high95 - g63$low95) / (2 * qnorm(0.975))
g63$se_r3  <- (g63$recount3_effect_high95 - g63$recount3_effect_low95) / (2 * qnorm(0.975))

lung <- read.delim(file.path(root, "v7r13_a1_lung/pathways.tsv"), stringsAsFactors = FALSE)
g92 <- subset(lung, study == "GSE92592" & mode == "common_CPM" & is.finite(gap))
g92$se_gap <- (g92$high95 - g92$low95) / (2 * qnorm(0.975))
g92$se_r3  <- (g92$recount3_effect_high95 - g92$recount3_effect_low95) / (2 * qnorm(0.975))

s1 <- read.delim(file.path(root, "v7r21_four_studies/B1_four_pathways.tsv"), stringsAsFactors = FALSE)
s1 <- subset(s1, is.finite(gap) & is.finite(DEE2) & is.finite(recount3))
# Approximate single-pathway SE from Bonferroni 50-test t interval using min(n_arm)-1 approx df=12 (conservative)
s1$se_gap <- (s1$t_high - s1$t_low) / (2 * qt(1 - 0.05 / 100, df = 12))

s2 <- read.delim(file.path(root, "v7r26_stage2_b1/stage2_pathways.tsv"), stringsAsFactors = FALSE)
s2 <- subset(s2, is.finite(gap) & is.finite(DEE2) & is.finite(recount3))
s2$se_gap <- (s2$t_high - s2$t_low) / (2 * qt(1 - 0.05 / 100, df = 6))

df17 <- rbind(
  data.frame(study = hist_df$study, feature = hist_df$hallmark, source_x = hist_df$recount3_effect,
             target_y = hist_df$DEE2_effect, gap = hist_df$gap, se_gap = hist_df$se_gap,
             se_r3 = hist_df$se_r3, group = "Historical_6", stringsAsFactors = FALSE),
  data.frame(study = g63$study, feature = g63$hallmark, source_x = g63$recount3_effect,
             target_y = g63$recount3_effect + g63$gap, gap = g63$gap, se_gap = g63$se_gap,
             se_r3 = g63$se_r3, group = "Targeted_2", stringsAsFactors = FALSE),
  data.frame(study = g92$study, feature = g92$hallmark, source_x = g92$recount3_effect,
             target_y = g92$DEE2_effect, gap = g92$gap, se_gap = g92$se_gap,
             se_r3 = g92$se_r3, group = "Targeted_2", stringsAsFactors = FALSE),
  data.frame(study = s1$study, feature = s1$hallmark, source_x = s1$recount3,
             target_y = s1$DEE2, gap = s1$gap, se_gap = s1$se_gap,
             se_r3 = NA_real_, group = "EffectBlind_9", stringsAsFactors = FALSE),
  data.frame(study = s2$study, feature = s2$hallmark, source_x = s2$recount3,
             target_y = s2$DEE2, gap = s2$gap, se_gap = s2$se_gap,
             se_r3 = NA_real_, group = "EffectBlind_9", stringsAsFactors = FALSE)
)
}
studies17 <- unique(df17$study)
cat(sprintf("Assembled 17 DEE2-recount3 cohorts: %d studies, %d total pathways\n",
            length(studies17), nrow(df17)))

# Proper Winkler Interval Score at alpha = 0.05 (lower is better)
winkler_score <- function(l, u, y, alpha = 0.05) {
  (u - l) + (2 / alpha) * pmax(l - y, 0) + (2 / alpha) * pmax(y - u, 0)
}

# ==============================================================================
# 2. G2a: Nested 17-Cohort LOSO Coverage, Width & Winkler Score vs Baselines
# ==============================================================================
pred_rows <- list()
for (s in studies17) {
  tr <- subset(df17, study != s)
  te <- subset(df17, study == s)
  pr <- suppressWarnings(fit_matrix_prior(tr[, c("study", "feature", "gap", "se_gap")], alpha = 0.05, kappa0 = 5))

  # Baseline 1: Global_Normal_Fixed
  hw_gn <- qnorm(0.975) * pr$tau_global
  # Baseline 2: Empirical_AbsGap_Q95
  hw_eq <- as.numeric(quantile(abs(tr$gap), probs = 0.95, names = FALSE))
  # Method 3: matuncert_EB_Normal (pure substitution se_samp = 0)
  iv_eb <- propagate_interval(te$source_x, se_samp = 0, prior = pr, feature = te$feature, method = "eb_normal")
  # Method 4: matuncert_Empirical_LOSO
  iv_lo <- propagate_interval(te$source_x, se_samp = 0, prior = pr, feature = te$feature, method = "empirical_loso")

  add_m <- function(mname, lo, hi) {
    data.frame(
      study = s, group = te$group[1], feature = te$feature, method = mname,
      source_x = te$source_x, target_y = te$target_y,
      lower = lo, upper = hi,
      halfwidth = (hi - lo) / 2,
      covered = (te$target_y >= lo) & (te$target_y <= hi),
      winkler = winkler_score(lo, hi, te$target_y, alpha = 0.05),
      stringsAsFactors = FALSE
    )
  }
  pred_rows[[length(pred_rows) + 1]] <- add_m("Global_Normal_Fixed", te$source_x - hw_gn, te$source_x + hw_gn)
  pred_rows[[length(pred_rows) + 1]] <- add_m("Empirical_AbsGap_Q95", te$source_x - hw_eq, te$source_x + hw_eq)
  pred_rows[[length(pred_rows) + 1]] <- add_m("matuncert_EB_Normal", iv_eb$lower, iv_eb$upper)
  pred_rows[[length(pred_rows) + 1]] <- add_m("matuncert_Empirical_LOSO", iv_lo$lower, iv_lo$upper)

  if (all(is.finite(te$se_r3))) {
    hw_s <- qnorm(0.975) * te$se_r3
    pred_rows[[length(pred_rows) + 1]] <- add_m("Sampling_only_8studies", te$source_x - hw_s, te$source_x + hw_s)
  }
}
g2_all <- do.call(rbind, pred_rows)
write.table(g2_all, file.path(out_dir, "G2_fold_predictions.tsv"), sep="\t", row.names=FALSE, quote=FALSE)
write.table(df17, file.path(out_dir, "G2_shared_definition_inputs.tsv"), sep="\t", row.names=FALSE, quote=FALSE)

sum_cov <- do.call(rbind, lapply(unique(g2_all$method), function(m) {
  sub <- subset(g2_all, method == m)
  scov <- tapply(sub$covered, sub$study, mean)
  swin <- tapply(sub$winkler, sub$study, mean)
  data.frame(
    method = m,
    n_studies = length(scov),
    n_pathways = nrow(sub),
    pooled_coverage = mean(sub$covered),
    macro_study_coverage = mean(scov),
    median_study_coverage = median(scov),
    worst_study_coverage = min(scov),
    worst_study = names(scov)[which.min(scov)],
    mean_halfwidth = mean(sub$halfwidth),
    mean_winkler_score = mean(sub$winkler),
    macro_winkler_score = mean(swin),
    stringsAsFactors = FALSE
  )
}))
write.table(sum_cov, file.path(out_dir, "G2_nested17_loso_coverage.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat("\n=== G2a NESTED 17-COHORT LOSO COVERAGE & WINKLER SCORE ===\n")
print(sum_cov, digits = 4)

# ==============================================================================
# 3. G2b: Equal-Sensitivity MRSP Benchmark vs Simple Baselines (17 cohorts)
# ==============================================================================
# Out-of-fold MRSP scores for every pathway in df17
mrsp_oof <- vector("list", length(studies17))
names(mrsp_oof) <- studies17
for (s in studies17) {
  tr <- subset(df17, study != s)
  te <- subset(df17, study == s)
  pr <- suppressWarnings(fit_matrix_prior(tr[, c("study", "feature", "gap", "se_gap")], alpha = 0.05, kappa0 = 5))
  for (cut in c(0.50, 1.00)) {
    th_eb <- propagate_threshold(te$source_x, se_samp = 0, cutoff = cut, prior = pr,
                                 feature = te$feature, direction = "two_sided", scale_mode = "eb_normal")
    # Global distance baseline (same model without feature-specific tau_eb shrinkage)
    pr_glob <- pr; pr_glob$feature_table <- pr_glob$feature_table[0, ]
    th_gl <- propagate_threshold(te$source_x, se_samp = 0, cutoff = cut, prior = pr_glob,
                                 feature = te$feature, direction = "two_sided", scale_mode = "eb_normal")
    mrsp_oof[[paste0(s, "_", cut)]] <- data.frame(
      study = s, feature = te$feature, cutoff = cut,
      source_x = te$source_x, target_y = te$target_y,
      true_target = abs(te$target_y) >= cut & sign(te$target_y) == sign(te$source_x),
      naive_call = th_eb$naive_call,
      mrsp_eb = th_eb$mrsp,
      mrsp_global = th_gl$mrsp,
      abs_excess = abs(te$source_x) - cut,
      stringsAsFactors = FALSE
    )
  }
}
m_df <- do.call(rbind, mrsp_oof)
write.table(m_df,file.path(out_dir,"G2_signed_fold_scores.tsv"),sep="\t",row.names=FALSE,quote=FALSE)

roc_auc_fn <- function(y, s) {
  y <- as.integer(y)
  r <- rank(s)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

eval_2x2 <- function(pred, truth, prob = NULL, label = "") {
  tp <- sum(pred & truth)
  fp <- sum(pred & !truth)
  fn <- sum(!pred & truth)
  tn <- sum(!pred & !truth)
  fcr <- if ((tp + fp) > 0) fp / (tp + fp) else NA_real_
  sens <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
  brier <- if (!is.null(prob)) mean((prob - as.numeric(truth))^2) else NA_real_
  auc <- if (!is.null(prob)) roc_auc_fn(truth, prob) else NA_real_
  data.frame(rule = label, TP = tp, FP = fp, FN = fn, TN = tn,
             n_called = tp + fp, cross_matrix_FCR = fcr, sensitivity = sens,
             brier = brier, roc_auc = auc, stringsAsFactors = FALSE)
}

mrsp_comp_rows <- list()
for (cut in c(0.50, 1.00)) {
  sub <- subset(m_df, cutoff == cut)
  truth <- sub$true_target

  # 1. Naive cutoff
  r_naive <- eval_2x2(sub$naive_call, truth, label = paste0("Naive_c", cut))

  # 2. matuncert MRSP >= 0.80
  call_mrsp80 <- sub$naive_call & (sub$mrsp_eb >= 0.80)
  r_mrsp80 <- eval_2x2(call_mrsp80, truth, prob = sub$mrsp_eb, label = paste0("matuncert_MRSP80_c", cut))

  # 3. Equal-Sensitivity Uniform Shifted Cutoff (find c_shift matching exact n_TP or sensitivity of MRSP >= 0.80)
  target_tp <- r_mrsp80$TP
  # Sort positive excess scores descending to match TP count of MRSP80
  cand_cuts <- sort(unique(abs(sub$source_x[sub$naive_call])), decreasing = TRUE)
  best_c <- cut
  best_diff <- Inf
  for (cc in cand_cuts) {
    tp_c <- sum((abs(sub$source_x) >= cc) & truth)
    if (abs(tp_c - target_tp) < best_diff) {
      best_diff <- abs(tp_c - target_tp)
      best_c <- cc
    }
  }
  call_unif <- abs(sub$source_x) >= best_c
  r_unif <- eval_2x2(call_unif, truth, prob = sub$mrsp_global,
                     label = sprintf("UniformShift_c%.3f_eqSens_c%s", best_c, cut))

  # 4. Global distance MRSP >= 0.80 (no feature shrinkage)
  call_glob80 <- sub$naive_call & (sub$mrsp_global >= 0.80)
  r_glob80 <- eval_2x2(call_glob80, truth, prob = sub$mrsp_global, label = paste0("GlobalDist80_c", cut))

  mrsp_comp_rows <- c(mrsp_comp_rows, list(r_naive, r_mrsp80, r_unif, r_glob80))
}
g2_mrsp <- do.call(rbind, mrsp_comp_rows)
write.table(g2_mrsp, file.path(out_dir, "G2_mrsp_equal_sensitivity.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat("\n=== G2b EQUAL-SENSITIVITY MRSP BENCHMARK (17 cohorts) ===\n")
print(g2_mrsp, digits = 4)

# ==============================================================================
# 4. G3: Focused Meta-Analysis Benchmark (DL-z, REML-HKSJ, MUPI-DL-z, MUPI-REML-HKSJ)
# ==============================================================================
set.seed(20261204)
n_sim <- 2000
g3_rows <- list()

for (K in c(6, 12)) {
  vi <- rep(0.01, K) # SE = 0.10
  src <- rep(c("r3", "DEE2"), each = K / 2)
  for (tb in c(0.00, 0.05, 0.15, 0.40)) {
    for (regime in c("independent_drift", "shared_source_bias")) {
      res_stats <- matrix(0, nrow = n_sim, ncol = 12)
      # cols: fp(DL, HKSJ, MUPI_DL, MUPI_HK), cov(4), width(4)
      for (i in seq_len(n_sim)) {
        bio  <- rnorm(K, 0, tb)
        samp <- rnorm(K, 0, sqrt(vi))
        if (regime == "independent_drift") {
          mat_shift <- ifelse(src == "DEE2", rnorm(K, 0, 0.18), 0)
        } else {
          sgn <- sample(c(-1, 1), 1)
          mat_shift <- ifelse(src == "DEE2", sgn * rnorm(K, 0.18, 0.08), 0)
        }
        yi <- bio + samp + mat_shift
        f_dl <- propagate_meta(yi, vi, matrix_source = src, ref_source = "r3", tau2_mat = 0.18^2, method = "dl_z")
        f_hk <- propagate_meta(yi, vi, matrix_source = src, ref_source = "r3", tau2_mat = 0.18^2, method = "reml_hksj")

        fits <- list(f_dl$standard, f_hk$standard, f_dl$mupi, f_hk$mupi)
        for (j in 1:4) {
          lo <- fits[[j]]$lower; hi <- fits[[j]]$upper
          res_stats[i, j]     <- as.numeric(lo > 0 | hi < 0)
          res_stats[i, j + 4] <- as.numeric(lo <= 0 & hi >= 0)
          res_stats[i, j + 8] <- hi - lo
        }
      }
      mnames <- c("DL_z", "REML_HKSJ", "MUPI_DL_z", "MUPI_REML_HKSJ")
      for (j in 1:4) {
        fpr <- mean(res_stats[, j])
        cov <- mean(res_stats[, j + 4])
        wid <- mean(res_stats[, j + 8])
        mc_se <- sqrt(fpr * (1 - fpr) / n_sim)
        g3_rows[[length(g3_rows) + 1]] <- data.frame(
          K = K, tau_bio = tb, regime = regime, method = mnames[j],
          null_FPR = fpr, fpr_mc_se = mc_se, coverage_95 = cov, mean_ci_width = wid,
          stringsAsFactors = FALSE
        )
      }
    }
  }
}
g3_df <- do.call(rbind, g3_rows)
write.table(g3_df, file.path(out_dir, "G3_meta_hksj_benchmark.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat("\n=== G3 FOCUSED META-ANALYSIS BENCHMARK (K=6,12; DL-z vs REML-HKSJ vs MUPI) ===\n")
print(subset(g3_df, tau_bio %in% c(0.00, 0.05, 0.15)), digits = 4)

