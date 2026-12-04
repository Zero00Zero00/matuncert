# matuncert

**Quantifying and Propagating Matrix Uncertainty in Public RNA-Seq Effect Reuse**

matuncert is a lightweight, dependency-minimal R package (base stats and utils only) for auditing matched-library RNA-seq expression matrices and propagating empirical-Bayes and leave-one-study-out (LOSO) conformal matrix uncertainty into single-matrix downstream decisions:

- **Matched-library auditing** (udit_matched_matrices): simultaneous Welch/Bonferroni intervals and intersection–union testing (IUT).
- **Empirical-Bayes & LOSO-conformal priors** (it_matrix_prior, get_builtin_prior): bundles four source-pair stratified priors (pathway_dee2_recount3, pathway_ncbi_ood, gene_deseq2_lfc, gene_seqc_log2).
- **Single-matrix uncertainty propagation**:
  - propagate_interval(): conformal / empirical-Bayes intervals and Matrix Uncertainty Fraction (MUF).
  - propagate_threshold(): Matrix-Robust Selection Probability (MRSP) and tipping-point shift.
  - propagate_meta(): matrix-aware random-effects meta-analysis (DerSimonian–Laird).
  - propagate_planning(): correlated mean–variance paired sample-size planning and power tipping-point curves.
- **Standardized reporting** (export_box2_report): generates Box 2 compliant Markdown audit summaries.

## Installation

```r
# Install from GitHub
remotes::install_github("Zero00Zero00/matuncert")
```

## Quick Start

```r
library(matuncert)

# 1. Single-matrix conformal interval using built-in DEE2 vs recount3 prior
pr <- get_builtin_prior("pathway_dee2_recount3")
propagate_interval(estimate = c(0.85, -0.42), se_samp = c(0.10, 0.12), prior = pr, method = "conformal")

# 2. Matrix-Robust Selection Probability (MRSP) for a 1.5-fold cutoff
pr_gene <- get_builtin_prior("gene_seqc_log2")
propagate_threshold(estimate = c(-1.15, -0.62), se_samp = c(0.08, 0.10),
                    cutoff = log2(1.5), prior = pr_gene, direction = "negative")
```

## License

MIT License © 2026 Ningkun Xiao.
