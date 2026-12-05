# Core reproducibility workflows

| Evidence | Script | Inputs |
| --- | --- | --- |
| Fig. 3 and Supplementary Table 7 | V2.5/rebuild_arrow.py | ARROW_inputs.zip in Supplementary Data 7 |
| Fig. 4e and Supplementary Table 8 | V2.5/replay_standard_workflows.R | V2.5/workflow_inputs/, the two frozen recount3 QC archives and public G026 coverage files |
| Fig. 7 | V2.5/replay_empirical_and_historical.R and V2.6/replay_G2_study_df.R | V2.5/G2_shared_definition_inputs.tsv and V2.6/interval_origins/ in Supplementary Data 7 |
| Fig. 8a, b and d | V2.5/shared_offset.R | Prespecified design and seed in the script |

The script files are taken from Supplementary Data 7. SHA256.tsv records their original bytes and the packaged R source. Obtain the matching **Supplementary_Data_7.zip** from the article's accompanying supplementary files. That archive includes scoring and fold definitions, the numerical panel index and the distinct sampling-only comparison.

## Requirements

The verified workflow used Linux and R 4.5.1. The R package itself requires R 4.1 or later. The standard workflows require data.table, DESeq2, edgeR, limma, fgsea and BiocParallel. See V2.5/Workflow_R_session.txt for the recorded R environment. The ARROW replay uses Python 3 with NumPy and pandas. The standard workflows retrieve public recount3 G026 data if local copies are absent. Compare their checksums with V2.5/Workflow_Input_SHA256.tsv.

## Run

Install matuncert as shown in the root README. From the repository root, give the launcher the extracted Supplementary Data 7 directory and a new output directory:

    sh reproducibility/run-core.sh /path/to/extracted-Supplementary-Data-7 /path/to/results

The launcher copies workflow inputs into the output directory because the standard workflow caches public coverage files there. Use PYTHON to select a Python command if needed. The Fig. 8 Gaussian simulation can be run without the supplementary volume:

    Rscript --vanilla reproducibility/V2.5/shared_offset.R results/gaussian

The replays regenerate the four ARROW normalization comparisons using 16 donor pairs, UC and AD workflow summaries for 17,431 and 17,032 tested genes, the corrected 17-study benchmark on 808 pathway records and the Gaussian simulation under its stipulated conditions. V3.0/Panel_Acceptance.tsv identifies the numerical checks. The benchmark uses shared score definitions, with the sampling-only comparator evaluated on a separate subset. Recruitment estimates are projections under the specified assumptions.
