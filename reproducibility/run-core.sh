#!/bin/sh
set -eu

if [ "$#" -ne 2 ]; then
    printf '%s\n' 'Usage: sh reproducibility/run-core.sh <extracted Supplementary Data 7> <output directory>' >&2
    exit 2
fi

scripts=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
inputs=$(CDPATH= cd -- "$1" && pwd)
output=$2
python=${PYTHON:-python3}

for item in \
    ARROW_inputs.zip \
    V2.5/G2_shared_definition_inputs.tsv \
    V2.5/workflow_inputs/mapping.tsv \
    V2.5/SRP129004.recount_qc.MD.gz \
    V2.5/SRP100948.recount_qc.MD.gz \
    V2.6/interval_origins/v7r21_four_studies/B1_four_pathways.tsv \
    V2.6/interval_origins/v7r26_stage2_b1/stage2_pathways.tsv
do
    if [ ! -f "$inputs/$item" ]; then
        printf 'Missing input: %s\n' "$inputs/$item" >&2
        exit 2
    fi
done

Rscript --vanilla -e 'stopifnot(packageVersion("matuncert") == package_version("0.3.0"))'
mkdir -p -- "$output"
output=$(CDPATH= cd -- "$output" && pwd)
mkdir -p -- "$output/workflow" "$output/workflow_inputs"
cp -R -- "$inputs/V2.5/workflow_inputs/." "$output/workflow_inputs/"
cp -- "$inputs"/V2.5/*.recount_qc.MD.gz "$output/workflow/"
cp -- "$inputs/V2.5/G2_shared_definition_inputs.tsv" "$output/"
cp -- "$scripts/V2.5/replay_empirical_and_historical.R" "$output/"

"$python" "$scripts/V2.5/rebuild_arrow.py" "$inputs/ARROW_inputs.zip" "$output/arrow"
Rscript --vanilla "$scripts/V2.5/shared_offset.R" "$output/gaussian"
GB_G2_FROZEN_INPUTS="$output/G2_shared_definition_inputs.tsv" \
    Rscript --vanilla "$output/replay_empirical_and_historical.R" "$output/historical"
Rscript --vanilla "$scripts/V2.6/replay_G2_study_df.R" "$inputs/V2.6/interval_origins" "$output" "$output/study_df"
Rscript --vanilla "$scripts/V2.5/replay_standard_workflows.R" "$output/workflow_inputs" "$output/workflow"
