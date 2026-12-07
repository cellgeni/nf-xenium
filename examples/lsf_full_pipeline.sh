#!/bin/bash
#BSUB -o ./log/%J.o
#BSUB -e ./log/%J.e
#BSUB -q imaging
#BSUB -M 2000
#BSUB -R "select[mem>2000]rusage[mem=2000]"
#BSUB -n 1
#BSUB -J segger_pipeline

source "$(dirname "$0")/../scripts/common_env.sh"

# nextflow.config loads nf-prov 1.8.0, which needs Nextflow >= 26.10
export NXF_VER=26.10.7

: "${WORKDIR:?Please set WORKDIR before submitting this script}"
: "${MANIFEST:?Please set MANIFEST before submitting this script}"

set -e
mkdir -p log

nextflow run "$(dirname "$0")/../main.nf" \
    -w "$WORKDIR" \
    -profile lsf,singularity \
    -qs 1000 \
    --format xenium \
    --segger_accelerator cuda \
    --segger_knn_method kd_tree \
    --exp_list "$MANIFEST" \
    -resume

## clean up on exit 0 - delete this if you want to keep the work dir
status=$?
if [[ $status -eq 0 ]]; then
    rm -r "$WORKDIR"
fi
