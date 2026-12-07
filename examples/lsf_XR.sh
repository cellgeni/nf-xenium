#!/bin/bash
#BSUB -o ./log/%J.o
#BSUB -e ./log/%J.e
#BSUB -q normal
#BSUB -M 2000
#BSUB -R "select[mem>2000]rusage[mem=2000]"
#BSUB -n 1
#BSUB -J xeniumranger_pipeline

source "$(dirname "$0")/../scripts/common_env.sh"

# nextflow.config loads nf-prov 1.8.0, which needs Nextflow >= 26.10
export NXF_VER=26.10.7

: "${WORKDIR:?Please set WORKDIR before submitting this script}"
: "${MANIFEST:?Please set MANIFEST before submitting this script}"

set -e
mkdir -p log

nextflow run "$(dirname "$0")/../main.nf" \
    -w "$WORKDIR" \
    --exp_list "$MANIFEST" \
    --units pixels \
    -profile lsf,singularity \
    -entry XeniumRanger_batch \
    -resume
