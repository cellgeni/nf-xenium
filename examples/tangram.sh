#!/bin/bash
# Example: Run Tangram gene expression mapping.
#
# Required env vars:
#   BUNDLE    - path to the Xenium output bundle directory
#   REF_H5AD  - path to the reference scRNA-seq H5AD file
#   OUTDIR    - path to the output directory
#
# Optional: set OMERO credentials before running if needed:
#   nextflow secrets set OMERO_USER "xx12"
#   nextflow secrets set OMERO_PASS "password"

source "$(dirname "$0")/../scripts/common_env.sh"

: "${BUNDLE:?Please set BUNDLE to the Xenium output bundle directory}"
: "${REF_H5AD:?Please set REF_H5AD to the reference scRNA-seq H5AD file}"
: "${OUTDIR:?Please set OUTDIR to the desired output directory}"

nextflow run "$(dirname "$0")/../main.nf" \
    -profile lsf,singularity \
    -entry RUN_TANGRAM \
    --bundle "$BUNDLE" \
    --ref_h5ad "$REF_H5AD" \
    --cell_type_label "annotation_granular" \
    --tangram_num_epochs 500 \
    --tangram_learning_rate 0.05 \
    --tangram_subsample true \
    --tangram_max_cells 5000 \
    --add_imputed_genes true \
    --add_celltypes true \
    --save_format both \
    --outdir "$OUTDIR" \
    -resume
