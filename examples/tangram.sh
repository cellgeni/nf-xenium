#!/bin/bash
# Example: Run Tangram gene expression mapping.
#
# Required env vars:
#   BUNDLE    - path to the Xenium output bundle directory
#   REF_H5AD  - path to the reference scRNA-seq H5AD file
#   OUT_DIR   - path to the output directory

# nextflow.config loads nf-prov 1.8.0, which needs Nextflow >= 26.10
export NXF_VER=26.10.7

: "${BUNDLE:?Please set BUNDLE to the Xenium output bundle directory}"
: "${REF_H5AD:?Please set REF_H5AD to the reference scRNA-seq H5AD file}"
: "${OUT_DIR:?Please set OUT_DIR to the desired output directory}"

nextflow run "$(dirname "$0")/../main.nf" \
    -profile sanger,singularity \
    --mode tangram \
    --bundle "$BUNDLE" \
    --ref_h5ad "$REF_H5AD" \
    --features "['obsm/tangram_ct_props']" \
    --add_imputed_genes true \
    --add_celltypes true \
    --save_format both \
    --out_dir "$OUT_DIR" \
    -resume

# Tangram tool-specific settings (cell-type label, epochs, learning rate,
# subsampling) are fixed in conf/modules.config's `withName: TANGRAM` block as
# `ext.args`, rather than being CLI-configurable. Add --tangram_use_gpu true to
# run on a GPU (--device cuda:0); otherwise Tangram runs on CPU.
