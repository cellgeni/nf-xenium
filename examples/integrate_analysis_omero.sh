#!/bin/bash
# Example: Integrate external analysis results and optionally push to OMERO.
#
# Set OMERO credentials before running if using OMERO import:
#   nextflow secrets set OMERO_USER "xx12"
#   nextflow secrets set OMERO_PASS "password"
#
# Required env vars:
#   BUNDLE    - path to the original Xenium output bundle
#   ANALYSIS  - path to analysis file (h5ad or csv)
#   OUT_DIR   - path to the output directory

# Optional: set any shared Nextflow environment variables here (e.g. NXF_OPTS, NXF_ANSI_LOG).

# nextflow.config loads nf-prov 1.8.0, which needs Nextflow >= 26.10
export NXF_VER=26.10.7

: "${BUNDLE:?Please set BUNDLE to the original Xenium output bundle}"
: "${ANALYSIS:?Please set ANALYSIS to the analysis file (h5ad or csv)}"
: "${OUT_DIR:?Please set OUT_DIR to the desired output directory}"

## Save output as h5ad with OMERO import
nextflow run "$(dirname "$0")/../main.nf" \
    -profile sanger,singularity \
    --mode integrate_omero \
    --out_dir "$OUT_DIR" \
    --features "['obsm/tangram_ct_pred']" \
    --output_type h5ad \
    --overwrite true \
    --original "$BUNDLE" \
    --analysis "$ANALYSIS" \
    --omero_image_id "${OMERO_IMAGE_ID:-}" \
    -resume

## Alternative: save as SpatialData without OMERO import (uncomment to use)
#nextflow run "$(dirname "$0")/../main.nf" \
#    -profile sanger,singularity \
#    --mode integrate_omero \
#    --out_dir "$OUT_DIR" \
#    --output_type spatialdata \
#    --overwrite true \
#    --original "$BUNDLE" \
#    --analysis "$ANALYSIS" \
#    --cell_id_col "cell_id" \
#    -resume
