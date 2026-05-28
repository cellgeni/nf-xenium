#!/bin/bash
# Example: Run the full pipeline locally with Docker.
#
# Required env vars:
#   SAMPLE_ID     - sample identifier
#   XENIUM_BUNDLE - path to the Xenium output bundle directory
#   NUCLEI        - path to the nuclei segmentation TIFF

source "$(dirname "$0")/../scripts/common_env.sh"

: "${SAMPLE_ID:?Please set SAMPLE_ID}"
: "${XENIUM_BUNDLE:?Please set XENIUM_BUNDLE to the Xenium output bundle directory}"
: "${NUCLEI:?Please set NUCLEI to the nuclei segmentation TIFF}"

nextflow run "$(dirname "$0")/../main.nf" \
    --id="$SAMPLE_ID" \
    --xenium_bundle "$XENIUM_BUNDLE" \
    --nuclei "$NUCLEI" \
    -profile docker \
    -resume
