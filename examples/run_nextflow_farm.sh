#!/bin/bash
# Example: Run the XeniumRanger single-sample workflow on the farm.
#
# Required env vars:
#   SAMPLE_ID     - sample identifier
#   XENIUM_BUNDLE - path to the Xenium output bundle directory
#   NUCLEI        - path to the nuclei segmentation TIFF

source "$(dirname "$0")/../scripts/common_env.sh"

# nextflow.config loads nf-prov 1.8.0, which needs Nextflow >= 26.10
export NXF_VER=26.10.7

: "${SAMPLE_ID:?Please set SAMPLE_ID}"
: "${XENIUM_BUNDLE:?Please set XENIUM_BUNDLE to the Xenium output bundle directory}"
: "${NUCLEI:?Please set NUCLEI to the nuclei segmentation TIFF}"

nextflow run "$(dirname "$0")/../main.nf" \
    --id="$SAMPLE_ID" \
    --xenium_bundle "$XENIUM_BUNDLE" \
    --nuclei "$NUCLEI" \
    --units pixels \
    -profile lsf,singularity \
    -entry XeniumRanger \
    -resume
