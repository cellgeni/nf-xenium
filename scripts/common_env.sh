#!/bin/bash
# Common environment setup for all nf-xenium run scripts.
# Source this file at the top of any run script:
#   source "$(dirname "$0")/../scripts/common_env.sh"

export NXF_ANSI_LOG=false
export NXF_OPTS="-Xms2G -Xmx2G -Dnxf.pool.maxThreads=2000"
export NXF_VER=25.04.4

export SINGULARITY_CACHEDIR=/nfs/cellgeni/singularity/pull/
export NXF_SINGULARITY_CACHEDIR=/nfs/cellgeni/singularity/pull/
