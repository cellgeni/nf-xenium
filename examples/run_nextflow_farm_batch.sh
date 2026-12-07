#!/bin/bash
# Example: submit the Xenium Ranger batch workflow (lsf_XR.sh) to LSF.
# MANIFEST and WORKDIR reach the job through the environment (-env).
bsub -env "all,MANIFEST=xenium_exp_batch.csv,WORKDIR=./work" < "$(dirname "$0")/lsf_XR.sh"
