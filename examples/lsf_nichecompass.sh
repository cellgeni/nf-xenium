#!/bin/bash
#BSUB -o ./log/%J.o
#BSUB -e ./log/%J.e
#BSUB -q normal
#BSUB -M 2000
#BSUB -R "select[mem>2000]rusage[mem=2000]"
#BSUB -n 1
#BSUB -J nichecompass_pipeline 

export NXF_ANSI_LOG=false
export NXF_OPTS="-Xms2G -Xmx2G -Dnxf.pool.maxThreads=2000"
export NXF_VER=24.10.4

export SINGULARITY_CACHEDIR=/nfs/cellgeni/singularity/pull/
export NXF_SINGULARITY_CACHEDIR=/nfs/cellgeni/singularity/pull/

set -e
mkdir -p log

nextflow run /lustre/scratch127/cellgen/cellgeni/tl10/nf-xenium/main.nf \
    -w $WORKDIR \
    -profile lsf,singularity \
    -qs 1000 \
    -entry RUN_NICHECOMPASS_WITH_H5ADS \
    --nichecompass_h5ads $MANIFEST \
    -resume

## clean up on exit 0 - delete this if you want to keep the work dir
# status=$?
# if [[ $status -eq 0 ]]; then
#   rm -r $WORKDIR
# fi

