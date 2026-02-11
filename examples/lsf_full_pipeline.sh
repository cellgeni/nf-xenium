#!/bin/bash
#BSUB -o ./log/%J.o
#BSUB -e ./log/%J.e
#BSUB -q imaging
#BSUB -M 2000
#BSUB -R "select[mem>2000]rusage[mem=2000]"
#BSUB -n 1
#BSUB -J segger_pipeline

export NXF_ANSI_LOG=false
export NXF_OPTS="-Xms2G -Xmx2G -Dnxf.pool.maxThreads=2000"
export NXF_VER=24.10.4

export SINGULARITY_CACHEDIR=/nfs/cellgeni/singularity/pull/
export NXF_SINGULARITY_CACHEDIR=/nfs/cellgeni/singularity/pull/

set -e
mkdir -p log

nextflow run main.nf \
    -w $WORKDIR \
    -profile lsf,singularity \
    -qs 1000 \
    --format xenium \
    --segger_accelerator cuda \
    --segger_knn_method kd_tree \
    --exp_list $MANIFEST \
    -resume

## clean up on exit 0 - delete this if you want to keep the work dir
status=$?
if [[ $status -eq 0 ]]; then
  rm -r $WORKDIR
fi

