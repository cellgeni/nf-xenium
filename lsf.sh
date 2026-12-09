#!/bin/bash
#BSUB -o logs/%J.out
#BSUB -e logs/%J.err
#BSUB -M 4G
#BSUB -R "select[mem>=4G] rusage[mem=4G]"
#BSUB -q oversubscribed
#BSUB -n 1

# make sure 'logs' folder exists so they aren't lost
mkdir -p logs

export NXF_ANSI_LOG=false
export NXF_OPTS="-Xms4G -Xmx4G -Dnxf.pool.maxThreads=4000"
export NXF_VER=26.10.7  # nextflow.config loads nf-prov 1.8.0, which needs Nextflow >= 26.10
export WORKDIR="./nxf-work"

nextflow run cellgeni/nf-xenium -r develop \
    -profile sanger,singularity \
    -params-file ./params.yaml \
    -w $WORKDIR \
    -resume

## clean up on exit 0 - delete this if you want to keep the work dir
status=$?
if [[ $status -eq 0 ]]; then
    rm -r "${WORKDIR}"
fi
