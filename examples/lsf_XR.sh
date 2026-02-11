nextflow run main.nf \
    --exp_list xenium_exp_batch.csv \
    --units pixels \
    -profile lsf,singularity \
    -entry XeniumRanger_batch \
    -c nextflow_nfs.config \
    -resume

