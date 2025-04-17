nextflow run main.nf \
    --id=Sob23-BRA-0-FFPE-5 \
    --xenium_bundle /nfs/team283_imaging/0XeniumExports/AA_ASD/20240611__114404__AA_ASD_Hs_foetal_brain_SFARI_7/output-XETG00272__0034200__Sob23-BRA-0-FFPE-5__20240611__114424 \
    --nuclei /nfs/team283_imaging/AA_ASD/playground_Tong/XETG00272__0034200__Sob23-BRA-0-FFPE-5__20240611__114424/expanded_label/morphology_mip.ome_25_label_expanded_by_23.tif \
    --units pixels \
    -profile lsf,singularity \
    -entry XeniumRanger \
    -c nextflow_nfs.config \
    -resume
