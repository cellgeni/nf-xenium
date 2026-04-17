process TANGRAM_SELECT_H5AD {
    tag "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(analysis_bundle)

    output:
    tuple val(meta), path("spatial_with_tangram_celltypes.h5ad"),                                 emit: h5ad
    tuple val("${task.process}"), val('bash'), eval('bash --version | head -1 | cut -d" " -f4'),  emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    if [ -f ${analysis_bundle}/spatial_with_tangram_celltypes.h5ad ]; then
        cp ${analysis_bundle}/spatial_with_tangram_celltypes.h5ad .
    else
        echo "ERROR: spatial_with_tangram_celltypes.h5ad not found in ${analysis_bundle}"
        ls -lah ${analysis_bundle}/
        exit 1
    fi
    """

    stub:
    """
    touch spatial_with_tangram_celltypes.h5ad
    """
}
