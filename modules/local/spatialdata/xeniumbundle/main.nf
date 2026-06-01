process SPATIALDATA_XENIUMBUNDLE {
    tag "${meta.id}"
    label 'process_single'

    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'quay.io/cellgeni/spatialdata:0.7.3-spatialdata-io-0.7.0'
        : 'quay.io/cellgeni/spatialdata:0.7.3-spatialdata-io-0.7.0'}"

    input:
    tuple val(meta), path(bundle), val(write_spatialdata)

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    tuple val(meta), path("${prefix}.zarr"), emit: zarr, optional: true
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def zarr_args = write_spatialdata ? "--output-zarr ${prefix}.zarr --overwrite" : ""
    """
    export NUMBA_DISABLE_JIT=0
    export NUMBA_CACHE_DIR=/tmp/numba_cache
    python3 ${moduleDir}/resources/usr/bin/spatialdata_xenium_to_h5ad.py \\
        --bundle ${bundle} \\
        --output-h5ad ${prefix}.h5ad \\
        ${zarr_args} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        spatialdata_xenium_to_h5ad: \$(python3 ${moduleDir}/resources/usr/bin/spatialdata_xenium_to_h5ad.py --version)
    END_VERSIONS
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo ${args}
    touch ${prefix}.h5ad
    if ${write_spatialdata}; then
        mkdir -p ${prefix}.zarr
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        spatialdata_xenium_to_h5ad: \$(python3 ${moduleDir}/resources/usr/bin/spatialdata_xenium_to_h5ad.py --version)
    END_VERSIONS
    """
}
