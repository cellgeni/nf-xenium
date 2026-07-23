process DOTPY_GPU {
    tag "$meta.id"
    label 'process_gpu'

    input:
    tuple val(meta), path(sc_adata), path(sp_adata)

    output:
    tuple val(meta), path("*_weights.csv"),      emit: weights
    tuple val(meta), path("*_annotations.csv"),  emit: annotations
    path "versions.yml",                          emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def no_h5ad  = task.ext.no_h5ad  ? '--no-h5ad'  : ''
    def no_plots = task.ext.no_plots ? '--no-plots' : ''
    """
    ${moduleDir}/bin/run_dot_cli.py \\
        --ref ${sc_adata} \\
        --spatial ${sp_adata} \\
        ${no_h5ad} \\
        ${no_plots} \\
        --output ${prefix} \\
        --output-dir . \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        dotpy: \$(python -c "import dotpy; print(dotpy.__version__)")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_weights.csv
    touch ${prefix}_annotations.csv
    touch versions.yml
    """
}

process DOTPY {
    tag "$meta.id"
    label 'process_normal'

    input:
    tuple val(meta), path(sc_adata), path(sp_adata)

    output:
    tuple val(meta), path("*_weights.csv"),      emit: weights
    tuple val(meta), path("*_annotations.csv"),  emit: annotations
    path "versions.yml",                          emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def no_h5ad  = task.ext.no_h5ad  ? '--no-h5ad'  : ''
    def no_plots = task.ext.no_plots ? '--no-plots' : ''
    """
    ${moduleDir}/bin/run_dot_cli.py \\
        --ref ${sc_adata} \\
        --spatial ${sp_adata} \\
        ${no_h5ad} \\
        ${no_plots} \\
        --output ${prefix} \\
        --output-dir . \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        dotpy: \$(python -c "import dotpy; print(dotpy.__version__)")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_weights.csv
    touch ${prefix}_annotations.csv
    touch versions.yml
    """
}
