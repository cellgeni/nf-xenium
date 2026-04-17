process TANGRAM_TRANSFER {
    tag "${meta.id}"
    label 'process_gpu'

    container params.cont_tangram

    publishDir "${params.outdir}/tangram", mode: 'copy'

    input:
    tuple val(meta), path(sc_data), path(sp_data), path(markers)
    val cell_type_label
    val mode
    val cluster_label
    val device
    val num_epochs
    val learning_rate
    val subsample
    val max_cells
    val subsample_seed

    output:
    tuple val(meta), path("tangram_aligned.h5ad"),                emit: mapped
    tuple val(meta), path("tangram_gene_proj.h5ad"),              emit: geneproj
    tuple val(meta), path("spatial_with_tangram_celltypes.h5ad"), emit: spatial_ct
    path "figures/*.png",                                         optional: true, emit: figures
    path "tangram.log",                                           emit: log
    tuple val("${task.process}"), val('tangram'), eval('python3 -c "import tangram; print(tangram.__version__)"'), emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args          = task.ext.args ?: ''
    def markers_arg   = markers.name != 'NO_FILE' && markers.size() > 0 ? "--markers ${markers}" : ""
    def cluster_arg   = cluster_label ? "--cluster-label ${cluster_label}" : ""
    def subsample_arg = subsample     ? "--subsample" : ""
    def epochs_arg    = num_epochs    ? "--num-epochs ${num_epochs}" : ""
    def lr_arg        = learning_rate ? "--learning-rate ${learning_rate}" : ""
    """
    unset PYTHONPATH
    unset PYTHONHOME
    unset PYTHONUSERBASE

    export NUMBA_CACHE_DIR=".numba_cache"
    export MPLCONFIGDIR=".mpl_config"
    export NUMBA_DISABLE_JIT=1

    mkdir -p "\$NUMBA_CACHE_DIR" "\$MPLCONFIGDIR" figures

    python3 ${moduleDir}/resources/usr/bin/tangram_wrapper.py \\
        --scrna ${sc_data} \\
        --spatial ${sp_data} \\
        --outdir . \\
        --device ${device} \\
        --mode ${mode} \\
        --cell-type-label ${cell_type_label} \\
        ${markers_arg} \\
        ${cluster_arg} \\
        ${epochs_arg} \\
        ${lr_arg} \\
        ${subsample_arg} \\
        --max-cells ${max_cells} \\
        --subsample-seed ${subsample_seed} \\
        --save-props-csv \\
        ${args}
    """

    stub:
    """
    touch tangram_aligned.h5ad tangram_gene_proj.h5ad spatial_with_tangram_celltypes.h5ad tangram.log
    mkdir -p figures
    """
}
