nextflow.enable.dsl = 2

process TANGRAM {
    tag "${meta.id}"
    label 'process_high'
    
    container "/lustre/scratch127/cellgen/cellgeni/tickets/tic-3929/actions/kc28/kc28/tangram-wrapper-gpu.sif"
    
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
    tuple val(meta), path("tangram_aligned.h5ad"), emit: mapped
    tuple val(meta), path("tangram_gene_proj.h5ad"), emit: geneproj
    tuple val(meta), path("spatial_with_tangram_celltypes.h5ad"), emit: spatial_ct
    path "figures/*.png", optional: true, emit: figures
    path "tangram.log", emit: log
    path "versions.yml", emit: versions
    
    script:
    def markers_arg = (markers.name != 'NO_FILE' && markers.size() > 0) ? "--markers ${markers}" : ""
    def cluster_arg = cluster_label ? "--cluster-label ${cluster_label}" : ""
    def subsample_arg = subsample ? "--subsample" : ""
    def epochs_arg = num_epochs ? "--num-epochs ${num_epochs}" : ""
    def lr_arg = learning_rate ? "--learning-rate ${learning_rate}" : ""
    
    """
    # Clear Python environment variables to prevent host contamination
    unset PYTHONPATH
    unset PYTHONHOME
    unset PYTHONUSERBASE
    
    # Local cache directories inside work directory
    export NUMBA_CACHE_DIR=".numba_cache"
    export MPLCONFIGDIR=".mpl_config"
    export NUMBA_DISABLE_JIT=1
    
    mkdir -p "\$NUMBA_CACHE_DIR" "\$MPLCONFIGDIR" figures

    python3 ${moduleDir}/bin/tangram_wrapper.py \\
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
        --save-props-csv
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        tangram: \$(python3 -c "import tangram; print(tangram.__version__)")
        scanpy: \$(python3 -c "import scanpy; print(scanpy.__version__)")
    END_VERSIONS
    """
}
