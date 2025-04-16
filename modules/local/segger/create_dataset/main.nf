process SEGGER_CREATE_DATASET {
    tag "$meta.id"
    label 'process_high'

    // TODO update segger container
    // TODO segger container is massive needs a reduction at some point, at least we need a warning for now
    container "quay.io/cellgeni/segger:0.1.0"

    input:
    tuple val(meta), path(base_dir)
    val(format)

    output:
    tuple val(meta), path("${dataset_out}") , emit: datasetdir
    path("versions.yml")                , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error "SEGGER_CREATE_DATASET module does not support Conda. Please use Docker / Singularity / Podman instead."
    }

    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def script_path = "${System.getenv('SEGGER_CREATE_DATASET')}"
    dataset_out = "${meta.id}_dataset"

    // check for platform values
    if ( !(format in ['xenium']) ) {
        error "${format} is an invalid platform type. Please specify xenium, cosmx, or merscope"
    }

    """
    export MPLCONFIGDIR=./mpl_config
    export NUMBA_CACHE_DIR=./numba_cache
    python3 /workspace/segger_dev/src/segger/cli/create_dataset_fast.py \\
        --base_dir ${base_dir} \\
        --data_dir ${dataset_out} \\
        --sample_type ${format} \\
        --n_workers ${task.cpus} \\
        --tile_width ${task.tile_width} \\
        --tile_height ${task.tile_height} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        segger: ${task.version}
    END_VERSIONS
    """

    stub:
    dataset_out = "${meta.id}_dataset"
    """
    mkdir -p ${dataset_out}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        segger: ${task.version}
    END_VERSIONS
    """
}
