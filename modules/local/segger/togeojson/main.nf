process SEGGER_TO_GEOJSON {
    tag "$meta.id"
    label 'process_medium'

    container "quay.io/cellgeni/segger:0.1.0"

    input:
    tuple val(meta), path(cell_boundaries)


    output:
    tuple val(meta), path("${out_geojson}")                                  , emit: geojson
    path("versions.yml")                                                     , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    out_geojson = "${meta.id}.geojson"

    """
    to_geojson.py run \\
        --cell_boundaries ${cell_boundaries} \\
        --output_file ${out_geojson} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        segger: \$(to_geojson.py version)
    END_VERSIONS
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    out_geojson = "${meta.id}.geojson"
    """
    touch ${out_geojson}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        segger: \$(to_geojson.py version)
    END_VERSIONS
    """
}
