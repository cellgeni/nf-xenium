process GEOJSON_TRANSCRIPTHULLS {
    tag "$meta.id"
    label 'process_single'

    container "quay.io/cellgeni/segtraq:0.0.4"

    input:
    tuple val(meta), path(assignments), path(transcripts)

    output:
    tuple val(meta), path("${prefix}.hulls.geojson"), emit: geojson
    eval("build_transcript_hulls.py --version"), emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: meta.id
    """
    build_transcript_hulls.py \\
        --assignments "${assignments}" \\
        --transcripts "${transcripts}" \\
        --output "${prefix}.hulls.geojson" \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: meta.id
    """
    cat << 'JSON' > "${prefix}.hulls.geojson"
    {
      "type": "FeatureCollection",
      "features": []
    }
    JSON
    """
}
