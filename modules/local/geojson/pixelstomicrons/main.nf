process GEOJSON_PIXELSTOMICRONS {
    tag "${meta.id}"
    label 'process_single'

    input:
    tuple val(meta), path(geojson), path(xenium)

    output:
    tuple val(meta), path("${prefix}.microns.geojson"), emit: geojson
    tuple val(meta), path("${prefix}.pixel_size.txt"), emit: pixel_size
    eval ("python3 ${moduleDir}/resources/usr/bin/scale_geojson_pixels_to_microns.py --version"), emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: meta.id
    """
    python3 ${moduleDir}/resources/usr/bin/scale_geojson_pixels_to_microns.py \\
        --input "${geojson}" \\
        --xenium "${xenium}" \\
        --output "${prefix}.microns.geojson" \\
        --pixel-size-output "${prefix}.pixel_size.txt" \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: meta.id
    """
    cat << 'JSON' > "${prefix}.microns.geojson"
    {
      "type": "FeatureCollection",
      "features": []
    }
    JSON
    echo "0.2125" > "${prefix}.pixel_size.txt"
    """
}
