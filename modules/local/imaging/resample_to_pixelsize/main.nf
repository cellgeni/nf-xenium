process IMAGING_RESAMPLE_TO_PIXELSIZE {
    tag "${meta.id}"
    label 'process_medium'

    container "quay.io/cellgeni/rasterio:1.5.0"

    input:
    tuple val(meta), path(reference_image), val(pixel_size)

    output:
    tuple val(meta), path("${prefix}_${pixel_size}umpp.tif"), emit: template
    tuple val("${task.process}"), val('gdal'), eval('gdal_translate --version | cut -d, -f1'), topic: versions, emit: versions_imaging_resample_to_pixelsize

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def pct = "${pixel_size}".toDouble() * 100
    """
    gdal_translate \\
        -outsize ${pct}% ${pct}% \\
        ${args} \\
        ${reference_image} \\
        ./${prefix}_${pixel_size}umpp.tif
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_${pixel_size}umpp.tif
    """
}
