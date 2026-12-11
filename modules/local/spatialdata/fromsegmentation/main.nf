process SPATIALDATA_FROMSEGMENTATION {
    tag "$meta.id"
    label 'process_high'

    // segtraq:0.0.4 has spatialdata, spatialdata-io, polars and shapely (also used by GEOJSON_TRANSCRIPTHULLS).
    container "quay.io/cellgeni/segtraq:0.0.4"

    input:
    // cells: polygons in microns. assignments: transcript assignment CSV (transcript_id, cell, is_noise), or []
    // to assign transcripts to the polygons that contain them. nuclei: nucleus polygons (GeoJSON, in
    // nuclei_units: microns or pixels), or [] for the bundle's own nuclei.
    tuple val(meta), path(bundle), path(cells), path(assignments), path(nuclei, stageAs: "nuclei/*"), val(nuclei_units)

    output:
    tuple val(meta), path("${prefix}.zarr"), emit: zarr
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    // Xenium Ranger-named QC files (metrics_summary.csv, cells.parquet, ...) for MultiQC's Xenium module; the
    // folder is named like the Xenium Ranger bundle so MultiQC's sample names match in both import modes.
    tuple val(meta), path("${prefix}"), emit: qc
    eval("build_spatialdata.py --version"), emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: meta.id
    def assignments_arg = assignments ? "--assignments \"${assignments}\"" : ""
    def method_arg = meta.segmentation_method ? "--segmentation-method \"${meta.segmentation_method}\"" : ""
    def nuclei_arg = nuclei ? "--nuclei \"${nuclei}\" --nuclei-units ${nuclei_units ?: 'microns'}" : ""
    """
    export NUMBA_CACHE_DIR=\$PWD/.numba_cache
    export MPLCONFIGDIR=\$PWD/.mpl_cache
    build_spatialdata.py \\
        --bundle "${bundle}" \\
        --cells "${cells}" \\
        ${assignments_arg} \\
        ${nuclei_arg} \\
        --sample-id "${meta.sample_id ?: meta.id}" \\
        ${method_arg} \\
        --output-zarr "${prefix}.zarr" \\
        --output-h5ad "${prefix}.h5ad" \\
        --output-qc-dir "${prefix}" \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: meta.id
    """
    mkdir -p "${prefix}.zarr" "${prefix}"
    touch "${prefix}.h5ad" "${prefix}/metrics_summary.csv" "${prefix}/experiment.xenium"
    """
}
