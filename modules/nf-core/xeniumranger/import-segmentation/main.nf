process XENIUMRANGER_IMPORT_SEGMENTATION {
    tag "${meta.id}"
    label 'process_high'

    // container "quay.io/nf-core/xeniumranger:4.0"
    container "quay.io/nf-core/xeniumranger:3.1.1"

    input:
    tuple val(meta), path(xenium_bundle), path(cells), path(nuclei), path(coordinate_transform), path(transcript_assignment), path(viz_polygons)
    val expansion_distance
    val units

    output:
    tuple val(meta), path("${meta.id}/outs"), emit: outs
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Exit if running this module with -profile conda / -profile mamba

    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("XENIUMRANGER_IMPORT-SEGMENTATION module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    // image based segmentation options
    def coordinate_transform_str = coordinate_transform.size() == 0 ? "" : "--coordinate-transform=\"${coordinate_transform}\""
    def cells_str = cells.size() == 0 ? "" : "--cells=\"${cells}\""
    def nuclei_str = nuclei.size() == 0 ? "" : "--nuclei=\"${nuclei}\""
    //def nuclei = file(nuclei).empty() ?"": "--nuclei=\"${nuclei}\""
    //def cells = cells ? "--cells=\"${cells}\"": ""
    //def nuclei = nuclei ? "--nuclei=\"${nuclei}\"": ""
    //def nuclei = (nuclei && !cells) ? "--nuclei=\"${nuclei}\"": ""
    def expansion_distance_str = expansion_distance && nuclei ? "--expansion-distance=${expansion_distance}" : ""
    // expansion distance (default - 5, range - 0 - 100)

    // transcript based segmentation
    def transcript_assignment_str = transcript_assignment && !nuclei && !cells ? "--transcript-assignment=\"${transcript_assignment}\"" : ""
    def viz_polygons_str = viz_polygons && !nuclei && !cells ? "--viz-polygons=\"${viz_polygons}\"" : ""
    """
    xeniumranger import-segmentation \\
        --id="${prefix}" \\
        --xenium-bundle="${xenium_bundle}" \\
        --localcores=${task.cpus} \\
        --localmem=${task.memory.toGiga()} \\
        --units='${units}'\\
        ${expansion_distance_str} \\
        ${coordinate_transform_str} \\
        ${nuclei_str} \\
        ${cells_str} \\
        ${transcript_assignment_str} \\
        ${viz_polygons_str} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        xeniumranger: \$(xeniumranger -V | sed -e "s/xeniumranger-/- /g")
    END_VERSIONS
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("XENIUMRANGER_IMPORT-SEGMENTATION module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p "${prefix}/outs/"
    touch "${prefix}/outs/fake_file.txt"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        xeniumranger: \$(xeniumranger -V | sed -e "s/xeniumranger-/- /g")
    END_VERSIONS
    """
}
