
process XENIUMRANGER_IMPORT_SEGMENTATION {
    tag "$meta.id"
    label 'process_high'

    container "quay.io/nf-core/xeniumranger:3.1.1"

    input:
    tuple val(meta), path(xenium_bundle)
    val(expansion_distance)
    path(coordinate_transform)
    path(nuclei)
    path(cells)
    val(transcript_assignment)
    val(viz_polygons)
    val(units)

    output:
    tuple val(meta), path("**/outs/**"), emit: outs
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when
    cpus = 8
    memory = 64

    script:
    // Exit if running this module with -profile conda / -profile mamba
    
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error "XENIUMRANGER_IMPORT-SEGMENTATION module does not support Conda. Please use Docker / Singularity / Podman instead."
    }[]
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    
   
    units = units ? "--units=\"${units}\"": "--units='pixels'"
    
    

    // check for all non-obligatory par-s 
    if (coordinate_transform == file("./dummy_files/dummyfile.txt")) {
        coordinate_transform = ""
    } 

    if (nuclei == file("./dummy_files/dummyfile1.txt")) {
        nuclei = ""
    } else { nuclei = "--nuclei=\"${nuclei}\"" }

    if (cells == file("./dummy_files/dummyfile2.txt")) {
        cells = ""
    } else { cells = "--cells=\"${cells}\"" }

    if (transcript_assignment == file("./dummy_files/dummyfile3.txt")) {
        transcript_assignment = ""
    } else {transcript_assignment = "--transcript-assignment=\"${transcript_assignment}\""}

    if (viz_polygons == file("./dummy_files/dummyfile4.txt")) {
        viz_polygons = ""
    } else {viz_polygons = "--viz-polygons=\"${viz_polygons}\""}



    

    """
    xeniumranger import-segmentation \\
        --id="${prefix}" \\
        --xenium-bundle="${xenium_bundle}" \\
        --localcores=${cpus} \\
        --localmem=${memory} \\
        ${coordinate_transform} \\
        ${nuclei} \\
        ${cells} \\
        ${transcript_assignment} \\
        ${viz_polygons} \\
        ${units} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        xeniumranger: \$(xeniumranger -V | sed -e "s/xeniumranger-/- /g")
    END_VERSIONS
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error "XENIUMRANGER_IMPORT-SEGMENTATION module does not support Conda. Please use Docker / Singularity / Podman instead."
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
