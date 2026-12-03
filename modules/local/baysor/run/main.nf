// Adapted from nf-core/spatialaxe (https://github.com/nf-core/spatialaxe), modules/local/baysor/run/main.nf,
// via the cellgeni/spatialxe fork (dev branch).
// Copyright (c) The nf-core/spatialaxe team. MIT License; see Acknowledgements in README.md.

process BAYSOR_RUN {
    tag "${meta.id}"
    label 'process_high'

    container "khersameesh24/baysor:0.7.1"

    input:
    tuple val(meta), path(transcripts)
    path prior_segmentation
    path config
    val scale

    output:
    tuple val(meta), path("${out_dir_name}/segmentation.csv"), emit: segmentation
    tuple val(meta), path("${out_dir_name}/segmentation_polygons_2d.geojson"), emit: polygons2d
    tuple val(meta), path("${out_dir_name}/segmentation_polygons_3d.geojson"), emit: polygons3d
    path ("${out_dir_name}/*.toml"), emit: params
    path ("${out_dir_name}/*.log"), emit: log
    path ("${out_dir_name}/*.loom"), emit: loom
    path ("${out_dir_name}/*.html"), emit: htmls
    path ("${out_dir_name}/segmentation_cell_stats.csv"), emit: stats
    path ("versions.yml"), emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("BAYSOR_RUN module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = task.ext.args ?: ''
    def prior_seg = prior_segmentation ? "${prior_segmentation}" : ""
    def scaling_factor = scale ? "--scale=${scale}" : ""
    out_dir_name = "${meta.id}_baysor_output"
    """
    mkdir ${out_dir_name}
    baysor run \\
        ${transcripts} \\
        ${prior_seg} \\
        ${scaling_factor} \\
        --config=${config} \\
        -o ./${out_dir_name}/ \\
        --plot \\
        ${args}
    mv ${out_dir_name}/segmentation_polygons_2d.json ${out_dir_name}/segmentation_polygons_2d.geojson
    mv ${out_dir_name}/segmentation_polygons_3d.json ${out_dir_name}/segmentation_polygons_3d.geojson

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        baysor: 0.7.1
    END_VERSIONS
    """

    stub:
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("BAYSOR_RUN module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    out_dir_name = "${meta.id}_baysor_output"
    """
    mkdir ${out_dir_name}
    touch ${out_dir_name}/segmentation.csv
    touch ${out_dir_name}/segmentation_polygons_2d.geojson
    touch ${out_dir_name}/segmentation_polygons_3d.geojson
    touch ${out_dir_name}/segmentation_log.log
    touch ${out_dir_name}/segmentation_counts.loom
    touch ${out_dir_name}/segmentation_cell_stats.csv
    touch ${out_dir_name}/segmentation_params.dump.toml
    touch ${out_dir_name}/segmentation_run.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        baysor: 0.7.1
    END_VERSIONS
    """
}
