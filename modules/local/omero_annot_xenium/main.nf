#!/usr/bin/env nextflow
params.imageIds = [50401, 50421]

params.download = "False"
params.local_crop = "False"

DEBUG=true



process GET_OMERO_ANNOTATIONS {
    tag "$sample_name"
    label 'process_high'

    // container './singularity/omero_annot.sif'

    input:
    val sample_name
    val omero_image_id
    val out_folder
    val xenium_bundle_path
    val save_images
    val save_polygons
    val save_csv
    val overwrite_xenium_bundle
    val pixelsize
    val flipX
    val flipY
    val rot_angle

    output:
    path "${sample_name}.json", optional: true
    path "${sample_name}.csv", optional: true
    path "${sample_name}_cells.csv", optional: true
    path "${sample_name}.png", optional: true

    script:
    def xbp = xenium_bundle_path ? "--xenium_bundle_path ${xenium_bundle_path}" : ""
    def save_images_opt = save_images ? "--save_images ${save_images}" : ""
    def save_polygons_opt = save_polygons ? "--save_polygons ${save_polygons}" : ""
    def save_csv_opt = save_csv ? "--save_csv ${save_csv}" : ""
    def overwrite_xenium_bundle_opt = overwrite_xenium_bundle ? "--overwrite_xenium_bundle ${overwrite_xenium_bundle}" : ""
    def pixelsize_opt = pixelsize ? "--pixelsize ${pixelsize}" : ""
    def flipX_opt = flipX ? "--flipX ${flipX}" : ""
    def flipY_opt = flipY ? "--flipY ${flipY}" : ""
    def rot_angle_opt = rot_angle ? "--rot_angle ${rot_angle}" : ""
    """
    echo $OMERO_USER
    mkdir -p "${out_folder}"
    python3 /usr/local/bin/pull_annot_omero.py \\
        --sample_name "${sample_name}" \\
        --omero_image_id ${omero_image_id} \\
        --omero_username "$OMERO_USER" \\
        --omero_password "$OMERO_PASS" \\
        --out_folder "${out_folder}" \\
        ${xbp} \\
        ${save_images_opt} \\
        ${save_polygons_opt} \\
        ${save_csv_opt} \\
        ${overwrite_xenium_bundle_opt} \\
        ${pixelsize_opt} \\
        ${flipX_opt} \\
        ${flipY_opt} \\
        ${rot_angle_opt}
    """
}



workflow GET_OMERO_WORKFLOW {

    /*
    Assumes these params are provided externally (in nextflow.config or CLI):
      --sample_name
      --omero_image_id
      --out_folder
    Optional params:
      --xenium_bundle_path
      --save_images
      --save_polygons
      --save_csv
      --overwrite_xenium_bundle
      --pixelsize
      --flipX
      --flipY
      --rot_angle
    */

    // Define input parameters
    def sample_name = params.sample_name
    def omero_image_id = params.omero_image_id
    def out_folder = params.out_folder

    def xenium_bundle_path = params.xenium_bundle_path ?: ''
    def save_images = params.save_images ?: false
    def save_polygons = params.save_polygons ?: true
    def save_csv = params.save_csv ?: true
    def overwrite_xenium_bundle = params.overwrite_xenium_bundle ?: false
    def pixelsize = params.pixelsize ?: 0.21
    def flipX = params.flipX ?: false
    def flipY = params.flipY ?: false
    def rot_angle = params.rot_angle ?: 0

    // Call the process
    GET_OMERO_ANNOTATIONS(
        sample_name,
        omero_image_id,
        out_folder,
        xenium_bundle_path,
        save_images,
        save_polygons,
        save_csv,
        overwrite_xenium_bundle,
        pixelsize,
        flipX,
        flipY,
        rot_angle
    )
}

workflow {
    GET_OMERO_WORKFLOW()
}