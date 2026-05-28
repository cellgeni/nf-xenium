#!/usr/bin/env nextflow

params.download = "False"
params.local_crop = "False"

process GET_OMERO_ANNOTATIONS {
    tag "${sample_name}"
    label 'process_high'

    secret 'OMERO_USER'
    secret 'OMERO_PASS'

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
    echo \${OMERO_USER}
    mkdir -p "${out_folder}"
    export PYTHONPATH="${moduleDir}"

    python3 "${moduleDir}/bin/pull_annot_omero.py" \\
        --sample_name "${sample_name}" \\
        --omero_image_id ${omero_image_id} \\
        --omero_username "\${OMERO_USER}" \\
        --omero_password "\${OMERO_PASS}" \\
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



workflow OMERO_ANNOT_XENIUM {

  take:
  sample_name
  omero_image_id
  out_folder
  xenium_bundle_path
  save_images
  save_polygons
  save_csv
  overwrite_xenium_bundle
  pixelsize
  flipX
  flipY
  rot_angle

  main:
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

  emit:
  json      = GET_OMERO_ANNOTATIONS.out[0]
  csv       = GET_OMERO_ANNOTATIONS.out[1]
  cells_csv = GET_OMERO_ANNOTATIONS.out[2]
  png       = GET_OMERO_ANNOTATIONS.out[3]
}
