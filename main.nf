include { XENIUMRANGER_IMPORT_SEGMENTATION } from './modules/nf-core/xeniumranger/import-segmentation/main.nf'
include { SEGGER_CREATE_TRAIN_PREDICT } from './subworkflows/local/segger_create_train_predict'
include { NICHECOMPASS } from './subworkflows/sanger-cellgeni/nichecompass/main'
include { TILED_SEGMENTATION } from './subworkflows/sanger-cellgeni/tiled_segmentation/main'
include { SPATIAL_SCRAFTPALOM } from './modules/sanger-cellgeni/spatial/scraftpalom/main'

// Define workflow input params
params.exp_list = null

params.expansion_distance = 0
params.coordinate_transform = []
params.nuclei = []
params.cells = []
params.transcript_assignment = []
params.viz_polygons = []
params.units = null
params.default_transcript_file_name = "transcripts.parquet"
params.manifest_sep = ","


workflow {
    ch_transcripts = channel.from(file(params.exp_list, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep))
        .map { line ->
            [
                ["id": line.id],
                file(line.xenium_exp + params.default_transcript_file_name, checkIfExists: true),
            ]
        }

    ch_bundles = channel.from(file(params.exp_list, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep))
        .map { line ->
            [
                ["id": line.id],
                file(line.xenium_exp, checkIfExists: true),
                line.scrnaseq_file ? file(line.scrnaseq_file, checkIfExists: true) : [],
            ]
        }

    SEGGER_CREATE_TRAIN_PREDICT(ch_bundles, ch_transcripts)

    for_xenium_ranger = ch_bundles
        .combine(SEGGER_CREATE_TRAIN_PREDICT.out.cell_boundaries, by: 0)
        .map { meta, bundle, sc_reference, cell_boundaries ->
            [
                meta,
                file(bundle, checkIfExists: true),
                file(cell_boundaries, checkIfExists: true),
                params.nuclei,
                params.coordinate_transform,
                params.transcript_assignment,
                params.viz_polygons,
            ]
        }

    // Create the input tuple for the process
    XENIUMRANGER_IMPORT_SEGMENTATION(
        for_xenium_ranger,
        params.expansion_distance,
        "microns",
    )
}

workflow XeniumRanger {

    meta = [id: params.id]
    def xenium_bundle = file(params.xenium_bundle)

    // Create the input tuple for the process
    XENIUMRANGER_IMPORT_SEGMENTATION(
        tuple(meta, xenium_bundle, params.cells, params.nuclei, params.coordinate_transform, params.transcript_assignment, params.viz_polygons),
        channel.of(params.expansion_distance),
        params.units,
    )
}

workflow XeniumRanger_batch {

    ch_bundles = channel.from(file(params.exp_list, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep))
        .map { line ->
            [
                ["id": line.id],
                file(line.xenium_exp, checkIfExists: true),
            ]
        }


    ch_cells = channel.from(file(params.exp_list, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep))
        .map { line ->
            [
                ["id": line.id],
                file(line.cells, checkIfExists: true),
            ]
        }


    for_xenium_ranger = ch_bundles
        .combine(ch_cells, by: 0)
        .map { meta, bundle, cells ->
            [
                meta,
                file(bundle, checkIfExists: true),
                file(cells, checkIfExists: true),
                params.nuclei,
                params.coordinate_transform,
                params.transcript_assignment,
                params.viz_polygons,
            ]
        }

    // Create the input tuple for the process
    XENIUMRANGER_IMPORT_SEGMENTATION(
        for_xenium_ranger,
        params.expansion_distance,
        params.units,
    )
}


workflow RUN_NICHECOMPASS_WITH_H5ADS {
    file_list = channel.from(
            file(params.nichecompass_h5ads, checkIfExists: true).splitCsv(header: true)
        )
        .map { line ->
            [
                ["id": line.id],
                line.anndatas.endsWith('zarr') ? files(line.anndatas, type: "dir", checkIfExists: true) : files(line.anndatas, checkIfExists: true),
            ]
        }
    NICHECOMPASS(file_list)
}


workflow RUN_PALOM_REGISTRATION {
    file_list = channel.from(
            file(params.palom_registration_list, checkIfExists: true).splitCsv(header: true)
        )
        .map { line ->
            [
                ["id": line.id],
                file(line.ref_image, checkIfExists: true),
                file(line.moving_image, checkIfExists: true),
            ]
        }
    SPATIAL_SCRAFTPALOM(file_list)
}
