include { XENIUMRANGER_IMPORT_SEGMENTATION  } from './modules/nf-core/xeniumranger/import-segmentation/main.nf'
include { SEGGER_CREATE_TRAIN_PREDICT  } from './subworkflows/local/segger_create_train_predict'

// Define workflow input params
params.exp_list = null

params.expansion_distance = 0
params.coordinate_transform = []
params.nuclei = []
params.cells =  []
params.transcript_assignment = []
params.viz_polygons = []
params.units = null

// Helper function to generate metadata files
// def generateMetadata(params) {
//     return [
//         coordinate_transform: params.coordinate_transform ? file(params.coordinate_transform, checkIfExists: true) : file("./dummy_files/dummyfile.txt"),
//         nuclei: params.nuclei ? file(params.nuclei, checkIfExists: true) : file("./dummy_files/dummyfile1.txt"),
//         cells: params.cells ? file(params.cells, checkIfExists: true) : file("./dummy_files/dummyfile2.txt"),
//         transcript_assignment: params.transcript_assignment ? file(params.transcript_assignment, checkIfExists: true) : file("./dummy_files/dummyfile3.txt"),
//         viz_polygons: params.viz_polygons ? file(params.viz_polygons, checkIfExists: true) : file("./dummy_files/dummyfile4.txt")
//     ]
// }

workflow {
    ch_transcripts = channel.from(file(params.exp_list, checkIfExists: true).splitCsv(header: true, sep: ',')).map { line ->
        [
            ["id": line.id],
            file(line.xenium_exp + "/transcripts.parquet", checkIfExists: true)
        ]
    }

    ch_bundles = channel.from(file(params.exp_list, checkIfExists: true).splitCsv(header: true, sep: ',')).map { line ->
        [
            ["id": line.id],
            file(line.xenium_exp, checkIfExists: true)
        ]
    }

    SEGGER_CREATE_TRAIN_PREDICT(ch_bundles, ch_transcripts)


    for_xenium_ranger = ch_bundles.combine(SEGGER_CREATE_TRAIN_PREDICT.out.cell_boundaries, by: 0).map { meta, bundle, cell_boundaries ->
        [
            meta,
            file(bundle, checkIfExists: true),
            file(cell_boundaries, checkIfExists: true),
            params.nuclei,
            params.coordinate_transform,
            params.transcript_assignment,
            params.viz_polygons
        ]
    }

    // Create the input tuple for the process
    XENIUMRANGER_IMPORT_SEGMENTATION(
        for_xenium_ranger,
        params.expansion_distance,
        "microns"
    )
}

workflow XeniumRanger {

    meta = [id: params.id]
    def xenium_bundle = file(params.xenium_bundle)

    // Create the input tuple for the process
    XENIUMRANGER_IMPORT_SEGMENTATION(
        tuple(meta, xenium_bundle, params.cells, params.nuclei, params.coordinate_transform, params.transcript_assignment, params.viz_polygons),
        channel.of(params.expansion_distance),
        params.units
    )
}

workflow XeniumRanger_batch{

    ch_bundles = channel.from(file(params.exp_list, checkIfExists: true).splitCsv(header: true, sep: ',')).map { line ->
        [
            ["id": line.id],
            file(line.xenium_exp, checkIfExists: true)
        ]
    }


    ch_cells = channel.from(file(params.exp_list, checkIfExists: true).splitCsv(header: true, sep: ',')).map { line ->
        [
            ["id": line.id],
            file(line.cells, checkIfExists: true)
        ]
    }
    

    for_xenium_ranger = ch_bundles.combine(ch_cells, by: 0).map { meta, bundle, cells ->
        [
            meta,
            file(bundle, checkIfExists: true),
            file(cells, checkIfExists: true),
            params.nuclei,
            params.coordinate_transform,
            params.transcript_assignment,
            params.viz_polygons
        ]
    }

    // Create the input tuple for the process
    XENIUMRANGER_IMPORT_SEGMENTATION(
        for_xenium_ranger,
        params.expansion_distance,
        params.units
    )
}