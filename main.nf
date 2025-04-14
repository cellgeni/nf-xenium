include { XENIUMRANGER_IMPORT_SEGMENTATION  } from './modules/nf-core/xeniumranger/import-segmentation/main.nf'
include { SEGGER_CREATE_TRAIN_PREDICT  } from './subworkflows/local/segger_create_train_predict'

// Define workflow input params
params.exp_list = null

params.expansion_distance = null
params.coordinate_transform = null
params.nuclei = null
params.cells = null
params.transcript_assignment = null
params.viz_polygons = null
params.units = null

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

    // Generate metadata
    def coordinate_transform = params.coordinate_transform ? file(params.coordinate_transform, checkIfExists: true) : file("./dummy_files/dummyfile.txt")
    def nuclei = params.nuclei ? file(params.nuclei, checkIfExists: true) : file("./dummy_files/dummyfile1.txt")
    def transcript_assignment = params.transcript_assignment ? file(params.transcript_assignment, checkIfExists: true) : file("./dummy_files/dummyfile3.txt")
    def viz_polygons = params.viz_polygons ? file(params.viz_polygons, checkIfExists: true) : file("./dummy_files/dummyfile4.txt")
	def expansion_distance = params.expansion_distance ? params.expansion_distance : 0

    for_xenium_ranger = ch_bundles.combine(SEGGER_CREATE_TRAIN_PREDICT.out.cell_boundaries, by:0).map { meta, bundle, cell_boundaries ->
        [
            meta,
            file(bundle, checkIfExists: true),
            file(cell_boundaries, checkIfExists: true),
            nuclei,
            coordinate_transform,
            transcript_assignment,
            viz_polygons
        ]
    } 

    // Create the input tuple for the process
    XENIUMRANGER_IMPORT_SEGMENTATION(
        for_xenium_ranger,
        expansion_distance,
	    "microns"	
    )
}

workflow XeniumRanger {
    // Generate metadata
    meta = [id: params.id]

	def xenium_bundle = file(params.xenium_bundle)
    def coordinate_transform = params.coordinate_transform ? file(params.coordinate_transform) : file("./dummy_files/dummyfile.txt")
    def nuclei = params.nuclei ? file(params.nuclei) : file("./dummy_files/dummyfile1.txt")
    def cells = params.cells ? file(params.cells) : file("./dummy_files/dummyfile2.txt")
    def transcript_assignment = params.transcript_assignment ? file(params.transcript_assignment) : file("./dummy_files/dummyfile3.txt")
    def viz_polygons = params.viz_polygons ? file(params.viz_polygons) : file("./dummy_files/dummyfile4.txt")
	def expansion_distance = params.expansion_distance ? file(params.expansion_distance) : 0
	def units = params.units ? file(params.units) : "pixels"

    // Create the input tuple for the process
    XENIUMRANGER_IMPORT_SEGMENTATION(
        tuple(meta, xenium_bundle, cells, nuclei, coordinate_transform, transcript_assignment, viz_polygons),
        expansion_distance,
		units
    )
}