nextflow.enable.dsl=2

include { XENIUMRANGER_IMPORT_SEGMENTATION  } from './modules/nf-core/xeniumranger/import-segmentation/import-segmentation.nf'

// Define workflow input params
params.id = 'test'
params.xenium_bundle = null
params.expansion_distance = null
params.coordinate_transform = null
params.nuclei = null
params.cells = null
params.transcript_assignment = null
params.viz_polygons = null
params.units = null

workflow {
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
        tuple(meta, xenium_bundle),
        expansion_distance,
        coordinate_transform,
        nuclei,
        cells,
        transcript_assignment,
        viz_polygons,
		units
    )
}