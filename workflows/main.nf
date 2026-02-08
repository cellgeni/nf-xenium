include { XENIUMRANGER_IMPORT_SEGMENTATION } from '../modules/nf-core/xeniumranger/import-segmentation/main.nf'
include { SEGGER_CREATE_TRAIN_PREDICT } from '../subworkflows/local/segger_create_train_predict'
include { NICHECOMPASS } from '../subworkflows/sanger-cellgeni/nichecompass/main'
include { TILED_SEGMENTATION } from '../subworkflows/sanger-cellgeni/tiled_segmentation/main'
include { PROSEG_PRESET_PROSEG2BAYSOR } from '../subworkflows/local/proseg_subprocess.nf'
include { TERRA } from '../subworkflows/sanger-cellgeni/terra/main'
include { SPATIALDATA_EXPORT } from '../modules/sanger-cellgeni/spatialdata/export/main'
include { MULTIQC } from '../modules/nf-core/multiqc/main'

// Define workflow input params
params.bundles_csv = null

params.expansion_distance = 0
params.coordinate_transform = []
params.nuclei = []
params.cells = []
params.transcript_assignment = []
params.viz_polygons = []
params.units = null
// "microns" or "pixels"
params.default_transcript_file_name = "transcripts.parquet"
params.default_image_file_path = "morphology_focus/morphology_focus_0000.ome.tif"
params.manifest_sep = ","
params.segmentation_method = "proseg"
// Tiled-segmentation params
params.cell_diameters = [30]
params.out_dir = "./results"


workflow DEFAULT_WORKFLOW {
    take:
    ch_transcripts
    ch_bundles

    main:
    // MULTIQC(ch_bundles)
    def segmentation_result
    if (params.segmentation_method?.toLowerCase() == "segger") {
        SEGGER_CREATE_TRAIN_PREDICT(ch_bundles, ch_transcripts)
        segmentation_result = SEGGER_CREATE_TRAIN_PREDICT.out.cell_boundaries
    }
    else if (params.segmentation_method?.toLowerCase() == "proseg") {
        PROSEG_PRESET_PROSEG2BAYSOR(ch_bundles, ch_transcripts)
        segmentation_result = PROSEG_PRESET_PROSEG2BAYSOR.out.xr_polygons
    }
    else if (params.segmentation_method?.toLowerCase() in ["cellpose", "stardist", "instanseg"]) {
        def ch_images = channel.from(file(params.bundles_csv, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep))
            .map { line ->
                [
                    ["id": line.id],
                    file(line.xenium_exp + params.default_image_file_path, checkIfExists: true),
                ]
            }
        TILED_SEGMENTATION(ch_images, params.segmentation_method?.toUpperCase())
        segmentation_result = TILED_SEGMENTATION.out.geojson
    }
    else {
        error("Segmentation method '${params.segmentation_method}' not recognised. Please choose either 'segger', 'proseg', or one of 'cellpose', 'stardist', or 'instanseg'.")
    }
    def for_xenium_ranger = ch_bundles
        .combine(segmentation_result, by: 0)
        .map { meta, bundle, cell_boundaries ->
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
    SPATIALDATA_EXPORT(XENIUMRANGER_IMPORT_SEGMENTATION.out.outs)
    TERRA(SPATIALDATA_EXPORT.out.anndata)
}
