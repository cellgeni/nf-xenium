include { SEGGER_CREATE_TRAIN_PREDICT                                    } from '../subworkflows/local/segger_create_train_predict'
include { NICHECOMPASS                                                   } from '../subworkflows/sanger-cellgeni/nichecompass/main'
include {
    TILED_SEGMENTATION as TILED_SEGMENTATION_CELLPOSE ;
    TILED_SEGMENTATION as TILED_SEGMENTATION_INSTANSEG ;
    TILED_SEGMENTATION as TILED_SEGMENTATION_BAYSOR_RUN
} from '../subworkflows/sanger-cellgeni/tiled_segmentation/main'
include { PROSEG_PRESET_PROSEG2BAYSOR                                    } from '../subworkflows/sanger-cellgeni/proseg_preset_proseg2baysor/main'
include { TERRA                                                          } from '../subworkflows/sanger-cellgeni/terra/main'
include { SEGGER_PREDICT                                                 } from '../subworkflows/sanger-cellgeni/segger_predict/main'
include { BAYSOR_RUN as BAYSOR_RUN_SEGFREE ; BAYSOR_RUN as BAYSOR_RUN_WITH_PRIOR } from '../modules/sanger-cellgeni/baysor/run/main'

include { COPY_XENIUM_BUNDLE                                             } from '../modules/local/copy_xenium_bundle/main'
include { OMERO_ANNOT_XENIUM                                             } from '../modules/local/omero_annot_xenium/main'
include { XENIUM_INTEGRATE                                               } from '../modules/local/integrate_analysis/main'
include { RASTERIO_RASTERIZE                                             } from '../modules/sanger-cellgeni/rasterio/rasterize/main'
include { STARDIST                                                       } from '../modules/sanger-cellgeni/stardist/main'
include { GEOJSON_PIXELSTOMICRONS as BAYSOR_RUN_GEOJSON_TO_MICRONS       } from '../modules/local/geojson/pixelstomicrons/main'
include { IMAGING_RESAMPLE_TO_PIXELSIZE as BAYSOR_RUN_RESAMPLE_REFERENCE } from '../modules/local/imaging/resample_to_pixelsize/main'


// Define workflow input params
params.bundles_csv                  = null

params.expansion_distance           = 0
params.coordinate_transform         = []
params.nuclei                       = []
params.cells                        = []
params.transcript_assignment        = []
params.viz_polygons                 = []
// "microns" or "pixels"
params.default_transcript_file_name = "transcripts.parquet"
params.default_image_file_path      = "morphology_focus/morphology_focus_0000.ome.tif"
params.manifest_sep                 = ","
params.segmentation_methods         = ["proseg"]
params.units                        = params.containsKey('units') && params.units ? params.units : null
params.baysor_prior_method          = "cellpose"
params.baysor_config                = []
params.baysor_scale                 = 30
// Tiled-segmentation params
params.cell_diameters               = [30]
params.out_dir                      = null
params.export_spatialdata           = false


workflow RESEGMENTATION {
    take:
    ch_transcripts
    ch_bundles
    methods
    selected_methods

    main:
    def selected_method_set = selected_methods.collect { method -> "${method}".trim().toLowerCase() } as Set

    def ch_method_bundles = methods
        .combine(ch_bundles)
        .map { method, meta, bundle ->
            def method_slug = "${method}".trim().toLowerCase()
            tuple(meta + [id: "${meta.id}_${method_slug}", segmentation_method: method_slug], bundle)
        }

    def ch_method_transcripts = methods
        .combine(ch_transcripts)
        .map { method, meta, transcripts ->
            def method_slug = "${method}".trim().toLowerCase()
            tuple(meta + [id: "${meta.id}_${method_slug}", segmentation_method: method_slug], transcripts)
        }

    def ch_segger_result = channel.empty()
    def ch_proseg_result = channel.empty()
    def ch_proseg_sd_zarr = channel.empty()
    def ch_baysor_segfree_result = channel.empty()
    def ch_cellpose_result = channel.empty()
    def ch_stardist_result = channel.empty()
    def ch_instanseg_result = channel.empty()
    def ch_baysor_run_result = channel.empty()

    if ("segger" in selected_method_set) {
        def ch_segger_bundles = ch_method_bundles.filter { meta, _bundle -> meta.segmentation_method == "segger" }
        SEGGER_PREDICT(ch_segger_bundles)
        ch_segger_result = SEGGER_PREDICT.out.geojson
    }

    if ("proseg" in selected_method_set) {
        def ch_proseg_bundles = ch_method_bundles.filter { meta, _bundle -> meta.segmentation_method == "proseg" }
        def ch_proseg_transcripts = ch_method_transcripts.filter { meta, _transcripts -> meta.segmentation_method == "proseg" }
        PROSEG_PRESET_PROSEG2BAYSOR(ch_proseg_bundles, ch_proseg_transcripts)
        ch_proseg_result = PROSEG_PRESET_PROSEG2BAYSOR.out.xr_polygons
        ch_proseg_sd_zarr = PROSEG_PRESET_PROSEG2BAYSOR.out.proseg_sd_zarr
    }

    if ("baysor_segfree" in selected_method_set) {
        def ch_baysor_segfree_transcripts = ch_method_transcripts.filter { meta, _transcripts -> meta.segmentation_method == "baysor_segfree" }
        def ch_baysor_segfree_config = params.baysor_config ? channel.fromPath(params.baysor_config, checkIfExists: true) : channel.value([])
        BAYSOR_RUN_SEGFREE(ch_baysor_segfree_transcripts.map { meta, transcripts -> tuple(meta, transcripts, []) }, ch_baysor_segfree_config)
        ch_baysor_segfree_result = BAYSOR_RUN_SEGFREE.out.molecules
    }

    if ("cellpose" in selected_method_set) {
        def ch_cellpose_images = ch_method_bundles
            .filter { meta, _bundle -> meta.segmentation_method == "cellpose" }
            .map { meta, bundle -> tuple(meta, file("${bundle}/${params.default_image_file_path}", checkIfExists: true)) }
        TILED_SEGMENTATION_CELLPOSE(ch_cellpose_images, "CELLPOSE")
        ch_cellpose_result = TILED_SEGMENTATION_CELLPOSE.out.geojson
    }

    if ("stardist" in selected_method_set) {
        def ch_stardist_images = ch_method_bundles
            .filter { meta, _bundle -> meta.segmentation_method == "stardist" }
            .map { meta, bundle -> tuple(meta, file("${bundle}/${params.default_image_file_path}", checkIfExists: true)) }
        STARDIST(ch_stardist_images)
        ch_stardist_result = STARDIST.out.geojson
    }

    if ("instanseg" in selected_method_set) {
        def ch_instanseg_images = ch_method_bundles
            .filter { meta, _bundle -> meta.segmentation_method == "instanseg" }
            .map { meta, bundle -> tuple(meta, file("${bundle}/${params.default_image_file_path}", checkIfExists: true)) }
        TILED_SEGMENTATION_INSTANSEG(ch_instanseg_images, "INSTANSEG")
        ch_instanseg_result = TILED_SEGMENTATION_INSTANSEG.out.geojson
    }

    if ("baysor_run" in selected_method_set) {
        def ch_baysor_run_images = ch_method_bundles
            .filter { meta, _bundle -> meta.segmentation_method == "baysor_run" }
            .map { meta, bundle -> tuple(meta, file("${bundle}/${params.default_image_file_path}", checkIfExists: true)) }
        def ch_baysor_run_xenium = ch_method_bundles
            .filter { meta, _bundle -> meta.segmentation_method == "baysor_run" }
            .map { meta, bundle -> tuple(meta, file("${bundle}/experiment.xenium", checkIfExists: true)) }
        def ch_baysor_run_transcripts = ch_method_transcripts.filter { meta, _transcripts -> meta.segmentation_method == "baysor_run" }
        def baysor_run_tiled_method = params.baysor_prior_method?.toUpperCase()
        TILED_SEGMENTATION_BAYSOR_RUN(ch_baysor_run_images, baysor_run_tiled_method)

        // Cellpose/Stardist/InstanSeg outlines are in pixel space (the morphology image's own
        // grid), but Baysor indexes the prior-segmentation mask directly against x_location/
        // y_location, which are in microns. Scale the geojson to microns and resample the
        // reference image to 1 unit (micron) per pixel so the rasterized mask aligns with the
        // molecule table instead of only covering the pixel-sized fraction of it.
        BAYSOR_RUN_GEOJSON_TO_MICRONS(TILED_SEGMENTATION_BAYSOR_RUN.out.geojson.combine(ch_baysor_run_xenium, by: 0))
        def ch_baysor_run_pixel_size = BAYSOR_RUN_GEOJSON_TO_MICRONS.out.pixel_size.map { meta, pixel_size_file -> tuple(meta, pixel_size_file.text.trim()) }
        BAYSOR_RUN_RESAMPLE_REFERENCE(ch_baysor_run_images.combine(ch_baysor_run_pixel_size, by: 0))

        RASTERIO_RASTERIZE(BAYSOR_RUN_GEOJSON_TO_MICRONS.out.geojson.combine(BAYSOR_RUN_RESAMPLE_REFERENCE.out.template, by: 0))
        def ch_baysor_run_label_image = RASTERIO_RASTERIZE.out.label_image
        def ch_baysor_run_config = params.baysor_config ? channel.fromPath(params.baysor_config, checkIfExists: true) : channel.value([])
        BAYSOR_RUN_WITH_PRIOR(ch_baysor_run_transcripts.join(ch_baysor_run_label_image, by: 0), ch_baysor_run_config)
        ch_baysor_run_result = BAYSOR_RUN_WITH_PRIOR.out.polygons_2d
    }

    segmentation_result = channel.empty()
        .mix(ch_segger_result)
        .mix(ch_proseg_result)
        .mix(ch_baysor_segfree_result)
        .mix(ch_cellpose_result)
        .mix(ch_stardist_result)
        .mix(ch_instanseg_result)
        .mix(ch_baysor_run_result)

    emit:
    segmentation_result = segmentation_result // channel: [ val(meta), path(geojson) ]
    proseg_sd_zarr      = ch_proseg_sd_zarr // channel: [ val(meta), path(*-output.zarr) ]
}


workflow INTEGRATE_ANALYSIS_OMERO {

    main:
    if (!params.xenium_bundle && params.original) {
        params.xenium_bundle = params.original
    }
    if (!params.analysis_files && params.analysis) {
        params.analysis_files = params.analysis
    }

    def xenium_bundle = file(params.xenium_bundle)
    def sample_name = params.sample_name ?: xenium_bundle.baseName
    def meta = [id: sample_name]

    // Channel always carries: (meta, dataset_path, sample_name)
    ch_current_dataset = channel.value(tuple(meta, xenium_bundle, sample_name))

    // ---- OMERO block (copy -> annotate copy -> point ch_current_dataset to copy)
    if (params.omero_image_id) {

        // 1) copy
        COPY_XENIUM_BUNDLE(sample_name, xenium_bundle)

        // COPY emits tuple(sample_name, copied_bundle_folder)
        COPY_XENIUM_BUNDLE.out
            .map { _s, b -> tuple(meta, b, sample_name) }
            .set { ch_current_dataset }

        // 2) run OMERO annotation export against the copied bundle
        def copied_bundle_path = COPY_XENIUM_BUNDLE.out.map { _s, b -> b }.first()

        def omero_out_folder = params.omero_out_folder ?: "${params.out_dir ?: 'results'}/omero"
        def save_images = params.save_images ?: false
        def save_polygons = params.save_polygons == null ? true : params.save_polygons
        def save_csv = params.save_csv == null ? true : params.save_csv
        def pixelsize = params.pixelsize ?: 0.2125
        def flipX = params.flipX ?: false
        def flipY = params.flipY ?: false
        def rot_angle = params.rot_angle ?: 0

        OMERO_ANNOT_XENIUM(
            sample_name,
            params.omero_image_id,
            omero_out_folder,
            copied_bundle_path,
            save_images,
            save_polygons,
            save_csv,
            pixelsize,
            flipX,
            flipY,
            rot_angle,
        )
    }

    // ---- integrate external analyses sequentially
    def ch_integrated = channel.empty()
    def analysis_list = []
    if (params.analysis_files) {
        if (params.analysis_files instanceof List) {
            analysis_list = params.analysis_files
        }
        else {
            analysis_list = params.analysis_files.toString().split(',')*.trim().findAll { it -> it }
        }
    }

    analysis_list.eachWithIndex { a, _idx ->
        def analysis_path = file(a)

        // Build the exact 4-tuple the process expects:
        // (meta, original_dataset_path, analysis_path, sample_name)
        ch_current_dataset.map { m, orig, sname -> tuple(m, orig, analysis_path, sname) } | XENIUM_INTEGRATE
        ch_integrated = ch_integrated.mix(XENIUM_INTEGRATE.out[0]).mix(XENIUM_INTEGRATE.out[1])

        // Update "current dataset pointer" to the new integrated output
        if ((params.output_type ?: 'h5ad') == 'spatialdata') {
            def ch_next = XENIUM_INTEGRATE.out[1]
            // (meta, *.zarr)
            // Turn it back into (meta, dataset_path, sample_name)
            ch_next.map { m, z -> tuple(m, z, sample_name) }.set { ch_current_dataset }
        }
        else {
            def ch_next = XENIUM_INTEGRATE.out[0]
            // (meta, *.h5ad)
            ch_next.map { m, h -> tuple(m, h, sample_name) }.set { ch_current_dataset }
        }
    }

    ch_current_dataset.view()

    emit:
    integrated = ch_integrated // channel: [ val(meta), path(<sample>.h5ad | <sample>.zarr) ]
}
