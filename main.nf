include { RESEGMENTATION ; RESEGMENTATION as NUCLEI_RESEGMENTATION } from './workflows/main.nf'
include { NICHECOMPASS                            } from './subworkflows/sanger-cellgeni/nichecompass/main'
include { SPATIAL_TERRA                           } from './modules/sanger-cellgeni/spatial/terra/main'
include { SPATIAL_SCRAFTPALOM                     } from './modules/sanger-cellgeni/spatial/scraftpalom/main'
include { INTEGRATE_ANALYSIS_OMERO                } from './workflows/main.nf'
include { SEGGER_PREDICT                          } from './subworkflows/sanger-cellgeni/segger_predict/main'
include { TANGRAM_RUN                             } from './workflows/tangram.nf'
include { DOTPY_RUN                               } from './workflows/dotpy.nf'
include { XENIUMRANGER_IMPORT_SEGMENTATION        } from './modules/nf-core/xeniumranger/import-segmentation/main.nf'
include { GEOJSON_PIXELSTOMICRONS                 } from './modules/local/geojson/pixelstomicrons/main.nf'
include { GEOJSON_TRANSCRIPTHULLS                 } from './modules/local/geojson/transcripthulls/main.nf'
include { SPATIALDATA_XENIUMBUNDLE                } from './modules/local/spatialdata/xeniumbundle/main.nf'
include { SPATIALDATA_FROMSEGMENTATION            } from './modules/local/spatialdata/fromsegmentation/main.nf'
include { GEOJSON_PIXELSTOMICRONS as GEOJSON_CELLS_PIXELSTOMICRONS } from './modules/local/geojson/pixelstomicrons/main.nf'
include { SEGTRAQ_QC_BEFORE_RESEG ; SEGTRAQ_QC_AFTER_RESEG ; MULTIQC_BEFORE_RESEG ; MULTIQC_AFTER_RESEG } from './workflows/qc.nf'
include { MIRRORXENIUM                            } from './modules/local/mirrorxenium/main'
include { XENIUM_BUNDLE_INPUTS                    } from './workflows/xenium_bundle_inputs.nf'
include { DOTPY                                   } from './modules/local/dotpy/main.nf'

// Entry workflow. The default mode runs the full pipeline; the other modes run a single stage
// (replaces the former `-entry RUN_*` entry points, which are not supported by the strict syntax).
// All results are published through the `output` block below (see --output-dir / params.out_dir).
workflow {

    main:
    def mode = (params.mode ?: 'pipeline').toString().trim().toLowerCase()
    def valid_modes = ['pipeline', 'terra', 'palom', 'tangram', 'dotpy', 'nichecompass', 'segger_predict', 'integrate_omero']
    if (!(mode in valid_modes)) {
        error("Unknown --mode '${mode}'. Please choose one of: ${valid_modes.join(', ')}.")
    }

    def ch_palom = channel.empty()
    def ch_segmentation = channel.empty()
    def ch_proseg_sd_zarr = channel.empty()
    def ch_nuclei_segmentation = channel.empty()
    def ch_bundles = channel.empty()
    def ch_spatialdata = channel.empty()
    def ch_segtraq_before = channel.empty()
    def ch_multiqc_before = channel.empty()
    def ch_segtraq_after = channel.empty()
    def ch_multiqc_after = channel.empty()
    def ch_tangram = channel.empty()
    def ch_tangram_integrated = channel.empty()
    def ch_bundle_h5ad = channel.empty()
    def ch_dotpy = channel.empty()
    def ch_terra = channel.empty()
    def ch_nichecompass = channel.empty()
    def ch_integrated = channel.empty()

    if (mode == 'pipeline') {
        XENIUM_PIPELINE()
        ch_palom = XENIUM_PIPELINE.out.palom
        ch_segmentation = XENIUM_PIPELINE.out.segmentation
        ch_proseg_sd_zarr = XENIUM_PIPELINE.out.proseg_sd_zarr
        ch_nuclei_segmentation = XENIUM_PIPELINE.out.nuclei_segmentation
        ch_bundles = XENIUM_PIPELINE.out.bundles
        ch_spatialdata = XENIUM_PIPELINE.out.spatialdata
        ch_segtraq_before = XENIUM_PIPELINE.out.segtraq_before
        ch_multiqc_before = XENIUM_PIPELINE.out.multiqc_before
        ch_segtraq_after = XENIUM_PIPELINE.out.segtraq_after
        ch_multiqc_after = XENIUM_PIPELINE.out.multiqc_after
        ch_tangram = XENIUM_PIPELINE.out.tangram
        ch_tangram_integrated = XENIUM_PIPELINE.out.tangram_integrated
        ch_bundle_h5ad = XENIUM_PIPELINE.out.bundle_h5ad
        ch_dotpy = XENIUM_PIPELINE.out.dotpy
        ch_terra = XENIUM_PIPELINE.out.terra
        ch_nichecompass = XENIUM_PIPELINE.out.nichecompass
    }
    else if (mode == 'terra') {
        RUN_TERRA()
        ch_terra = RUN_TERRA.out.processed_anndata.mix(RUN_TERRA.out.tokenized_data)
    }
    else if (mode == 'palom') {
        RUN_PALOM()
        ch_palom = RUN_PALOM.out.aligned_moving_image
    }
    else if (mode == 'tangram') {
        RUN_TANGRAM()
        ch_tangram = RUN_TANGRAM.out.mapped
            .mix(RUN_TANGRAM.out.geneproj)
            .mix(RUN_TANGRAM.out.spatial_ct)
            .mix(RUN_TANGRAM.out.figures)
            .mix(RUN_TANGRAM.out.tangram_log)
        ch_tangram_integrated = RUN_TANGRAM.out.integrated
        ch_bundle_h5ad = RUN_TANGRAM.out.h5ad
    }
    else if (mode == 'dotpy') {
        RUN_DOTPY()
        ch_dotpy = RUN_DOTPY.out.weights.mix(RUN_DOTPY.out.annotations)
    }
    else if (mode == 'nichecompass') {
        RUN_NICHECOMPASS()
        ch_nichecompass = RUN_NICHECOMPASS.out.nichecompass_dir.mix(RUN_NICHECOMPASS.out.notebook)
    }
    else if (mode == 'segger_predict') {
        RUN_SEGGER_PREDICT()
        ch_segmentation = RUN_SEGGER_PREDICT.out.geojson.mix(RUN_SEGGER_PREDICT.out.segmentation).mix(RUN_SEGGER_PREDICT.out.export_dir)
    }
    else if (mode == 'integrate_omero') {
        RUN_INTEGRATE_ANALYSIS_OMERO()
        ch_integrated = RUN_INTEGRATE_ANALYSIS_OMERO.out.integrated
    }

    publish:
    palom               = ch_palom
    segmentation        = ch_segmentation
    proseg_sd_zarr      = ch_proseg_sd_zarr
    nuclei_segmentation = ch_nuclei_segmentation
    bundles             = ch_bundles
    spatialdata         = ch_spatialdata
    segtraq_before      = ch_segtraq_before
    multiqc_before      = ch_multiqc_before
    segtraq_after       = ch_segtraq_after
    multiqc_after       = ch_multiqc_after
    tangram             = ch_tangram
    tangram_integrated  = ch_tangram_integrated
    bundle_h5ad         = ch_bundle_h5ad
    dotpy               = ch_dotpy
    terra               = ch_terra
    nichecompass        = ch_nichecompass
    integrated          = ch_integrated
}

output {
    palom {
        path { _meta, img -> img >> "registration/palom/" }
    }
    segmentation {
        path { meta, seg -> seg >> "segmentation/${methodSampleDir(meta)}/" }
    }
    proseg_sd_zarr {
        path { meta, zarr -> zarr >> "segmentation/${methodSampleDir(meta)}/" }
    }
    nuclei_segmentation {
        path { meta, seg -> seg >> "segmentation/nuclei_${methodSampleDir(meta)}/" }
    }
    bundles {
        path { row -> row.bundle >> "bundles/${row.sample}/${row.method}" }
        index {
            path 'bundles.csv'
            header true
        }
    }
    // --import_method spatialdata: one SpatialData zarr (and its table as h5ad) per sample and method
    spatialdata {
        path { row ->
            row.zarr >> "spatialdata/${row.method}/${row.sample}/"
            row.h5ad >> "spatialdata/${row.method}/${row.sample}/"
        }
        index {
            path 'spatialdata.csv'
            header true
        }
    }
    segtraq_before {
        path { meta, f -> f >> "qc/segtraq/before/${sampleOf(meta)}/" }
    }
    multiqc_before {
        path { _meta, f -> f >> "qc/multiqc/before/" }
    }
    segtraq_after {
        path { meta, f -> f >> "qc/segtraq/after/${methodSampleDir(meta)}/" }
    }
    multiqc_after {
        path { meta, f -> f >> "qc/multiqc/after/${methodOf(meta)}/" }
    }
    tangram {
        path { meta, f -> f >> "downstream/tangram/${methodSampleDir(meta)}/" }
    }
    tangram_integrated {
        path { meta, f -> f >> "downstream/tangram/${methodSampleDir(meta)}/" }
    }
    bundle_h5ad {
        path { meta, f -> f >> "downstream/h5ad/${methodSampleDir(meta)}/" }
    }
    dotpy {
        path { meta, f -> f >> "downstream/dotpy/${methodSampleDir(meta)}/" }
    }
    terra {
        path { meta, f -> f >> "downstream/terra/${methodSampleDir(meta)}/" }
    }
    nichecompass {
        path { meta, f -> f >> "downstream/nichecompass/${methodSampleDir(meta)}/" }
    }
    integrated {
        path { meta, f -> f >> "downstream/integrate/${sampleOf(meta)}/" }
    }
}

workflow XENIUM_PIPELINE {

    main:
    def export_spatialdata = params.export_spatialdata instanceof Boolean
        ? params.export_spatialdata
        : params.export_spatialdata.toString().trim().toLowerCase() in ["true", "1", "yes", "y"]
    def run_terra = params.run_terra instanceof Boolean
        ? params.run_terra
        : params.run_terra.toString().trim().toLowerCase() in ["true", "1", "yes", "y"]
    def run_nichecompass = params.run_nichecompass instanceof Boolean
        ? params.run_nichecompass
        : params.run_nichecompass.toString().trim().toLowerCase() in ["true", "1", "yes", "y"]
    def run_qc = params.run_qc instanceof Boolean
        ? params.run_qc
        : params.run_qc.toString().trim().toLowerCase() in ["true", "1", "yes", "y"]
    def run_tangram = params.run_tangram instanceof Boolean
        ? params.run_tangram
        : params.run_tangram.toString().trim().toLowerCase() in ["true", "1", "yes", "y"]
    def run_dotpy = params.run_dotpy instanceof Boolean
        ? params.run_dotpy
        : params.run_dotpy.toString().trim().toLowerCase() in ["true", "1", "yes", "y"]
    def run_multiqc = (params.run_multiqc instanceof Boolean
        ? params.run_multiqc
        : params.run_multiqc.toString().trim().toLowerCase() in ["true", "1", "yes", "y"]) || run_qc
    def valid_segtraq_metrics = ["baseline", "clustering_stability", "region_similarity", "volume"]
    def raw_segtraq_metrics = params.containsKey('segtraq_metrics') && params.segtraq_metrics != null ? params.segtraq_metrics : []
    def segtraq_metric_tokens = raw_segtraq_metrics instanceof List
        ? raw_segtraq_metrics
        : "${raw_segtraq_metrics}".split(',')
    segtraq_metric_tokens = segtraq_metric_tokens
        .collect { metric -> "${metric}".trim().toLowerCase() }
        .unique()
    def segtraq_explicitly_disabled = segtraq_metric_tokens.any { metric -> metric in ["none", "false", "0"] }
    def segtraq_metrics = segtraq_metric_tokens.findAll { metric -> metric && !(metric in ["none", "false", "0"]) }
    if (run_qc && !segtraq_metrics && !segtraq_explicitly_disabled) {
        segtraq_metrics = ["all"]
    }
    if ("all" in segtraq_metrics) {
        segtraq_metrics = valid_segtraq_metrics
    }
    def invalid_segtraq_metrics = segtraq_metrics.findAll { metric -> !(metric in valid_segtraq_metrics) }
    if (invalid_segtraq_metrics) {
        error("SegTraQ metric(s) '${invalid_segtraq_metrics.join(', ')}' not recognised. Please choose one or more of: ${valid_segtraq_metrics.join(', ')}, or 'all'.")
    }

    def ch_palom = channel.empty()
    def ch_segtraq_before = channel.empty()
    def ch_multiqc_before = channel.empty()
    def ch_segtraq_after = channel.empty()
    def ch_multiqc_after = channel.empty()
    def ch_tangram = channel.empty()
    def ch_tangram_integrated = channel.empty()
    def ch_tangram_h5ad = channel.empty()
    def ch_dotpy = channel.empty()
    def ch_dotpy_h5ad = channel.empty()
    def ch_terra = channel.empty()
    def ch_nichecompass = channel.empty()

    XENIUM_BUNDLE_INPUTS()
    def ch_bundles = XENIUM_BUNDLE_INPUTS.out.bundles
    if (params.mirror) {
        MIRRORXENIUM(ch_bundles)
        ch_checked_bundles = MIRRORXENIUM.out.mirrored
    }
    else {
        ch_checked_bundles = ch_bundles
    }

    def ch_he_images = ch_checked_bundles
        .filter { meta, _bundle -> meta.he_image }
        .map { meta, bundle ->
            tuple(
                meta,
                file("${bundle}/${params.default_image_file_path}", checkIfExists: true),
                file(meta.he_image, checkIfExists: true),
            )
        }
    SPATIAL_SCRAFTPALOM(ch_he_images)
    ch_palom = SPATIAL_SCRAFTPALOM.out.aligned_moving_image

    def ch_transcripts = ch_checked_bundles.map { meta, bundle ->
        [
            meta,
            file("${bundle}/${params.default_transcript_file_name}", checkIfExists: true),
        ]
    }

    def valid_segmentation_methods = ["segger", "proseg", "baysor_segfree", "cellpose", "stardist", "instanseg", "baysor_run"]
    def raw_segmentation_methods = params.containsKey('segmentation_methods') && params.segmentation_methods
        ? params.segmentation_methods
        : (params.containsKey('segmentation_method') && params.segmentation_method ? params.segmentation_method : "proseg")
    def segmentation_methods = raw_segmentation_methods instanceof List
        ? raw_segmentation_methods
        : "${raw_segmentation_methods}".split(',')
    segmentation_methods = segmentation_methods
        .collect { method -> "${method}".trim().toLowerCase() }
        .findAll { method -> method }
        .unique()

    if (!segmentation_methods) {
        error("No segmentation methods were provided via --segmentation_methods.")
    }
    def invalid_segmentation_methods = segmentation_methods.findAll { method -> !(method in valid_segmentation_methods) }
    if (invalid_segmentation_methods) {
        error("Segmentation method(s) '${invalid_segmentation_methods.join(', ')}' not recognised. Please choose one or more of: ${valid_segmentation_methods.join(', ')}.")
    }
    if (params.nuclei_segmentation_method instanceof List) {
        error("Nuclei segmentation method must be a single string, not a list. Please choose one of: none, cellpose, stardist.")
    }
    def valid_nuclei_segmentation_methods = ["none", "cellpose", "stardist"]
    def nuclei_segmentation_method = (params.nuclei_segmentation_method ?: "none").toString().trim().toLowerCase()
    if (!(nuclei_segmentation_method in valid_nuclei_segmentation_methods)) {
        error("Nuclei segmentation method '${nuclei_segmentation_method}' not recognised. Please choose one of: ${valid_nuclei_segmentation_methods.join(', ')}.")
    }
    def segmentation_methods_label = segmentation_methods.join('_')
    def ch_segmentation_methods = channel.fromList(segmentation_methods)
    def run_nuclei_resegmentation = nuclei_segmentation_method != "none"
    def micron_based_segmentation_methods = ["proseg", "segger", "baysor_segfree", "baysor_run"]
    def pixel_based_nuclei_segmentation_methods = ["cellpose", "stardist", "instanseg"]
    // Where segmentation results go (--import_method):
    //   xeniumranger: imported into each Xenium bundle with `xeniumranger import-segmentation` (one new bundle each).
    //   spatialdata:  no Xenium Ranger. SPATIALDATA_FROMSEGMENTATION assigns the bundle's transcripts to the new
    //                 cells and writes a SpatialData zarr (plus its table as h5ad). --xr_import_mode and
    //                 --xr_viz_polygons below choose between, and shape, the two forms in the same way.
    def valid_import_methods = ["xeniumranger", "spatialdata"]
    def import_method = "${params.import_method}".trim().toLowerCase()
    if (!(import_method in valid_import_methods)) {
        error("Unknown --import_method '${params.import_method}'. Please choose one of: ${valid_import_methods.join(', ')}.")
    }
    def use_spatialdata_import = import_method == "spatialdata"
    def import_target = use_spatialdata_import ? "SpatialData" : "Xenium Ranger"
    // How transcript-based methods are imported into Xenium Ranger or SpatialData (--xr_import_mode):
    //   transcript_assignment: --transcript-assignment/--viz-polygons, keeping the per-transcript cell assignments
    //                          the tool made instead of recomputing them from 2D polygons. No nucleus boundaries.
    //   cells:                 their 2D polygons with --cells/--nuclei, like the image-based methods (the import
    //                          used before transcript assignments were introduced).
    //   both:                  one bundle per import. The --cells bundle keeps the usual "<sample>_<method>" id
    //                          and output paths; the transcript-assignment bundle gets a "_ta" suffix.
    // Image-based methods are always imported with --cells.
    // With --import_method spatialdata, "transcript_assignment" counts each cell's transcripts from the tool's
    // assignment CSV and "cells" assigns transcripts to the 2D polygons that contain them.
    def transcript_assignment_methods = ["proseg", "segger", "baysor_segfree", "baysor_run"]
    def valid_xr_import_modes = ["transcript_assignment", "cells", "both"]
    def xr_import_mode = "${params.xr_import_mode}".trim().toLowerCase()
    if (params.containsKey('xr_transcript_assignment') && params.xr_transcript_assignment != null) {
        // Deprecated boolean form of --xr_import_mode.
        def legacy_ta = params.xr_transcript_assignment instanceof Boolean
            ? params.xr_transcript_assignment
            : params.xr_transcript_assignment.toString().trim().toLowerCase() in ["true", "1", "yes", "y"]
        xr_import_mode = legacy_ta ? "transcript_assignment" : "cells"
        log.warn("--xr_transcript_assignment is deprecated; use --xr_import_mode ${xr_import_mode} (or 'both').")
    }
    if (!(xr_import_mode in valid_xr_import_modes)) {
        error("Unknown --xr_import_mode '${params.xr_import_mode}'. Please choose one of: ${valid_xr_import_modes.join(', ')}.")
    }
    def selected_transcript_methods = segmentation_methods.findAll { method -> method in transcript_assignment_methods }
    // Methods imported with --transcript-assignment, and transcript-based methods (also) imported with --cells.
    def xr_transcript_assignment_methods = xr_import_mode in ["transcript_assignment", "both"] ? selected_transcript_methods : []
    def xr_cells_methods = segmentation_methods.findAll { method -> !(method in transcript_assignment_methods) || xr_import_mode in ["cells", "both"] }
    // Only in "both" mode do two bundles share a method, so only then do the transcript-assignment ones need a suffix.
    def xr_ta_suffix = xr_import_mode == "both" ? "_ta" : ""
    log.info("Importing segmentation results with --import_method ${import_method}${use_spatialdata_import ? ' (SpatialData objects; Xenium Ranger is not run)' : ''}.")
    if (selected_transcript_methods) {
        log.info("${import_target} import mode for ${selected_transcript_methods.join(', ')}: ${xr_import_mode}.")
    }
    if (use_spatialdata_import) {
        if (xr_transcript_assignment_methods) {
            log.info("Building SpatialData for ${xr_transcript_assignment_methods.join(', ')} from their transcript assignments${xr_ta_suffix ? " (suffixed '${xr_ta_suffix}')" : ""}.")
        }
        log.info("SpatialData nuclei (nucleus_boundaries and nucleus_table, in every import): ${run_nuclei_resegmentation ? "--nuclei_segmentation_method ${nuclei_segmentation_method}" : "each bundle's own nuclei"}.")
        if (params.coordinate_transform) {
            log.warn("--coordinate_transform is not applied with --import_method spatialdata: polygons must already be in the transcripts' space (microns, or morphology-image pixels for cellpose/stardist/instanseg).")
        }
    }
    else if (xr_transcript_assignment_methods) {
        log.info("Importing ${xr_transcript_assignment_methods.join(', ')} into Xenium Ranger with --transcript-assignment/--viz-polygons${xr_ta_suffix ? " (bundles suffixed '${xr_ta_suffix}')" : ""}.")
        if (run_nuclei_resegmentation) {
            log.warn("--nuclei_segmentation_method ${nuclei_segmentation_method} is not applied to the transcript-assignment imports of ${xr_transcript_assignment_methods.join(', ')}: Xenium Ranger cannot combine nuclei with transcript assignments.${xr_import_mode == 'both' ? ' Their --cells imports use nuclei as usual.' : ' Set --xr_import_mode cells or both to import their polygons with nuclei.'}")
        }
        if (params.coordinate_transform) {
            log.warn("--coordinate_transform is ignored by Xenium Ranger when importing transcript assignments (${xr_transcript_assignment_methods.join(', ')}).")
        }
    }
    // Outlines shown for transcript-assignment imports. Xenium Ranger requires --viz-polygons but counts only
    // from the CSV, so the segmentation tool's own polygons can disagree with the counts (proseg draws them
    // around its re-estimated transcript positions). The hulls are rebuilt from each cell's assigned
    // transcripts at their observed positions, so every counted transcript is drawn inside its cell.
    def valid_xr_viz_polygons = ["concave_hull", "convex_hull", "segmentation"]
    def xr_viz_polygons = "${params.xr_viz_polygons}".trim().toLowerCase()
    if (!(xr_viz_polygons in valid_xr_viz_polygons)) {
        error("Unknown --xr_viz_polygons '${params.xr_viz_polygons}'. Please choose one of: ${valid_xr_viz_polygons.join(', ')}.")
    }
    if (xr_transcript_assignment_methods) {
        log.info("${use_spatialdata_import ? 'SpatialData cell shapes' : 'Xenium Ranger --viz-polygons'} for ${xr_transcript_assignment_methods.join(', ')}: ${xr_viz_polygons == 'segmentation' ? "the segmentation tool's own polygons" : "${xr_viz_polygons.replace('_', ' ')}s of each cell's assigned transcripts"}.")
    }

    if (segtraq_metrics) {
        log.info("Will run SegTraq QC before resegmentation with metric(s): ${segtraq_metrics.join(', ')}.")
        SEGTRAQ_QC_BEFORE_RESEG(ch_checked_bundles, segmentation_methods_label, segtraq_metrics.join(','))
        ch_segtraq_before = channel.empty()
            .mix(SEGTRAQ_QC_BEFORE_RESEG.out.baseline_obs)
            .mix(SEGTRAQ_QC_BEFORE_RESEG.out.baseline_summary)
            .mix(SEGTRAQ_QC_BEFORE_RESEG.out.clustering_obs)
            .mix(SEGTRAQ_QC_BEFORE_RESEG.out.clustering_metrics)
            .mix(SEGTRAQ_QC_BEFORE_RESEG.out.region_similarity_obs)
            .mix(SEGTRAQ_QC_BEFORE_RESEG.out.volume_obs)
    }
    else {
        log.info("Skipping SegTraq QC before resegmentation because --segtraq_metrics is empty.")
    }
    if (run_multiqc) {
        log.info("Will run MultiQC before resegmentation.")
        MULTIQC_BEFORE_RESEG(ch_checked_bundles, segmentation_methods_label)
        ch_multiqc_before = channel.empty()
            .mix(MULTIQC_BEFORE_RESEG.out.report)
            .mix(MULTIQC_BEFORE_RESEG.out.data)
            .mix(MULTIQC_BEFORE_RESEG.out.plots)
    }
    else {
        log.info("Skipping MultiQC before resegmentation because --run_multiqc is false.")
    }

    RESEGMENTATION(ch_transcripts, ch_checked_bundles, ch_segmentation_methods, segmentation_methods)

    def ch_nuclei_segmentation = channel.empty()
    if (run_nuclei_resegmentation) {
        def ch_nuclei_segmentation_method = channel.value(nuclei_segmentation_method)
        NUCLEI_RESEGMENTATION(ch_transcripts, ch_checked_bundles, ch_nuclei_segmentation_method, [nuclei_segmentation_method])
        ch_nuclei_segmentation = NUCLEI_RESEGMENTATION.out.segmentation_result.map { meta, nuclei_file -> tuple(meta.sample_id ?: meta.id, file(nuclei_file, checkIfExists: true)) }
    }

    def ch_original_method_bundles = ch_segmentation_methods
        .combine(ch_bundles)
        .map { method, meta, bundle ->
            def method_slug = "${method}".trim().toLowerCase()
            def import_meta = meta + [id: "${meta.id}_${method_slug}", segmentation_method: method_slug]
            tuple(import_meta.id, import_meta, bundle)
        }

    def ch_cell_segmentation = RESEGMENTATION.out.segmentation_result
        .filter { meta, _seg_file -> meta.segmentation_method in xr_cells_methods }
        .map { meta, seg_file -> tuple(meta.id, seg_file) }

    def ch_transcript_assignment = RESEGMENTATION.out.transcript_assignment
        .filter { meta, _csv, _polygons -> meta.segmentation_method in xr_transcript_assignment_methods }
        .map { meta, csv, polygons -> tuple(meta.id, csv, polygons) }

    if (xr_viz_polygons != "segmentation") {
        def ch_hull_input = ch_original_method_bundles
            .join(ch_transcript_assignment, by: 0)
            .map { _key, meta, bundle, csv, _polygons -> tuple(meta, file(csv, checkIfExists: true), file("${bundle}/transcripts.parquet", checkIfExists: true)) }
        GEOJSON_TRANSCRIPTHULLS(ch_hull_input)
        ch_transcript_assignment = ch_transcript_assignment
            .join(GEOJSON_TRANSCRIPTHULLS.out.geojson.map { meta, hulls -> tuple(meta.id, hulls) }, by: 0)
            .map { key, csv, _polygons, hulls -> tuple(key, csv, hulls) }
    }

    def ch_resegmented_bundles = channel.empty()
    def ch_spatialdata = channel.empty()
    def ch_spatialdata_qc = channel.empty()
    if (use_spatialdata_import) {
        // Polygons (--cells imports): transcripts are assigned to the polygon that contains them. The builder
        // works in microns (the transcripts' space), so pixel-based polygons are scaled with experiment.xenium.
        def ch_sd_cells = ch_original_method_bundles
            .join(ch_cell_segmentation, by: 0)
            .map { _key, meta, bundle, seg_file ->
                def units = params.units ?: (meta.segmentation_method in micron_based_segmentation_methods ? "microns" : "pixels")
                tuple(meta + [method_label: meta.segmentation_method, sd_import: "cells"], bundle, seg_file, units)
            }
            .branch { _meta, _bundle, _seg_file, units ->
                pixels: units == "pixels"
                microns: true
            }
        GEOJSON_CELLS_PIXELSTOMICRONS(
            ch_sd_cells.pixels.map { meta, bundle, seg_file, _units ->
                tuple(meta + [xenium_bundle: bundle], seg_file, file("${bundle}/experiment.xenium", checkIfExists: true))
            }
        )
        def ch_sd_cells_microns = ch_sd_cells.microns
            .map { meta, bundle, seg_file, _units -> tuple(meta, bundle, seg_file) }
            .mix(
                GEOJSON_CELLS_PIXELSTOMICRONS.out.geojson.map { meta, geojson ->
                    tuple(meta.findAll { key, _value -> key != "xenium_bundle" }, meta.xenium_bundle, geojson)
                }
            )
            .map { meta, bundle, seg_file -> tuple(meta, file(bundle, checkIfExists: true), file(seg_file, checkIfExists: true), []) }

        // Transcript assignments: counts come from the tool's CSV; the shapes are the hulls of each cell's
        // transcripts (or the tool's own polygons with --xr_viz_polygons segmentation). Same ids/suffix as Xenium Ranger.
        def ch_sd_transcript_assignment = ch_original_method_bundles
            .join(ch_transcript_assignment, by: 0)
            .map { _key, meta, bundle, csv, polygons ->
                tuple(
                    meta + [
                        id: "${meta.id}${xr_ta_suffix}",
                        method_label: "${meta.segmentation_method}${xr_ta_suffix}",
                        sd_import: "transcript_assignment",
                    ],
                    file(bundle, checkIfExists: true),
                    file(polygons, checkIfExists: true),
                    file(csv, checkIfExists: true),
                )
            }

        // Nuclei are a segmentation of their own (their own shapes and table), so every import gets them, transcript
        // assignments included: --nuclei_segmentation_method's polygons, or else (passing []) the bundle's nuclei.
        def ch_sd_inputs = ch_sd_cells_microns.mix(ch_sd_transcript_assignment)
        if (run_nuclei_resegmentation) {
            def nuclei_units = nuclei_segmentation_method in pixel_based_nuclei_segmentation_methods ? "pixels" : "microns"
            ch_sd_inputs = ch_sd_inputs
                .map { meta, bundle, cells, assignments -> tuple(meta.sample_id ?: meta.id, meta, bundle, cells, assignments) }
                .combine(ch_nuclei_segmentation, by: 0)
                .map { _sample_id, meta, bundle, cells, assignments, nuclei -> tuple(meta, bundle, cells, assignments, nuclei, nuclei_units) }
        }
        else {
            ch_sd_inputs = ch_sd_inputs.map { meta, bundle, cells, assignments -> tuple(meta, bundle, cells, assignments, [], "microns") }
        }
        SPATIALDATA_FROMSEGMENTATION(ch_sd_inputs)
        ch_spatialdata = SPATIALDATA_FROMSEGMENTATION.out.zarr.join(SPATIALDATA_FROMSEGMENTATION.out.h5ad, by: 0)
        ch_spatialdata_qc = SPATIALDATA_FROMSEGMENTATION.out.qc
    }
    else {
        // Transcript assignments: no nuclei, no coordinate transform (Xenium Ranger ignores it in this mode),
        // and the proseg/segger/Baysor outputs are in transcript (micron) space.
        // method_label names the bundle in output paths, so that in "both" mode it does not collide with the --cells one.
        def ch_transcript_assignment_for_xenium_ranger = ch_original_method_bundles
            .join(ch_transcript_assignment, by: 0)
            .map { _key, meta, bundle, csv, polygons ->
                tuple(
                    meta + [
                        id: "${meta.id}${xr_ta_suffix}",
                        method_label: "${meta.segmentation_method}${xr_ta_suffix}",
                        xr_import: "transcript_assignment",
                    ],
                    file(bundle, checkIfExists: true),
                    file(csv, checkIfExists: true),
                    file(polygons, checkIfExists: true),
                    [],
                    [],
                    [],
                    "microns",
                )
            }

        def ch_for_xenium_ranger = ch_original_method_bundles
            .join(ch_cell_segmentation, by: 0)
            .map { _cell_key, meta, bundle, seg_file ->
                tuple(meta.sample_id ?: meta.id, meta, bundle, seg_file)
            }

        if (run_nuclei_resegmentation) {
            ch_for_xenium_ranger = ch_for_xenium_ranger
                .join(ch_nuclei_segmentation, by: 0)
                .map { _sample_id, meta, bundle, seg_file, nuclei_file ->
                    def cell_units = meta.segmentation_method in micron_based_segmentation_methods ? "microns" : "pixels"
                    def nuclei_units = nuclei_segmentation_method in pixel_based_nuclei_segmentation_methods ? "pixels" : "microns"
                    tuple(meta, bundle, nuclei_file, seg_file, cell_units, nuclei_units)
                }

            def ch_unit_branches = ch_for_xenium_ranger.branch { _meta, _bundle, _nuclei_file, _seg_file, cell_units, nuclei_units ->
                convert_nuclei: cell_units == "microns" && nuclei_units == "pixels"
                matching_units: !(cell_units == "microns" && nuclei_units == "pixels")
            }

            def ch_nuclei_pixels_to_microns_input = ch_unit_branches.convert_nuclei.map { meta, bundle, nuclei_file, seg_file, cell_units, _nuclei_units ->
                def converter_meta = meta + [
                    xenium_bundle: bundle,
                    cell_segmentation_file: seg_file,
                    cell_units: cell_units,
                ]
                tuple(converter_meta, nuclei_file, file("${bundle}/experiment.xenium", checkIfExists: true))
            }
            def ch_matching_units = ch_unit_branches.matching_units.map { meta, bundle, nuclei_file, seg_file, cell_units, nuclei_units ->
                if (cell_units != nuclei_units) {
                    error("Unsupported mixed segmentation units for ${meta.id}: cells are ${cell_units}, nuclei are ${nuclei_units}. Add a converter before Xenium Ranger import.")
                }
                tuple(meta, bundle, nuclei_file, seg_file, cell_units)
            }

            GEOJSON_PIXELSTOMICRONS(ch_nuclei_pixels_to_microns_input)
            def ch_converted_units = GEOJSON_PIXELSTOMICRONS.out.geojson.map { meta, nuclei_file ->
                def import_meta = meta.findAll { key, _value -> !(key in ["xenium_bundle", "cell_segmentation_file", "cell_units"]) }
                tuple(import_meta, meta.xenium_bundle, nuclei_file, meta.cell_segmentation_file, meta.cell_units)
            }
            ch_for_xenium_ranger = ch_matching_units.mix(ch_converted_units)
        }
        else {
            ch_for_xenium_ranger = ch_for_xenium_ranger.map { _sample_id, meta, bundle, seg_file ->
                def cell_units = meta.segmentation_method in micron_based_segmentation_methods ? "microns" : "pixels"
                def bundle_cells_zarr = file("${bundle}/cells.zarr.zip")
                if (!bundle_cells_zarr.exists()) {
                    log.warn("cells.zarr.zip not found in bundle '${bundle}' for sample '${meta.id}'; running without a nuclei file.")
                }
                tuple(meta, bundle, bundle_cells_zarr.exists() ? bundle_cells_zarr : [], seg_file, cell_units)
            }
        }

        ch_for_xenium_ranger = ch_for_xenium_ranger.map { meta, bundle, nuclei_file, seg_file, units ->
            tuple(
                meta + [method_label: meta.segmentation_method, xr_import: "cells"],
                file(bundle, checkIfExists: true),
                params.transcript_assignment,
                params.viz_polygons,
                nuclei_file,
                file(seg_file, checkIfExists: true),
                params.coordinate_transform,
                params.units ?: units,
            )
        }
        XENIUMRANGER_IMPORT_SEGMENTATION(ch_for_xenium_ranger.mix(ch_transcript_assignment_for_xenium_ranger))
        ch_resegmented_bundles = XENIUMRANGER_IMPORT_SEGMENTATION.out.outs
    }

    // With --import_method spatialdata, SegTraQ reads the SpatialData zarr (same layout as spatialdata-io's
    // Xenium reader), and MultiQC reads the Xenium Ranger-named QC files SPATIALDATA_FROMSEGMENTATION writes.
    if (segtraq_metrics) {
        log.info("Will run SegTraq QC after resegmentation with metric(s): ${segtraq_metrics.join(', ')}.")
        SEGTRAQ_QC_AFTER_RESEG(
            use_spatialdata_import ? ch_spatialdata.map { meta, zarr, _h5ad -> tuple(meta, zarr) } : ch_resegmented_bundles,
            segtraq_metrics.join(','),
        )
        ch_segtraq_after = channel.empty()
            .mix(SEGTRAQ_QC_AFTER_RESEG.out.baseline_obs)
            .mix(SEGTRAQ_QC_AFTER_RESEG.out.baseline_summary)
            .mix(SEGTRAQ_QC_AFTER_RESEG.out.clustering_obs)
            .mix(SEGTRAQ_QC_AFTER_RESEG.out.clustering_metrics)
            .mix(SEGTRAQ_QC_AFTER_RESEG.out.region_similarity_obs)
            .mix(SEGTRAQ_QC_AFTER_RESEG.out.volume_obs)
    }
    else {
        log.info("Skipping SegTraq QC after resegmentation because --segtraq_metrics is empty.")
    }
    if (run_multiqc) {
        log.info("Will run MultiQC after resegmentation.")
        MULTIQC_AFTER_RESEG(use_spatialdata_import ? ch_spatialdata_qc : ch_resegmented_bundles)
        ch_multiqc_after = channel.empty()
            .mix(MULTIQC_AFTER_RESEG.out.report)
            .mix(MULTIQC_AFTER_RESEG.out.data)
            .mix(MULTIQC_AFTER_RESEG.out.plots)
    }
    else {
        log.info("Skipping MultiQC after resegmentation because --run_multiqc is false.")
    }

    if (run_tangram || run_dotpy) {
        def allowed_save_formats = ['h5ad', 'spatialdata', 'both']
        if (run_tangram && !allowed_save_formats.contains(params.save_format ?: 'h5ad')) {
            error("Invalid --save_format='${params.save_format}'. Use: ${allowed_save_formats.join(', ')}")
        }
        // With --import_method spatialdata, Tangram and DOTPY read the SpatialData table (h5ad) instead of a bundle.
        def ch_spatial_inputs = use_spatialdata_import
            ? ch_spatialdata.map { meta, _zarr, h5ad -> tuple(meta, h5ad) }
            : ch_resegmented_bundles.map { meta, bundle -> tuple(meta + [bundle_abs_path: bundle.toString()], bundle) }
        def ch_ref_branches = ch_spatial_inputs
            .branch { meta, _bundle ->
                with_ref: meta.ref_h5ad
                without_ref: true
            }
        ch_ref_branches.without_ref.subscribe { meta, _bundle ->
            log.info("Skipping Tangram/DOTPY for sample '${meta.id}': no --ref_h5ad was provided globally or in the samplesheet's ref_h5ad column.")
        }
        def ch_ref_bundles = ch_ref_branches.with_ref.map { meta, bundle ->
            tuple(meta + [ref_h5ad: file(meta.ref_h5ad, checkIfExists: true).toString()], bundle)
        }
        if (run_tangram) {
            log.info("Will run Tangram because --run_tangram is true.")
            TANGRAM_RUN(ch_ref_bundles, use_spatialdata_import)
            ch_tangram = channel.empty()
                .mix(TANGRAM_RUN.out.mapped)
                .mix(TANGRAM_RUN.out.geneproj)
                .mix(TANGRAM_RUN.out.spatial_ct)
                .mix(TANGRAM_RUN.out.figures)
                .mix(TANGRAM_RUN.out.tangram_log)
            ch_tangram_integrated = TANGRAM_RUN.out.integrated
            ch_tangram_h5ad = TANGRAM_RUN.out.h5ad
        }
        else {
            log.info("Skipping Tangram because --run_tangram is false.")
        }
        if (run_dotpy) {
            log.info("Will run DOTPY because --run_dotpy is true.")
            DOTPY_RUN(ch_ref_bundles, use_spatialdata_import)
            ch_dotpy = DOTPY_RUN.out.weights.mix(DOTPY_RUN.out.annotations)
            ch_dotpy_h5ad = DOTPY_RUN.out.h5ad
        }
        else {
            log.info("Skipping DOTPY because --run_dotpy is false.")
        }
    }
    else {
        log.info("Skipping Tangram and DOTPY because --run_tangram and --run_dotpy are both false.")
    }

    if (run_terra || export_spatialdata || run_nichecompass) {
        def ch_exported_h5ad = channel.empty()
        if (use_spatialdata_import) {
            // The SpatialData objects already exist; use their tables.
            ch_exported_h5ad = ch_spatialdata.map { meta, _zarr, h5ad -> tuple(meta, h5ad) }
        }
        else {
            def ch_resegmented_bundles_to_h5ad = ch_resegmented_bundles.map { meta, bundle -> tuple(meta, bundle, export_spatialdata) }
            SPATIALDATA_XENIUMBUNDLE(ch_resegmented_bundles_to_h5ad)
            ch_exported_h5ad = SPATIALDATA_XENIUMBUNDLE.out.h5ad
        }
        if (run_terra) {
            log.info("Will run TERRA because --run_terra is true.")
            SPATIAL_TERRA(ch_exported_h5ad)
            ch_terra = SPATIAL_TERRA.out.processed_anndata.mix(SPATIAL_TERRA.out.tokenized_data)
        }
        else {
            log.info("Skipping TERRA because --run_terra is false.")
        }
        if (run_nichecompass) {
            def missing_nichecompass_params = ["cell_type_key", "sample_key", "counts_key", "spatial_key"].findAll { key -> !params[key] }
            if (missing_nichecompass_params) {
                error("Missing NicheCompass parameter(s): --${missing_nichecompass_params.join(', --')}. Required when --run_nichecompass true.")
            }
            def ch_nichecompass_input = ch_exported_h5ad.map { meta, h5ad ->
                tuple(
                    meta,
                    h5ad,
                    params.cell_type_key,
                    params.sample_key,
                    params.counts_key,
                    params.spatial_key,
                )
            }
            NICHECOMPASS(ch_nichecompass_input)
            ch_nichecompass = NICHECOMPASS.out.nichecompass_dir.mix(NICHECOMPASS.out.notebook)
        }
    }
    else {
        log.info("Skipping SPATIALDATA_XENIUMBUNDLE, TERRA, and NICHECOMPASS because --run_terra, --export_spatialdata, and --run_nichecompass are false.")
    }

    // Only one copy of the bundle-derived h5ad is published (Tangram and DOTPY build identical ones)
    def ch_bundle_h5ad = run_tangram ? ch_tangram_h5ad : ch_dotpy_h5ad

    emit:
    palom               = ch_palom // channel: [ val(meta), path(aligned_moving_image) ]
    segmentation        = RESEGMENTATION.out.segmentation_result // channel: [ val(meta), path(geojson) ]
    proseg_sd_zarr      = RESEGMENTATION.out.proseg_sd_zarr // channel: [ val(meta), path(*-output.zarr) ]
    nuclei_segmentation = run_nuclei_resegmentation ? NUCLEI_RESEGMENTATION.out.segmentation_result : channel.empty() // channel: [ val(meta), path(geojson) ]
    bundles             = ch_resegmented_bundles.map { meta, bundle ->
        [sample: meta.sample_id ?: meta.id, method: methodOf(meta), xr_import: meta.xr_import, nuclei_method: meta.xr_import == "transcript_assignment" ? "none" : nuclei_segmentation_method, bundle: bundle]
    } // channel: [ sample, method, xr_import, nuclei_method, bundle ]
    spatialdata         = ch_spatialdata.map { meta, zarr, h5ad ->
        [sample: meta.sample_id ?: meta.id, method: methodOf(meta), sd_import: meta.sd_import, zarr: zarr, h5ad: h5ad]
    } // channel: [ sample, method, sd_import, zarr, h5ad ] (--import_method spatialdata)
    segtraq_before      = ch_segtraq_before // channel: [ val(meta), path ]
    multiqc_before      = ch_multiqc_before // channel: [ val(meta), path ]
    segtraq_after       = ch_segtraq_after // channel: [ val(meta), path ]
    multiqc_after       = ch_multiqc_after // channel: [ val(meta), path ]
    tangram             = ch_tangram // channel: [ val(meta), path ]
    tangram_integrated  = ch_tangram_integrated // channel: [ val(meta), path ]
    bundle_h5ad         = ch_bundle_h5ad // channel: [ val(meta), path(<sample>.h5ad) ]
    dotpy               = ch_dotpy // channel: [ val(meta), path ]
    terra               = ch_terra // channel: [ val(meta), path ]
    nichecompass        = ch_nichecompass // channel: [ val(meta), path ]
}

workflow RUN_INTEGRATE_ANALYSIS_OMERO {

    main:
    // Uses single-sample params expected by INTEGRATE_ANALYSIS_OMERO:
    // --xenium_bundle (required)
    // --sample_name (optional)
    // --omero_image_id (optional)
    // --analysis_files (optional, csv/h5ad; comma-separated or repeated)
    // --output_type (h5ad|spatialdata)
    // --out_dir (results)

    INTEGRATE_ANALYSIS_OMERO()

    emit:
    integrated = INTEGRATE_ANALYSIS_OMERO.out.integrated // channel: [ val(meta), path ]
}

workflow RUN_TANGRAM {

    main:
    if (!params.bundle) {
        error("Please provide --bundle /path/to/xenium_bundle_dir")
    }
    if (!params.ref_h5ad) {
        error("Please provide --ref_h5ad /path/to/reference.h5ad")
    }

    def allowed = ['h5ad', 'spatialdata', 'both']
    if (!allowed.contains(params.save_format ?: 'h5ad')) {
        error("Invalid --save_format='${params.save_format}'. Use: ${allowed.join(', ')}")
    }

    def ref_file = file(params.ref_h5ad, checkIfExists: true)

    def ch_bundles = channel.fromPath(params.bundle, type: 'dir')
        .map { dir ->
            def abs_path = dir.toAbsolutePath()
            tuple([id: dir.getBaseName(), bundle_abs_path: abs_path.toString(), ref_h5ad: ref_file.toString()], dir)
        }

    TANGRAM_RUN(ch_bundles, false)

    emit:
    mapped      = TANGRAM_RUN.out.mapped // channel: [ val(meta), path ]
    geneproj    = TANGRAM_RUN.out.geneproj // channel: [ val(meta), path ]
    spatial_ct  = TANGRAM_RUN.out.spatial_ct // channel: [ val(meta), path ]
    figures     = TANGRAM_RUN.out.figures // channel: [ val(meta), path ]
    tangram_log = TANGRAM_RUN.out.tangram_log // channel: [ val(meta), path ]
    integrated  = TANGRAM_RUN.out.integrated // channel: [ val(meta), path ]
    h5ad        = TANGRAM_RUN.out.h5ad // channel: [ val(meta), path ]
}

workflow RUN_PALOM {

    main:
    image_list = channel.from(
            file(params.manifest, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep ? params.manifest_sep : ",")
        )
        .map { line ->
            if (line.containsKey('HE') && line.HE) {
                def xenium_exp = file(line.xenium_exp, checkIfExists: true)
                return [
                    ["id": line.id ?: xenium_exp.getBaseName()],
                    file("${xenium_exp}/${params.default_image_file_path}", checkIfExists: true),
                    file(line.HE, checkIfExists: true),
                ]
            }
            [
                ["id": line.id],
                file(line.ref_image, checkIfExists: true),
                file(line.moving_image, checkIfExists: true),
            ]
        }
    SPATIAL_SCRAFTPALOM(image_list)

    emit:
    aligned_moving_image = SPATIAL_SCRAFTPALOM.out.aligned_moving_image // channel: [ val(meta), path ]
}

workflow RUN_NICHECOMPASS {

    main:
    def file_list = channel.from(
            file(params.manifest, checkIfExists: true).splitCsv(header: true)
        )
        .map { line ->
            [
                ["id": line.id],
                file(line.anndatas, checkIfExists: true, type: 'any'),
                params.cell_type_key,
                params.sample_key,
                params.counts_key,
                params.spatial_key,
            ]
        }
    NICHECOMPASS(file_list)

    emit:
    nichecompass_dir = NICHECOMPASS.out.nichecompass_dir // channel: [ val(meta), path ]
    notebook         = NICHECOMPASS.out.notebook // channel: [ val(meta), path ]
}

workflow RUN_TERRA {

    main:
    def anndata_list = channel.from(
            file(params.manifest, checkIfExists: true).splitCsv(header: true)
        )
        .map { line ->
            [
                ["id": line.id],
                file(line.anndata, checkIfExists: true),
            ]
        }
    SPATIAL_TERRA(anndata_list)

    emit:
    processed_anndata = SPATIAL_TERRA.out.processed_anndata // channel: [ val(meta), path ]
    tokenized_data    = SPATIAL_TERRA.out.tokenized_data // channel: [ val(meta), path ]
}

workflow RUN_SEGGER_PREDICT {

    main:
    def ch_bundles = channel.from(file(params.manifest, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep ? params.manifest_sep : ","))
        .map { line ->
            def xenium_exp = file(line.xenium_exp, checkIfExists: true)
            [
                ["id": xenium_exp.getBaseName()],
                xenium_exp,
            ]
        }
    SEGGER_PREDICT(ch_bundles)

    emit:
    segmentation = SEGGER_PREDICT.out.segmentation // channel: [ val(meta), path ]
    export_dir   = SEGGER_PREDICT.out.export_dir // channel: [ val(meta), path ]
    geojson      = SEGGER_PREDICT.out.geojson // channel: [ val(meta), path ]
}

workflow RUN_DOTPY {

    main:
    if (!params.manifest) {
        error("Please provide a samplesheet with --input <samplesheet.csv>")
    }

    ch_input = channel.fromPath(params.manifest, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            tuple(
                [id: row.sample],
                file(row.sc_adata, checkIfExists: true),
                file(row.sp_adata, checkIfExists: true),
            )
        }

    DOTPY(ch_input)

    emit:
    weights     = DOTPY.out.weights // channel: [ val(meta), path ]
    annotations = DOTPY.out.annotations // channel: [ val(meta), path ]
}

// Helpers for building publish paths from the sample meta map
def sampleOf(meta) {
    return meta.sample_id ?: meta.id
}

// Method name used in output paths. After Xenium Ranger import this is method_label, which carries a "_ta"
// suffix for transcript-assignment bundles in --xr_import_mode both; before it, the segmentation method.
def methodOf(meta) {
    return meta.method_label ?: meta.segmentation_method
}

// "<method>/<sample>" when the meta carries a segmentation method, otherwise just "<sample>"
def methodSampleDir(meta) {
    return methodOf(meta) ? "${methodOf(meta)}/${sampleOf(meta)}" : "${sampleOf(meta)}"
}
