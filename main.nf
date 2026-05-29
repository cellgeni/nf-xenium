include { RESEGMENTATION ; RESEGMENTATION as NUCLEI_RESEGMENTATION } from './workflows/main.nf'
include { NICHECOMPASS } from './subworkflows/sanger-cellgeni/nichecompass/main'
include { SPATIAL_TERRA } from './modules/sanger-cellgeni/spatial/terra/main'
include { SPATIAL_SCRAFTPALOM } from './modules/sanger-cellgeni/spatial/scraftpalom/main'
include { INTEGRATE_ANALYSIS_OMERO } from './workflows/main.nf'
include { SEGGER_PREDICT } from './subworkflows/sanger-cellgeni/segger_predict/main'
include { TANGRAM } from './workflows/tangram.nf'
include { XENIUMRANGER_IMPORT_SEGMENTATION } from './modules/nf-core/xeniumranger/import-segmentation/main.nf'
include { GEOJSON_PIXELSTOMICRONS } from './modules/local/geojson/pixelstomicrons/main.nf'
include { SPATIALDATA_XENIUMBUNDLE } from './modules/local/spatialdata/xeniumbundle/main.nf'
include { QC_BEFORE_RESEG ; QC_AFTER_RESEG } from './workflows/qc.nf'
include { MIRRORXENIUM } from './modules/local/mirrorxenium/main'

params.segmentation_methods = params.containsKey('segmentation_methods') && params.segmentation_methods ? params.segmentation_methods : (params.containsKey('segmentation_method') && params.segmentation_method ? params.segmentation_method : "proseg")
params.nuclei_segmentation_method = params.nuclei_segmentation_method ? params.nuclei_segmentation_method : "none"


workflow {
    def segmentation_only = params.segmentation_only instanceof Boolean
        ? params.segmentation_only
        : params.segmentation_only.toString().trim().toLowerCase() in ["true", "1", "yes", "y"]
    def export_spatialdata = params.export_spatialdata instanceof Boolean
        ? params.export_spatialdata
        : params.export_spatialdata.toString().trim().toLowerCase() in ["true", "1", "yes", "y"]
    def run_nichecompass = params.run_nichecompass instanceof Boolean
        ? params.run_nichecompass
        : params.run_nichecompass.toString().trim().toLowerCase() in ["true", "1", "yes", "y"]

    def ch_bundles = channel.from(file(params.manifest, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep))
        .map { line ->
            def xenium_exp = file(line.xenium_exp, checkIfExists: true)
            def he_image = line.containsKey('HE') && line.HE ? line.HE.toString().trim() : null
            [
                ["id": xenium_exp.getBaseName(), "sample_id": xenium_exp.getBaseName(), "he_image": he_image],
                xenium_exp,
            ]
        }
    if (params.mirror) {
        MIRRORXENIUM(ch_bundles)
        ch_checked_bundles = MIRRORXENIUM.out.mirrored
    }
    else {
        ch_checked_bundles = ch_bundles
    }

    def ch_he_images = ch_checked_bundles
        .filter { meta, bundle -> meta.he_image }
        .map { meta, bundle ->
            tuple(
                meta,
                file("${bundle}/${params.default_image_file_path}", checkIfExists: true),
                file(meta.he_image, checkIfExists: true),
            )
        }
    SPATIAL_SCRAFTPALOM(ch_he_images)

    def ch_transcripts = ch_checked_bundles.map { meta, bundle ->
        [
            meta,
            file("${bundle}/${params.default_transcript_file_name}", checkIfExists: true),
        ]
    }

    def valid_segmentation_methods = ["segger", "proseg", "baysor_segfree", "cellpose", "stardist", "instanseg", "baysor_run"]
    def segmentation_methods = params.segmentation_methods instanceof List
        ? params.segmentation_methods
        : "${params.segmentation_methods}".split(',')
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
    def nuclei_segmentation_method = params.nuclei_segmentation_method.toString().trim().toLowerCase()
    if (!(nuclei_segmentation_method in valid_nuclei_segmentation_methods)) {
        error("Nuclei segmentation method '${nuclei_segmentation_method}' not recognised. Please choose one of: ${valid_nuclei_segmentation_methods.join(', ')}.")
    }
    params.nuclei_segmentation_method = nuclei_segmentation_method
    def segmentation_methods_label = segmentation_methods.join('_')
    def ch_segmentation_methods = channel.fromList(segmentation_methods)
    def run_nuclei_resegmentation = nuclei_segmentation_method != "none"
    def micron_based_segmentation_methods = ["proseg", "segger"]
    def pixel_based_nuclei_segmentation_methods = ["cellpose", "stardist", "instanseg"]

    if (params.run_qc) {
        log.info("Running QC steps before and after resegmentation.")
        QC_BEFORE_RESEG(ch_checked_bundles, segmentation_methods_label)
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
            tuple(meta + [id: "${meta.id}_${method_slug}", segmentation_method: method_slug], bundle)
        }

    def ch_for_xenium_ranger = ch_original_method_bundles
        .combine(RESEGMENTATION.out.segmentation_result, by: 0)
        .map { meta, bundle, seg_file ->
            tuple(meta.sample_id ?: meta.id, meta, bundle, seg_file)
        }

    if (run_nuclei_resegmentation) {
        ch_for_xenium_ranger = ch_for_xenium_ranger
            .combine(ch_nuclei_segmentation, by: 0)
            .map { sample_id, meta, bundle, seg_file, nuclei_file ->
                def cell_units = meta.segmentation_method in micron_based_segmentation_methods ? "microns" : "pixels"
                def nuclei_units = nuclei_segmentation_method in pixel_based_nuclei_segmentation_methods ? "pixels" : "microns"
                tuple(meta, bundle, nuclei_file, seg_file, cell_units, nuclei_units)
            }

        def ch_nuclei_pixels_to_microns_input = ch_for_xenium_ranger
            .filter { meta, bundle, nuclei_file, seg_file, cell_units, nuclei_units -> cell_units == "microns" && nuclei_units == "pixels" }
            .map { meta, bundle, nuclei_file, seg_file, cell_units, nuclei_units ->
                tuple(meta, nuclei_file, file("${bundle}/experiment.xenium", checkIfExists: true))
            }
        def ch_nuclei_pixels_to_microns_context = ch_for_xenium_ranger
            .filter { meta, bundle, nuclei_file, seg_file, cell_units, nuclei_units -> cell_units == "microns" && nuclei_units == "pixels" }
            .map { meta, bundle, nuclei_file, seg_file, cell_units, nuclei_units ->
                tuple(meta.id, meta, bundle, seg_file, cell_units)
            }
        def ch_matching_units = ch_for_xenium_ranger
            .filter { meta, bundle, nuclei_file, seg_file, cell_units, nuclei_units -> !(cell_units == "microns" && nuclei_units == "pixels") }
            .map { meta, bundle, nuclei_file, seg_file, cell_units, nuclei_units ->
                if (cell_units != nuclei_units) {
                    error("Unsupported mixed segmentation units for ${meta.id}: cells are ${cell_units}, nuclei are ${nuclei_units}. Add a converter before Xenium Ranger import.")
                }
                tuple(meta, bundle, nuclei_file, seg_file, cell_units)
            }

        GEOJSON_PIXELSTOMICRONS(ch_nuclei_pixels_to_microns_input)
        def ch_scaled_nuclei = GEOJSON_PIXELSTOMICRONS.out.geojson.map { meta, nuclei_file -> tuple(meta.id, nuclei_file) }
        def ch_converted_units = ch_nuclei_pixels_to_microns_context
            .combine(ch_scaled_nuclei, by: 0)
            .map { id, meta, bundle, seg_file, cell_units, nuclei_file ->
                tuple(meta, bundle, nuclei_file, seg_file, cell_units)
            }
        ch_for_xenium_ranger = ch_matching_units.mix(ch_converted_units)
    }
    else {
        ch_for_xenium_ranger = ch_for_xenium_ranger.map { sample_id, meta, bundle, seg_file ->
            def cell_units = meta.segmentation_method in micron_based_segmentation_methods ? "microns" : "pixels"
            tuple(meta, bundle, [], seg_file, cell_units)
        }
    }

    ch_for_xenium_ranger = ch_for_xenium_ranger.map { meta, bundle, nuclei_file, seg_file, units ->
        tuple(
            meta,
            file(bundle, checkIfExists: true),
            params.transcript_assignment,
            params.viz_polygons,
            nuclei_file,
            file(seg_file, checkIfExists: true),
            params.coordinate_transform,
            params.units ?: units,
        )
    }
    XENIUMRANGER_IMPORT_SEGMENTATION(ch_for_xenium_ranger)
    def ch_resegmented_bundles = XENIUMRANGER_IMPORT_SEGMENTATION.out.outs

    if (params.run_qc) {
        QC_AFTER_RESEG(ch_resegmented_bundles)
    }

    if (!segmentation_only || export_spatialdata || run_nichecompass) {
        def ch_resegmented_bundles_to_h5ad = ch_resegmented_bundles.map { meta, bundle -> tuple(meta, bundle, export_spatialdata) }
        SPATIALDATA_XENIUMBUNDLE(ch_resegmented_bundles_to_h5ad)
        def ch_exported_h5ad = SPATIALDATA_XENIUMBUNDLE.out.h5ad
        if (!segmentation_only) {
            SPATIAL_TERRA(ch_exported_h5ad)
        }
        else {
            log.info("Skipping TERRA because --segmentation_only is set.")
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
        }
    }
    else {
        log.info("Skipping SPATIALDATA_XENIUMBUNDLE, TERRA, and NICHECOMPASS because --segmentation_only is set and --export_spatialdata/--run_nichecompass are false.")
    }
}

workflow RUN_INTEGRATE_ANALYSIS_OMERO {
    // Uses single-sample params expected by INTEGRATE_ANALYSIS_OMERO:
    // --xenium_bundle (required)
    // --sample_name (optional)
    // --omero_image_id (optional)
    // --analysis_files (optional, csv/h5ad; comma-separated or repeated)
    // --output_type (h5ad|spatialdata)
    // --outdir (results)

    INTEGRATE_ANALYSIS_OMERO()
}

workflow RUN_TANGRAM {
    TANGRAM()
}

workflow RUN_PALOM {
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
}

workflow RUN_NICHECOMPASS {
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
}

workflow RUN_TERRA {
    def anndata_list = channel.from(
            file(params.manifest, checkIfExists: true).splitCsv(header: true)
        )
        .map { line ->
            [
                ["id": line.id],
                file(line.anndata, checkIfExists: true),
            ]
        }
    TERRA(anndata_list)
}

workflow RUN_SEGGER_PREDICT {
    def ch_bundles = channel.from(file(params.manifest, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep ? params.manifest_sep : ","))
        .map { line ->
            def xenium_exp = file(line.xenium_exp, checkIfExists: true)
            [
                ["id": xenium_exp.getBaseName()],
                xenium_exp,
            ]
        }
    SEGGER_PREDICT(ch_bundles)
}
