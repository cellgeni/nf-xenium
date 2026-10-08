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
include { SPATIALDATA_XENIUMBUNDLE                } from './modules/local/spatialdata/xeniumbundle/main.nf'
include { SEGTRAQ_QC_BEFORE_RESEG ; SEGTRAQ_QC_AFTER_RESEG ; MULTIQC_BEFORE_RESEG ; MULTIQC_AFTER_RESEG } from './workflows/qc.nf'
include { MIRRORXENIUM                            } from './modules/local/mirrorxenium/main'
include { XENIUM_BUNDLE_INPUTS                    } from './workflows/xenium_bundle_inputs.nf'
include { DOTPY                                   } from './modules/local/dotpy/main.nf'

workflow {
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
    def micron_based_segmentation_methods = ["proseg", "segger"]
    def pixel_based_nuclei_segmentation_methods = ["cellpose", "stardist", "instanseg"]

    if (segtraq_metrics) {
        log.info("Will run SegTraq QC before resegmentation with metric(s): ${segtraq_metrics.join(', ')}.")
        SEGTRAQ_QC_BEFORE_RESEG(ch_checked_bundles, segmentation_methods_label, segtraq_metrics.join(','))
    }
    else {
        log.info("Skipping SegTraq QC before resegmentation because --segtraq_metrics is empty.")
    }
    if (run_multiqc) {
        log.info("Will run MultiQC before resegmentation.")
        MULTIQC_BEFORE_RESEG(ch_checked_bundles, segmentation_methods_label)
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

    def ch_cell_segmentation = RESEGMENTATION.out.segmentation_result.map { meta, seg_file ->
        tuple(meta.id, seg_file)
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
                _xenium_bundle: bundle,
                _cell_segmentation_file: seg_file,
                _cell_units: cell_units,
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

    if (segtraq_metrics) {
        log.info("Will run SegTraq QC after resegmentation with metric(s): ${segtraq_metrics.join(', ')}.")
        SEGTRAQ_QC_AFTER_RESEG(ch_resegmented_bundles, segtraq_metrics.join(','))
    }
    else {
        log.info("Skipping SegTraq QC after resegmentation because --segtraq_metrics is empty.")
    }
    if (run_multiqc) {
        log.info("Will run MultiQC after resegmentation.")
        MULTIQC_AFTER_RESEG(ch_resegmented_bundles)
    }
    else {
        log.info("Skipping MultiQC after resegmentation because --run_multiqc is false.")
    }

    if (run_tangram || run_dotpy) {
        def allowed_save_formats = ['h5ad', 'spatialdata', 'both']
        if (run_tangram && !allowed_save_formats.contains(params.save_format ?: 'h5ad')) {
            error("Invalid --save_format='${params.save_format}'. Use: ${allowed_save_formats.join(', ')}")
        }
        def ch_ref_branches = ch_resegmented_bundles
            .map { meta, bundle -> tuple(meta + [bundle_abs_path: bundle.toString()], bundle) }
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
            TANGRAM_RUN(ch_ref_bundles)
        }
        else {
            log.info("Skipping Tangram because --run_tangram is false.")
        }
        if (run_dotpy) {
            log.info("Will run DOTPY because --run_dotpy is true.")
            DOTPY_RUN(ch_ref_bundles)
        }
        else {
            log.info("Skipping DOTPY because --run_dotpy is false.")
        }
    }
    else {
        log.info("Skipping Tangram and DOTPY because --run_tangram and --run_dotpy are both false.")
    }

    if (run_terra || export_spatialdata || run_nichecompass) {
        def ch_resegmented_bundles_to_h5ad = ch_resegmented_bundles.map { meta, bundle -> tuple(meta, bundle, export_spatialdata) }
        SPATIALDATA_XENIUMBUNDLE(ch_resegmented_bundles_to_h5ad)
        def ch_exported_h5ad = SPATIALDATA_XENIUMBUNDLE.out.h5ad
        if (run_terra) {
            log.info("Will run TERRA because --run_terra is true.")
            SPATIAL_TERRA(ch_exported_h5ad)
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
        }
    }
    else {
        log.info("Skipping SPATIALDATA_XENIUMBUNDLE, TERRA, and NICHECOMPASS because --run_terra, --export_spatialdata, and --run_nichecompass are false.")
    }
}

workflow RUN_INTEGRATE_ANALYSIS_OMERO {
    // Uses single-sample params expected by INTEGRATE_ANALYSIS_OMERO:
    // --xenium_bundle (required)
    // --sample_name (optional)
    // --omero_image_id (optional)
    // --analysis_files (optional, csv/h5ad; comma-separated or repeated)
    // --output_type (h5ad|spatialdata)
    // --out_dir (results)

    INTEGRATE_ANALYSIS_OMERO()
}

workflow RUN_TANGRAM {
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

    TANGRAM_RUN(ch_bundles)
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
    SPATIAL_TERRA(anndata_list)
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

workflow RUN_DOTPY {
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
}
