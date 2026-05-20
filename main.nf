include { RESEGMENT2BUNDLE } from './workflows/main.nf'
include { NICHECOMPASS } from './subworkflows/sanger-cellgeni/nichecompass/main'
include { TERRA } from './subworkflows/sanger-cellgeni/terra/main'
include { SPATIAL_SCRAFTPALOM } from './modules/sanger-cellgeni/spatial/scraftpalom/main'
include { INTEGRATE_ANALYSIS_OMERO } from './workflows/main.nf'
include { SEGGER_PREDICT } from './subworkflows/sanger-cellgeni/segger_predict/main'
include { TANGRAM } from './workflows/tangram.nf'
include { MULTIQC as MULTIQC_INPUT_BUNDLES } from './modules/nf-core/multiqc/main'
include { MULTIQC as MULTIQC_AFTER_XR } from './modules/nf-core/multiqc/main'
include { SEGTRAQ_QC as SEGTRAQ_QC_BEFORE } from './subworkflows/sanger-cellgeni/segtraq_qc/main'
include { SEGTRAQ_QC as SEGTRAQ_QC_AFTER } from './subworkflows/sanger-cellgeni/segtraq_qc/main'
include { SPATIALDATA_EXPORT as SPATIALDATA_EXPORT_BEFORE ; SPATIALDATA_EXPORT as SPATIALDATA_EXPORT_AFTER } from './modules/sanger-cellgeni/spatialdata/export/main'
include { MIRRORXENIUM } from './modules/local/mirrorxenium/main'


workflow {
    def ch_bundles = channel.from(file(params.manifest, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep))
        .map { line ->
            def xenium_exp = file(line.xenium_exp, checkIfExists: true)
            [
                ["id": xenium_exp.getBaseName()],
                xenium_exp,
            ]
        }
    if (params.localmirror) {
        MIRRORXENIUM(ch_bundles)
        ch_checked_bundles = MIRRORXENIUM.out.mirrored
    }
    else {
        ch_checked_bundles = ch_bundles
    }


    def ch_transcripts = ch_checked_bundles.map { meta, bundle ->
        [
            ["id": meta.id],
            file("${bundle}/${params.default_transcript_file_name}", checkIfExists: true),
        ]
    }
    if (params.run_qc) {
        log.info("Running QC steps before and after resegmentation.")
        MULTIQC_INPUT_BUNDLES(
            ch_checked_bundles.map { _meta, bundle -> bundle }.collect().map { files -> tuple([id: 'multiqc_input_bundles'], files, [], [], [], []) }
        )
        SPATIALDATA_EXPORT_BEFORE(ch_checked_bundles)
        SEGTRAQ_QC_BEFORE(SPATIALDATA_EXPORT_BEFORE.out.zarr)
    }

    RESEGMENT2BUNDLE(ch_transcripts, ch_checked_bundles)
    def run_spatialdata_export_after = params.run_qc || !params.segmentation_only || params.export_spatialdata
    if (run_spatialdata_export_after) {
        SPATIALDATA_EXPORT_AFTER(RESEGMENT2BUNDLE.out.resegmented_bundles)
    }
    else {
        log.info("Skipping SPATIALDATA_EXPORT_AFTER because it is not required by QC, TERRA, or --export_spatialdata.")
    }

    if (params.run_qc) {
        MULTIQC_AFTER_XR(
            RESEGMENT2BUNDLE.out.resegmented_bundles.map { _meta, out -> out }.collect().map { files -> tuple([id: 'multiqc_after_xr'], files, [], [], [], []) }
        )
        SEGTRAQ_QC_AFTER(SPATIALDATA_EXPORT_AFTER.out.zarr)
    }

    if (!params.segmentation_only) {
        TERRA(SPATIALDATA_EXPORT_AFTER.out.anndata_zarr)
    }
    else {
        log.info("Skipping TERRA because --segmentation_only is set.")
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
    def image_list = channel.from(
            file(params.manifest, checkIfExists: true).splitCsv(header: true)
        )
        .map { line ->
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
