include { DEFAULT_WORKFLOW } from './workflows/main.nf'
include { NICHECOMPASS } from './subworkflows/sanger-cellgeni/nichecompass/main'
include { TERRA } from './subworkflows/sanger-cellgeni/terra/main'
include { SPATIAL_SCRAFTPALOM } from './modules/sanger-cellgeni/spatial/scraftpalom/main'
include { INTEGRATE_ANALYSIS_OMERO } from './workflows/main.nf'
include { SEGGER_PREDICT } from './subworkflows/sanger-cellgeni/segger_predict/main'
include { TANGRAM } from './workflows/tangram.nf'

workflow {
    def ch_transcripts = channel.from(file(params.manifest, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep))
        .map { line ->
            [
                ["id": line.id],
                file(line.xenium_exp + params.default_transcript_file_name, checkIfExists: true),
            ]
        }
    def ch_bundles = channel.from(file(params.manifest, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep))
        .map { line ->
            [
                ["id": line.id],
                file(line.xenium_exp, checkIfExists: true),
            ]
        }
    DEFAULT_WORKFLOW(ch_transcripts, ch_bundles)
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
            [
                ["id": line.id],
                file(line.xenium_exp, checkIfExists: true),
            ]
        }
    SEGGER_PREDICT(ch_bundles)
}
