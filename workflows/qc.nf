include { MULTIQC as MULTIQC_INPUT_BUNDLES } from '../modules/nf-core/multiqc/main'
include { MULTIQC as MULTIQC_AFTER_XR } from '../modules/nf-core/multiqc/main'
include { SEGTRAQ_QC as SEGTRAQ_QC_BEFORE } from '../subworkflows/sanger-cellgeni/segtraq_qc/main'
include { SEGTRAQ_QC as SEGTRAQ_QC_AFTER } from '../subworkflows/sanger-cellgeni/segtraq_qc/main'
include { SPATIALDATA_EXPORT as SPATIALDATA_EXPORT_BEFORE ; SPATIALDATA_EXPORT as SPATIALDATA_EXPORT_AFTER } from '../modules/sanger-cellgeni/spatialdata/export/main'

workflow MULTIQC_BEFORE_RESEG {
    take:
    ch_checked_bundles
    segmentation_methods_label

    main:
    MULTIQC_INPUT_BUNDLES(
        ch_checked_bundles.map { _meta, bundle -> bundle }.collect().map { files -> tuple([id: 'multiqc_input_bundles', segmentation_methods: segmentation_methods_label], files, [], [], [], []) }
    )

    emit:
    report = MULTIQC_INPUT_BUNDLES.out.report
    data = MULTIQC_INPUT_BUNDLES.out.data
    plots = MULTIQC_INPUT_BUNDLES.out.plots
}

workflow SEGTRAQ_QC_BEFORE_RESEG {
    take:
    ch_checked_bundles
    segmentation_methods_label

    main:
    SPATIALDATA_EXPORT_BEFORE(ch_checked_bundles)
    SEGTRAQ_QC_BEFORE(SPATIALDATA_EXPORT_BEFORE.out.zarr.map { meta, zarr -> tuple(meta + [segmentation_methods: segmentation_methods_label], zarr) })

    emit:
    zarr = SPATIALDATA_EXPORT_BEFORE.out.zarr
    anndata_zarr = SPATIALDATA_EXPORT_BEFORE.out.anndata_zarr
}

workflow MULTIQC_AFTER_RESEG {
    take:
    ch_resegmented_bundles

    main:
    MULTIQC_AFTER_XR(
        ch_resegmented_bundles.map { meta, out -> tuple([id: "multiqc_after_xr_${meta.segmentation_method}", segmentation_method: meta.segmentation_method], out) }.groupTuple(by: 0).map { meta, files -> tuple(meta, files, [], [], [], []) }
    )

    emit:
    report = MULTIQC_AFTER_XR.out.report
    data = MULTIQC_AFTER_XR.out.data
    plots = MULTIQC_AFTER_XR.out.plots
}

workflow SEGTRAQ_QC_AFTER_RESEG {
    take:
    ch_resegmented_bundles

    main:
    SPATIALDATA_EXPORT_AFTER(ch_resegmented_bundles)
    SEGTRAQ_QC_AFTER(SPATIALDATA_EXPORT_AFTER.out.zarr)

    emit:
    zarr = SPATIALDATA_EXPORT_AFTER.out.zarr
    anndata_zarr = SPATIALDATA_EXPORT_AFTER.out.anndata_zarr
}
