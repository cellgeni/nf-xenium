include { MULTIQC as MULTIQC_INPUT_BUNDLES } from '../modules/nf-core/multiqc/main'
include { MULTIQC as MULTIQC_AFTER_XR      } from '../modules/nf-core/multiqc/main'
include { SEGTRAQ_QC as SEGTRAQ_QC_BEFORE  } from '../subworkflows/sanger-cellgeni/segtraq_qc/main'
include { SEGTRAQ_QC as SEGTRAQ_QC_AFTER   } from '../subworkflows/sanger-cellgeni/segtraq_qc/main'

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
    data   = MULTIQC_INPUT_BUNDLES.out.data
    plots  = MULTIQC_INPUT_BUNDLES.out.plots
}

workflow SEGTRAQ_QC_BEFORE_RESEG {
    take:
    ch_checked_bundles
    segmentation_methods_label
    segtraq_metrics

    main:
    SEGTRAQ_QC_BEFORE(
        ch_checked_bundles.map { meta, bundle ->
            tuple(meta + [segmentation_methods: segmentation_methods_label], bundle, segtraq_metrics)
        }
    )

    emit:
    baseline_obs          = SEGTRAQ_QC_BEFORE.out.baseline_obs
    baseline_summary      = SEGTRAQ_QC_BEFORE.out.baseline_summary
    clustering_obs        = SEGTRAQ_QC_BEFORE.out.clustering_obs
    clustering_metrics    = SEGTRAQ_QC_BEFORE.out.clustering_metrics
    region_similarity_obs = SEGTRAQ_QC_BEFORE.out.region_similarity_obs
    volume_obs            = SEGTRAQ_QC_BEFORE.out.volume_obs
}

workflow MULTIQC_AFTER_RESEG {
    take:
    ch_resegmented_bundles

    main:
    MULTIQC_AFTER_XR(
        ch_resegmented_bundles.map { meta, out -> tuple([id: "multiqc_after_xr_${meta.method_label ?: meta.segmentation_method}", segmentation_method: meta.segmentation_method, method_label: meta.method_label ?: meta.segmentation_method], out) }.groupTuple(by: 0).map { meta, files -> tuple(meta, files, [], [], [], []) }
    )

    emit:
    report = MULTIQC_AFTER_XR.out.report
    data   = MULTIQC_AFTER_XR.out.data
    plots  = MULTIQC_AFTER_XR.out.plots
}

workflow SEGTRAQ_QC_AFTER_RESEG {
    take:
    ch_resegmented_bundles
    segtraq_metrics

    main:
    SEGTRAQ_QC_AFTER(
        ch_resegmented_bundles.map { meta, bundle ->
            tuple(meta, bundle, segtraq_metrics)
        }
    )

    emit:
    baseline_obs          = SEGTRAQ_QC_AFTER.out.baseline_obs
    baseline_summary      = SEGTRAQ_QC_AFTER.out.baseline_summary
    clustering_obs        = SEGTRAQ_QC_AFTER.out.clustering_obs
    clustering_metrics    = SEGTRAQ_QC_AFTER.out.clustering_metrics
    region_similarity_obs = SEGTRAQ_QC_AFTER.out.region_similarity_obs
    volume_obs            = SEGTRAQ_QC_AFTER.out.volume_obs
}
