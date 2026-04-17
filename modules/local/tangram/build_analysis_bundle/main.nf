process TANGRAM_BUILD_ANALYSIS_BUNDLE {
    tag "${meta.id}"
    label 'process_low'

    publishDir "${params.outdir}", mode: 'copy', overwrite: true, pattern: "analysis_bundle_*"

    input:
    tuple val(meta), path(gene_proj), path(spatial_ct)
    val add_imputed_genes
    val add_celltypes

    output:
    tuple val(meta), path("analysis_bundle_${meta.id}"),                                           emit: bundle
    tuple val("${task.process}"), val('bash'), eval('bash --version | head -1 | cut -d" " -f4'),  emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def cp_cmds = []
    if (add_imputed_genes) {
        cp_cmds << "cp -v ${gene_proj} analysis_bundle_${meta.id}/tangram_gene_proj.h5ad"
    }
    if (add_celltypes) {
        cp_cmds << "cp -v ${spatial_ct} analysis_bundle_${meta.id}/spatial_with_tangram_celltypes.h5ad"
    }
    """
    set -euo pipefail
    mkdir -p analysis_bundle_${meta.id}
    ${cp_cmds ? cp_cmds.join('\n    ') : 'echo "No analysis files selected; leaving bundle empty"'}
    ls -lah analysis_bundle_${meta.id} || true
    """

    stub:
    """
    mkdir -p analysis_bundle_${meta.id}
    """
}
