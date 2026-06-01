nextflow.enable.dsl = 2

include { XENIUM_BUNDLE_TO_H5AD } from "..//modules/local/bundle2h5ad/main.nf"
include { TANGRAM as TANGRAM_MODULE } from "..//modules/local/tangram/main.nf"

// 🔧 Import both processes from the same file with different aliases
include { XENIUM_INTEGRATE } from "../modules/local/integrate_analysis/main.nf"
include { XENIUM_INTEGRATE_WITH_TYPE as INTEGRATE_H5AD } from "../modules/local/integrate_analysis/main.nf"
include { XENIUM_INTEGRATE_WITH_TYPE as INTEGRATE_SPATIALDATA } from "../modules/local/integrate_analysis/main.nf"

// -------------------- Helper: create an empty markers file --------------------
process MAKE_EMPTY_MARKERS {
  output:
  path "markers.tsv"

  script:
  """
    touch markers.tsv
    """
}

// -------------------- Helper: analysis bundle dir for integrate_analysis --------------------
process BUILD_ANALYSIS_BUNDLE {
  tag "${meta.id}"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true, pattern: "analysis_bundle_*"

  input:
  tuple val(meta), path(gene_proj), path(spatial_ct)

  output:
  tuple val(meta), path("analysis_bundle_${meta.id}")

  script:
  def cp_cmds = []
  if (params.add_imputed_genes) {
    cp_cmds << "cp -v ${gene_proj} analysis_bundle_${meta.id}/tangram_gene_proj.h5ad"
  }
  if (params.add_celltypes) {
    cp_cmds << "cp -v ${spatial_ct} analysis_bundle_${meta.id}/spatial_with_tangram_celltypes.h5ad"
  }

  """
    set -euo pipefail
    mkdir -p analysis_bundle_${meta.id}
    ${cp_cmds ? cp_cmds.join('\n    ') : 'echo "No analysis files selected; leaving bundle empty"'}
    ls -lah analysis_bundle_${meta.id} || true
    """
}

// -------------------- Helper to select the specific h5ad file --------------------
process SELECT_TANGRAM_H5AD {
  tag "${meta.id}"

  input:
  tuple val(meta), path(analysis_bundle)

  output:
  tuple val(meta), path("spatial_with_tangram_celltypes.h5ad")

  script:
  """
    if [ -f ${analysis_bundle}/spatial_with_tangram_celltypes.h5ad ]; then
        cp ${analysis_bundle}/spatial_with_tangram_celltypes.h5ad .
    else
        echo "ERROR: spatial_with_tangram_celltypes.h5ad not found in ${analysis_bundle}"
        ls -lah ${analysis_bundle}/
        exit 1
    fi
    """
}

// -------------------- Main workflow --------------------
workflow TANGRAM {

  if (!params.bundle) {
    error("Please provide --bundle /path/to/xenium_bundle_dir")
  }

  if (!params.ref_h5ad) {
    error("Please provide --ref_h5ad /path/to/reference.h5ad")
  }

  def allowed = ['h5ad', 'spatialdata', 'both']
  if (!allowed.contains(params.save_format)) {
    error("Invalid --save_format='${params.save_format}'. Use: ${allowed.join(', ')}")
  }

  def ref_file = file(params.ref_h5ad, checkIfExists: true)

  // 0) Create empty markers
  MAKE_EMPTY_MARKERS()

  // 1) Store bundle absolute paths
  ch_bundles = channel.fromPath(params.bundle, type: 'dir')
    .map { dir ->
      def abs_path = dir.toAbsolutePath()
      tuple(
        [id: dir.getBaseName(), bundle_abs_path: abs_path.toString()],
        dir,
      )
    }

  // 2) Bundle -> h5ad
  XENIUM_BUNDLE_TO_H5AD(ch_bundles)

  // 3) Tangram inputs
  XENIUM_BUNDLE_TO_H5AD.out.h5ad
    .combine(MAKE_EMPTY_MARKERS.out)
    .map { meta, sp_h5ad, markers_file ->
      tuple(meta, ref_file, sp_h5ad, markers_file)
    }
    .set { ch_tangram_in }

  // 4) Run Tangram
  TANGRAM_MODULE(
    ch_tangram_in,
    params.cell_type_label,
    params.tangram_mode,
    params.tangram_cluster_label ?: '',
    params.tangram_device,
    params.tangram_num_epochs,
    params.tangram_learning_rate,
    params.tangram_subsample,
    params.tangram_max_cells,
    params.tangram_subsample_seed,
  )

  // 5) Build analysis bundle
  TANGRAM_MODULE.out.geneproj
    .join(TANGRAM_MODULE.out.mapped, by: 0)
    .map { meta, geneproj, mapped ->
      tuple(meta, geneproj, mapped)
    }
    .set { ch_tangram_pair }

  BUILD_ANALYSIS_BUNDLE(ch_tangram_pair)

  // 6) Select specific h5ad
  SELECT_TANGRAM_H5AD(BUILD_ANALYSIS_BUNDLE.out)

  // 7) Prepare base channel for integration
  ch_bundles
    .join(SELECT_TANGRAM_H5AD.out, by: 0)
    .map { meta, _bundle_dir, analysis_h5ad ->
      def bundle_path = file(meta.bundle_abs_path)
      tuple(meta, bundle_path, analysis_h5ad, meta.id)
    }
    .set { ch_integrate_base }

  def want_any = (params.add_imputed_genes || params.add_celltypes)
  if (!want_any) {
    log.warn("Both --add_imputed_genes=false and --add_celltypes=false. Skipping integrate_analysis.")
    return null
  }

  // 8) 🔧 FIX: Run integration with explicit output_type values using aliased processes
  if (params.save_format == 'h5ad') {
    ch_integrate_base
      .map { meta, bundle, h5ad, sample_name ->
        tuple(meta, bundle, h5ad, sample_name, 'h5ad')
      }
      .set { ch_integrate_h5ad }

    INTEGRATE_H5AD(ch_integrate_h5ad)
  }
  else if (params.save_format == 'spatialdata') {
    ch_integrate_base
      .map { meta, bundle, h5ad, sample_name ->
        tuple(meta, bundle, h5ad, sample_name, 'spatialdata')
      }
      .set { ch_integrate_spatialdata }

    INTEGRATE_SPATIALDATA(ch_integrate_spatialdata)
  }
  else {
    // BOTH formats - use aliased processes to avoid "already used" error
    ch_integrate_base
      .map { meta, bundle, h5ad, sample_name ->
        tuple(meta, bundle, h5ad, sample_name, 'h5ad')
      }
      .set { ch_integrate_h5ad }

    ch_integrate_base
      .map { meta, bundle, h5ad, sample_name ->
        tuple(meta, bundle, h5ad, sample_name, 'spatialdata')
      }
      .set { ch_integrate_spatialdata }

    INTEGRATE_H5AD(ch_integrate_h5ad)
    INTEGRATE_SPATIALDATA(ch_integrate_spatialdata)
  }
}
