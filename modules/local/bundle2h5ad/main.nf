process XENIUM_BUNDLE_TO_H5AD {
  tag "${meta.id ?: bundle_dir.getBaseName()}"

  publishDir "${params.outdir ?: 'results'}", mode: 'copy', pattern: "*.h5ad"
  
  input:
  tuple val(meta), path(bundle_dir)
  
  output:
  tuple val(meta), path("${meta.id ?: bundle_dir.getBaseName()}.h5ad"), emit: h5ad

  script:
  def sample_id = meta.id ?: bundle_dir.getBaseName()
  def script_path = "${moduleDir}/bin/xenium_bundle_to_h5ad.py"
  """
  set -euo pipefail

  export NUMBACACHE_DISABLE=1
  export NUMBA_CACHE_DIR="\$PWD/numba_cache"
  export MPLCONFIGDIR="\$PWD/mpl_cache"
  export XDG_CACHE_HOME="\$PWD/.cache"
  mkdir -p "\$NUMBA_CACHE_DIR" "\$MPLCONFIGDIR" "\$XDG_CACHE_HOME"

  echo "Using xenium_bundle_to_h5ad script: ${script_path}"
  python3 "${script_path}" \
    --bundle "${bundle_dir}" \
    --out "${sample_id}.h5ad" \
    --sample_id "${sample_id}"
  """
}