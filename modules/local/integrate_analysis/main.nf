// Safe single-quote wrapper for CLI args that may contain brackets/commas/quotes
def shellQuote(String s) {
    if( s == null ) return "''"
    return "'" + s.replace("'", "'\\''") + "'"
}

// ============================================================================
// ORIGINAL PROCESS - Uses params.output_type (for backward compatibility)
// ============================================================================
process XENIUM_INTEGRATE {
    tag "$meta.id"
    label 'process_medium'
    container params.sif_image_integrate
    publishDir params.out_dir, mode: 'copy', overwrite: true

    input:
    tuple val(meta), path(original), path(analysis), val(sample_name)

    output:
    tuple val(meta), path("${sample_name}.h5ad"), optional: true
    tuple val(meta), path("${sample_name}.zarr"), optional: true
    path "versions.yml"

    script:
    def work_out = "."
    def opt_output_type   = params.output_type   ?: 'h5ad'
    def opt_sample_col    = params.sample_col    ?: 'sample'
    def opt_cell_id_col   = params.cell_id_col   ?: ''
    def opt_csv_cols      = params.csv_cols      ?: ''
    def opt_save_full_df  = params.save_full_df_to ?: ''
    def opt_overwrite     = params.overwrite     ?: false
    def opt_features      = params.features      ?: ''
    def opt_append_to_X   = params.append_to_X   ?: ''

    def flags = []
    if (opt_features)      flags << "--features ${shellQuote(opt_features)}"
    if (opt_sample_col)    flags << "--sample_col ${shellQuote(opt_sample_col)}"
    if (opt_output_type)   flags << "--output_type ${shellQuote(opt_output_type)}"
    if (opt_cell_id_col)   flags << "--cell_id_col ${shellQuote(opt_cell_id_col)}"
    if (opt_csv_cols)      flags << "--csv_cols ${shellQuote(opt_csv_cols)}"
    if (opt_save_full_df)  flags << "--save_full_df_to ${shellQuote(opt_save_full_df)}"
    if (opt_overwrite)     flags << "--overwrite ${opt_overwrite}"
    if (opt_append_to_X)   flags << "--append_to_X ${shellQuote(opt_append_to_X)}"
    flags << "--sample_name ${shellQuote(sample_name)}"

    // Determine expected output extension based on output_type
    def expected_ext = opt_output_type == 'spatialdata' ? 'zarr' : 'h5ad'

    """
    set -euo pipefail

    export PYTHONUNBUFFERED=1
    export PYTHONNOUSERSITE=1
    unset PYTHONHOME || true
    unset CONDA_PREFIX || true
    unset MAMBA_ROOT_PREFIX || true

    # Disable numba caching to avoid read-only filesystem errors
    export NUMBA_DISABLE_JIT=0
    export NUMBA_CACHE_DIR=/tmp
    export NUMBA_DISABLE_INTEL_SVML=1
    
    # Set matplotlib config to writable directory
    export MPLCONFIGDIR=/tmp/matplotlib-config
    mkdir -p /tmp/matplotlib-config

    export PYTHONPATH="${moduleDir}"

    # Run integrate_analysis
    python -m bin.integrate_analysis \\
      "${original}" \\
      "${analysis}" \\
      "${work_out}" \\
      ${flags.join(' ')}

    # Verify the output file was created
    if [ "${expected_ext}" = "zarr" ]; then
        if [ ! -d "${sample_name}.zarr" ]; then
            echo "ERROR: Expected output directory '${sample_name}.zarr' was not created!"
            echo "Files present in work directory:"
            ls -lah
            exit 1
        fi
    else
        if [ ! -f "${sample_name}.h5ad" ]; then
            echo "ERROR: Expected output file '${sample_name}.h5ad' was not created!"
            echo "Files present in work directory:"
            ls -lah *.h5ad 2>/dev/null || echo "  No .h5ad files found"
            exit 1
        fi
    fi

    # Generate versions file
    cat <<-EOF > versions.yml
nf_xenium_integrate_analysis:
  container: ${task.container}
  python: \$(python --version 2>&1 | sed 's/^ *//')
EOF
    """
}

// ============================================================================
// NEW PROCESS - Takes output_type as explicit channel input (recommended)
// ============================================================================
process XENIUM_INTEGRATE_WITH_TYPE {
    tag "$meta.id"
    label 'process_medium'
    container params.sif_image_integrate
    publishDir params.out_dir, mode: 'copy', overwrite: true

    input:
    tuple val(meta), path(original), path(analysis), val(sample_name), val(output_type)

    output:
    tuple val(meta), path("${sample_name}.h5ad"), optional: true
    tuple val(meta), path("${sample_name}.zarr"), optional: true
    path "versions.yml"

    script:
    def work_out = "."
    def opt_sample_col    = params.sample_col    ?: 'sample'
    def opt_cell_id_col   = params.cell_id_col   ?: ''
    def opt_csv_cols      = params.csv_cols      ?: ''
    def opt_save_full_df  = params.save_full_df_to ?: ''
    def opt_overwrite     = params.overwrite     ?: false
    def opt_features      = params.features      ?: ''
    def opt_append_to_X   = params.append_to_X   ?: ''

    def flags = []
    if (opt_features)      flags << "--features ${shellQuote(opt_features)}"
    if (opt_sample_col)    flags << "--sample_col ${shellQuote(opt_sample_col)}"
    flags << "--output_type ${shellQuote(output_type)}"  // 🔧 Use the channel value!
    if (opt_cell_id_col)   flags << "--cell_id_col ${shellQuote(opt_cell_id_col)}"
    if (opt_csv_cols)      flags << "--csv_cols ${shellQuote(opt_csv_cols)}"
    if (opt_save_full_df)  flags << "--save_full_df_to ${shellQuote(opt_save_full_df)}"
    if (opt_overwrite)     flags << "--overwrite ${opt_overwrite}"
    if (opt_append_to_X)   flags << "--append_to_X ${shellQuote(opt_append_to_X)}"
    flags << "--sample_name ${shellQuote(sample_name)}"

    def expected_ext = output_type == 'spatialdata' ? 'zarr' : 'h5ad'

    """
    set -euo pipefail

    export PYTHONUNBUFFERED=1
    export PYTHONNOUSERSITE=1
    unset PYTHONHOME || true
    unset CONDA_PREFIX || true
    unset MAMBA_ROOT_PREFIX || true

    export NUMBA_DISABLE_JIT=0
    export NUMBA_CACHE_DIR=/tmp
    export NUMBA_DISABLE_INTEL_SVML=1
    
    export MPLCONFIGDIR=/tmp/matplotlib-config
    mkdir -p /tmp/matplotlib-config

    export PYTHONPATH="${moduleDir}"

    echo "🔍 Running integrate_analysis with output_type: ${output_type}"

    python -m bin.integrate_analysis \\
      "${original}" \\
      "${analysis}" \\
      "${work_out}" \\
      ${flags.join(' ')}

    # Verify output
    if [ "${expected_ext}" = "zarr" ]; then
        if [ ! -d "${sample_name}.zarr" ]; then
            echo "❌ ERROR: Expected output '${sample_name}.zarr' not created!"
            ls -lah
            exit 1
        fi
        echo "✅ Created: ${sample_name}.zarr"
    else
        if [ ! -f "${sample_name}.h5ad" ]; then
            echo "❌ ERROR: Expected output '${sample_name}.h5ad' not created!"
            ls -lah *.h5ad 2>/dev/null || echo "No .h5ad files found"
            exit 1
        fi
        echo "✅ Created: ${sample_name}.h5ad"
    fi

    cat <<-EOF > versions.yml
nf_xenium_integrate_analysis:
  container: ${task.container}
  python: \$(python --version 2>&1 | sed 's/^ *//')
EOF
    """
}