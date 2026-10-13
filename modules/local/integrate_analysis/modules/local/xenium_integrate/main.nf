// Safe single-quote wrapper for CLI args that may contain brackets/commas/quotes
def shellQuote(String s) {
    if( s == null ) return "''"
    return "'" + s.replace("'", "'\\''") + "'"
}

process XENIUM_INTEGRATE {
    tag "$meta.id"
    label 'process_medium'

    publishDir params.out_dir, mode: 'copy', overwrite: true

    input:
    tuple val(meta), path(original), path(analysis)

    output:
    tuple val(meta), path("*.h5ad"), optional: true
    tuple val(meta), path("*.zarr"), optional: true
    path "versions.yml"

    /*
     * Notes
     * - The container provides python & deps. We run repo's bin/ scripts.
     * - Google Fire CLI expects positional args for original_dataset, analysis_output, out_folder
     *   with optional flags for the rest (examples in README).
     */

    script:
    // required positional args
    def out_dir = params.out_dir ?: 'results'
    // optional args (strings; Fire will parse booleans, lists, dicts if you pass Python-literals)
    def opt_output_type   = params.output_type   ?: 'h5ad'          // 'h5ad' | 'spatialdata'
    def opt_sample_col    = params.sample_col    ?: 'sample'
    def opt_cell_id_col   = params.cell_id_col   ?: ''
    def opt_csv_cols      = params.csv_cols      ?: ''
    def opt_save_full_df  = params.save_full_df_to ?: ''
    def opt_overwrite     = params.overwrite     ?: false
    def opt_features      = params.features      ?: ''
    def opt_append_to_X   = params.append_to_X   ?: ''

    // build CLI flags only if provided
    def flags = []
    if (opt_features)      flags << "--features ${shellQuote(opt_features)}"
    if (opt_sample_col)    flags << "--sample_col ${shellQuote(opt_sample_col)}"
    if (opt_output_type)   flags << "--output_type ${shellQuote(opt_output_type)}"
    if (opt_cell_id_col)   flags << "--cell_id_col ${shellQuote(opt_cell_id_col)}"
    if (opt_csv_cols)      flags << "--csv_cols ${shellQuote(opt_csv_cols)}"
    if (opt_save_full_df)  flags << "--save_full_df_to ${shellQuote(opt_save_full_df)}"
    if (opt_overwrite)     flags << "--overwrite ${opt_overwrite}"
    if (opt_append_to_X)   flags << "--append_to_X ${shellQuote(opt_append_to_X)}"

    def cmd = """
    export PYTHONUNBUFFERED=1
    export PYTHONNOUSERSITE=1
    unset PYTHONHOME
    unset CONDA_PREFIX
    unset MAMBA_ROOT_PREFIX
    export PYTHONPATH="${projectDir}"

    python -m bin.integrate_analysis \\
      "${original}" \\
      "${analysis}" \\
      "${out_dir}" \\
      ${flags.join(' ')}
"""

    """
    ${cmd}

    cat <<-EOF > versions.yml
    nf_xenium_integrate_analysis:
      container: ${task.container}
      python: \$(python --version 2>&1 | sed 's/^ *//')
    EOF
    """
}