nextflow.enable.dsl = 2

include { XENIUM_INTEGRATE } from './modules/local/xenium_integrate/main.nf'

workflow {
    if( !params.original || !params.analysis )
        error "Please provide --original and --analysis"

    // Accept file OR directory for 'original'
    def orig = file(params.original)
    def ana  = file(params.analysis)

    // Derive a sample id; let user override with --sample_id if desired
    def sample_id = params.sample_id ?: orig.getName().replaceFirst(/\.h5ad$/,'')

    Channel
      .value( [ [id: sample_id], orig, ana ] )     // tuple(meta, original, analysis)
      | XENIUM_INTEGRATE
}
