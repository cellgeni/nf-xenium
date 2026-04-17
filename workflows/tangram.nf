include { XENIUM_BUNDLE_TO_H5AD                               } from '../modules/local/bundle2h5ad/main.nf'
include { TANGRAM_TRANSFER as TANGRAM_MODULE                  } from '../modules/local/tangram/transfer/main.nf'
include { XENIUM_INTEGRATE_WITH_TYPE                          } from '../modules/local/integrate_analysis/main.nf'

workflow TANGRAM {

    take:
    ch_bundles  // channel: [ val(meta), path(bundle_dir) ]  — meta must carry bundle_abs_path key
    ref_h5ad    // val: Path to reference h5ad file

    main:
    def ch_versions = Channel.empty()

    // 1) Bundle -> h5ad
    XENIUM_BUNDLE_TO_H5AD(ch_bundles)

    // 2) Combine into Tangram inputs; empty markers file created inline
    def ch_markers = Channel.of('').collectFile(name: 'markers.tsv')

    XENIUM_BUNDLE_TO_H5AD.out.h5ad
        .combine(ch_markers)
        .map { meta, sp_h5ad, markers_file ->
            tuple(meta, ref_h5ad, sp_h5ad, markers_file)
        }
        .set { ch_tangram_in }

    // 3) Run Tangram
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
    ch_versions = ch_versions.mix(TANGRAM_MODULE.out.versions.first())

    // 4) Integrate — save_format drives output_type per item; 'both' emits two tasks per sample
    if (!(params.add_imputed_genes || params.add_celltypes)) {
        log.warn("Both --add_imputed_genes=false and --add_celltypes=false. Skipping integrate_analysis.")
    }
    else {
        ch_bundles
            .join(TANGRAM_MODULE.out.spatial_ct, by: 0)
            .map { meta, bundle_dir, spatial_ct ->
                tuple(meta, file(meta.bundle_abs_path), spatial_ct, meta.id)
            }
            .flatMap { meta, bundle, h5ad, sample_name ->
                (params.save_format == 'both')
                    ? [tuple(meta, bundle, h5ad, sample_name, 'h5ad'),
                       tuple(meta, bundle, h5ad, sample_name, 'spatialdata')]
                    : [tuple(meta, bundle, h5ad, sample_name, params.save_format ?: 'h5ad')]
            }
            .set { ch_integrate }

        XENIUM_INTEGRATE_WITH_TYPE(ch_integrate)
    }

    emit:
    mapped     = TANGRAM_MODULE.out.mapped      // channel: [ val(meta), path(tangram_aligned.h5ad) ]
    geneproj   = TANGRAM_MODULE.out.geneproj    // channel: [ val(meta), path(tangram_gene_proj.h5ad) ]
    spatial_ct = TANGRAM_MODULE.out.spatial_ct  // channel: [ val(meta), path(spatial_with_tangram_celltypes.h5ad) ]
    versions   = ch_versions                    // channel: versions
}
