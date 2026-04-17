include { XENIUM_BUNDLE_TO_H5AD                               } from '../modules/local/bundle2h5ad/main.nf'
include { TANGRAM_TRANSFER as TANGRAM_MODULE                  } from '../modules/local/tangram/transfer/main.nf'
include { TANGRAM_MAKE_EMPTY_MARKERS                          } from '../modules/local/tangram/make_empty_markers/main.nf'
include { TANGRAM_BUILD_ANALYSIS_BUNDLE                       } from '../modules/local/tangram/build_analysis_bundle/main.nf'
include { TANGRAM_SELECT_H5AD                                 } from '../modules/local/tangram/select_h5ad/main.nf'
include { XENIUM_INTEGRATE_WITH_TYPE as INTEGRATE_H5AD        } from '../modules/local/integrate_analysis/main.nf'
include { XENIUM_INTEGRATE_WITH_TYPE as INTEGRATE_SPATIALDATA } from '../modules/local/integrate_analysis/main.nf'

workflow TANGRAM {

    take:
    ch_bundles  // channel: [ val(meta), path(bundle_dir) ]  — meta must carry bundle_abs_path key
    ref_h5ad    // val: Path to reference h5ad file

    main:
    def ch_versions = Channel.empty()

    // 1) Create empty markers
    TANGRAM_MAKE_EMPTY_MARKERS()
    ch_versions = ch_versions.mix(TANGRAM_MAKE_EMPTY_MARKERS.out.versions.first())

    // 2) Bundle -> h5ad
    XENIUM_BUNDLE_TO_H5AD(ch_bundles)

    // 3) Combine into Tangram inputs
    XENIUM_BUNDLE_TO_H5AD.out.h5ad
        .combine(TANGRAM_MAKE_EMPTY_MARKERS.out.markers)
        .map { meta, sp_h5ad, markers_file ->
            tuple(meta, ref_h5ad, sp_h5ad, markers_file)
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
    ch_versions = ch_versions.mix(TANGRAM_MODULE.out.versions.first())

    // 5) Build analysis bundle
    TANGRAM_MODULE.out.geneproj
        .join(TANGRAM_MODULE.out.spatial_ct, by: 0)
        .set { ch_tangram_pair }

    TANGRAM_BUILD_ANALYSIS_BUNDLE(
        ch_tangram_pair,
        params.add_imputed_genes,
        params.add_celltypes,
    )
    ch_versions = ch_versions.mix(TANGRAM_BUILD_ANALYSIS_BUNDLE.out.versions.first())

    // 6) Extract h5ad from bundle for integration
    TANGRAM_SELECT_H5AD(TANGRAM_BUILD_ANALYSIS_BUNDLE.out.bundle)
    ch_versions = ch_versions.mix(TANGRAM_SELECT_H5AD.out.versions.first())

    // 7) Prepare base channel for integrate_analysis
    ch_bundles
        .join(TANGRAM_SELECT_H5AD.out.h5ad, by: 0)
        .map { meta, bundle_dir, analysis_h5ad ->
            def bundle_path = file(meta.bundle_abs_path)
            tuple(meta, bundle_path, analysis_h5ad, meta.id)
        }
        .set { ch_integrate_base }

    def want_any = (params.add_imputed_genes || params.add_celltypes)
    if (!want_any) {
        log.warn("Both --add_imputed_genes=false and --add_celltypes=false. Skipping integrate_analysis.")
    }
    else if (params.save_format == 'h5ad') {
        INTEGRATE_H5AD(
            ch_integrate_base.map { meta, bundle, h5ad, sample_name ->
                tuple(meta, bundle, h5ad, sample_name, 'h5ad')
            }
        )
    }
    else if (params.save_format == 'spatialdata') {
        INTEGRATE_SPATIALDATA(
            ch_integrate_base.map { meta, bundle, h5ad, sample_name ->
                tuple(meta, bundle, h5ad, sample_name, 'spatialdata')
            }
        )
    }
    else {
        // both
        INTEGRATE_H5AD(
            ch_integrate_base.map { meta, bundle, h5ad, sample_name ->
                tuple(meta, bundle, h5ad, sample_name, 'h5ad')
            }
        )
        INTEGRATE_SPATIALDATA(
            ch_integrate_base.map { meta, bundle, h5ad, sample_name ->
                tuple(meta, bundle, h5ad, sample_name, 'spatialdata')
            }
        )
    }

    emit:
    mapped     = TANGRAM_MODULE.out.mapped      // channel: [ val(meta), path(tangram_aligned.h5ad) ]
    geneproj   = TANGRAM_MODULE.out.geneproj    // channel: [ val(meta), path(tangram_gene_proj.h5ad) ]
    spatial_ct = TANGRAM_MODULE.out.spatial_ct  // channel: [ val(meta), path(spatial_with_tangram_celltypes.h5ad) ]
    versions   = ch_versions                    // channel: versions
}
