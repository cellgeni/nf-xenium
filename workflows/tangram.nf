include { XENIUM_BUNDLE_TO_H5AD      } from '../modules/local/bundle2h5ad/main.nf'
include { TANGRAM                    } from '../modules/sanger-cellgeni/tangram/main'
include { XENIUM_INTEGRATE_WITH_TYPE } from '../modules/local/integrate_analysis/main.nf'

workflow TANGRAM_RUN {
  take:
  ch_bundles // channel: [ val(meta), path(bundle_dir) ]  — meta must carry bundle_abs_path and ref_h5ad keys

  main:
  def ch_versions = channel.empty()
  def ch_integrated = channel.empty()

  // 1) Bundle -> h5ad
  XENIUM_BUNDLE_TO_H5AD(ch_bundles)

  // 2) Combine into Tangram inputs; empty markers file created inline
  def ch_markers = channel.of('').collectFile(name: 'markers.tsv')

  XENIUM_BUNDLE_TO_H5AD.out.h5ad
    .combine(ch_markers)
    .map { meta, sp_h5ad, markers_file ->
      tuple(meta, file(meta.ref_h5ad, checkIfExists: true), sp_h5ad, markers_file)
    }
    .set { ch_tangram_in }

  // 3) Run Tangram
  TANGRAM(
    ch_tangram_in
  )
  ch_versions = ch_versions.mix(TANGRAM.out.versions.first())

  // 4) Integrate — save_format drives output_type per item; 'both' emits two tasks per sample
  // toBoolean(): a command-line `false` arrives as the string "false"
  if (!(params.add_imputed_genes.toString().toBoolean() || params.add_celltypes.toString().toBoolean())) {
    log.warn("Both --add_imputed_genes=false and --add_celltypes=false. Skipping integrate_analysis.")
  }
  else {
    ch_bundles
      .join(TANGRAM.out.spatial_ct, by: 0)
      .map { meta, _bundle_dir, spatial_ct ->
        tuple(meta, file(meta.bundle_abs_path), spatial_ct, meta.id)
      }
      .flatMap { meta, bundle, h5ad, sample_name ->
        (params.save_format == 'both')
          ? [tuple(meta, bundle, h5ad, sample_name, 'h5ad'), tuple(meta, bundle, h5ad, sample_name, 'spatialdata')]
          : [tuple(meta, bundle, h5ad, sample_name, params.save_format ?: 'h5ad')]
      }
      .set { ch_integrate }

    XENIUM_INTEGRATE_WITH_TYPE(ch_integrate)
    ch_integrated = XENIUM_INTEGRATE_WITH_TYPE.out[0].mix(XENIUM_INTEGRATE_WITH_TYPE.out[1])
  }

  emit:
  mapped     = TANGRAM.out.mapped // channel: [ val(meta), path(tangram_aligned.h5ad) ]
  geneproj   = TANGRAM.out.geneproj // channel: [ val(meta), path(tangram_gene_proj.h5ad) ]
  spatial_ct = TANGRAM.out.spatial_ct // channel: [ val(meta), path(spatial_with_tangram_celltypes.h5ad) ]
  figures    = TANGRAM.out.figures // channel: [ val(meta), path(figures/*.png) ]
  tangram_log = TANGRAM.out.log // channel: [ val(meta), path(tangram.log) ]
  integrated = ch_integrated // channel: [ val(meta), path(<sample>.h5ad | <sample>.zarr) ]
  h5ad       = XENIUM_BUNDLE_TO_H5AD.out.h5ad // channel: [ val(meta), path(<sample>.h5ad) ]
  versions   = ch_versions // channel: versions
}
