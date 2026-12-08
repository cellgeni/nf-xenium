include { XENIUM_BUNDLE_TO_H5AD      } from '../modules/local/bundle2h5ad/main.nf'
include { TANGRAM                    } from '../modules/sanger-cellgeni/tangram/main'
include { XENIUM_INTEGRATE_WITH_TYPE } from '../modules/local/integrate_analysis/main.nf'

workflow TANGRAM_RUN {
  take:
  ch_bundles // channel: [ val(meta), path(bundle_dir | h5ad) ]  — meta must carry ref_h5ad (and bundle_abs_path for bundles)
  from_h5ad  // boolean: inputs are spatial h5ad files (--import_method spatialdata), not Xenium bundles

  main:
  def ch_versions = channel.empty()
  def ch_integrated = channel.empty()
  def ch_bundle_h5ad = channel.empty()

  // 1) Bundle -> h5ad (h5ad inputs are used as they are)
  def ch_sp_h5ad = ch_bundles
  if (!from_h5ad) {
    XENIUM_BUNDLE_TO_H5AD(ch_bundles)
    ch_sp_h5ad = XENIUM_BUNDLE_TO_H5AD.out.h5ad
    ch_bundle_h5ad = XENIUM_BUNDLE_TO_H5AD.out.h5ad
  }

  // 2) Combine into Tangram inputs; empty markers file created inline
  def ch_markers = channel.of('').collectFile(name: 'markers.tsv')

  ch_sp_h5ad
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
  if (from_h5ad) {
    // integrate_analysis writes into a copy of the Xenium bundle; spatial_with_tangram_celltypes.h5ad has the cell types.
    log.info("Skipping Tangram integrate_analysis: it needs a Xenium bundle (--import_method spatialdata).")
  }
  else if (!(params.add_imputed_genes || params.add_celltypes)) {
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
  h5ad       = ch_bundle_h5ad // channel: [ val(meta), path(<sample>.h5ad) ] (empty for h5ad inputs)
  versions   = ch_versions // channel: versions
}
