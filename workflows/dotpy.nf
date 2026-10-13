include { XENIUM_BUNDLE_TO_H5AD } from '../modules/local/bundle2h5ad/main.nf'
include { DOTPY                 } from '../modules/sanger-cellgeni/dotpy/main.nf'

workflow DOTPY_RUN {
  take:
  ch_bundles // channel: [ val(meta), path(bundle_dir) ]  — meta must carry ref_h5ad key

  main:
  def ch_versions = channel.empty()

  // 1) Bundle -> h5ad
  XENIUM_BUNDLE_TO_H5AD(ch_bundles)

  // 2) Pair each spatial h5ad with its reference scRNA-seq h5ad
  def ch_dotpy_in = XENIUM_BUNDLE_TO_H5AD.out.h5ad.map { meta, sp_h5ad ->
    tuple(meta, file(meta.ref_h5ad, checkIfExists: true), sp_h5ad)
  }

  // 3) Run DOTPY
  DOTPY(ch_dotpy_in)
  ch_versions = ch_versions.mix(DOTPY.out.versions_dotpy.first())

  emit:
  h5ad        = XENIUM_BUNDLE_TO_H5AD.out.h5ad // channel: [ val(meta), path(<sample>.h5ad) ]
  weights     = DOTPY.out.weights // channel: [ val(meta), path(*_weights.csv) ]
  annotations = DOTPY.out.annotations // channel: [ val(meta), path(*_annotations.csv) ]
  versions    = ch_versions // channel: versions
}
