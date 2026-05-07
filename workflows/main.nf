include { XENIUMRANGER_IMPORT_SEGMENTATION } from '../modules/nf-core/xeniumranger/import-segmentation/main.nf'
include { SEGGER_CREATE_TRAIN_PREDICT } from '../subworkflows/local/segger_create_train_predict'
include { NICHECOMPASS } from '../subworkflows/sanger-cellgeni/nichecompass/main'
include { TILED_SEGMENTATION } from '../subworkflows/sanger-cellgeni/tiled_segmentation/main'
include { PROSEG_PRESET_PROSEG2BAYSOR } from '../subworkflows/local/proseg_subprocess.nf'
include { TERRA } from '../subworkflows/sanger-cellgeni/terra/main'
include { SEGGER_PREDICT } from '../subworkflows/sanger-cellgeni/segger_predict/main'
include { BAYSOR_RUN as BAYSOR_RUN_SEGFREE ; BAYSOR_RUN as BAYSOR_RUN_WITH_PRIOR } from '../modules/local/baysor/run/main'

include { COPY_XENIUM_BUNDLE } from '../modules/local/copy_xenium_bundle/main'
include { OMERO_ANNOT_XENIUM } from '../modules/local/omero_annot_xenium/main'
include { XENIUM_INTEGRATE } from '../modules/local/integrate_analysis/main'
include { RASTERIO_RASTERIZE } from '../modules/sanger-cellgeni/rasterio/rasterize/main'


// Define workflow input params
params.bundles_csv = null

params.expansion_distance = 0
params.coordinate_transform = []
params.nuclei = []
params.cells = []
params.transcript_assignment = []
params.viz_polygons = []
// "microns" or "pixels"
params.default_transcript_file_name = "transcripts.parquet"
params.default_image_file_path = "morphology_focus/morphology_focus_0000.ome.tif"
params.manifest_sep = ","
params.segmentation_method = "proseg"
params.units = params.containsKey('units') && params.units ? params.units : (params.segmentation_method?.toString()?.toLowerCase() == "proseg" ? "microns" : "pixels")
params.baysor_prior_method = "cellpose"
params.baysor_config = []
params.baysor_scale = 30
params.segmentation_only = true
// Tiled-segmentation params
params.cell_diameters = [30]
params.out_dir = "./results"
params.export_spatialdata = false


workflow RESEGMENT2BUNDLE {
  take:
  ch_transcripts
  ch_bundles

  main:
  def segmentation_result
  if (params.segmentation_method?.toLowerCase() == "segger") {
    SEGGER_PREDICT(ch_bundles)
    segmentation_result = SEGGER_PREDICT.out.xenium_bundle
  }
  else if (params.segmentation_method?.toLowerCase() == "proseg") {
    PROSEG_PRESET_PROSEG2BAYSOR(ch_bundles, ch_transcripts)
    segmentation_result = PROSEG_PRESET_PROSEG2BAYSOR.out.xr_polygons
  }
  else if (params.segmentation_method?.toLowerCase() == "baysor_segfree") {
    def ch_config = params.baysor_config ? channel.fromPath(params.baysor_config, checkIfExists: true) : channel.value([])
    BAYSOR_RUN_SEGFREE(ch_transcripts, [], ch_config, params.baysor_scale ?: 30)
    segmentation_result = BAYSOR_RUN_SEGFREE.out.segmentation
  }
  else if (params.segmentation_method?.toLowerCase() in ["cellpose", "stardist", "instanseg", "baysor_run"]) {
    // for standalone image-based methods the tiled method is the segmentation_method itself;
    // for baysor_run it is params.baysor_prior_method, and the tiled output is passed to baysor
    def tiled_method = params.segmentation_method?.toLowerCase() == "baysor_run"
      ? params.baysor_prior_method?.toUpperCase()
      : params.segmentation_method?.toUpperCase()
    def ch_images = channel.from(file(params.manifest, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep))
      .map { line ->
        [
          ["id": line.id],
          file(line.xenium_exp + params.default_image_file_path, checkIfExists: true),
        ]
      }
    TILED_SEGMENTATION(ch_images, tiled_method)
    if (params.segmentation_method?.toLowerCase() == "baysor_run") {
      def ch_config = params.baysor_config ? channel.fromPath(params.baysor_config, checkIfExists: true) : channel.value([])
      RASTERIO_RASTERIZE(TILED_SEGMENTATION.out.geojson.combine(ch_images, by: 0))
      def ch_label_image = RASTERIO_RASTERIZE.out.label_image.map { _meta, label_img -> label_img }
      BAYSOR_RUN_WITH_PRIOR(ch_transcripts, ch_label_image, ch_config, params.baysor_scale ?: 30)
      segmentation_result = BAYSOR_RUN_WITH_PRIOR.out.polygons2d
    }
    else {
      segmentation_result = TILED_SEGMENTATION.out.geojson
    }
  }
  else {
    error("Segmentation method '${params.segmentation_method}' not recognised. Please choose one of: 'segger', 'proseg', 'cellpose', 'stardist', 'instanseg', 'baysor_segfree', or 'baysor_run'.")
  }
  if (params.segmentation_method?.toLowerCase() != "segger") {
    for_xenium_ranger = ch_bundles
      .combine(segmentation_result, by: 0)
      .map { meta, bundle, seg_file ->
        [
          meta,
          file(bundle, checkIfExists: true),
          params.transcript_assignment,
          params.viz_polygons,
          [],
          file(seg_file, checkIfExists: true),
          params.coordinate_transform,
          params.units,
        ]
      }
    XENIUMRANGER_IMPORT_SEGMENTATION(for_xenium_ranger)
    resegmented_bundles = XENIUMRANGER_IMPORT_SEGMENTATION.out.outs
  }
  else {
    resegmented_bundles = segmentation_result
  }

  emit:
  resegmented_bundles = resegmented_bundles // channel: [ val(meta), [ re-segmented bundles ] ] 
}


workflow INTEGRATE_ANALYSIS_OMERO {

  if (!params.xenium_bundle && params.original) {
    params.xenium_bundle = params.original
  }
  if (!params.analysis_files && params.analysis) {
    params.analysis_files = params.analysis
  }
  if (!params.outdir && params.out_dir) {
    params.outdir = params.out_dir
  }

  def xenium_bundle = file(params.xenium_bundle)
  def sample_name = params.sample_name ?: xenium_bundle.baseName
  def meta = [id: sample_name]

  // Channel always carries: (meta, dataset_path, sample_name)
  ch_current_dataset = channel.value(tuple(meta, xenium_bundle, sample_name))

  // ---- OMERO block (copy -> annotate copy -> point ch_current_dataset to copy)
  if (params.omero_image_id) {

    // 1) copy
    COPY_XENIUM_BUNDLE(sample_name, xenium_bundle)

    // COPY emits tuple(sample_name, copied_bundle_folder)
    COPY_XENIUM_BUNDLE.out
      .map { _s, b -> tuple(meta, b, sample_name) }
      .set { ch_current_dataset }

    // 2) run OMERO overwrite against the copied bundle
    def copied_bundle_path = COPY_XENIUM_BUNDLE.out.map { _s, b -> b }.first()

    def omero_out_folder = params.omero_out_folder ?: "${params.outdir ?: 'results'}/omero"
    def save_images = params.save_images ?: false
    def save_polygons = params.save_polygons == null ? true : params.save_polygons
    def save_csv = params.save_csv == null ? true : params.save_csv
    def overwrite_xenium_bundle = true
    def pixelsize = params.pixelsize ?: 0.2125
    def flipX = params.flipX ?: false
    def flipY = params.flipY ?: false
    def rot_angle = params.rot_angle ?: 0

    OMERO_ANNOT_XENIUM(
      sample_name,
      params.omero_image_id,
      omero_out_folder,
      copied_bundle_path,
      save_images,
      save_polygons,
      save_csv,
      overwrite_xenium_bundle,
      pixelsize,
      flipX,
      flipY,
      rot_angle,
    )
  }

  // ---- integrate external analyses sequentially
  def analysis_list = []
  if (params.analysis_files) {
    if (params.analysis_files instanceof List) {
      analysis_list = params.analysis_files
    }
    else {
      analysis_list = params.analysis_files.toString().split(',')*.trim().findAll { it -> it }
    }
  }

  analysis_list.eachWithIndex { a, _idx ->
    def analysis_path = file(a)

    // Build the exact 4-tuple the process expects:
    // (meta, original_dataset_path, analysis_path, sample_name)
    ch_current_dataset.map { m, orig, sname -> tuple(m, orig, analysis_path, sname) }
      | XENIUM_INTEGRATE

    // Update "current dataset pointer" to the new integrated output
    if ((params.output_type ?: 'h5ad') == 'spatialdata') {
      def ch_next = XENIUM_INTEGRATE.out[1]
      // (meta, *.zarr)
      // Turn it back into (meta, dataset_path, sample_name)
      ch_next.map { m, z -> tuple(m, z, sample_name) }.set { ch_current_dataset }
    }
    else {
      def ch_next = XENIUM_INTEGRATE.out[0]
      // (meta, *.h5ad)
      ch_next.map { m, h -> tuple(m, h, sample_name) }.set { ch_current_dataset }
    }
  }

  ch_current_dataset.view()
}
