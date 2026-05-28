process COPY_XENIUM_BUNDLE {
  tag "${sample_name}"
  label 'process_medium'

  input:
  val sample_name
  path xenium_bundle

  output:
  tuple val(sample_name), path("xenium_bundle_copy")

  script:
  """
  mkdir -p xenium_bundle_copy
  # rsync preserves structure and is fast; falls back to cp if needed
  if command -v rsync >/dev/null 2>&1; then
    rsync -a "${xenium_bundle}/" xenium_bundle_copy/
  else
    cp -a "${xenium_bundle}/." xenium_bundle_copy/
  fi
  """
}
