workflow XENIUM_BUNDLE_INPUTS {
    main:
    def using_manifest = params.manifest && params.manifest.toString().trim()
    def using_single_bundle = params.xenium_bundle && params.xenium_bundle.toString().trim()

    if (using_manifest && using_single_bundle) {
        error("Provide either --manifest or --xenium_bundle, not both.")
    }
    if (!using_manifest && !using_single_bundle) {
        error("Provide --manifest for batch input or --xenium_bundle for a single-bundle run.")
    }
    def default_ref_h5ad = params.ref_h5ad ? params.ref_h5ad.toString().trim() : null
    def ch_bundles
    if (using_single_bundle) {
        def xenium_exp = file(params.xenium_bundle, checkIfExists: true)
        def sample_id = params.sample_id ? params.sample_id.toString().trim() : xenium_exp.getBaseName()
        def he_image = params.he_image ? params.he_image.toString().trim() : null
        ch_bundles = channel.of(tuple(
            ["id": sample_id, "sample_id": sample_id, "he_image": he_image, "ref_h5ad": default_ref_h5ad],
            xenium_exp,
        ))
    }
    else {
        ch_bundles = channel.from(file(params.manifest, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep))
            .map { line ->
                def xenium_exp = file(line.xenium_exp, checkIfExists: true)
                def id = line.containsKey('id') && line.id ? line.id.toString().trim() : xenium_exp.getBaseName()
                def sample_id = line.containsKey('sample_id') && line.sample_id ? line.sample_id.toString().trim() : id
                def he_image = line.containsKey('HE') && line.HE ? line.HE.toString().trim() : null
                def ref_h5ad = line.containsKey('ref_h5ad') && line.ref_h5ad ? line.ref_h5ad.toString().trim() : default_ref_h5ad
                tuple(
                    ["id": id, "sample_id": sample_id, "he_image": he_image, "ref_h5ad": ref_h5ad],
                    xenium_exp,
                )
            }
    }

    emit:
    bundles = ch_bundles
}
