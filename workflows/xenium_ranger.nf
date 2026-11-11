include { XENIUMRANGER_IMPORT_SEGMENTATION } from '../modules/nf-core/xeniumranger/import-segmentation/main.nf'

// Optional file-valued params are passed to the module as [] when unset.
def optionalFile(value) {
    return value ? file(value, checkIfExists: true) : []
}

workflow XeniumRanger {

    def meta = [id: params.id]
    def xenium_bundle = file(params.xenium_bundle, checkIfExists: true)

    // Input order must match the module:
    // (meta, bundle, transcript_assignment, viz_polygons, nuclei, cells, coordinate_transform, units)
    XENIUMRANGER_IMPORT_SEGMENTATION(
        tuple(
            meta,
            xenium_bundle,
            optionalFile(params.transcript_assignment),
            optionalFile(params.viz_polygons),
            optionalFile(params.nuclei),
            optionalFile(params.cells),
            optionalFile(params.coordinate_transform),
            params.units,
        )
    )
}

workflow XeniumRanger_batch {

    def ch_for_xenium_ranger = channel.from(file(params.bundles_csv, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep))
        .map { line ->
            tuple(
                ["id": line.id],
                file(line.xenium_exp, checkIfExists: true),
                optionalFile(params.transcript_assignment),
                optionalFile(params.viz_polygons),
                optionalFile(params.nuclei),
                file(line.cells, checkIfExists: true),
                optionalFile(params.coordinate_transform),
                params.units,
            )
        }

    XENIUMRANGER_IMPORT_SEGMENTATION(ch_for_xenium_ranger)
}
