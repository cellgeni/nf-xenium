include { XENIUMRANGER_IMPORT_SEGMENTATION } from '../modules/nf-core/xeniumranger/import-segmentation/main.nf'

workflow XeniumRanger {

    def meta = [id: params.id]
    def xenium_bundle = file(params.xenium_bundle)

    // Create the input tuple for the process
    XENIUMRANGER_IMPORT_SEGMENTATION(
        tuple(meta, xenium_bundle, params.cells, params.nuclei, params.coordinate_transform, params.transcript_assignment, params.viz_polygons),
        channel.of(params.expansion_distance),
        params.units,
    )
}

workflow XeniumRanger_batch {

    def ch_bundles = channel.from(file(params.bundles_csv, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep))
        .map { line ->
            [
                ["id": line.id],
                file(line.xenium_exp, checkIfExists: true),
            ]
        }


    def ch_cells = channel.from(file(params.bundles_csv, checkIfExists: true).splitCsv(header: true, sep: params.manifest_sep))
        .map { line ->
            [
                ["id": line.id],
                file(line.cells, checkIfExists: true),
            ]
        }


    def for_xenium_ranger = ch_bundles
        .combine(ch_cells, by: 0)
        .map { meta, bundle, cells ->
            [
                meta,
                file(bundle, checkIfExists: true),
                file(cells, checkIfExists: true),
                params.nuclei,
                params.coordinate_transform,
                params.transcript_assignment,
                params.viz_polygons,
            ]
        }

    // Create the input tuple for the process
    XENIUMRANGER_IMPORT_SEGMENTATION(
        for_xenium_ranger,
        params.expansion_distance,
        params.units,
    )
}
