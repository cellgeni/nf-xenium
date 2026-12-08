process MIRRORXENIUM {
    label 'process_single'

    input:
    tuple val(meta), path(xenium_dir)

    output:
    tuple val(meta), path("mirrored/${mirror_name}"), emit: mirrored

    script:
    mirror_name = task.ext.prefix ?: xenium_dir.getName()
    """
    mkdir -p "mirrored/${mirror_name}"

    copy_required() {
        src="\$1"
        dest="\$2"
        if [ ! -e "\$src" ]; then
            echo "Missing required Xenium archive file: \$src" >&2
            exit 1
        fi
        mkdir -p "\$(dirname "\$dest")"
        cp -rL "\$src" "\$dest"
    }

    copy_required "${xenium_dir}/transcripts.parquet" "mirrored/${mirror_name}/transcripts.parquet"
    # Xenium Ranger import-segmentation reads the transcripts from transcripts.zarr.zip, not the parquet
    copy_required "${xenium_dir}/transcripts.zarr.zip" "mirrored/${mirror_name}/transcripts.zarr.zip"
    if [ -e "${xenium_dir}/gene_panel.json" ]; then
        cp -L "${xenium_dir}/gene_panel.json" "mirrored/${mirror_name}/gene_panel.json"
    fi
    copy_required "${xenium_dir}/cells.zarr.zip" "mirrored/${mirror_name}/cells.zarr.zip"
    copy_required "${xenium_dir}/analysis.zarr.zip" "mirrored/${mirror_name}/analysis.zarr.zip"
    copy_required "${xenium_dir}/experiment.xenium" "mirrored/${mirror_name}/experiment.xenium"
    copy_required "${xenium_dir}/cell_feature_matrix.h5" "mirrored/${mirror_name}/cell_feature_matrix.h5"
    copy_required "${xenium_dir}/cells.parquet" "mirrored/${mirror_name}/cells.parquet"
    copy_required "${xenium_dir}/nucleus_boundaries.parquet" "mirrored/${mirror_name}/nucleus_boundaries.parquet"
    copy_required "${xenium_dir}/cell_boundaries.parquet" "mirrored/${mirror_name}/cell_boundaries.parquet"

    # don't copy the 3D stack for now since it's not needed for downstream analysis and can be very large
    #copy_required "${xenium_dir}/morphology.ome.tif" "mirrored/${mirror_name}/morphology.ome.tif"

    if [ -d "${xenium_dir}/morphology_focus" ]; then
        mkdir -p "mirrored/${mirror_name}/morphology_focus"
        find "${xenium_dir}/morphology_focus" -maxdepth 1 -type f -name "*.ome.tif" -exec cp -rL {} "mirrored/${mirror_name}/morphology_focus/" \\;
    fi
    """

    stub:
    mirror_name = task.ext.prefix ?: xenium_dir.getName()
    """
    mkdir -p "mirrored/${mirror_name}/morphology_focus"
    touch "mirrored/${mirror_name}/transcripts.parquet"
    touch "mirrored/${mirror_name}/transcripts.zarr.zip"
    touch "mirrored/${mirror_name}/cells.zarr.zip"
    touch "mirrored/${mirror_name}/analysis.zarr.zip"
    touch "mirrored/${mirror_name}/morphology.ome.tif"
    touch "mirrored/${mirror_name}/morphology_focus/ch0000_dapi.ome.tif"
    touch "mirrored/${mirror_name}/experiment.xenium"
    """
}
