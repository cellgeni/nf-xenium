from pathlib import Path
from typing import Optional, List
import numpy as np
import pandas as pd
import anndata as ad
from inspect import signature

from spatialdata import SpatialData
from spatialdata.models import TableModel, Image2DModel
from spatialdata_io import xenium as _xenium_reader

try:
    import tifffile
except ImportError:  # fallback if tifffile is not present
    tifffile = None


# -----------------------
# Reader compatibility layer
# -----------------------
def _make_obs_zarr_safe(adata):
    for col, s in adata.obs.items():
        # convert object columns that are string-like (or NA) to categorical
        if pd.api.types.is_object_dtype(s.dtype):
            if s.map(lambda x: (x is None) or isinstance(x, str) or pd.isna(x)).all():
                adata.obs[col] = s.astype("category")
    return adata


def _xenium_call_compat(path, **opts):
    """
    Call spatialdata_io.xenium with kwargs compatible across versions.
    Remaps/drops unknown args based on installed signature.
    """
    allowed = set(signature(_xenium_reader).parameters.keys())

    # map "newer" names to older equivalents where needed
    synonyms = {
        # boundaries / shapes:
        "cells_boundaries": "cells_as_shapes",  # older API name
        # raster labels (may be unsupported in older versions):
        "cells_labels": None,
        "nucleus_labels": None,
        # others are usually stable:
        "nucleus_boundaries": "nucleus_boundaries",
        "transcripts": "transcripts",
        "morphology_mip": "morphology_mip",
        "morphology_focus": "morphology_focus",
        "aligned_images": "aligned_images",
        "cells_table": "cells_table",
        # sometimes called cells_as_circles in some variants; drop if unknown
        "cells_as_circles": None,
    }

    norm = {}
    for k, v in opts.items():
        if k in allowed:
            norm[k] = v
        elif k in synonyms:
            alt = synonyms[k]
            if alt is not None and alt in allowed:
                norm[alt] = v
            # else: silently drop if unsupported
        # else: silently drop

    return _xenium_reader(path, **norm)


# -----------------------
# Asset detection & loader for focus folder
# -----------------------
def _detect_morphology_assets(root: Path):
    """Detect which morphology assets exist in the Xenium bundle."""
    mip_file = root / "morphology_mip.ome.tif"
    focus_file = root / "morphology_focus.ome.tif"
    focus_dir = root / "morphology_focus"  # newer XeniumRanger layout

    exts = {".tif", ".tiff", ".ome.tif", ".ome.tiff"}
    focus_dir_files: List[Path] = []
    if focus_dir.is_dir():
        for p in sorted(focus_dir.iterdir()):
            if p.is_file():
                low = p.name.lower()
                if any(low.endswith(e) for e in exts):
                    focus_dir_files.append(p)

    return {
        "mip_file": mip_file if mip_file.exists() else None,
        "focus_file": focus_file if focus_file.exists() else None,
        "focus_dir_files": focus_dir_files,  # may be empty
    }


def _stack_focus_folder_to_array(files: List[Path]) -> np.ndarray:
    """
    Read a list of per-channel TIFFs (same shape) and stack into (c, y, x).
    Uses tifffile if available, else imageio.v3.
    """
    if not files:
        raise ValueError("No morphology_focus images found to stack.")

    readers = []
    for f in files:
        if tifffile is not None:
            arr = tifffile.imread(f)
        else:
            import imageio.v3 as iio  # lightweight fallback

            arr = iio.imread(f)
        # normalize to 2D (y,x) if single-plane; if multi-plane, take first
        if arr.ndim == 3:
            # try (y,x,c) or (z,y,x): pick a 2D slice if needed
            if arr.shape[-1] in (3, 4):  # (y,x,c)
                # convert to grayscale average to keep shape consistent? Prefer channel stacking:
                # but each file is one channel → choose first channel
                arr = arr[..., 0]
            else:  # (z,y,x) -> take z=0
                arr = arr[0]
        if arr.ndim != 2:
            raise ValueError(f"Unsupported image ndim for {f}: {arr.ndim}")
        readers.append(arr)

    # ensure shapes match
    shapes = {r.shape for r in readers}
    if len(shapes) != 1:
        raise ValueError(f"Channel images have inconsistent shapes: {shapes}")

    stack = np.stack(readers, axis=0)  # (c, y, x)
    return stack


def _insert_focus_image(
    sdata: SpatialData, arr_cyx: np.ndarray, name: str = "morphology_focus"
):
    """
    Insert a (c,y,x) image into SpatialData as Image2DModel.
    """
    if arr_cyx.ndim != 3:
        raise ValueError("Expected (c,y,x) array for morphology_focus.")
    img = Image2DModel.parse(arr_cyx, dims=("c", "y", "x"))
    sdata.images[name] = img


# -----------------------
# Main builder
# -----------------------
def build_spatialdata_from_xenium(
    adata: ad.AnnData,
    xenium_path: str | Path,
    out_path: str | Path,
    *,
    instance_key_col: Optional[
        str
    ] = None,  # column in adata.obs holding label/cell IDs; if None uses index
    region_preference: Optional[
        str
    ] = None,  # force region ('cell_labels' or 'cell_boundaries'); else auto
    region_key: str = "region",
    instance_key_name: str = "instance_id",
    # Auto-detect morphology assets; you can override with True/False
    include_morphology_mip: Optional[bool] = None,  # None=auto
    include_morphology_focus: Optional[bool] = None,  # None=auto
    include_transcripts: bool = False,
    include_nucleus_boundaries: bool = True,
    include_cells_boundaries: bool = True,  # will map to cells_as_shapes on older API
    include_aligned_images: bool = True,  # only passed if supported
    overwrite_out: bool = True,
) -> SpatialData:
    """
    Create and save a SpatialData object from a Xenium bundle + your AnnData table.
    Handles new layouts where 'morphology_focus/' is a folder with per-channel images.
    """
    xenium_path = Path(xenium_path)
    out_path = Path(out_path)

    # --- detect available morphology assets ---
    assets = _detect_morphology_assets(xenium_path)

    # Decide which to request from the reader
    if include_morphology_mip is None:
        include_morphology_mip = assets["mip_file"] is not None
    if include_morphology_focus is None:
        # request focus via reader only if a single OME-TIFF exists;
        # folder will be loaded manually after.
        include_morphology_focus = assets["focus_file"] is not None

    # Call reader with only supported/available flags
    sdata = _xenium_call_compat(
        xenium_path,
        cells_boundaries=include_cells_boundaries,
        nucleus_boundaries=include_nucleus_boundaries,
        transcripts=include_transcripts,
        morphology_mip=include_morphology_mip,
        morphology_focus=include_morphology_focus,
        aligned_images=include_aligned_images,
        cells_table=False,  # we'll attach our table
    )

    # If there is a focus folder with per-channel images, add it as a multi-channel image
    if assets["focus_dir_files"] and not include_morphology_focus:
        try:
            arr = _stack_focus_folder_to_array(assets["focus_dir_files"])
            _insert_focus_image(sdata, arr, name="morphology_focus")
            focus_loaded = f"folder with {arr.shape[0]} channels"
        except Exception as e:
            focus_loaded = f"failed to load focus folder: {type(e).__name__}: {e}"
    else:
        focus_loaded = "reader" if include_morphology_focus else "not present"

    # ------------- Table binding -------------
    adata = adata.copy()
    _make_obs_zarr_safe(adata)
    # choose instance IDs
    if instance_key_col is None:
        inst = adata.obs_names.to_series()
    else:
        if instance_key_col not in adata.obs:
            raise KeyError(f"'{instance_key_col}' not found in adata.obs")
        inst = adata.obs[instance_key_col]

    # pick a valid region to annotate
    available_labels = getattr(sdata, "labels", {})
    available_shapes = getattr(sdata, "shapes", {})

    if region_preference is not None:
        region = region_preference
    else:
        if "cell_labels" in available_labels:
            region = "cell_labels"
        elif "cells_labels" in available_labels:  # just in case of plural variant
            region = "cells_labels"
        elif "cell_boundaries" in available_shapes:
            region = "cell_boundaries"
        elif "cells_boundaries" in available_shapes:
            region = "cells_boundaries"
        else:
            # fallback: pick first available element
            keys = list(available_labels.keys()) + list(available_shapes.keys())
            if not keys:
                raise RuntimeError(
                    "No label or shape elements found to annotate in SpatialData."
                )
            region = keys[0]

    # Try to coerce instance IDs to the region index dtype (often integer for boundaries)
    target_index = None
    if region in available_shapes:
        target_index = available_shapes[region].index
    elif region in available_labels:
        target_index = available_labels[region].coords.get(
            "z", None
        )  # labels may not expose an index
        # if no explicit index, just leave inst as-is

    if (
        target_index is not None
        and hasattr(target_index, "dtype")
        and pd.api.types.is_integer_dtype(target_index.dtype)
    ):
        inst = pd.to_numeric(inst, errors="coerce")

    adata.obs[region_key] = pd.Categorical([region] * adata.n_obs)
    adata.obs[instance_key_name] = inst

    table = TableModel.parse(
        adata,
        region=[region],
        region_key=region_key,
        instance_key=instance_key_name,
    )
    sdata["table"] = table
    sdata.set_table_annotates_spatialelement("table", region=region)

    # --------- reporting ---------
    # Match rate (if shapes are present)
    match_info = "n/a"
    try:
        if region in available_shapes:
            target_ids = available_shapes[region].index
            matched = int(pd.Series(inst).isin(target_ids).sum())
            match_info = f"{matched} / {len(target_ids)} ({matched / max(1, len(target_ids)):.1%})"
    except Exception:
        pass

    present = []
    if include_morphology_mip:
        present.append("morphology_mip (file)")
    if include_morphology_focus or assets["focus_dir_files"]:
        present.append(f"morphology_focus ({focus_loaded})")
    if include_cells_boundaries:
        present.append("cell_boundaries (shapes)")
    if include_nucleus_boundaries:
        present.append("nucleus_boundaries (shapes)")
    if include_transcripts:
        present.append("transcripts")
    if include_aligned_images:
        present.append("aligned_images")

    print("SpatialData build report:")
    print(f"- Region annotated: {region}")
    print(
        f"- Instance-key column: {'index' if instance_key_col is None else instance_key_col}"
    )
    print(f"- Instance ID match: {match_info}")
    print(f"- Loaded elements: {', '.join(present) if present else '(none)'}")

    # --------- save ---------
    if out_path.exists() and not overwrite_out:
        raise FileExistsError(f"{out_path} exists and overwrite_out=False")
    sdata.write(out_path.as_posix())
    print(f"- Saved SpatialData → {out_path}")

    return sdata
