#!/usr/bin/env python3
# -*- coding: utf-8 -*-
from __future__ import annotations
from typing import Dict, Iterable, Optional, Tuple, Union, List
import numpy as np
import pandas as pd
import anndata as ad
from pathlib import Path
import os
from typing import Any
import scanpy as sc
import json
import scipy.sparse as sp

# ---------- Path grammar ----------
# Use strings like:
#   "X"                              -> main matrix
#   "obs/<colname>"                  -> a single column from .obs
#   "var/<colname>"                  -> a single column from .var
#   "uns/<key>"                      -> entry in .uns (any Python object)
#   "layers/<key>"                   -> matrix layer
#   "obsm/<key>"                     -> n_obs × k matrix-like
#   "varm/<key>"                     -> n_var × k matrix-like
#   "obsp/<key>"                     -> n_obs × n_obs
#   "varp/<key>"                     -> n_var × n_var


class _Path:
    def __init__(self, raw: str):
        parts = raw.split("/")
        if len(parts) == 0 or parts[0] == "":
            raise ValueError(f"Invalid path: {raw}")
        self.container = parts[0]
        self.key = "/".join(parts[1:]) if len(parts) > 1 else None

        allowed = {"X", "obs", "var", "uns", "layers", "obsm", "varm", "obsp", "varp"}
        if self.container not in allowed:
            raise ValueError(
                f"Unsupported container '{self.container}' in path '{raw}'"
            )

        if self.container in {"obs", "var"} and not self.key:
            raise ValueError(
                f"Path '{raw}' must specify a column name (e.g. 'obs/mycol')"
            )
        if self.container not in {"obs", "var", "X"} and not self.key:
            raise ValueError(
                f"Path '{raw}' must specify a key (e.g. '{self.container}/mykey')"
            )


def _as_df_for_alignment(val, index, *, colname: str):
    """
    Coerce `val` (DataFrame/Series/ndarray) into a DataFrame with the given `index`.
    - Series: ensure index; make 1-col DF
    - 1D array: make (n,1) DF named `colname`
    - 2D array: make (n,k) DF with given index
    """
    if isinstance(val, pd.DataFrame):
        # if it has no index or wrong length, reset to provided index
        if len(val) != len(index) or not val.index.equals(index):
            val = val.copy()
            val.index = index
        return val

    if isinstance(val, pd.Series):
        s = val
        if (s.index is None) or (len(s) != len(index)) or not s.index.equals(index):
            if len(s) != len(index):
                raise ValueError(
                    f"Cannot align Series of len {len(s)} to index of len {len(index)}; "
                    "sizes differ and no index to reindex by."
                )
            s = s.copy()
            s.index = index
        return s.to_frame(name=colname)

    # numpy or array-like
    arr = np.asarray(val)
    if arr.ndim == 1:
        if len(arr) != len(index):
            raise ValueError(
                f"Cannot align 1D array of len {len(arr)} to index of len {len(index)}."
            )
        return pd.DataFrame(arr, index=index, columns=[colname])
    elif arr.ndim == 2:
        if arr.shape[0] != len(index):
            raise ValueError(
                f"Cannot align 2D array with first dim {arr.shape[0]} to index of len {len(index)}."
            )
        return pd.DataFrame(arr, index=index)
    else:
        raise ValueError(f"Unsupported value ndim={arr.ndim} for obsm/varm alignment.")


def _ensure_str_columns(df, prefix="col"):
    df = df.copy()
    # make all names strings; replace empties & deduplicate if needed
    cols = [str(c) if (c is not None and str(c) != "") else None for c in df.columns]
    if any(c is None for c in cols) or len(set(cols)) < len(cols):
        cols = [f"{prefix}_{i}" for i in range(len(cols))]
    df.columns = cols
    return df


def _fetch(adata: ad.AnnData, p: _Path):
    c, k = p.container, p.key
    if c == "X":
        return adata.X
    if c == "obs":
        if k not in adata.obs.columns:
            raise KeyError(f"Missing obs column '{k}'")
        return adata.obs[k]
    if c == "var":
        if k not in adata.var.columns:
            raise KeyError(f"Missing var column '{k}'")
        return adata.var[k]
    if c == "uns":
        if k not in adata.uns:
            raise KeyError(f"Missing uns key '{k}'")
        return adata.uns[k]
    if c == "layers":
        if k not in adata.layers:
            raise KeyError(f"Missing layers key '{k}'")
        return adata.layers[k]
    if c == "obsm":
        if k not in adata.obsm:
            raise KeyError(f"Missing obsm key '{k}'")
        return adata.obsm[k]
    if c == "varm":
        if k not in adata.varm:
            raise KeyError(f"Missing varm key '{k}'")
        return adata.varm[k]
    if c == "obsp":
        if k not in adata.obsp:
            raise KeyError(f"Missing obsp key '{k}'")
        return adata.obsp[k]
    if c == "varp":
        if k not in adata.varp:
            raise KeyError(f"Missing varp key '{k}'")
        return adata.varp[k]
    raise ValueError(f"Unknown container {c}")


def _place(
    adata: ad.AnnData,
    p: _Path,
    value,
    *,
    align: str,
    fill_value=np.nan,
    overwrite: bool,
):
    """
    Write `value` into `adata` at path `p`, aligning dimensions if needed.
    align: 'strict' | 'intersect' | 'reindex'
    """
    c, k = p.container, p.key


def _align_obs_vector(v: Union[pd.Series, np.ndarray]):
    if isinstance(v, pd.Series):
        if align == "strict":
            if not v.index.equals(adata.obs_names):
                raise ValueError(
                    "obs index mismatch for Series under 'strict' alignment."
                )
            return v.reindex(adata.obs_names)
        elif align == "intersect":
            common = adata.obs_names.intersection(v.index)
            return v.reindex(common)
        elif align == "reindex":
            return v.reindex(adata.obs_names, fill_value=fill_value)
    return v


def _align_var_vector(v: Union[pd.Series, np.ndarray]):
    if isinstance(v, pd.Series):
        if align == "strict":
            if not v.index.equals(adata.var_names):
                raise ValueError(
                    "var index mismatch for Series under 'strict' alignment."
                )
            return v.reindex(adata.var_names)
        elif align == "intersect":
            common = adata.var_names.intersection(v.index)
            return v.reindex(common)
        elif align == "reindex":
            return v.reindex(adata.var_names, fill_value=fill_value)
    return v


def _make_unique_with_base(existing: set, candidates: List[str]) -> List[str]:
    """Ensure candidate names are unique w.r.t. existing set by adding _1, _2, ... suffixes."""
    out = []
    used = set(existing)
    for name in candidates:
        base = str(name)
        candidate = base
        i = 1
        while candidate in used:
            candidate = f"{base}_{i}"
            i += 1
        out.append(candidate)
        used.add(candidate)
    return out


def _align_obs_df(
    df: pd.DataFrame, target_index: pd.Index, align: str, fill_value=np.nan
) -> pd.DataFrame:
    """Align an obs-indexed DataFrame to target obs index according to align policy."""
    if align == "strict":
        if not df.index.equals(target_index):
            raise ValueError(
                "obs index mismatch for DataFrame under 'strict' alignment."
            )
        return df.reindex(target_index)
    elif align == "intersect":
        common = target_index.intersection(df.index)
        return df.reindex(common)
    elif align == "reindex":
        return df.reindex(target_index).fillna(fill_value)
    else:
        raise ValueError(f"Unknown align={align}")


def _append_block_to_X(
    adata: ad.AnnData,
    block_df: pd.DataFrame,  # obs-aligned rows; columns become new vars
    *,
    var_names: Optional[
        List[str]
    ] = None,  # if None, uses block_df.columns (stringified)
    feature_type_col: str = "feature_type",
    feature_type_existing: str = "gene_expression",
    feature_type_new: str = "celltype_loadings",
    fill_for_sparse: float = 0.0,  # used if X is sparse and NaNs present
    nan_fill_for_X: Optional[float] = None,  # fill NaNs in block (dense & sparse)
) -> ad.AnnData:
    """Return a new AnnData with `block_df` appended to X as new variables."""
    # --- 1) names for new variables, unique vs existing ---
    if var_names is None:
        var_names = [str(c) for c in block_df.columns]
    else:
        var_names = [str(c) for c in var_names]
    var_names = _make_unique_with_base(set(map(str, adata.var_names)), var_names)

    # --- 2) numeric matrix for the block (respect sparse/dense, NaNs) ---
    vals = block_df.values
    if nan_fill_for_X is not None:
        vals = np.nan_to_num(vals, nan=nan_fill_for_X)
    elif sp.issparse(adata.X):
        # sparse backends can't hold NaN
        vals = np.nan_to_num(vals, nan=fill_for_sparse)

    if sp.issparse(adata.X):
        block_X = sp.csr_matrix(vals)
    else:
        # keep dtype compatible with existing X
        if np.isnan(vals).any() and not np.issubdtype(adata.X.dtype, np.floating):
            adataX = adata.X.astype(float)
        else:
            adataX = adata.X
        block_X = vals

    # --- 3) build a tiny AnnData for the new block ---
    new_var = pd.DataFrame(index=pd.Index(var_names, name=adata.var.index.name))
    block = ad.AnnData(X=block_X, obs=adata.obs.copy(), var=new_var)

    # --- 4) concatenate along variables (axis=1) so X and var update together ---
    out = ad.concat([adata, block], axis=1, join="outer", merge="first", label=None)

    # --- 5) set/patch feature_type column ---
    if feature_type_col not in out.var.columns:
        out.var[feature_type_col] = np.nan

    # mark existing genes if still NaN
    mask_new = out.var_names.isin(var_names)
    out.var.loc[~mask_new, feature_type_col] = out.var.loc[
        ~mask_new, feature_type_col
    ].fillna(feature_type_existing)
    out.var.loc[mask_new, feature_type_col] = feature_type_new

    return out


def _align_2d_obs(mat):
    if isinstance(mat, pd.DataFrame):
        if align == "strict":
            if not mat.index.equals(adata.obs_names):
                raise ValueError(
                    "obs index mismatch for DataFrame under 'strict' alignment."
                )
            return mat.reindex(adata.obs_names)
        elif align == "intersect":
            common = adata.obs_names.intersection(mat.index)
            return mat.reindex(common)
        elif align == "reindex":
            return mat.reindex(adata.obs_names).fillna(fill_value)
    return mat


def _align_2d_var(mat):
    if isinstance(mat, pd.DataFrame):
        if align == "strict":
            if not mat.index.equals(adata.var_names):
                raise ValueError(
                    "var index mismatch for DataFrame under 'strict' alignment."
                )
            return mat.reindex(adata.var_names)
        elif align == "intersect":
            common = adata.var_names.intersection(mat.index)
            return mat.reindex(common)
        elif align == "reindex":
            return mat.reindex(adata.var_names).fillna(fill_value)
    return mat

    if c == "X":
        if not overwrite and adata.X is not None:
            raise ValueError("X already present and overwrite=False.")
        adata.X = value
        return

    if c == "obs":
        ser = _align_obs_vector(value)
        if not overwrite and k in adata.obs:
            raise ValueError(f"obs['{k}'] already exists and overwrite=False.")
        adata.obs[k] = ser.values if isinstance(ser, pd.Series) else ser
        return

    if c == "var":
        ser = _align_var_vector(value)
        if not overwrite and k in adata.var:
            raise ValueError(f"var['{k}'] already exists and overwrite=False.")
        adata.var[k] = ser.values if isinstance(ser, pd.Series) else ser
        return


def _set_dictlike(dct, key, val):
    if not overwrite and key in dct:
        raise ValueError(f"Key '{c}/{key}' already exists and overwrite=False.")
    dct[key] = val

    if c == "uns":
        _set_dictlike(adata.uns, k, value)
        return

    if c == "layers":
        _set_dictlike(adata.layers, k, value)
        return

    if c == "obsm":
        val = _align_2d_obs(value)
        _set_dictlike(adata.obsm, k, val)
        return

    if c == "varm":
        val = _align_2d_var(value)
        _set_dictlike(adata.varm, k, val)
        return

    if c == "obsp":
        _set_dictlike(adata.obsp, k, value)
        return

    if c == "varp":
        _set_dictlike(adata.varp, k, value)
        return

    raise ValueError(f"Unknown container {c}")


def _is_obs_scoped(container: str) -> bool:
    return container in {"X", "layers", "obs", "obsm", "obsp"}


def _is_var_scoped(container: str) -> bool:
    return container in {"X", "layers", "var", "varm", "varp"}


def integrate_postanalysis(
    original_adata: ad.AnnData,
    postanalysis_adata: ad.AnnData,
    items: Optional[Union[Iterable[str], Dict[str, str]]] = None,
    *,
    default_same_path: bool = True,
    align: str = "reindex",  # 'strict' | 'intersect' | 'reindex'
    fill_value=np.nan,
    overwrite: bool = True,
    in_place: bool = True,
    report: bool = True,
    return_report: bool = False,
    # append certain sources to X as new vars
    append_to_X: Optional[Union[Iterable[str], Dict[str, Dict[str, Any]]]] = None,
) -> Union[ad.AnnData, Tuple[ad.AnnData, str]]:
    """
    Copy selected elements from `postanalysis_adata` into `original_adata`
    and optionally append selected sources (e.g. 'obsm/tangram_ct_pred') to X as new vars.

    `items` can be None (append-only use case).
    `append_to_X`:
      - list: ["obsm/tangram_ct_pred", ...]  -> defaults used
      - dict: {"obsm/tangram_ct_pred": {"var_prefix":"tangram_", "feature_type_new":"celltype_loadings"}}
    """
    if not in_place:
        original_adata = original_adata.copy()

    # ---- normalize mapping (items) ----
    if items is None:
        mapping: Dict[str, str] = {}
    elif isinstance(items, dict):
        mapping = dict(items)
    else:
        if not default_same_path:
            raise ValueError(
                "Provide a dict for custom destinations or set default_same_path=True."
            )
        mapping = {p: p for p in items}

    # ---- normalize append rules ----
    append_rules: Dict[str, Dict[str, Any]] = {}
    if append_to_X is not None:
        if isinstance(append_to_X, dict):
            append_rules = {k: dict(v) for k, v in append_to_X.items()}
        else:
            append_rules = {src: {} for src in append_to_X}

    # if both empty, nothing to do
    if not mapping and not append_rules:
        if report:
            print(
                "Integration report:\n- nothing to copy or append (both 'items' and 'append_to_X' are empty)."
            )
        return (
            original_adata
            if not return_report
            else (original_adata, "Integration report:\n- nothing to do.")
        )

    # precompute intersections for summary
    obs_intersection = original_adata.obs_names.intersection(
        postanalysis_adata.obs_names
    )
    var_intersection = original_adata.var_names.intersection(
        postanalysis_adata.var_names
    )
    n_obs_match = len(obs_intersection)
    n_var_match = len(var_intersection)

    lines: List[str] = []
    header = [
        "Integration report:",
        f"- original n_obs={original_adata.n_obs}, n_var={original_adata.n_vars}",
        f"- postanalysis n_obs={postanalysis_adata.n_obs}, n_var={postanalysis_adata.n_vars}",
        f"- alignment='{align}'",
        "",
    ]
    lines.extend(header)

    # ---------- iterate over union of sources ----------
    # preserve order: first the ones from mapping (if any), then the ones only in append_rules
    all_srcs = list(
        dict.fromkeys(
            list(mapping.keys()) + [k for k in append_rules.keys() if k not in mapping]
        )
    )

    for src_raw in all_srcs:
        src = _Path(src_raw)
        val = _fetch(postanalysis_adata, src)

        # Coerce to DF for proper alignment when working with obsm/varm
        if src.container == "obsm":
            val = _as_df_for_alignment(
                val, postanalysis_adata.obs_names, colname=src.key or "obsm_col"
            )
            val = _ensure_str_columns(val, prefix=(src.key or "obsm"))
        elif src.container == "varm":
            val = _as_df_for_alignment(
                val, postanalysis_adata.var_names, colname=src.key or "varm_col"
            )
            val = _ensure_str_columns(val, prefix=(src.key or "varm"))

        # A) append-to-X if requested for this source
        if src_raw in append_rules:
            # must be obs-aligned 2D block
            if not isinstance(val, pd.DataFrame):
                if src.container != "obsm":
                    raise ValueError(
                        f"append_to_X expects an obs-aligned 2D block; got {src.container} {type(val)}"
                    )
                val = _as_df_for_alignment(
                    val, postanalysis_adata.obs_names, colname=src.key or "feature"
                )
            block_df = _align_obs_df(
                val, original_adata.obs_names, align=align, fill_value=fill_value
            )

            opts = {
                "var_prefix": "",
                "feature_type_col": "feature_type",
                "feature_type_existing": "gene_expression",
                "feature_type_new": "celltype_loadings",
                "fill_for_sparse": 0.0,
                "nan_fill_for_X": None,  # NEW: set to e.g. 0.0 to fill NaNs everywhere
            }
            opts.update(append_rules[src_raw])

            # new_var_names = [f"{opts['var_prefix']}{c}" for c in block_df.columns]
            out_after = _append_block_to_X(
                original_adata,
                block_df,
                var_names=[f"{opts['var_prefix']}{c}" for c in block_df.columns],
                feature_type_col=opts["feature_type_col"],
                feature_type_existing=opts["feature_type_existing"],
                feature_type_new=opts["feature_type_new"],
                fill_for_sparse=opts["fill_for_sparse"],
                nan_fill_for_X=opts["nan_fill_for_X"],
            )
            original_adata = out_after
            lines.append(
                f"• {src_raw} ⇒ X (+{block_df.shape[1]} vars; feature_type='{opts['feature_type_new']}')"
            )

        # B) regular placement if this source is in mapping
        if src_raw in mapping:
            dst_raw = mapping[src_raw]
            dst = _Path(dst_raw)
            _place(
                original_adata,
                dst,
                val,
                align=align,
                fill_value=fill_value,
                overwrite=overwrite,
            )

            # per-item report
            obs_part = var_part = ""
            if _is_obs_scoped(src.container) or _is_obs_scoped(dst.container):
                obs_part = f"matched_obs={n_obs_match}/{original_adata.n_obs}"
            if _is_var_scoped(src.container) or _is_var_scoped(dst.container):
                var_part = f"matched_var={n_var_match}/{original_adata.n_vars}"
            parts = " | ".join([p for p in [obs_part, var_part] if p])
            lines.append(f"• {src_raw} → {dst_raw}" + (f"  [{parts}]" if parts else ""))

    report_text = "\n".join(lines)
    if report:
        print(report_text)

    return (original_adata, report_text) if return_report else original_adata


# taken from https://github.com/cellgeni/webatlas-pipeline/blob/main/bin/process_xenium.py
def xenium_to_anndata(
    path: str,
    spatial_as_pixel: bool = True,
    resolution: float = 0.2125,
    load_clusters: bool = True,
    load_embeddings: bool = True,
) -> sc.AnnData:
    """Function to create an AnnData object from Xenium output.

    Args:
        path (str): Path to a xenium output directory
        spatial_as_pixel (bool, optional): Boolean indicating whether spatial coordinates should be
        converted to pixels. Defaults to True.
        resolution (float, optional): Pixel resolution. Defaults to 0.2125.
        load_clusters (bool, optional): If cluster files should be included in the
            AnnData object. Defaults to True.
        load_embeddings (bool, optional): If embedding coordinates files should be included
            in the AnnData object. Defaults to True.

    Returns:
        AnnData: AnnData object created from the xenium output data
    """

    path = Path(path)

    matrix_file = os.path.join(path, "cell_feature_matrix.h5")
    cells_file = os.path.join(path, "cells.csv.gz")

    adata = sc.read_10x_h5(matrix_file)

    with open(os.path.join(path, "experiment.xenium"), "rt") as f:
        adata.uns["xenium"] = json.load(f)

    adata.obs = pd.read_csv(cells_file, compression="gzip", index_col="cell_id")

    adata.obsm["X_spatial"] = adata.obs[["x_centroid", "y_centroid"]].to_numpy()

    if spatial_as_pixel:
        adata.obsm["X_spatial"] = adata.obsm["X_spatial"] / resolution

    if load_clusters:
        for cluster in [
            d for d in (path / "analysis" / "clustering").iterdir() if d.is_dir()
        ]:
            cluster_name = cluster.name.replace("gene_expression_", "")
            cluster_df = pd.read_csv(
                cluster / "clusters.csv",
                index_col="Barcode",
            )

            clusters = cluster_df.reindex(adata.obs.index, fill_value="Undefined")
            adata.obs[cluster_name] = pd.Categorical(clusters["Cluster"].astype(str))

    if load_embeddings:
        embeddings = [
            ("umap", "2_components"),
            ("pca", "10_components"),
        ]
        for embedding, components in embeddings:
            components_name = (
                components
                if (path / "analysis" / embedding / components).exists()
                else f"gene_expression_{components}"
            )
            embedding_df = pd.read_csv(
                os.path.join(
                    path / "analysis" / embedding / components_name / "projection.csv"
                ),
                index_col="Barcode",
            )

            emb = embedding_df.reindex(adata.obs.index, fill_value=0)
            adata.obsm[f"X_{embedding}"] = emb.values

    # starting on v1.3 cell_id looks like "aaabinlp-1"
    # pd.Categorical.codes converts them to int this is done manually at this step
    # instead of reindex_anndata so we control what matches the label image
    # adata.obs = adata.obs.reset_index()
    # adata.obs.index = (pd.Categorical(adata.obs["cell_id"]).codes + 1).astype(str)

    return adata


def add_dataframe_to_obs(
    adata: ad.AnnData,
    df: pd.DataFrame,
    *,
    cell_id_col: Optional[str] = None,  # None -> use the first df column as ID
    columns: Optional[Iterable[str]] = None,  # None -> all df columns except ID
    prefix: str = "",
    suffix: str = "",
    overwrite: bool = True,  # refuse to overwrite existing obs cols / keys unless True
    in_place: bool = True,
    report: bool = True,
    return_report: bool = False,
    # NEW: save the whole DataFrame inside adata
    # - "obsm/<key>": store as obs-aligned table (rows aligned to adata.obs_names, ID col removed if auto-detected)
    # - "uns/<key>":  store as raw table indexed by cell IDs (ID col removed if auto-detected)
    save_full_df_to: Optional[str] = None,
) -> Union[ad.AnnData, Tuple[ad.AnnData, str]]:
    """
    Add selected columns from `df` into `adata.obs`, aligning by a cell ID.
    If `cell_id_col` is None, the first df column is used as the ID.

    Additionally, if `save_full_df_to` is provided, the entire DataFrame is saved into
    `adata.obsm[<key>]` (obs-aligned) or `adata.uns[<key>]` (raw), with the ID column
    *removed* if it was auto-detected (i.e., you didn't specify cell_id_col).

    Behavior:
      - Left-align to adata.obs index (no row additions/deletions).
      - Cells present only in df are skipped.
      - Cells present only in adata get NaN for added obs columns.
    """
    if not isinstance(df, pd.DataFrame):
        raise TypeError("df must be a pandas DataFrame.")

    # --- Choose the ID column ---
    autodetected_id = False
    if cell_id_col is None:
        if df.shape[1] == 0:
            raise ValueError("DataFrame has no columns to choose as an ID.")
        cell_id_col = df.columns[0]
        autodetected_id = True
    if cell_id_col not in df.columns:
        raise KeyError(f"'{cell_id_col}' not found in DataFrame columns.")

    tgt = adata if in_place else adata.copy()

    # --- Decide which columns to bring into obs ---
    if columns is None:
        take_cols = [c for c in df.columns if c != cell_id_col]
    else:
        take_cols = [c for c in columns if c != cell_id_col]
        missing = [c for c in take_cols if c not in df.columns]
        if missing:
            raise KeyError(f"Requested columns not found in df: {missing}")

    # Early out if nothing to add to obs
    added_cols: List[str] = []
    if len(take_cols) > 0:
        # unique rows by cell_id_col (last wins), index by ID
        work = (
            df[[cell_id_col] + take_cols]
            .drop_duplicates(subset=[cell_id_col], keep="last")
            .set_index(cell_id_col)
        )
        # align to adata.obs index
        aligned = work.reindex(tgt.obs_names)

        # destination names with prefix/suffix
        dest_cols = [f"{prefix}{c}{suffix}" for c in take_cols]

        collisions = [c for c in dest_cols if c in tgt.obs.columns]
        if collisions and not overwrite:
            raise ValueError(
                "Refusing to overwrite existing obs columns (set overwrite=True to allow): "
                + ", ".join(collisions)
            )

        aligned.columns = dest_cols
        for c in dest_cols:
            tgt.obs[c] = aligned[c].values  # NaN for unmatched cells
        added_cols = dest_cols

        # stats for matching
        n_total = tgt.n_obs
        n_matched = int(tgt.obs_names.isin(work.index).sum())
        n_skipped_df_rows = int(work.shape[0] - n_matched)
    else:
        n_total = tgt.n_obs
        n_matched = 0
        n_skipped_df_rows = 0

    # --- Optionally save the full DataFrame into adata.{obsm,uns} ---
    saved_full_info = None
    if save_full_df_to is not None:
        if "/" not in save_full_df_to:
            raise ValueError(
                "save_full_df_to must look like 'obsm/<key>' or 'uns/<key>'."
            )

        container, key = save_full_df_to.split("/", 1)
        container = container.strip().lower()
        key = key.strip()
        if container not in {"obsm", "uns"} or key == "":
            raise ValueError(
                "Only 'obsm/<key>' and 'uns/<key>' are supported for save_full_df_to."
            )

        # de-duplicate by ID and set index
        df_full = df.drop_duplicates(subset=[cell_id_col], keep="last").set_index(
            cell_id_col
        )

        # Drop ID column if we auto-detected it (as requested)
        if autodetected_id and cell_id_col in df_full.columns:
            df_full = df_full.drop(columns=[cell_id_col])

        if container == "obsm":
            # align rows to obs_names (left-join semantics)
            df_aligned = df_full.reindex(tgt.obs_names)
            if (key in tgt.obsm) and not overwrite:
                raise ValueError(f"obsm['{key}'] already exists and overwrite=False.")
            tgt.obsm[key] = df_aligned
            saved_full_info = f"obsm['{key}'] <- DataFrame aligned to obs (shape {df_aligned.shape[0]}×{df_aligned.shape[1]})"
        else:
            # 'uns': store raw table indexed by IDs (not aligned to obs)
            if (key in tgt.uns) and not overwrite:
                raise ValueError(f"uns['{key}'] already exists and overwrite=False.")
            tgt.uns[key] = df_full
            saved_full_info = f"uns['{key}'] <- DataFrame indexed by IDs (shape {df_full.shape[0]}×{df_full.shape[1]})"

    # --- Report ---
    lines = ["Add-to-obs report:"]
    if len(added_cols) > 0:
        lines += [
            f"- Used cell_id_col: {cell_id_col}"
            + (" (auto-detected as the first column)" if autodetected_id else ""),
            f"- Added columns ({len(added_cols)}): {', '.join(added_cols)}",
            f"- Matched obs: {n_matched}/{n_total} ({(n_matched / max(1, n_total)):.1%})",
            f"- Skipped df-only rows: {n_skipped_df_rows}",
        ]
    else:
        lines.append("- No obs columns added (no columns selected).")

    if saved_full_info:
        lines.append(f"- Saved full DataFrame to: {saved_full_info}")

    rep = "\n".join(lines)
    if report:
        print(rep)

    return (tgt, rep) if return_report else tgt
