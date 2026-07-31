#!/usr/bin/env python3
"""
Convert a 10x Xenium bundle directory into an AnnData .h5ad.

Prefer:
  - cell_feature_matrix.h5
Fallback:
  - cell_feature_matrix/ (MTX)

Optional:
  - cells.parquet or cells.csv.gz -> merged into adata.obs (best effort)
  - gene_panel.json, metrics_summary.csv, experiment.xenium -> stored in adata.uns
  - transcripts.parquet -> store path only (optional)
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import traceback
from pathlib import Path
from typing import dict, tuple

import numpy as np
import pandas as pd

import anndata as ad
import scanpy as sc


def parse_args():
    ap = argparse.ArgumentParser(
        description="Convert Xenium bundle directory to AnnData .h5ad"
    )
    ap.add_argument(
        "--bundle",
        required=True,
        type=str,
        help="Path to Xenium bundle/output directory",
    )
    ap.add_argument("--out", required=True, type=str, help="Output .h5ad path")
    ap.add_argument(
        "--sample_id",
        default=None,
        type=str,
        help="Sample ID (defaults to bundle dir name)",
    )
    ap.add_argument(
        "--store_transcripts_path",
        action="store_true",
        help="Do not load transcripts; just store transcripts.parquet path in adata.uns if present.",
    )
    ap.add_argument(
        "--fail_if_missing_cells_table",
        action="store_true",
        help="Error if cells.parquet/cells.csv.gz is not found. Default: proceed with matrix only.",
    )
    return ap.parse_args()


def _pick_existing(bundle: Path, candidates) -> Path | None:
    for rel in candidates:
        p = bundle / rel
        if p.exists():
            return p
    return None


def _sanitize_df_for_h5ad(df: pd.DataFrame) -> pd.DataFrame:
    """
    Make DataFrame safe for AnnData h5ad writing:
    - ensure column names are strings
    - ensure index is strings
    - coerce object columns to strings (avoids list/dict/Path objects)
    """
    df = df.copy()

    df.columns = [str(c) for c in df.columns]
    try:
        df.index = df.index.astype(str)
    except (TypeError, ValueError):
        df.index = df.index.map(str)

    for col in df.columns:
        if df[col].dtype == "object":
            df[col] = df[col].map(lambda x: str(x) if x is not None else None)

    return df


def _sanitize_uns(obj):
    """
    Recursively make `uns` content serializable / h5ad-safe.
    """
    if obj is None:
        return None
    if isinstance(obj, (str, int, float, bool, np.number)):
        return obj
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, (list, tuple)):
        return [_sanitize_uns(x) for x in obj]
    if isinstance(obj, dict):
        return {str(k): _sanitize_uns(v) for k, v in obj.items()}
    if isinstance(obj, np.ndarray):
        return obj
    if isinstance(obj, pd.Series):
        return obj.astype(str).tolist()
    if isinstance(obj, pd.DataFrame):
        return obj.astype(str).to_dict(orient="list")
    return str(obj)


def safe_write_h5ad(adata: ad.AnnData, out_path: Path):
    """
    Write AnnData to h5ad with defensive sanitization.
    """
    # obs/var names should be strings
    adata.obs_names = adata.obs_names.astype(str)
    adata.var_names = adata.var_names.astype(str)

    # sanitize obs/var
    if adata.obs is not None:
        adata.obs = _sanitize_df_for_h5ad(adata.obs)
    if adata.var is not None:
        adata.var = _sanitize_df_for_h5ad(adata.var)

    # sanitize uns
    if adata.uns is not None:
        adata.uns = _sanitize_uns(adata.uns)

    adata.write_h5ad(str(out_path))


def _read_cells_table(cells_path: Path) -> pd.DataFrame:
    if cells_path.suffix == ".parquet":
        return pd.read_parquet(str(cells_path))
    return pd.read_csv(str(cells_path), compression="infer")


def _read_metrics(metrics_path: Path) -> dict[str, str]:
    try:
        df = pd.read_csv(str(metrics_path))
    except (FileNotFoundError, pd.errors.EmptyDataError, pd.errors.ParserError) as e:
        return {"_warning": f"failed to read metrics_summary.csv: {e}"}

    cols = [c.lower() for c in df.columns]
    out: dict[str, str] = {}

    if len(df.columns) >= 2:
        key_col = None
        val_col = None
        for kc in ["metric", "name", "key", "parameter"]:
            if kc in cols:
                key_col = df.columns[cols.index(kc)]
                break
        for vc in ["value", "val"]:
            if vc in cols:
                val_col = df.columns[cols.index(vc)]
                break
        if key_col and val_col:
            for k, v in zip(df[key_col].astype(str), df[val_col].astype(str)):
                out[k] = v
            return out

    return {
        "_note": "unrecognized metrics_summary.csv format",
        "preview_rows": df.head(20).to_json(),
    }


def _read_gene_panel(gene_panel_path: Path) -> dict:
    try:
        return json.loads(gene_panel_path.read_text(encoding="utf-8"))
    except Exception as e:
        return {"_warning": f"failed to read gene_panel.json: {e}"}


def _load_count_matrix(bundle: Path) -> ad.AnnData:
    h5 = _pick_existing(bundle, ["cell_feature_matrix.h5"])
    if h5:
        adata = sc.read_10x_h5(str(h5))
        adata.var_names_make_unique()
        return adata

    mtx_dir = _pick_existing(bundle, ["cell_feature_matrix"])
    if mtx_dir and mtx_dir.is_dir():
        adata = sc.read_10x_mtx(
            str(mtx_dir), var_names="gene_symbols", make_unique=True
        )
        return adata

    raise FileNotFoundError(
        f"Could not find cell_feature_matrix.h5 or cell_feature_matrix/ in bundle: {bundle}"
    )


def _infer_spatial_cols(
    df: pd.DataFrame,
) -> tuple[str | None, str | None, str | None]:
    cols = list(df.columns)
    lower = {c.lower(): c for c in cols}

    def pick(prefixes):
        for p in prefixes:
            for key, orig in lower.items():
                if key == p or key.endswith(p) or p in key:
                    return orig
        return None

    x = pick(["x_centroid", "x_centroid_um", "x", "x_um", "center_x", "centroid_x"])
    y = pick(["y_centroid", "y_centroid_um", "y", "y_um", "center_y", "centroid_y"])
    z = pick(["z_centroid", "z_centroid_um", "z", "z_um", "center_z", "centroid_z"])
    return x, y, z


def _best_effort_join_obs(adata: ad.AnnData, cells_df: pd.DataFrame, sample_id: str):
    df = cells_df.copy()
    df.index = df.index.astype(str)

    obs_names = adata.obs_names.astype(str)

    colmap = {c.lower(): c for c in df.columns}
    candidates = []
    for k in [
        "barcode",
        "cell_barcode",
        "cellid",
        "cell_id",
        "cell",
        "cellname",
        "cell_name",
    ]:
        if k in colmap:
            candidates.append(colmap[k])

    def attempt_join(key_series: pd.Series, key_name: str) -> bool:
        tmp = df.copy()
        tmp["_join_key"] = key_series.astype(str)

        # direct match
        if tmp["_join_key"].isin(obs_names).any():
            tmp2 = tmp.set_index("_join_key")
            aligned = tmp2.reindex(obs_names)
            for c in aligned.columns:
                if c == "_join_key" or c in adata.obs.columns:
                    continue
                adata.obs[c] = aligned[c].values
            adata.uns["xenium_obs_join"] = {"method": "direct_match", "key": key_name}
            return True

        # try "cell_<id>" pattern
        obs_has_cell_prefix = np.any(
            [s.startswith("cell_") for s in obs_names[: min(1000, len(obs_names))]]
        )
        if obs_has_cell_prefix:
            prefixed = "cell_" + tmp["_join_key"].astype(str)
            if prefixed.isin(obs_names).any():
                tmp["_join_key2"] = prefixed
                tmp2 = tmp.set_index("_join_key2")
                aligned = tmp2.reindex(obs_names)
                for c in aligned.columns:
                    if c in ("_join_key", "_join_key2") or c in adata.obs.columns:
                        continue
                    adata.obs[c] = aligned[c].values
                adata.uns["xenium_obs_join"] = {
                    "method": "cell_prefix",
                    "key": key_name,
                }
                return True

        return False

    # try index first
    if attempt_join(df.index.to_series(), "cells_table_index"):
        return

    for col in candidates:
        if attempt_join(df[col], col):
            return

    # last resort: best overlap column
    best_col = None
    best_overlap = 0
    for c in df.columns:
        try:
            overlap = len(set(df[c]) & set(adata.obs_names))
        except (TypeError, ValueError) as e:
            logging.debug(f"Failed to calculate overlap for column {c}: {e}")
            continue
        if overlap > best_overlap:
            best_overlap = overlap
            best_col = c

    if (
        best_col is not None
        and best_overlap > 0
        and attempt_join(df[best_col], best_col)
    ):
        return

    adata.uns["xenium_obs_join"] = {
        "method": "none",
        "note": "No matching key found between matrix rows and cells.* table; metadata not merged.",
    }
    adata.obs["sample_id"] = sample_id


def _add_spatial(adata: ad.AnnData):
    cols = list(adata.obs.columns)
    lower = {c.lower(): c for c in cols}

    def pick(keys):
        for k in keys:
            if k in lower:
                return lower[k]
        for k in keys:
            for lk, orig in lower.items():
                if lk == k or lk.endswith(k) or k in lk:
                    return orig
        return None

    x = pick(["x_centroid", "x_centroid_um", "x", "x_um", "centroid_x"])
    y = pick(["y_centroid", "y_centroid_um", "y", "y_um", "centroid_y"])
    z = pick(["z_centroid", "z_centroid_um", "z", "z_um", "centroid_z"])

    if x and y:
        xy = np.vstack([adata.obs[x].to_numpy(), adata.obs[y].to_numpy()]).T
        adata.obsm["spatial"] = xy
        adata.uns["spatial"] = {"x_col": x, "y_col": y, "units": "unknown"}
    if z:
        adata.obs["z"] = adata.obs[z].to_numpy()
        if "spatial" in adata.uns:
            adata.uns["spatial"]["z_col"] = z


def _gene_panel_summary(gene_panel_path: Path) -> dict:
    """
    Extract a small, h5ad-safe summary from gene_panel.json.
    """
    try:
        obj = json.loads(gene_panel_path.read_text(encoding="utf-8"))
    except Exception as e:
        return {"_warning": f"failed to read/parse gene_panel.json: {e}"}

    summary: dict = {}
    # Common fields vary; keep only small scalar-ish values
    for k in [
        "name",
        "panel_name",
        "panel_version",
        "version",
        "organism",
        "reference_genome",
    ]:
        if k in obj and isinstance(obj[k], (str, int, float, bool)):
            summary[k] = obj[k]

    # Try to infer #targets without storing the full list
    # The path in your error suggests obj["payload"]["targets"]
    try:
        targets = obj.get("payload", {}).get("targets", None)
        if isinstance(targets, list):
            summary["n_targets"] = len(targets)
    except Exception as e:
        logging.warning(f"failed to infer n_targets from gene_panel: {e}")

    return summary


def main():
    args = parse_args()
    bundle = Path(args.bundle).resolve()
    out = Path(args.out).resolve()
    sample_id = args.sample_id or bundle.name

    if not bundle.is_dir():
        raise FileNotFoundError(f"--bundle is not a directory: {bundle}")

    adata = _load_count_matrix(bundle)
    adata.obs_names = adata.obs_names.astype(str)
    adata.var_names = adata.var_names.astype(str)

    adata.obs["sample_id"] = sample_id
    adata.uns["xenium_bundle"] = {"path": str(bundle), "sample_id": sample_id}

    cells_path = _pick_existing(bundle, ["cells.parquet", "cells.csv.gz", "cells.csv"])
    if cells_path:
        cells_df = _read_cells_table(cells_path)
        adata.uns["xenium_bundle"]["cells_table"] = str(cells_path)

        xcol, ycol, zcol = _infer_spatial_cols(cells_df)

        # Avoid None values in .uns for compatibility with older anndata readers
        # otherwise anndata_read_h5ad fails afterswards
        sp_cols = {}
        if xcol is not None:
            sp_cols["x"] = str(xcol)
        if ycol is not None:
            sp_cols["y"] = str(ycol)
        if zcol is not None:
            sp_cols["z"] = str(zcol)
        # If still want explicit keys, use empty string instead of None:
        # sp_cols = {"x": xcol or "", "y": ycol or "", "z": zcol or ""}

        _best_effort_join_obs(adata, cells_df, sample_id)
        _add_spatial(adata)
    else:
        if args.fail_if_missing_cells_table:
            raise FileNotFoundError(f"Missing cells table in bundle: {bundle}")
        adata.uns["xenium_obs_join"] = {
            "method": "skipped",
            "note": "No cells.parquet/csv found.",
        }

    gene_panel = _pick_existing(bundle, ["gene_panel.json"])
    if gene_panel:
        adata.uns["xenium_bundle"]["gene_panel_json"] = str(gene_panel)
        adata.uns["gene_panel_summary"] = _gene_panel_summary(gene_panel)
        # optional: keep raw JSON text for reproducibility
        adata.uns["gene_panel_json_text"] = gene_panel.read_text(encoding="utf-8")

    metrics = _pick_existing(bundle, ["metrics_summary.csv"])
    if metrics:
        adata.uns["metrics_summary"] = _read_metrics(metrics)
        adata.uns["xenium_bundle"]["metrics_summary_csv"] = str(metrics)

    experiment = _pick_existing(bundle, ["experiment.xenium"])
    if experiment:
        adata.uns["xenium_bundle"]["experiment_xenium"] = str(experiment)

    transcripts = _pick_existing(bundle, ["transcripts.parquet"])
    if transcripts and args.store_transcripts_path:
        adata.uns["xenium_bundle"]["transcripts_parquet"] = str(transcripts)

    inventory = [
        "analysis",
        "aux_outputs",
        "analysis_summary.html",
        "cell_boundaries.parquet",
        "cell_boundaries.csv.gz",
        "nucleus_boundaries.parquet",
        "nucleus_boundaries.csv.gz",
        "morphology.ome.tif",
        "morphology_focus",
        "cells.zarr.zip",
        "analysis.zarr.zip",
        "cell_feature_matrix.zarr.zip",
        "transcripts.zarr.zip",
    ]
    adata.uns["xenium_bundle"]["present"] = {
        k: (bundle / k).exists() for k in inventory
    }

    out.parent.mkdir(parents=True, exist_ok=True)
    safe_write_h5ad(adata, out)

    print(f"[xenium_bundle_to_h5ad] Wrote: {out}", file=sys.stderr)
    print(
        f"[xenium_bundle_to_h5ad] n_obs={adata.n_obs} n_vars={adata.n_vars}",
        file=sys.stderr,
    )
    if "spatial" in adata.obsm:
        print(
            f"[xenium_bundle_to_h5ad] spatial: shape={adata.obsm['spatial'].shape}",
            file=sys.stderr,
        )


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"[xenium_bundle_to_h5ad] ERROR: {e}", file=sys.stderr)
        traceback.print_exc()
        sys.exit(1)
