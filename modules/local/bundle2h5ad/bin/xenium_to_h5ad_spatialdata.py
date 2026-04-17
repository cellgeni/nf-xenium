#!/usr/bin/env python3
"""
Convert a 10x Xenium bundle directory into an AnnData .h5ad using spatialdata-io.

Reads the bundle with spatialdata_io.xenium(), extracts the cell × gene table,
enriches adata.uns with gene panel / metrics / bundle inventory (same keys as
the legacy xenium_bundle_to_h5ad.py), then writes to h5ad.

spatialdata-io handles:
  - count matrix (cell_feature_matrix.h5 / MTX fallback)
  - cell metadata from cells.parquet merged into adata.obs
  - spatial coordinates in adata.obsm["spatial"]
  - cell / nucleus boundary shapes
  - morphology images (loaded lazily; not written to h5ad)
"""

from __future__ import annotations

import argparse
import json
import sys
import traceback
from pathlib import Path
from typing import Dict, Optional

import anndata as ad
import pandas as pd
import spatialdata_io


# ---------------------------------------------------------------------------
# uns enrichment helpers (mirrors legacy script)
# ---------------------------------------------------------------------------

def _pick_existing(bundle: Path, candidates) -> Optional[Path]:
    for rel in candidates:
        p = bundle / rel
        if p.exists():
            return p
    return None


def _sanitize_uns(obj):
    if obj is None:
        return None
    if isinstance(obj, (str, int, float, bool)):
        return obj
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, (list, tuple)):
        return [_sanitize_uns(x) for x in obj]
    if isinstance(obj, dict):
        return {str(k): _sanitize_uns(v) for k, v in obj.items()}
    if isinstance(obj, pd.Series):
        return obj.astype(str).tolist()
    if isinstance(obj, pd.DataFrame):
        return obj.astype(str).to_dict(orient="list")
    return str(obj)


def _read_metrics(metrics_path: Path) -> Dict[str, str]:
    try:
        df = pd.read_csv(str(metrics_path))
    except Exception as e:
        return {"_warning": f"failed to read metrics_summary.csv: {e}"}

    cols = [c.lower() for c in df.columns]
    if len(df.columns) >= 2:
        key_col = next((df.columns[cols.index(k)] for k in ["metric", "name", "key", "parameter"] if k in cols), None)
        val_col = next((df.columns[cols.index(k)] for k in ["value", "val"] if k in cols), None)
        if key_col and val_col:
            return dict(zip(df[key_col].astype(str), df[val_col].astype(str)))

    return {"_note": "unrecognized metrics_summary.csv format", "preview_rows": df.head(20).to_json()}


def _gene_panel_summary(gene_panel_path: Path) -> Dict:
    try:
        obj = json.loads(gene_panel_path.read_text(encoding="utf-8"))
    except Exception as e:
        return {"_warning": f"failed to read/parse gene_panel.json: {e}"}

    summary: Dict = {}
    for k in ["name", "panel_name", "panel_version", "version", "organism", "reference_genome"]:
        if k in obj and isinstance(obj[k], (str, int, float, bool)):
            summary[k] = obj[k]
    try:
        targets = obj.get("payload", {}).get("targets", None)
        if isinstance(targets, list):
            summary["n_targets"] = len(targets)
    except Exception:
        pass
    return summary


def _enrich_uns(adata: ad.AnnData, bundle: Path, sample_id: str) -> None:
    """Add Xenium-specific metadata to adata.uns (same keys as legacy script)."""
    adata.uns["xenium_bundle"] = {"path": str(bundle), "sample_id": sample_id}

    gene_panel = _pick_existing(bundle, ["gene_panel.json"])
    if gene_panel:
        adata.uns["xenium_bundle"]["gene_panel_json"] = str(gene_panel)
        adata.uns["gene_panel_summary"] = _gene_panel_summary(gene_panel)
        adata.uns["gene_panel_json_text"] = gene_panel.read_text(encoding="utf-8")

    metrics = _pick_existing(bundle, ["metrics_summary.csv"])
    if metrics:
        adata.uns["metrics_summary"] = _read_metrics(metrics)
        adata.uns["xenium_bundle"]["metrics_summary_csv"] = str(metrics)

    experiment = _pick_existing(bundle, ["experiment.xenium"])
    if experiment:
        adata.uns["xenium_bundle"]["experiment_xenium"] = str(experiment)

    cells_path = _pick_existing(bundle, ["cells.parquet", "cells.csv.gz", "cells.csv"])
    if cells_path:
        adata.uns["xenium_bundle"]["cells_table"] = str(cells_path)

    inventory = [
        "analysis", "aux_outputs", "analysis_summary.html",
        "cell_boundaries.parquet", "cell_boundaries.csv.gz",
        "nucleus_boundaries.parquet", "nucleus_boundaries.csv.gz",
        "morphology.ome.tif", "morphology_focus",
        "cells.zarr.zip", "analysis.zarr.zip", "cell_feature_matrix.zarr.zip",
        "transcripts.zarr.zip",
    ]
    adata.uns["xenium_bundle"]["present"] = {k: (bundle / k).exists() for k in inventory}

    # sanitize so h5ad writing never chokes on Path objects etc.
    adata.uns = _sanitize_uns(adata.uns)


# ---------------------------------------------------------------------------
# table extraction
# ---------------------------------------------------------------------------

def _extract_table(sdata) -> ad.AnnData:
    """Pull the cell × gene AnnData out of a SpatialData object."""
    tables = sdata.tables
    if not tables:
        raise KeyError("SpatialData object contains no tables.")

    # spatialdata-io names the Xenium table "table" by default
    for key in ("table", "Table", "cell_table"):
        if key in tables:
            return tables[key]

    # fall back to the first (and usually only) table
    key = next(iter(tables))
    print(f"[xenium_to_h5ad] Using table key '{key}'", file=sys.stderr)
    return tables[key]


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def parse_args():
    ap = argparse.ArgumentParser(
        description="Convert Xenium bundle to AnnData .h5ad via spatialdata-io"
    )
    ap.add_argument("--bundle",    required=True,  help="Path to Xenium bundle directory")
    ap.add_argument("--out",       required=True,  help="Output .h5ad path")
    ap.add_argument("--sample_id", default=None,   help="Sample ID (defaults to bundle dir name)")
    ap.add_argument(
        "--no-images",
        action="store_true",
        default=True,
        help="Skip loading morphology images (default: True — images are heavy and not needed for Tangram)",
    )
    return ap.parse_args()


def main():
    args = parse_args()
    bundle    = Path(args.bundle).resolve()
    out       = Path(args.out).resolve()
    sample_id = args.sample_id or bundle.name

    if not bundle.is_dir():
        raise FileNotFoundError(f"--bundle is not a directory: {bundle}")

    print(f"[xenium_to_h5ad] Reading bundle with spatialdata-io: {bundle}", file=sys.stderr)

    imread_kwargs = {"level": 0} if not args.no_images else {}
    sdata = spatialdata_io.xenium(
        path=bundle,
        n_jobs=1,
        imread_kwargs=imread_kwargs,
        # do not load images / labels when only the table is needed
        **({"image": False, "label": False} if args.no_images else {}),
    )

    adata = _extract_table(sdata)

    # ensure string obs/var names for h5ad compatibility
    adata.obs_names = adata.obs_names.astype(str)
    adata.var_names = adata.var_names.astype(str)

    adata.obs["sample_id"] = sample_id

    # add the same uns metadata as the legacy script
    _enrich_uns(adata, bundle, sample_id)

    out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(str(out))

    print(f"[xenium_to_h5ad] Wrote: {out}", file=sys.stderr)
    print(f"[xenium_to_h5ad] n_obs={adata.n_obs}  n_vars={adata.n_vars}", file=sys.stderr)
    if "spatial" in adata.obsm:
        print(f"[xenium_to_h5ad] obsm['spatial']: shape={adata.obsm['spatial'].shape}", file=sys.stderr)


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"[xenium_to_h5ad] ERROR: {e}", file=sys.stderr)
        traceback.print_exc()
        sys.exit(1)
