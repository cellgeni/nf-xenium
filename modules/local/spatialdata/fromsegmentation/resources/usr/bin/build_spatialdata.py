#!/usr/bin/env python3
"""Build a SpatialData object from a Xenium bundle and a new segmentation, without Xenium Ranger.

The segmentation is given in one of two forms:

  polygons        --cells only. Each transcript is assigned to the cell polygon that contains it
                  (observed x/y; a transcript on a shared edge or in overlapping polygons goes to the
                  first one in the file). Polygons with no transcripts are kept as empty cells.
  transcript ids  --cells and --assignments. The assignment CSV (transcript_id, cell, is_noise, as
                  written by proseg-to-baysor, Baysor and segger) decides which cell each transcript
                  belongs to; --cells only gives the cell shapes (e.g. the concave hulls of each
                  cell's transcripts). Every polygon is a cell in the table, so the polygon ids must
                  match the CSV's cell ids.

--cells must be in microns (the transcripts' coordinate space).

The output follows spatialdata-io's Xenium reader, so it can be used like a SpatialData object read
from a Xenium Ranger bundle. Shapes and points keep micron coordinates and are mapped to the "global"
coordinate system (morphology image pixels) by a Scale(1 / pixel_size) from experiment.xenium:
  images/morphology_focus  the bundle's morphology focus image (unless --no-images)
  shapes/cell_boundaries   the cell polygons, indexed by cell_id
  points/transcripts       all transcripts; cell_id is the new assignment ("UNASSIGNED" if none),
                           xenium_cell_id the bundle's original one
  tables/table             cells x genes counts of assigned gene transcripts with qv >= --min-qv,
                           annotating cell_boundaries (region_key "region", instance_key "cell_id").
                           Genes are the bundle's Gene Expression features (cell_feature_matrix.h5), in
                           its order, so tables from different samples and methods line up.
The table is also written as --output-h5ad, with the cell centroids (microns) in obsm["spatial"].

The store is zarr v3. Images are stored in --shard-size x --shard-size shards of --chunk-size x
--chunk-size chunks, one channel per chunk. The metadata of the store and of each element is
consolidated, so each element can also be opened as a zarr root of its own.

--output-qc-dir writes the new segmentation's results under Xenium Ranger's file names, for MultiQC's
Xenium module (and the xenium_extra plugin), which finds its inputs by file name:
  metrics_summary.csv      the bundle's, with the metrics that depend on the cells recomputed and those
                           this script cannot recompute (nuclei, segmentation stains, polygon repairs) blank
  experiment.xenium        copied from the bundle
  cells.parquet            per-cell counts and areas (nucleus_area is empty: there are no nuclei)
  cell_feature_matrix.h5   the table's counts in 10x HDF5 format
transcripts.parquet is left out: its plots do not depend on the segmentation and are in the
before-resegmentation report.
"""
import argparse
import contextlib
import functools
import json
import logging
import os
import sys
import warnings
from pathlib import Path

VERSION = "0.3.0"
UNASSIGNED = "UNASSIGNED"
SHAPES_KEY = "cell_boundaries"
POINTS_KEY = "transcripts"
TABLE_KEY = "table"
# Feature names of non-gene codewords in Xenium bundles that predate the is_gene/codeword_category columns.
CONTROL_PATTERN = r"^(NegControl|BLANK_|UnassignedCodeword|DeprecatedCodeword|Intergenic|antisense_)"

LOGGER = logging.getLogger("build_spatialdata")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--version", action="version", version=VERSION)
    p.add_argument("--bundle", required=True, help="Xenium bundle directory (transcripts.parquet, morphology_focus/)")
    p.add_argument("--cells", required=True, help="Cell polygons (GeoJSON, microns)")
    p.add_argument("--assignments", default=None,
                   help="Transcript assignment CSV (transcript_id, cell, is_noise). If given, transcripts are "
                        "assigned from it; otherwise by point-in-polygon on --cells.")
    p.add_argument("--output-zarr", required=True, help="Output SpatialData .zarr")
    p.add_argument("--output-h5ad", required=True, help="Output AnnData .h5ad (the table)")
    p.add_argument("--output-qc-dir", default=None,
                   help="Also write Xenium Ranger-style QC files (metrics_summary.csv, cells.parquet, ...) "
                        "for MultiQC to this directory; its name becomes the MultiQC sample name")
    p.add_argument("--transcripts", default="transcripts.parquet",
                   help="Transcripts file, relative to --bundle (default transcripts.parquet)")
    p.add_argument("--sample-id", default=None, help="Stored in obs['sample_id'] (default: bundle name)")
    p.add_argument("--segmentation-method", default=None, help="Stored in obs['segmentation_method'] and uns")
    p.add_argument("--min-qv", type=float, default=20.0,
                   help="Count only transcripts with qv >= this, as Xenium Ranger does (default 20; 0 counts all)")
    p.add_argument("--batch-size", type=int, default=5_000_000,
                   help="Transcripts per batch for point-in-polygon assignment (default 5,000,000)")
    p.add_argument("--no-images", action="store_true", help="Do not add the morphology focus image")
    p.add_argument("--tmp-dir", default=".", help="Where the intermediate assigned-transcripts parquet goes")
    p.add_argument("--shard-size", type=int, default=8192,
                   help="Image shard size in pixels (y and x; default 8192). 0 writes the images unsharded, "
                        "in --chunk-size chunks.")
    p.add_argument("--chunk-size", type=int, default=1024,
                   help="Image chunk size in pixels (y and x; default 1024). Must divide --shard-size.")
    args = p.parse_args(argv)
    if args.chunk_size <= 0:
        p.error("--chunk-size must be positive")
    if args.shard_size > 0 and args.shard_size % args.chunk_size:
        p.error(f"--shard-size ({args.shard_size}) must be a multiple of --chunk-size ({args.chunk_size})")
    return args


# ----------------------------------------------------------------------------------------------- cells

def _feature_id(feature, geometry, idx):
    """Cell id of a GeoJSON feature: feature.id, a properties id field, Baysor's geometry.cell, or its index."""
    if isinstance(feature, dict):
        if feature.get("id") is not None:
            return str(feature["id"])
        props = feature.get("properties") or {}
        for key in ("cell_id", "id", "cell", "label", "name"):
            if props.get(key) is not None:
                return str(props[key])
    if isinstance(geometry, dict) and geometry.get("cell") is not None:
        return str(geometry["cell"])
    return f"cell-{idx}"


def read_cells(path):
    """Read cell polygons from a GeoJSON FeatureCollection, GeometryCollection (Baysor) or bare geometry list."""
    import geopandas as gpd
    import numpy as np
    import shapely

    with open(path) as fh:
        payload = json.load(fh)
    if isinstance(payload, dict) and payload.get("type") == "FeatureCollection":
        items = [(f, f.get("geometry")) for f in payload.get("features") or []]
    elif isinstance(payload, dict) and payload.get("type") == "GeometryCollection":
        items = [(None, g) for g in payload.get("geometries") or []]
    elif isinstance(payload, dict) and payload.get("type") == "Feature":
        items = [(payload, payload.get("geometry"))]
    elif isinstance(payload, list):
        items = [(f, f.get("geometry")) if isinstance(f, dict) and f.get("type") == "Feature" else (None, f)
                 for f in payload]
    else:
        sys.exit(f"{path}: not a GeoJSON FeatureCollection or GeometryCollection")

    ids, geoms = [], []
    for idx, (feature, geometry) in enumerate(items):
        if not isinstance(geometry, dict) or geometry.get("type") not in ("Polygon", "MultiPolygon"):
            continue
        geom = shapely.geometry.shape({"type": geometry["type"], "coordinates": geometry["coordinates"]})
        ids.append(_feature_id(feature, geometry, idx))
        geoms.append(geom)
    if not geoms:
        sys.exit(f"{path}: no Polygon/MultiPolygon features")

    geoms = np.asarray(geoms, dtype=object)
    invalid = ~shapely.is_valid(geoms)
    if invalid.any():
        geoms[invalid] = shapely.make_valid(geoms[invalid])
        # make_valid can return a GeometryCollection with stray lines/points; keep the polygonal part.
        geoms[invalid] = [_polygonal(g) for g in geoms[invalid]]
    keep = ~shapely.is_empty(geoms) & (shapely.area(geoms) > 0)
    gdf = gpd.GeoDataFrame({"cell_id": ids}, geometry=list(geoms)).loc[keep]

    dup = gdf["cell_id"].duplicated(keep=False)
    if dup.any():
        LOGGER.warning("%d polygons share a cell id with another; merging them into one (Multi)Polygon per id.",
                       int(dup.sum()))
        gdf = gdf.dissolve(by="cell_id", sort=False).reset_index()
    gdf = gdf.set_index("cell_id")
    gdf.index = gdf.index.astype(str)
    LOGGER.info("cells: %d polygons read (%d invalid repaired, %d empty dropped)",
                len(gdf), int(invalid.sum()), int((~keep).sum()))
    return gdf


def _polygonal(geom):
    import shapely

    if geom.geom_type in ("Polygon", "MultiPolygon"):
        return geom
    parts = [g for g in getattr(geom, "geoms", []) if g.geom_type in ("Polygon", "MultiPolygon")]
    return shapely.union_all(parts) if parts else shapely.Polygon()


# ----------------------------------------------------------------------------------------- transcripts

def normalize_transcripts(frame, schema):
    """Normalise a transcripts (Lazy)Frame: string feature names, and the bundle's cell_id kept as
    xenium_cell_id so cell_id can hold the new assignment."""
    import polars as pl

    exprs = []
    if schema["feature_name"] == pl.Binary:
        exprs.append(pl.col("feature_name").cast(pl.String))
    if "cell_id" in schema:
        exprs.append(pl.col("cell_id").cast(pl.String).alias("xenium_cell_id"))
    frame = frame.with_columns(exprs) if exprs else frame
    return frame.drop("cell_id", strict=False)


def assign_by_transcript_ids(transcripts, assignments, out_path):
    """Transcripts + cell_id from the assignment CSV, written to out_path. Returns the number assigned."""
    import polars as pl

    tx = pl.scan_parquet(transcripts)
    schema = tx.collect_schema()
    is_noise = pl.col("is_noise").cast(pl.String).str.strip_chars().str.to_lowercase().is_in(["true", "1"])
    asg = (
        pl.scan_csv(assignments,
                    schema_overrides={"transcript_id": pl.UInt64, "cell": pl.String, "is_noise": pl.String})
        .filter(~is_noise & pl.col("cell").is_not_null() & (pl.col("cell").str.strip_chars() != ""))
        .select("transcript_id", pl.col("cell").str.strip_chars().alias("cell_id"))
    )
    tx_ids = tx.select(pl.col("transcript_id").cast(pl.UInt64))
    missing = asg.join(tx_ids, on="transcript_id", how="anti").select(pl.len()).collect(engine="streaming").item()
    if missing:
        sys.exit(f"{missing} assigned transcripts in {assignments} are not in {transcripts}")
    dup = (asg.group_by("transcript_id").len().filter(pl.col("len") > 1).select(pl.len())
           .collect(engine="streaming").item())
    if dup:
        sys.exit(f"{dup} transcripts are assigned to more than one cell in {assignments}")

    (
        normalize_transcripts(tx, schema)
        .with_columns(pl.col("transcript_id").cast(pl.UInt64))
        .join(asg, on="transcript_id", how="left")
        .with_columns(pl.col("cell_id").fill_null(UNASSIGNED))
        .sink_parquet(out_path)
    )
    n = pl.scan_parquet(out_path).filter(pl.col("cell_id") != UNASSIGNED).select(pl.len()).collect().item()
    return n


def assign_by_polygons(transcripts, cells, out_path, batch_size):
    """Transcripts + cell_id of the polygon containing each one, written to out_path. Returns the number assigned."""
    import numpy as np
    import polars as pl
    import pyarrow.parquet as pq
    import shapely

    tree = shapely.STRtree(np.asarray(cells.geometry.values, dtype=object))
    cell_ids = pl.Series("cell_id", cells.index.to_list(), dtype=pl.String)
    pf = pq.ParquetFile(transcripts)
    schema = pl.from_arrow(pf.schema_arrow.empty_table()).schema
    writer = None
    n_total = n_assigned = n_multi = 0
    try:
        for batch in pf.iter_batches(batch_size=batch_size):
            df = normalize_transcripts(pl.from_arrow(batch), schema)
            pts = shapely.points(df["x_location"].to_numpy().astype(np.float64),
                                 df["y_location"].to_numpy().astype(np.float64))
            pt_idx, cell_idx = tree.query(pts, predicate="intersects")
            del pts
            # A point in several polygons goes to the first one in the file (lowest index).
            order = np.lexsort((cell_idx, pt_idx))
            pt_idx, cell_idx = pt_idx[order], cell_idx[order]
            first = np.ones(len(pt_idx), dtype=bool)
            first[1:] = pt_idx[1:] != pt_idx[:-1]
            n_multi += int(len(np.unique(pt_idx[~first])))
            idx = np.full(df.height, -1, dtype=np.int64)
            idx[pt_idx[first]] = cell_idx[first]
            gather = pl.Series(idx).replace(-1, None)
            df = df.with_columns(cell_ids.gather(gather).fill_null(UNASSIGNED).alias("cell_id"))
            table = df.to_arrow()
            if writer is None:
                writer = pq.ParquetWriter(out_path, table.schema)
            writer.write_table(table)
            n_total += df.height
            n_assigned += int(first.sum())
            LOGGER.info("assigned %d / %d transcripts so far", n_assigned, n_total)
    finally:
        if writer is not None:
            writer.close()
    if n_multi:
        LOGGER.warning("%d transcripts fall in more than one polygon (overlap or shared edge); "
                       "each went to the first polygon in the file.", n_multi)
    return n_assigned


# -------------------------------------------------------------------------------------------- counting

def gene_mask(schema):
    """Polars expression selecting gene transcripts (not control probes/codewords)."""
    import polars as pl

    if "is_gene" in schema:
        return pl.col("is_gene").cast(pl.Boolean)
    if "codeword_category" in schema:
        return pl.col("codeword_category").is_in(["predesigned_gene", "custom_gene"])
    return ~pl.col("feature_name").str.contains(CONTROL_PATTERN)


def panel_genes(bundle):
    """(names, ids) of the Gene Expression features in the bundle's cell_feature_matrix.h5, or None."""
    h5 = Path(bundle) / "cell_feature_matrix.h5"
    if not h5.exists():
        return None
    import h5py

    with h5py.File(h5, "r") as fh:
        feats = fh["matrix/features"]
        dec = lambda arr: [v.decode() if isinstance(v, bytes) else str(v) for v in arr[:]]  # noqa: E731
        names, ids, types = dec(feats["name"]), dec(feats["id"]), dec(feats["feature_type"])
    keep = [i for i, t in enumerate(types) if t == "Gene Expression"]
    return [names[i] for i in keep], [ids[i] for i in keep]


def count_matrix(assigned_path, cells, min_qv, panel):
    """Cells x genes count matrix (CSR, float32), gene names and ids, and per-cell control counts."""
    import numpy as np
    import polars as pl
    import scipy.sparse as sp

    lf = pl.scan_parquet(assigned_path)
    schema = lf.collect_schema()
    is_gene = gene_mask(schema)
    passed = (pl.col("cell_id") != UNASSIGNED)
    if min_qv > 0 and "qv" in schema:
        passed = passed & (pl.col("qv") >= min_qv)
    elif min_qv > 0:
        LOGGER.warning("transcripts have no qv column; --min-qv %s is not applied.", min_qv)

    seen = (lf.filter(is_gene).select(pl.col("feature_name").unique()).collect(engine="streaming")
            .to_series().sort().to_list())
    if panel is None:
        LOGGER.warning("no cell_feature_matrix.h5 in the bundle; genes are those seen in the transcripts.")
        genes, gene_ids = seen, seen
    else:
        genes, gene_ids = panel
        extra = sorted(set(seen) - set(genes))
        if extra:
            LOGGER.warning("%d gene features in the transcripts are not in cell_feature_matrix.h5; adding them: %s",
                           len(extra), ", ".join(extra[:10]))
            genes, gene_ids = genes + extra, gene_ids + extra
    if len(set(genes)) != len(genes):
        sys.exit("duplicate gene names in the panel")
    high_quality = pl.lit(True)
    if min_qv > 0 and "qv" in schema:
        high_quality = pl.col("qv") >= min_qv
    n_high_quality = int(lf.filter(high_quality & is_gene).select(pl.len()).collect(engine="streaming").item())
    pairs = (lf.filter(passed & is_gene).group_by("cell_id", "feature_name").len()
             .collect(engine="streaming"))
    controls = (lf.filter(passed & ~is_gene).group_by("cell_id").len()
                .collect(engine="streaming"))

    cell_index = pl.DataFrame({"cell_id": cells.index.to_list(),
                               "row": np.arange(len(cells), dtype=np.int64)})
    gene_index = pl.DataFrame({"feature_name": genes, "col": np.arange(len(genes), dtype=np.int64)})
    pairs = pairs.join(gene_index, on="feature_name", how="left").join(cell_index, on="cell_id", how="left")
    orphan = pairs.filter(pl.col("row").is_null())
    if orphan.height:
        # Only possible with --assignments whose cells have no polygon (e.g. the tool's own polygons).
        LOGGER.warning("%d transcripts are assigned to %d cells that have no polygon; they stay assigned in "
                       "points/transcripts but are left out of the table.",
                       int(orphan["len"].sum()), orphan["cell_id"].n_unique())
        pairs = pairs.filter(pl.col("row").is_not_null())

    X = sp.csr_matrix(
        (pairs["len"].to_numpy().astype(np.float32), (pairs["row"].to_numpy(), pairs["col"].to_numpy())),
        shape=(len(cells), len(genes)),
    )
    control_counts = (cell_index.join(controls, on="cell_id", how="left")
                      .sort("row")["len"].fill_null(0).to_numpy().astype(np.int64))
    return X, genes, gene_ids, control_counts, n_high_quality


# ---------------------------------------------------------------------------------------------- output

def pixel_size(bundle):
    """Microns per morphology-image pixel, from experiment.xenium."""
    path = Path(bundle) / "experiment.xenium"
    if not path.exists():
        sys.exit(f"{path} not found: it gives the pixel size that maps microns to the image")
    with open(path) as fh:
        value = json.load(fh).get("pixel_size")
    if not value:
        sys.exit(f"{path} has no pixel_size")
    return float(value)


def build_table(cells, X, genes, gene_ids, control_counts, sample_id, method, provenance):
    import anndata as ad
    import numpy as np
    import pandas as pd
    import shapely
    from spatialdata.models import TableModel

    centroids = shapely.centroid(np.asarray(cells.geometry.values, dtype=object))
    obs = pd.DataFrame(index=pd.Index(cells.index.to_list(), name=None, dtype=str))
    obs["cell_id"] = cells.index.to_list()
    obs["region"] = pd.Categorical([SHAPES_KEY] * len(cells))
    obs["transcript_counts"] = np.asarray(X.sum(axis=1)).ravel().astype(np.int64)
    obs["control_counts"] = control_counts
    obs["total_counts"] = obs["transcript_counts"] + obs["control_counts"]
    obs["cell_area"] = shapely.area(np.asarray(cells.geometry.values, dtype=object))
    obs["x_centroid"] = shapely.get_x(centroids)
    obs["y_centroid"] = shapely.get_y(centroids)
    obs["sample_id"] = sample_id
    if method:
        obs["segmentation_method"] = method
    var = pd.DataFrame(index=pd.Index(genes, dtype=str))
    var["gene_ids"] = gene_ids
    var["feature_types"] = "Gene Expression"

    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.obsm["spatial"] = obs[["x_centroid", "y_centroid"]].to_numpy()
    adata.uns["spatialdata_from_segmentation"] = provenance
    return TableModel.parse(adata, region=SHAPES_KEY, region_key="region", instance_key="cell_id")


# Metrics in metrics_summary.csv that depend on the segmentation but are not recomputed here: left blank
# rather than carried over from the bundle's original segmentation.
QC_BLANK_METRICS = (
    "nuclear_transcripts_per_100um2",
    "negative_control_probe_counts_per_control_per_cell",
    "genomic_control_probe_counts_per_control_per_cell",
    "estimated_number_of_false_positive_transcripts_per_cell",
    "estimated_number_of_false_positive_transcripts_per_cell_including_genomic_counts",
    "median_predesigned_genes_per_cell",
    "median_custom_genes_per_cell",
    "median_predesigned_transcripts_per_cell",
    "median_custom_transcripts_per_cell",
)
QC_BLANK_PREFIXES = ("segmented_cell_", "fraction_of_", "number_of_")


def write_qc_dir(qc_dir, bundle, table, n_high_quality, method):
    """Xenium Ranger-named QC files for MultiQC's Xenium module (see the module docstring)."""
    import csv
    import shutil

    import h5py
    import numpy as np
    import pandas as pd

    qc_dir = Path(qc_dir)
    qc_dir.mkdir(parents=True, exist_ok=True)
    obs, X = table.obs, table.X.tocsr()
    n_cells = X.shape[0]
    genes_per_cell = np.diff(X.indptr)
    tx_per_cell = obs["transcript_counts"].to_numpy()
    # Xenium Ranger's medians are over cells with at least one transcript.
    nonempty = tx_per_cell > 0
    median = lambda values: float(np.median(values[nonempty])) if nonempty.any() else 0.0  # noqa: E731

    shutil.copyfile(Path(bundle) / "experiment.xenium", qc_dir / "experiment.xenium")

    header, row = [], []
    src = Path(bundle) / "metrics_summary.csv"
    if src.exists():
        with open(src, newline="") as fh:
            rows = list(csv.reader(fh))
        if len(rows) >= 2:
            header, row = rows[0], rows[1]
    metrics = dict(zip(header, row))
    for key in header:
        if key in QC_BLANK_METRICS or key.startswith(QC_BLANK_PREFIXES):
            metrics[key] = ""
    total_area = float(obs["cell_area"].sum())
    region_area = float(metrics["region_area"]) if metrics.get("region_area") else None
    metrics.update({
        "total_cell_area": total_area,
        "num_cells_detected": n_cells,
        "fraction_empty_cells": float((tx_per_cell == 0).mean()) if n_cells else 0.0,
        "cells_per_100um2": 100.0 * n_cells / region_area if region_area else "",
        "fraction_transcripts_assigned": float(X.sum()) / n_high_quality if n_high_quality else 0.0,
        "median_genes_per_cell": median(genes_per_cell),
        "median_transcripts_per_cell": median(tx_per_cell),
    })
    with open(qc_dir / "metrics_summary.csv", "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(list(metrics))
        writer.writerow(list(metrics.values()))

    cells = pd.DataFrame({
        "cell_id": obs["cell_id"].astype(str).to_numpy(),
        "x_centroid": obs["x_centroid"].to_numpy(),
        "y_centroid": obs["y_centroid"].to_numpy(),
        "transcript_counts": obs["transcript_counts"].to_numpy(),
        "control_counts": obs["control_counts"].to_numpy(),
        "total_counts": obs["total_counts"].to_numpy(),
        "cell_area": obs["cell_area"].to_numpy(),
        "nucleus_area": np.full(n_cells, np.nan),
        "segmentation_method": method or "",
    })
    cells.to_parquet(qc_dir / "cells.parquet", index=False)

    # 10x HDF5 (features x barcodes, CSC): the CSR arrays of the cells x genes table, as is.
    var = table.var
    enc = lambda values: np.array([str(v).encode() for v in values], dtype=object)  # noqa: E731
    with h5py.File(qc_dir / "cell_feature_matrix.h5", "w") as fh:
        m = fh.create_group("matrix")
        str_dt = h5py.special_dtype(vlen=bytes)
        m.create_dataset("barcodes", data=enc(obs["cell_id"]), dtype=str_dt)
        m.create_dataset("data", data=X.data.astype(np.int32), compression="gzip")
        m.create_dataset("indices", data=X.indices.astype(np.int64), compression="gzip")
        m.create_dataset("indptr", data=X.indptr.astype(np.int64))
        m.create_dataset("shape", data=np.array([X.shape[1], X.shape[0]], dtype=np.int32))
        f = m.create_group("features")
        f.create_dataset("_all_tag_keys", data=enc(["genome"]), dtype=str_dt)
        f.create_dataset("feature_type", data=enc(var["feature_types"]), dtype=str_dt)
        f.create_dataset("genome", data=enc(["Unknown"] * len(var)), dtype=str_dt)
        f.create_dataset("id", data=enc(var["gene_ids"]), dtype=str_dt)
        f.create_dataset("name", data=enc(var.index), dtype=str_dt)
    LOGGER.info("wrote MultiQC files to %s", qc_dir)


@contextlib.contextmanager
def chunked_image_writes(shard_size, chunk_size):
    """Make SpatialData.write() store images in chunk_size chunks, grouped into shard_size shards (zarr v3).

    spatialdata has no option for this, so its write_image is wrapped while the write runs to pass
    `storage_options` on to ome-zarr, which rechunks the dask array to the shard (or chunk) shape so each
    dask task writes whole shards. Images are (c, y, x), with one channel per chunk.

    This relies on spatialdata internals (SpatialData._write_element importing write_image from
    spatialdata._io at call time), as PaSTa's to_spatialdata.py does; checked with spatialdata 0.8.0 and
    0.9.0. Recheck after upgrading spatialdata.
    """
    import spatialdata._io as sdio

    options = {"chunks": (1, chunk_size, chunk_size)}
    if shard_size > 0:
        options["shards"] = (1, shard_size, shard_size)
    original = sdio.write_image

    @functools.wraps(original)
    def write_image(*args, storage_options=None, **kwargs):
        return original(*args, storage_options=storage_options or dict(options), **kwargs)

    sdio.write_image = write_image
    try:
        yield
    finally:
        sdio.write_image = original


def check_zarr_v3(store_path):
    """Fail if any group or array of the store was written as zarr v2."""
    v2_files = [os.path.join(dirpath, name)
                for dirpath, _, filenames in os.walk(store_path)
                for name in filenames if name in (".zgroup", ".zarray", ".zattrs", ".zmetadata")]
    if v2_files:
        sys.exit(f"{store_path}: {len(v2_files)} zarr v2 metadata file(s) written, e.g. {v2_files[:3]}")


def consolidate_zarr_metadata(store_path):
    """Consolidate the metadata of every element of a written SpatialData store, and of the store itself.

    Each element (images/morphology_focus, tables/table, ...) is a zarr group that tools such as viewers
    open as a zarr root of its own, so each gets its own consolidated metadata (in its zarr.json, for zarr
    v3). The store root is consolidated last so that it covers the updated element metadata.
    """
    import zarr

    with warnings.catch_warnings():
        # zarr warns that the points/shapes parquet files are not zarr nodes, and that v3 consolidated
        # metadata is not in the spec: both expected here.
        warnings.filterwarnings("ignore", message=".*parquet.*")
        warnings.filterwarnings("ignore", message="Consolidated metadata is currently")
        root = zarr.open_group(store_path, mode="r", use_consolidated=False)
        for element_type, type_group in root.groups():
            for element_name, _ in type_group.groups():
                element_path = os.path.join(store_path, element_type, element_name)
                LOGGER.info("consolidating zarr metadata of %s", element_path)
                zarr.consolidate_metadata(element_path)
        LOGGER.info("consolidating zarr metadata of %s", store_path)
        zarr.consolidate_metadata(store_path)


def write_sdata(sdata, path, shard_size, chunk_size):
    """Write sdata as a zarr v3 store with chunked (and sharded) images and consolidated metadata."""
    import zarr

    if int(zarr.__version__.split(".")[0]) < 3:
        sys.exit(f"zarr {zarr.__version__} is installed; writing zarr v3 with sharding needs zarr >= 3")
    with chunked_image_writes(shard_size, chunk_size):
        sdata.write(path, overwrite=True)
    check_zarr_v3(path)
    consolidate_zarr_metadata(path)


def read_images(bundle):
    import spatialdata_io as sdio

    sdata = sdio.xenium(
        str(bundle),
        cells_boundaries=False,
        nucleus_boundaries=False,
        cells_as_circles=False,
        cells_labels=False,
        nucleus_labels=False,
        transcripts=False,
        morphology_mip=False,
        morphology_focus=True,
        aligned_images=False,
        cells_table=False,
    )
    return dict(sdata.images)


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    args = parse_args(argv)
    # Imported after argument parsing so --version works without the scientific stack.
    import dask.dataframe as dd
    import pandas as pd
    import polars as pl
    import spatialdata as sd
    from spatialdata.models import PointsModel, ShapesModel
    from spatialdata.transformations import Scale

    bundle = Path(args.bundle)
    transcripts = bundle / args.transcripts
    if not transcripts.exists():
        sys.exit(f"{transcripts} not found")
    sample_id = args.sample_id or bundle.resolve().name
    mode = "transcript_ids" if args.assignments else "polygons"
    px = pixel_size(bundle)
    to_global = {"global": Scale([1.0 / px, 1.0 / px], axes=("x", "y"))}

    cells = read_cells(args.cells)
    assigned_path = Path(args.tmp_dir) / f".{Path(args.output_zarr).stem}.transcripts.parquet"
    LOGGER.info("assigning transcripts to cells by %s", "the assignment CSV" if args.assignments else "point-in-polygon")
    if args.assignments:
        n_assigned = assign_by_transcript_ids(transcripts, args.assignments, assigned_path)
    else:
        n_assigned = assign_by_polygons(transcripts, cells, assigned_path, args.batch_size)

    X, genes, gene_ids, control_counts, n_high_quality = count_matrix(assigned_path, cells, args.min_qv, panel_genes(bundle))
    provenance = {
        "version": VERSION,
        "assignment": mode,
        "segmentation_method": args.segmentation_method or "",
        "cells": Path(args.cells).name,
        "assignments": Path(args.assignments).name if args.assignments else "",
        "min_qv": args.min_qv,
        "pixel_size": px,
        "n_cells": int(X.shape[0]),
        "n_genes": int(X.shape[1]),
        "n_transcripts_assigned": int(n_assigned),
        "n_gene_counts": int(X.sum()),
    }
    table = build_table(cells, X, genes, gene_ids, control_counts, sample_id, args.segmentation_method, provenance)
    LOGGER.info("table: %d cells x %d genes, %d counts (%d cells with no counts)",
                X.shape[0], X.shape[1], int(X.sum()), int((table.obs["transcript_counts"] == 0).sum()))

    shapes = ShapesModel.parse(cells.rename_axis("cell_id"), transformations=to_global)
    points_ddf = dd.read_parquet(str(assigned_path))
    # Known categories up front: otherwise PointsModel makes dask scan every transcript to find them.
    features = (pl.scan_parquet(assigned_path).select(pl.col("feature_name").unique())
                .collect(engine="streaming").to_series().sort().to_list())
    points_ddf["feature_name"] = points_ddf["feature_name"].astype(pd.CategoricalDtype(features))
    coords = {"x": "x_location", "y": "y_location"}
    if "z_location" in points_ddf.columns:
        coords["z"] = "z_location"
    points = PointsModel.parse(points_ddf, coordinates=coords, feature_key="feature_name",
                               instance_key="cell_id", transformations=to_global)
    images = {} if args.no_images else read_images(bundle)

    sdata = sd.SpatialData(images=images, shapes={SHAPES_KEY: shapes}, points={POINTS_KEY: points},
                           tables={TABLE_KEY: table})
    LOGGER.info("writing %s", args.output_zarr)
    write_sdata(sdata, args.output_zarr, args.shard_size, args.chunk_size)
    LOGGER.info("writing %s", args.output_h5ad)
    table.write_h5ad(args.output_h5ad)
    if args.output_qc_dir:
        write_qc_dir(args.output_qc_dir, bundle, table, n_high_quality, args.segmentation_method)
    assigned_path.unlink(missing_ok=True)
    print(json.dumps(provenance), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
