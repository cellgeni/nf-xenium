#!/usr/bin/env python3
"""Build Xenium Ranger --viz-polygons from a transcript assignment CSV.

Each cell's outline is the hull of its assigned transcripts at their observed (Xenium) positions,
so every transcript counted for a cell lies inside that cell's outline. This replaces the
segmentation tool's own polygons, which can disagree with its assignments (e.g. proseg draws
polygons around its re-estimated transcript positions, not the observed ones).

Outlines are buffered by --buffer microns so transcripts are not on the edge and cells with fewer
than 3 (or collinear) transcripts still get an area. Neighbouring outlines may overlap.

The buffered outlines are then simplified (Douglas-Peucker, --simplify microns), which removes about
half of the vertices that the hull and the buffer's rounded corners create while moving the outline
by at most --simplify. Any cell whose simplified outline would leave out one of its transcripts keeps
its unsimplified outline, so the guarantee above holds for every cell.
"""
import argparse
import json
import sys

VERSION = "1.2.1"
CHUNK_POINTS = 20_000_000


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--version", action="version", version=VERSION)
    p.add_argument("--assignments", required=True, help="CSV with transcript_id, cell, is_noise")
    p.add_argument("--transcripts", required=True, help="Xenium bundle transcripts.parquet")
    p.add_argument("--output", required=True, help="Output GeoJSON FeatureCollection")
    p.add_argument("--hull", choices=["convex", "concave"], default="concave")
    p.add_argument("--concave-ratio", type=float, default=0.1,
                   help="shapely concave_hull ratio: 0 = most concave, 1 = convex hull (default 0.1)")
    p.add_argument("--buffer", type=float, default=0.25, help="Outline buffer in microns (default 0.25)")
    p.add_argument("--simplify", type=float, default=0.125,
                   help="Simplification tolerance in microns; 0 disables it (default 0.125, half the default buffer)")
    return p.parse_args()


def main():
    args = parse_args()
    # Imported after argument parsing so --version works without the scientific stack.
    import numpy as np
    import polars as pl
    import shapely

    if args.buffer <= 0:
        sys.exit("--buffer must be > 0 so every cell gets a non-empty polygon")
    if args.simplify < 0:
        sys.exit("--simplify must be >= 0")

    # Polars streams the CSV and joins in native code: a full Xenium sample has ~1e9 transcripts
    # (a ~50 GB proseg-to-baysor CSV), which does not fit through pandas object strings + merge.
    is_noise = pl.col("is_noise").cast(pl.String).str.strip_chars().str.to_lowercase().is_in(["true", "1"])
    tx = (
        pl.scan_csv(
            args.assignments,
            schema_overrides={"transcript_id": pl.UInt64, "cell": pl.String, "is_noise": pl.String},
        )
        .select("transcript_id", "cell", "is_noise")
        .filter(~is_noise & pl.col("cell").is_not_null() & (pl.col("cell").str.strip_chars() != ""))
        .select("transcript_id", "cell")
        .join(
            pl.scan_parquet(args.transcripts).select(
                pl.col("transcript_id").cast(pl.UInt64), "x_location", "y_location"
            ),
            on="transcript_id",
            how="left",
        )
        .select("cell", "x_location", "y_location")
        .collect(engine="streaming")
    )
    missing = tx["x_location"].null_count()
    if missing:
        sys.exit(f"{missing} assigned transcripts are not in {args.transcripts}")

    # multipoints() needs the indices grouped and sorted; cells are ordered by id, as before.
    tx = tx.sort("cell", maintain_order=True)
    codes = tx["cell"].rle_id().to_numpy()
    cells = tx["cell"].unique(maintain_order=True).to_list()
    coords = tx.select("x_location", "y_location").to_numpy().astype(np.float64)
    n_assigned = tx.height
    del tx

    # shapely.multipoints() creates one Point object per transcript (~200 bytes each), so build the hulls
    # a chunk of cells at a time (~CHUNK_POINTS transcripts); each cell's hull is independent of the others.
    n_pts = np.bincount(codes)
    offsets = np.concatenate([[0], np.cumsum(n_pts)])
    cell_bounds = np.unique(np.concatenate([
        np.searchsorted(offsets, np.arange(0, n_assigned, CHUNK_POINTS), side="right") - 1,
        [len(cells)],
    ]))
    outlines = []
    n_unsimplified = 0
    for c0, c1 in zip(cell_bounds[:-1], cell_bounds[1:]):
        p0, p1 = offsets[c0], offsets[c1]
        idx = codes[p0:p1] - c0
        points = shapely.multipoints(coords[p0:p1], indices=idx)
        if args.hull == "convex":
            hulls = shapely.convex_hull(points)
        else:
            hulls = shapely.concave_hull(points, ratio=args.concave_ratio, allow_holes=False)
        del points
        buffered = shapely.buffer(hulls, args.buffer, quad_segs=2)
        del hulls
        if args.simplify > 0:
            simplified = shapely.simplify(buffered, args.simplify, preserve_topology=True)
            # Keep the unsimplified outline for any cell whose simplified one leaves out a transcript,
            # or is invalid (simplifying a spiky concave hull can make it self-touch, which set_precision rejects).
            shapely.prepare(simplified)
            covered = shapely.covers(simplified[idx], shapely.points(coords[p0:p1]))
            lost = np.unique(np.concatenate([idx[~covered], np.flatnonzero(~shapely.is_valid(simplified))]))
            simplified[lost] = buffered[lost]
            n_unsimplified += len(lost)
            buffered = simplified
            del simplified, covered
        outlines.append(buffered)
        del buffered
    del coords
    outlines = np.concatenate(outlines)
    outlines = shapely.set_precision(shapely.make_valid(outlines), 1e-3)
    # Xenium Ranger rejects multipolygons; a positive buffer of a hull is always one polygon, but guard anyway.
    multi = shapely.get_type_id(outlines) != shapely.GeometryType.POLYGON
    outlines[multi] = shapely.convex_hull(outlines[multi])
    # Xenium Ranger also rejects holes, which buffering a spiky concave hull can create where spikes touch.
    holes = shapely.get_num_interior_rings(outlines) > 0
    outlines[holes] = shapely.polygons(shapely.get_exterior_ring(outlines[holes]))

    features = [
        {"type": "Feature", "id": str(cell), "properties": {}, "geometry": json.loads(shapely.to_geojson(geom))}
        for cell, geom in zip(cells, outlines)
    ]
    with open(args.output, "w") as fh:
        json.dump({"type": "FeatureCollection", "features": features}, fh)

    print(f"cells: {len(cells)}; assigned transcripts: {n_assigned}; "
          f"cells with <3 transcripts: {int((n_pts < 3).sum())}; multipolygons fixed: {int(multi.sum())}; holes filled: {int(holes.sum())}; "
          f"left unsimplified: {n_unsimplified}; vertices: {int(shapely.get_num_coordinates(outlines).sum())}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
