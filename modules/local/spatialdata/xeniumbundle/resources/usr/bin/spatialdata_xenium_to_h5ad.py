#!/usr/bin/env python3
"""Parse a Xenium bundle with spatialdata-io and export its AnnData table."""

import argparse
import logging
import os
import sys
import tempfile
from pathlib import Path

try:
    import spatialdata_io as sdio
except ImportError as exc:
    raise SystemExit("ERROR: spatialdata-io is required.") from exc


LOGGER = logging.getLogger(__name__)

XENIUM_PARQUET_SCHEMAS = {
    "nucleus_boundaries.parquet": {
        "reader_flag": "nucleus_boundaries",
        "cell_id": "string",
        "vertex_x": "float32",
        "vertex_y": "float32",
        "label_id": "int64",
    },
    "cell_boundaries.parquet": {
        "reader_flag": "cells_boundaries",
        "cell_id": "string",
        "vertex_x": "float32",
        "vertex_y": "float32",
        "label_id": "int64",
    },
}


def _prepare_xenium_bundle(input_path, kwargs):
    try:
        import pyarrow as pa
        import pyarrow.parquet as pq
    except ImportError:
        LOGGER.warning("pyarrow is unavailable; skipping Xenium parquet preflight.")
        return input_path, None

    parquet_fixes = []
    for filename, expected_schema in XENIUM_PARQUET_SCHEMAS.items():
        parquet_path = input_path / filename
        if not parquet_path.exists():
            continue
        metadata = pq.ParquetFile(parquet_path).metadata
        reader_flag = expected_schema["reader_flag"]
        if metadata.num_rows == 0:
            if kwargs.get(reader_flag, True):
                kwargs[reader_flag] = False
                LOGGER.warning(
                    "Disabled Xenium reader option %s because %s is empty.",
                    reader_flag,
                    filename,
                )
            continue
        schema = pq.read_schema(parquet_path)
        null_columns = [
            field.name for field in schema if pa.types.is_null(field.type)
        ]
        if null_columns:
            parquet_fixes.append((filename, expected_schema, null_columns))

    if not parquet_fixes:
        return input_path, None

    temp_dir = tempfile.TemporaryDirectory(
        prefix=f".{input_path.name}.spatialdata_xeniumbundle_", dir="."
    )
    sanitized_path = Path(temp_dir.name)

    for child in input_path.iterdir():
        os.symlink(child.resolve(), sanitized_path / child.name)

    for filename, expected_schema, null_columns in parquet_fixes:
        source = input_path / filename
        target = sanitized_path / filename
        target.unlink()
        table = pq.read_table(source)
        schema = pa.schema(
            [
                pa.field(name, getattr(pa, type_name)())
                for name, type_name in expected_schema.items()
                if name != "reader_flag"
            ]
        )
        table = table.select([field.name for field in schema]).cast(schema)
        pq.write_table(table, target)
        LOGGER.warning(
            "Rewrote %s in a local sanitized Xenium bundle because columns %s "
            "had Arrow null type.",
            filename,
            ", ".join(null_columns),
        )

    return sanitized_path, temp_dir


def _handle_single_polygon_set(input_path, kwargs):
    """Xenium Ranger --transcript-assignment imports write cells.zarr.zip with only the cell polygon set
    (polygon_sets/0, no nuclei), but spatialdata-io always reads polygon_sets/0 (nuclei) and /1 (cells).
    Skip the missing index mapping and the label/nucleus elements that would need it."""
    try:
        import zarr
    except ImportError:
        return
    cells_zarr = input_path / "cells.zarr.zip"
    if not cells_zarr.exists():
        return
    group = zarr.open(zarr.storage.ZipStore(cells_zarr, read_only=True), mode="r")
    if "polygon_sets" not in group or "1" in group["polygon_sets"]:
        return

    from spatialdata_io.readers import xenium as sdio_xenium

    sdio_xenium._XeniumCells.get_indices_mapping = lambda self, mask_index: None
    for reader_flag in ("cells_labels", "nucleus_labels", "nucleus_boundaries"):
        kwargs[reader_flag] = False
    LOGGER.warning(
        "cells.zarr.zip has a single polygon set (transcript-assignment import): "
        "reading without cell/nucleus labels and nucleus boundaries."
    )


def _get_table(sdata, table_name):
    tables = getattr(sdata, "tables", {})
    if table_name:
        if table_name not in tables:
            raise KeyError(
                f"Table '{table_name}' not found. Available tables: {', '.join(tables.keys())}"
            )
        return tables[table_name]

    if "table" in tables:
        return tables["table"]
    if len(tables) == 1:
        return next(iter(tables.values()))
    raise KeyError(
        "Could not choose an AnnData table automatically. "
        f"Available tables: {', '.join(tables.keys())}"
    )


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Read a Xenium bundle with spatialdata-io and write an h5ad."
    )
    parser.add_argument("--bundle", required=True, help="Input Xenium bundle directory.")
    parser.add_argument("--output-h5ad", required=True, help="Output AnnData .h5ad path.")
    parser.add_argument(
        "--output-zarr",
        help="Optional output SpatialData .zarr path. If omitted, no zarr is written.",
    )
    parser.add_argument(
        "--table-name",
        default=None,
        help="SpatialData table name to export. Defaults to 'table' or the only table.",
    )
    parser.add_argument("--overwrite", action="store_true", help="Overwrite zarr output.")
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument(
        "--version", action="version", version="spatialdata_xenium_to_h5ad.py 0.1.1"
    )
    args = parser.parse_args(argv)

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
    )

    bundle = Path(args.bundle)
    if not bundle.exists():
        LOGGER.error("Bundle does not exist: %s", bundle)
        return 2

    kwargs = {}
    temp_bundle = None
    try:
        bundle, temp_bundle = _prepare_xenium_bundle(bundle, kwargs)
        _handle_single_polygon_set(bundle, kwargs)
        LOGGER.info("Reading Xenium bundle: %s", bundle)
        sdata = sdio.xenium(str(bundle), **kwargs)
        adata = _get_table(sdata, args.table_name).copy()

        output_h5ad = Path(args.output_h5ad)
        output_h5ad.parent.mkdir(parents=True, exist_ok=True)
        LOGGER.info("Writing AnnData: %s", output_h5ad)
        adata.write_h5ad(output_h5ad)

        if args.output_zarr:
            output_zarr = Path(args.output_zarr)
            LOGGER.info("Writing SpatialData zarr: %s", output_zarr)
            sdata.write(str(output_zarr), overwrite=args.overwrite)
    finally:
        if temp_bundle is not None:
            temp_bundle.cleanup()

    return 0


if __name__ == "__main__":
    sys.exit(main())
