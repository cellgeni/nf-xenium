#!/usr/bin/env python3
import argparse
import json
import math
from pathlib import Path
from typing import Any

VERSION = "1.0.0"

PIXEL_SIZE_KEYS = {
    "pixelsize",
    "pixel_size",
    "pixelsizeum",
    "pixel_size_um",
    "pixelsizemicrons",
    "pixel_size_microns",
    "pixelsizemicronsperpixel",
    "pixel_size_microns_per_pixel",
    "micronperpixel",
    "micron_per_pixel",
    "micronsperpixel",
    "microns_per_pixel",
    "umperpixel",
    "um_per_pixel",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Scale GeoJSON X/Y coordinates from pixels to microns using Xenium experiment metadata."
    )
    parser.add_argument("--input", required=False, help="Input pixel-based GeoJSON file")
    parser.add_argument("--xenium", required=False, help="Xenium bundle directory or experiment.xenium file")
    parser.add_argument("--output", required=False, help="Output micron-based GeoJSON file")
    parser.add_argument(
        "--pixel-size",
        type=float,
        default=None,
        help="Override pixel size in microns per pixel instead of reading experiment.xenium",
    )
    parser.add_argument(
        "--pixel-size-output",
        required=False,
        help="Optional path to write the resolved pixel size (microns per pixel) as plain text",
    )
    parser.add_argument("--version", action="store_true", help="Print version and exit")
    args = parser.parse_args()

    if args.version:
        return args
    if not args.input or not args.xenium or not args.output:
        parser.error("--input, --xenium, and --output are required unless --version is used")
    return args


def normalized_key(key: str) -> str:
    return key.lower().replace("-", "_").replace(" ", "_").replace("µ", "u")


def candidate_pixel_sizes(value: Any, parent_key: str = "") -> list[float]:
    candidates = []
    if isinstance(value, dict):
        for key, child in value.items():
            norm_key = normalized_key(key)
            if isinstance(child, (int, float)) and not isinstance(child, bool):
                compact_key = norm_key.replace("_", "")
                describes_pixel_size = (
                    norm_key in PIXEL_SIZE_KEYS
                    or compact_key in PIXEL_SIZE_KEYS
                    or ("pixel" in norm_key and ("micron" in norm_key or "_um" in norm_key or norm_key.endswith("um")))
                )
                if describes_pixel_size:
                    candidates.append(float(child))
            candidates.extend(candidate_pixel_sizes(child, norm_key))
    elif isinstance(value, list):
        for child in value:
            candidates.extend(candidate_pixel_sizes(child, parent_key))
    return candidates


def resolve_experiment_path(xenium: Path) -> Path:
    if xenium.is_dir():
        experiment = xenium / "experiment.xenium"
    else:
        experiment = xenium
    if not experiment.exists():
        raise FileNotFoundError(f"Could not find experiment.xenium at {experiment}")
    return experiment


def read_pixel_size(xenium: Path) -> float:
    experiment = resolve_experiment_path(xenium)
    with experiment.open("r", encoding="utf-8") as handle:
        metadata = json.load(handle)

    candidates = [
        value
        for value in candidate_pixel_sizes(metadata)
        if math.isfinite(value) and value > 0
    ]
    unique = []
    for value in candidates:
        if not any(math.isclose(value, existing, rel_tol=1e-9, abs_tol=1e-12) for existing in unique):
            unique.append(value)

    if not unique:
        raise ValueError(f"No pixel size in microns per pixel was found in {experiment}")
    if len(unique) > 1:
        raise ValueError(
            f"Multiple distinct pixel sizes were found in {experiment}: "
            + ", ".join(str(value) for value in unique)
        )
    return unique[0]


def scale_position(position: list[Any], scale: float) -> list[Any]:
    if len(position) < 2:
        return position
    scaled = list(position)
    if isinstance(scaled[0], (int, float)) and isinstance(scaled[1], (int, float)):
        scaled[0] = scaled[0] * scale
        scaled[1] = scaled[1] * scale
    return scaled


def scale_coordinates(coordinates: Any, scale: float) -> Any:
    if not isinstance(coordinates, list):
        return coordinates
    if len(coordinates) >= 2 and all(isinstance(value, (int, float)) for value in coordinates[:2]):
        return scale_position(coordinates, scale)
    return [scale_coordinates(child, scale) for child in coordinates]


def scale_bbox(bbox: Any, scale: float) -> Any:
    if not isinstance(bbox, list):
        return bbox
    scaled = list(bbox)
    if len(scaled) == 4:
        for idx in (0, 1, 2, 3):
            if isinstance(scaled[idx], (int, float)):
                scaled[idx] = scaled[idx] * scale
    elif len(scaled) == 6:
        for idx in (0, 1, 3, 4):
            if isinstance(scaled[idx], (int, float)):
                scaled[idx] = scaled[idx] * scale
    return scaled


def scale_geojson(value: Any, scale: float) -> Any:
    if isinstance(value, dict):
        scaled = {}
        for key, child in value.items():
            if key == "coordinates":
                scaled[key] = scale_coordinates(child, scale)
            elif key == "bbox":
                scaled[key] = scale_bbox(child, scale)
            else:
                scaled[key] = scale_geojson(child, scale)
        return scaled
    if isinstance(value, list):
        return [scale_geojson(child, scale) for child in value]
    return value


def main() -> None:
    args = parse_args()
    if args.version:
        print(f"scale_geojson_pixels_to_microns.py\t{VERSION}")
        return

    pixel_size = args.pixel_size if args.pixel_size else read_pixel_size(Path(args.xenium))
    if not math.isfinite(pixel_size) or pixel_size <= 0:
        raise ValueError(f"Pixel size must be a positive finite number, got {pixel_size}")

    if args.pixel_size_output:
        pixel_size_output_path = Path(args.pixel_size_output)
        pixel_size_output_path.parent.mkdir(parents=True, exist_ok=True)
        pixel_size_output_path.write_text(f"{pixel_size}\n", encoding="utf-8")

    with Path(args.input).open("r", encoding="utf-8") as handle:
        payload = json.load(handle)

    scaled_payload = scale_geojson(payload, pixel_size)
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8") as handle:
        json.dump(scaled_payload, handle, ensure_ascii=False, indent=2)
        handle.write("\n")


if __name__ == "__main__":
    main()
