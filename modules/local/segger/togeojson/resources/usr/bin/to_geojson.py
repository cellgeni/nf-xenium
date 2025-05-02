#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2025 Wellcome Sanger Institute

import pandas as pd
from shapely import wkb
from shapely import to_geojson
import pandas as pd
from segger.prediction.boundary import generate_boundaries
import fire


def main(transcritps_file, output_file):
    df = pd.read_parquet(transcritps_file)
    poly = generate_boundaries(df, x="x_location", y="y_location", cell_id="segger_cell_id")
    poly['geometry_decoded'] = poly['geometry'].apply(lambda x: wkb.loads(x) if isinstance(x, bytes) else None)
    valid_simple_polys = [f'{{ "type": "Feature", "geometry": {to_geojson(p)} }}' for p in poly['geometry_decoded'].values if p ]
    geojson_output = f"""{{
        "type": "FeatureCollection",
        "features": [{",".join(valid_simple_polys)}]
    }}"""
    with open(output_file, "wt") as f:
        f.write(geojson_output)


if __name__ == "__main__":
    options = {
        "run": main,
        "version": "0.1.0",
    }
    fire.Fire(options)