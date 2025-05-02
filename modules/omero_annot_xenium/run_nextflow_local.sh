#!/bin/bash


nextflow run main.nf \
  -profile local \
  -entry GET_OMERO_WORKFLOW \
  --sample_name 'Hob23_test' \
  --omero_image_id 64924 \
  --out_folder '/lustre/scratch127/cellgen/cellgeni/tickets/tic-3836/omero_annotations/out_nf' \
  --xenium_bundle_path /lustre/scratch127/cellgen/cellgeni/tickets/tic-3836/omero_annotations/output-XETG00055__0003753__Hob23-BRA-3_frontal__20230710__174614 \
  --save_images True \
  --save_polygons True \
  --save_csv True