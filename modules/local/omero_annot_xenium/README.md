**Short description**

This module is able to pull annotations from OMERO and either (i) save them as polygons; (ii) assign them to the cells if xenium_bundle path is provided; (iii) assign them to the cells and rewrite original cells.csv.gz file (careful with overwriting!)
Assignment part of this module works only for xenium results. Host address, queue (imaging) and also some par-rs are hardcoded.

**Important**

The process reads your OMERO username and password from Nextflow secrets. Set them once before running:

```bash
nextflow secrets set OMERO_USER "username"
nextflow secrets set OMERO_PASS "password"
```

In the pipeline this module runs through `--mode integrate_omero` when `--omero_image_id` is set
(see the main README and `examples/integrate_analysis_omero.sh`).

**TODO:**
 - Make it work with excel-like input for many samples. Use the same column names as in other processes
