**Short description**

This module is able to pull annotations from OMERO and either (i) save them as polygons; (ii) assign them to the cells if xenium_bundle path is provided; (iii) assign them to the cells and rewrite original cells.csv.gz file (careful with overwriting!)
Assignment part of this module works only for xenium results. Host address, queue (imaging) and also some par-rs are hardcoded.

**Important**

You have to set environment variables for you OMERO username and password with:

`
export OMERO_USER="username"
export OMERO_PASS="password"
`

**TODO:**
 - Merge it with main.nf in the root branch, update correspondingly main nextflow.config file (or use my config file for the process only)
 - Make it work with excel-like input for many samples. Use the same column names as in other processes


