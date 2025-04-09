# nf-xenium
A Xenium post-processing pipeline. Mainly for re-segmentation for now.

## developer notes
Now it is possible to run the workflow - example can be found in run_nextflow.sh. Pleae note that there are only one mandatory input parameter: **xenium_bundle**, rest is optional, but you need to put something else for sure (at least one mask image for example). TODO list:
 - Make it work with singularity profile
 - Make it work on our farm
 - Add possibility to specify cpus and ram as input paarameters for workflow 
