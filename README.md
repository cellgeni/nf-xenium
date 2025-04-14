# nf-xenium
A Xenium post-processing pipeline. Mainly for re-segmentation for now.

# Run
1. Generate your manifest file for each xenium run. Example can be found in the root directory of the repository. The manifest file should contain the following columns:
   - **id**: id of the sample
   - **xenium_exp**: path to the xenium bundle

2. Submit to the FARM using the following command:
```bash
bsub -env "all,MANIFEST=./<your-manifest>.csv,WORKDIR=./work" < lsf_full_pipeline.sh
```
3. Check the logs in the `logs` folder.

## developer notes
Now it is possible to run the workflow - example can be found in run_nextflow.sh. Pleae note that there are only one mandatory input parameter: **xenium_bundle**, rest is optional, but you need to put something else for sure (at least one mask image for example). TODO list:

 - [x] Make it work with singularity profile
 - [x] Make it work on our farm
 - [x] Add possibility to specify cpus and ram as input parameters for workflow 
 
# Using nf-core modules

By running the following command, you can install the modules used in this pipeline to your local nf-core modules directory. 
```bash
nf-core modules install xeniumranger/import-segmentation

> tree modules/nf-core/
modules/nf-core/
└── xeniumranger
    └── import-segmentation
        ├── import-segmentation.nf
        ├── meta.yml
        ├── nextflow.config
        └── tests
            ├── main.nf.test
            ├── main.nf.test.snap
            ├── nextflow.config
            └── tags.yml
```

to import the modules to your pipeline, you can add the following line to your main.nf file:
```nextflow
include { XENIUMRANGER_IMPORT_SEGMENTATION  } from './modules/nf-core/xeniumranger/import-segmentation/import-segmentation.nf'
```

