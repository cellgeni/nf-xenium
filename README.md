# nf-xenium
A Xenium post-processing pipeline. Mainly for re-segmentation for now.

## developer notes
Now it is possible to run the workflow - example can be found in run_nextflow.sh. Pleae note that there are only one mandatory input parameter: **xenium_bundle**, rest is optional, but you need to put something else for sure (at least one mask image for example). TODO list:
 - Make it work with singularity profile
 - Make it work on our farm
 - Add possibility to specify cpus and ram as input paarameters for workflow 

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

