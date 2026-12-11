# nf-xenium

`nf-xenium` is a Nextflow toolbox for Xenium post-processing. The main workflow
resegments Xenium bundles with one or more methods, imports the segmentation back
into Xenium Ranger output, and can optionally run QC, SpatialData export, and
TERRA.

## Requirements

- Nextflow >= 26.10 (required by the nf-prov plugin; older versions stop at launch)
- Docker or Singularity/Apptainer
- Access to the input Xenium output bundle paths listed in your manifest or
  passed with `--xenium_bundle`
- Sanger FARM users: use the `sanger,singularity` profile

## Inputs

The default workflow accepts either a CSV manifest for batch runs or a single
Xenium bundle path for one-off runs. Use only one of `--manifest` or
`--xenium_bundle` per run.

For batch runs, `--manifest` must point to a CSV with a `xenium_exp` column
containing one Xenium output bundle path per row. It may also contain `id`,
`sample_id`, `HE`, and `ref_h5ad` columns. `HE` is the full path to an H&E
image. `ref_h5ad` is the path to a per-sample reference scRNA-seq h5ad used
for Tangram and DOTPY; a row without it falls back to `--ref_h5ad` if that is
set, otherwise Tangram and DOTPY are skipped for that sample.

```csv
xenium_exp
/path/to/xenium/output-bundle
```

```csv
xenium_exp,HE
/path/to/xenium/output-bundle,/path/to/he.ome.tif
```

See [samplesheets/xenium_exp.csv](samplesheets/xenium_exp.csv) for an example.
If your manifest uses a delimiter other than comma, set `--manifest_sep`.

For single-bundle runs, pass `--xenium_bundle` directly. Optionally pass
`--sample_id` to control output naming and `--he_image` to run PALOM. In both
input modes, the H&E image is the PALOM moving image and the bundle image at
`--default_image_file_path` is the reference image.

## Quick start

Run the default resegmentation workflow locally:

```bash
nextflow run main.nf \
  --manifest samplesheets/xenium_exp.csv \
  --segmentation_methods proseg \
  -profile docker \
  -resume
```

Run a single Xenium bundle locally:

```bash
nextflow run main.nf \
  --xenium_bundle /path/to/xenium/output-bundle \
  --he_image /path/to/he.ndpi \
  --sample_id sample_1 \
  --segmentation_methods proseg \
  -profile local,docker \
  -resume
```

Run on Sanger FARM:

```bash
nextflow run main.nf \
  --manifest samplesheets/xenium_exp.csv \
  --segmentation_methods proseg \
  -profile sanger,singularity \
  -resume
```

You can also pass a parameter file:

```bash
nextflow run main.nf \
  -params-file params.yaml \
  -profile sanger,singularity \
  -resume
```

## Main Workflow

The default entry point is `main.nf`. It:

1. Reads Xenium bundle paths from `--manifest` or `--xenium_bundle`.
2. Optionally mirrors bundles locally with `--mirror true`.
3. Runs the selected segmentation method or methods.
4. Imports segmentation results into each Xenium bundle with
   `XENIUMRANGER_IMPORT_SEGMENTATION`. Transcript-based methods (`proseg`, `segger`,
   `baysor_segfree`, `baysor_run`) are by default imported as transcript assignments
   (`--transcript-assignment` + `--viz-polygons`); `--xr_import_mode cells` imports
   their 2D polygons with `--cells` instead (the import used before transcript
   assignments were added), and `--xr_import_mode both` produces one bundle of each
   (see below). Transcript-assignment outlines are, by default,
   concave hulls of each cell's assigned transcripts at the observed positions
   (`--xr_viz_polygons`), so every counted transcript is drawn inside its cell;
   neighbouring outlines may overlap. Image-based methods are
   imported as cell polygons (`--cells`), paired with nuclei from
   `--nuclei_segmentation_method`, or with the bundle's original nuclei when that
   is `none`. In the original-nuclei case, nuclei that fall outside every
   imported cell are expanded into extra cells by Xenium Ranger.

   With `--import_method spatialdata`, Xenium Ranger is not run. Instead, each
   segmentation result becomes a SpatialData object (see
   [Importing without Xenium Ranger](#importing-without-xenium-ranger)).
5. Optionally runs QC.
6. When `--run_tangram true` is set, runs Tangram on each resegmented bundle
   that has a reference h5ad, from either the manifest's `ref_h5ad` column or
   `--ref_h5ad`. Samples with neither skip Tangram.
7. When `--run_dotpy true` is set, runs DOTPY on each resegmented bundle that
   has a reference h5ad, from either the manifest's `ref_h5ad` column or
   `--ref_h5ad`. Samples with neither skip DOTPY.
8. Converts resegmented bundles to `.h5ad` with spatialdata-io when TERRA,
   NicheCompass, or `--export_spatialdata true` needs it. It can also write a
   SpatialData `.zarr` with `--export_spatialdata true`. With
   `--import_method spatialdata`, TERRA and NicheCompass use the table of each
   SpatialData object instead.
9. Runs TERRA when `--run_terra true` is set.
10. Runs NicheCompass when `--run_nichecompass true` is set.

TERRA support is currently work in progress and only expected to run on Sanger
FARM with the `sanger,singularity` profile.

### Importing without Xenium Ranger

`--import_method spatialdata` skips `xeniumranger import-segmentation`.
`SPATIALDATA_FROMSEGMENTATION` assigns the bundle's transcripts to the new cells
and writes one SpatialData `.zarr` per sample and method, plus its table as
`.h5ad`. It takes the segmentation in either of two forms, chosen with the same
`--xr_import_mode` as the Xenium Ranger import:

- **Polygons** (`cells`, and always for `cellpose`, `stardist` and
  `instanseg`): each transcript goes to the cell polygon that contains it, at its
  observed x/y. A transcript in overlapping polygons, or on a shared edge, goes to
  the first polygon in the file. Polygons with no transcripts stay in the table as
  empty cells. Pixel-based polygons are converted to microns first, using
  `experiment.xenium`.
- **Transcript ids** (`transcript_assignment`, the default for `proseg`,
  `segger`, `baysor_segfree` and `baysor_run`): each tool's transcript-to-cell
  assignment CSV decides the counts. The cell shapes are the concave hulls of each
  cell's assigned transcripts (`--xr_viz_polygons concave_hull`, the default), so
  every counted transcript lies inside its cell. Use `convex_hull` for convex hulls,
  or `segmentation` to keep the tool's own polygons.

`both` makes one object of each, and the transcript-id one gets a `_ta` suffix.

Each object follows spatialdata-io's Xenium reader, so code written for a
SpatialData object read from a Xenium bundle also works on it:

| Element                   | Content                                                                                                                                              |
| ------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------- |
| `images/morphology_focus`   | The bundle's morphology focus image, with all its channels (DAPI only, or the 4 channels of the multimodal segmentation kit). Also `morphology_mip` (Xenium Onboard Analysis v1 bundles) and the aligned `he_image`/`if_image`, when the bundle has them. |
| `shapes/cell_boundaries`    | The cell polygons, in microns, indexed by `cell_id`. `original_cell_id` is the segmentation tool's own id. |
| `shapes/nucleus_boundaries` | The nucleus polygons, in microns, indexed by `nucleus_id`. `cell_id` is the cell each nucleus overlaps most (`0` if none), and `original_nucleus_id` the id in the nuclei file (for the bundle's nuclei, the Xenium cell id). |
| `points/transcripts`        | All transcripts. `cell_id` and `nucleus_id` are the new assignments (`0` if none), `original_cell_id` is the tool's own cell id (`UNASSIGNED` if none) and `xenium_cell_id` is the bundle's original cell. |
| `tables/table`              | Cells x the bundle's Gene Expression features (`cell_feature_matrix.h5`), counting assigned transcripts with `qv >= 20` like Xenium Ranger. `obs` has the columns of Xenium Ranger's `cells.parquet` (`transcript_counts`, control counts by category, `total_counts`, `cell_area` and `nucleus_area` in µm², `nucleus_count`, centroids, `segmentation_method`), and `obsm["spatial"]` has the centroids. Written as the `.h5ad` too. |
| `tables/nucleus_table`      | The same for the nuclei (same genes), annotating `nucleus_boundaries` (instance key `nucleus_id`); `obs["cell_id"]` links each nucleus to its cell. |

`cell_id` and `nucleus_id` are integers 1…n, as napari-spatialdata needs to link the tables
to the shapes, and `0` means none, like a label image's background. They are also the `.h5ad`'s
`obs_names`.

The nuclei are a segmentation of their own, so every object has them, transcript-assignment
imports included (Xenium Ranger cannot add nuclei to those): the `--nuclei_segmentation_method`
polygons, or, when that is `none`, the bundle's own nuclei (as in Xenium Ranger's `--cells`
import). Each transcript goes to the nucleus polygon that contains it. There are no label
images: cells and nuclei are there as shapes.

Shapes and points map to the `global` coordinate system (image pixels) by
`1 / pixel_size`, as in spatialdata-io. The store is zarr v3: images are written in
1024 x 1024 px chunks (one channel per chunk) grouped into 8192 x 8192 px shards,
and the metadata of the store and of each element is consolidated. Tune the import
with `ext.args` of `SPATIALDATA_FROMSEGMENTATION`: `--min-qv` (`0` counts every
transcript), `--batch-size`, `--no-images`, `--no-nuclei`, `--chunk-size` and `--shard-size`
(`0` writes the images unsharded).

Steps that read Xenium Ranger bundles change in this mode:

- SegTraQ after resegmentation reads the `.zarr`. The `similarity_nucleus_cytoplasm` metric
  is left out, as for Xenium Ranger imports (`--nucleus_shapes_key None`).
- MultiQC after resegmentation reads a small folder that `SPATIALDATA_FROMSEGMENTATION` writes
  with Xenium Ranger's file names: `metrics_summary.csv`, `experiment.xenium`, `cells.parquet`
  and `cell_feature_matrix.h5`. In `metrics_summary.csv`, the cell count, empty-cell fraction,
  cells per 100 µm², transcript assignment rate, median genes and transcripts per cell, and
  total cell area are recomputed for the new cells. The metrics it cannot recompute (nuclei,
  segmentation stains, polygon repairs, per-cell control rates) are left blank, and the
  sample-level ones (Q20 decoding, control rates) are copied from the bundle. The report has
  no transcript-quality plots, because they do not depend on the segmentation and are in the
  before-resegmentation report. These files are only used by MultiQC and are not published.
- Tangram and DOTPY run on the table `.h5ad`. Tangram's `integrate_analysis`
  step is skipped, because it writes into a Xenium bundle. The Tangram cell types
  are in `spatial_with_tangram_celltypes.h5ad`.
- `--coordinate_transform` is not applied.

Supported `--segmentation_methods` values:

- `proseg`
- `segger`
- `baysor_segfree`
- `cellpose`
- `stardist`
- `instanseg`
- `baysor_run`

Pass multiple methods as a comma-separated string or a list in a params file:

```bash
nextflow run main.nf \
  --manifest samplesheets/xenium_exp.csv \
  --segmentation_methods proseg,cellpose,stardist \
  -profile sanger,singularity \
  -resume
```

## Common Parameters

| Parameter                        | Default                                          | Description                                                                                                                                                                                               |
| -------------------------------- | ------------------------------------------------ | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--manifest`                     | unset                                            | CSV file listing Xenium bundles. Mutually exclusive with `--xenium_bundle`.                                                                                                                               |
| `--manifest_sep`                 | `,`                                              | Manifest delimiter.                                                                                                                                                                                       |
| `--xenium_bundle`                | unset                                            | Single Xenium bundle path. Mutually exclusive with `--manifest`.                                                                                                                                          |
| `--he_image`                     | unset                                            | H&E image for single-bundle PALOM registration. Manifest mode uses the `HE` column instead.                                                                                                               |
| `--sample_id`                    | bundle basename                                  | Sample/output ID for single-bundle runs. Manifest mode can use `sample_id` or `id` columns.                                                                                                               |
| `--out_dir`                      | `.`                                              | Root directory for all published outputs (see [Outputs](#outputs)). Defaults to a timestamped directory. |
| `--segmentation_methods`         | `proseg`                                         | One or more segmentation methods to run.                                                                                                                                                                  |
| `--nuclei_segmentation_method`   | `none`                                           | Optional nuclei segmentation method: `none`, `cellpose`, or `stardist`.                                                                                                                                   |
| `--default_transcript_file_name` | `transcripts.parquet`                            | Transcript file inside each Xenium bundle.                                                                                                                                                                |
| `--default_image_file_path`      | `morphology_focus/morphology_focus_0000.ome.tif` | Image used by image-based segmentation methods.                                                                                                                                                           |
| `--baysor_prior_method`          | `cellpose`                                       | Prior method for `baysor_run`.                                                                                                                                                                            |
| `--baysor_config`                | unset                                            | Optional Baysor config file.                                                                                                                                                                              |
| `--baysor_scale`                 | `30`                                             | Scale passed to Baysor.                                                                                                                                                                                   |
| `--cell_diameters`               | `[30]`                                           | Cell diameter setting for tiled segmentation.                                                                                                                                                             |
| `--mirror`                       | `false`                                          | Copy input bundles before processing.                                                                                                                                                                     |
| `--run_terra`                    | `false`                                          | Export h5ad and run TERRA after Xenium Ranger import. WIP; only supported on Sanger FARM with `sanger,singularity` for now.                                                                               |
| `--run_qc`                       | `false`                                          | Run all QC outputs. Equivalent to `--run_multiqc true` plus `--segtraq_metrics all`, unless SegTraQ is explicitly disabled with `--segtraq_metrics none`.                                                 |
| `--segtraq_metrics`              | `[]`                                             | SegTraQ metric groups to run before and after resegmentation. Leave empty to skip unless `--run_qc true`; use `all`, `none`, or any of `baseline`, `clustering_stability`, `region_similarity`, `volume`. |
| `--run_multiqc`                  | `false`                                          | Run MultiQC on input bundles and on the resegmented results (Xenium Ranger bundles, or the QC files of `--import_method spatialdata`).                                                                    |
| `--export_spatialdata`           | `false`                                          | Export SpatialData after Xenium Ranger import.                                                                                                                                                            |
| `--import_method`                | `xeniumranger`                                   | How segmentation results are imported. `xeniumranger`: `xeniumranger import-segmentation` into a new bundle per sample and method. `spatialdata`: no Xenium Ranger; transcripts are assigned to the new cells (by polygon or by each tool's transcript ids) and written as a SpatialData `.zarr` and `.h5ad` per sample and method. See [Importing without Xenium Ranger](#importing-without-xenium-ranger). |
| `--run_nichecompass`             | `false`                                          | Run NicheCompass on the exported h5ad files. Requires `--cell_type_key`, `--sample_key`, `--counts_key`, and `--spatial_key`.                                                                             |
| `--xr_import_mode`              | `transcript_assignment`                          | How `proseg`, `segger`, `baysor_segfree` and `baysor_run` are imported into Xenium Ranger (or, with `--import_method spatialdata`, into SpatialData: `transcript_assignment` counts from the tool's transcript ids, `cells` assigns transcripts by polygon). `transcript_assignment`: `--transcript-assignment`/`--viz-polygons`, keeping each tool's own transcript-to-cell assignments; these bundles have no nucleus boundaries, and `--nuclei_segmentation_method` and `--coordinate_transform` are not applied to them. `cells`: their 2D polygons with `--cells` (plus nuclei), as before transcript assignments were added. `both`: one bundle of each per sample and method. The `--cells` bundle keeps the usual id and paths (`bundles/<sample>/<method>`); the transcript-assignment bundle gets a `_ta` suffix (`<sample>_<method>_ta`, `bundles/<sample>/<method>_ta`, and likewise for QC/downstream outputs). `bundles.csv` has an `xr_import` column (`cells` / `transcript_assignment`). Image-based methods always use `--cells`. Replaces the deprecated `--xr_transcript_assignment true\|false`, which is still accepted. |
| `--xr_viz_polygons`             | `concave_hull`                                   | Outlines Xenium Ranger shows for transcript-assignment imports (with `--import_method spatialdata`, the cell shapes of those imports). Xenium Ranger takes counts only from the assignment CSV, so the tool's own polygons can disagree with them (for proseg, about 25% of a cell's counted transcripts fall outside its polygon). `concave_hull` / `convex_hull` rebuild each outline from the cell's assigned transcripts at their observed positions (buffered by 0.25 µm), so all counted transcripts are inside; outlines may overlap and cell area means the area covered by the cell's transcripts. `segmentation` keeps the tool's polygons. Outlines are simplified by up to 0.125 µm to cut vertices, unless that would leave out one of the cell's transcripts. Tune via `ext.args` of `GEOJSON_TRANSCRIPTHULLS` (`--concave-ratio`, `--buffer`, `--simplify`). |
| `--units`                        | inferred                                         | Units passed to Xenium Ranger import segmentation (with `--import_method spatialdata`, `pixels` polygons are converted to microns). Override only when all imported segmentation files use the same explicit unit. |
| `--run_tangram`                  | `false`                                          | Run Tangram on each resegmented bundle that ends up with a reference h5ad (per-sample or `--ref_h5ad`) right after Xenium Ranger import.                                                                  |
| `--run_dotpy`                    | `false`                                          | Run DOTPY on each resegmented bundle that ends up with a reference h5ad (per-sample or `--ref_h5ad`) right after Xenium Ranger import.                                                                    |
| `--ref_h5ad`                     | unset                                            | Default reference scRNA-seq h5ad for Tangram and DOTPY, used by any sample that doesn't set its own `ref_h5ad` in the manifest. See `--save_format`, `--add_imputed_genes`, and `--add_celltypes` to control Tangram's output.                            |

## Additional Modes

`main.nf` has a single entry workflow. By default (`--mode pipeline`) it runs the
full pipeline; the other modes run one stage on its own:

| `--mode`          | Purpose                                                                                                |
| ----------------- | ------------------------------------------------------------------------------------------------------ |
| `integrate_omero` | Integrate external analysis files into a Xenium bundle and optionally annotate from OMERO.             |
| `tangram`         | Run the Tangram workflow.                                                                              |
| `palom`           | Run PALOM image registration from either `xenium_exp` + `HE` or `id` + `ref_image` + `moving_image`.   |
| `nichecompass`    | Run NicheCompass from an AnnData manifest.                                                             |
| `terra`           | Run TERRA from a manifest with `id` and `anndata`. WIP; Sanger FARM `sanger,singularity` only for now. |
| `segger_predict`  | Run the Segger prediction subworkflow on Xenium bundles.                                               |
| `dotpy`           | Run DOTPY from a manifest with `sample`, `sc_adata` and `sp_adata`.                                    |

Example:

```bash
nextflow run main.nf \
  --mode terra \
  --manifest samplesheets/terra_only.csv \
  -profile sanger,singularity \
  -resume
```

The former `-entry RUN_*` entry points are gone: Nextflow's strict syntax does
not support `-entry`, and named workflows cannot publish outputs.

See the scripts in [examples](examples) for additional command templates.

## Outputs

All results are published by the workflow `output` block (no `publishDir`) into
`--out_dir` (equivalently `-output-dir`), which defaults to a timestamped
directory in the launch directory:

```text
<out_dir>/
  bundles/<sample>/<method>/        # Xenium Ranger resegmented bundle
  bundles.csv                       # index: sample, method, nuclei_method, bundle path
  spatialdata/<method>/<sample>/    # --import_method spatialdata: <sample>_<method>.zarr and .h5ad
  spatialdata.csv                   # index: sample, method, sd_import, zarr path, h5ad path
  segmentation/<method>/<sample>/   # polygons (and proseg zarr) from each method
  segmentation/nuclei_<method>/<sample>/
  qc/segtraq/before/<sample>/
  qc/segtraq/after/<method>/<sample>/
  qc/multiqc/before/
  qc/multiqc/after/<method>/
  downstream/{tangram,dotpy,terra,nichecompass}/<method>/<sample>/
  downstream/h5ad/<method>/<sample>/
  registration/palom/
```

`bundles.csv` can be used to build manifests for downstream steps. Nextflow work
files are written to the default `work` directory unless `-w` is set.

### Provenance and BioImage Archive submission

Add `-profile prov` to record provenance. When the run succeeds,
[nf-prov](https://github.com/nextflow-io/nf-prov) writes a Workflow Run RO-Crate at
`<out_dir>/ro-crate-metadata.json`. It also writes `provenance/bco.json` and the
trace, timeline and report under `<out_dir>/provenance/`. A failed run writes no
crate. If you forgot the profile, rerun with `-resume -profile prov`: cached tasks
are recorded too.

The `prov` profile also copies published outputs instead of symlinking them into
`work/`, so they survive cleaning `work/`. This uses more disk space.

To record who ran the pipeline, pass a personal config with `-c`. If you set
`organization`, set `agent` too, otherwise nf-prov 1.8.0 fails to write the crate.

```groovy
prov.formats.wrroc.agent.name        = 'Jane Doe'
prov.formats.wrroc.agent.orcid       = 'https://orcid.org/0000-0000-0000-0000'
prov.formats.wrroc.organization.name = 'Wellcome Sanger Institute'
prov.formats.wrroc.organization.ror  = 'https://ror.org/05cy4wa09'
```

The converter below then fills in the contributor automatically.

`bin/wrroc_to_bia.py` converts that crate into a
[BioImage Archive submission RO-Crate](https://github.com/BioImage-Archive/bia-ro-crate-validator)
(profile `bia-submission-v0`). Copy
[assets/bia/bia_metadata_template.yaml](assets/bia/bia_metadata_template.yaml),
fill in the study, contributors and biosample, then run:

```bash
bin/wrroc_to_bia.py <out_dir> -m bia_metadata.yaml -o <out_dir>_bia
bia-ro-crate validate <out_dir>_bia --profile bia-submission-v0
```

The submission folder contains `ro-crate-metadata.json`, `file_list.tsv` and
symlinks to the listed files (`--link copy|hardlink|none` to change this). The
script sorts the files into these datasets:

- Xenium morphology images: kept once per sample, since they are identical
  across methods.
- Registered H&E images.
- One annotation dataset per segmentation method. Each file is linked to the
  morphology image it was segmented from.
- The workflow provenance.

Instrument, panel, preservation and organism are read from `experiment.xenium`.
Transcripts, matrices, QC and downstream outputs are left out unless you pass
`--include-other`. Use `--exclude GLOB` to drop more files.

## FAQ

### How should I tune resources or model parameters?

The default parameters are chosen to work well for common runs, but you may need
to adjust settings for your infrastructure or data. Typical examples include
CPU, RAM, or GPU allocation, and model-specific hyperparameters such as the cell
diameter used by Cellpose.

Default CPU and memory values in `configs/modules.config` are chosen from
observed successful runs where LSF reported resource usage in `.command.log`.
For each module with enough successful examples, the configured first-attempt
CPU and memory are approximately half of the largest observed successful usage,
rounded up to practical whole-core and whole-GB values. For example, if a module
successfully used up to about 156 GB, its first-attempt memory may be set to
about 78 GB.

Memory and selected CPU directives use `2 ** (task.attempt - 1)` so retries
increase resources for larger datasets without over-requesting for typical
inputs. This means attempt 1 uses the empirical half-max value, attempt 2 uses
roughly the largest observed successful value, and later retries continue to
scale if needed. These defaults are therefore estimates, not hard limits on what
all future datasets require.

In these cases, create your own run config and pass it to Nextflow with
`-c run.config`:

```bash
nextflow run main.nf \
  -profile local,docker \
  -c run.config \
  ...
```

This should let you override the defaults without changing the pipeline logic.
Please open an issue or contact the maintainers if you need to modify workflow
or module code to complete a run.

### Why did `PROSEG` run out of memory or time?

`PROSEG` can require high memory and long running time for large Xenium bundles.
If it is killed or times out, increase memory and also request a longer-running
queue in your run config:

```groovy
process {
    withName: PROSEG {
        memory = { 120.GB * (2 ** (task.attempt - 1)) }
        time = 2.d
        queue = 'long'
    }
}
```

Choose a queue and time limit that match your cluster. On Sanger FARM, longer
time limits may require moving from `normal` to a longer queue such as `long` or
`week`.

### Why did StarDist fail with `OSError: Unable to synchronously open file (file signature not found)`?

This can happen when multiple StarDist tasks try to open the same file at the
same time. The easiest fix is to limit StarDist processing to one fork in your
run config:

```groovy
process {
    withName: STARDIST {
        maxForks = 1
    }
}
```

### Why did SegTraQ QC after resegmentation fail with a linear ring error?

This is a known issue that can happen when newly created segmentation polygons
contain invalid linear rings. The pipeline does not currently remove those
polygons before running SegTraQ QC.

To keep the rest of the pipeline running, set the error strategy to `ignore` for
the post-resegmentation SegTraQ QC tasks in your run config:

```groovy
process {
    withName: '.*SEGTRAQ_QC_AFTER:.*' {
        errorStrategy = 'ignore'
    }
}
```

After the run finishes, inspect the failed task directory under `./work/<hash>`
to find the data with the invalid polygons, then fix or remove those polygons
before rerunning QC.

## Development

Run module and subworkflow tests with `nf-test` from the relevant test path, for
example:

```bash
nf-test test modules/nf-core/proseg/proseg/tests/main.nf.test
```

The repository contains local modules under `modules/local`, Sanger CellGenI
modules under `modules/sanger-cellgeni`, and nf-core modules under
`modules/nf-core`.

## Citation

If you use nf-xenium, please cite it and the tools it runs. See
[CITATION.cff](CITATION.cff) for the full list of references.

## Acknowledgements

Some local modules and one subworkflow are copied or adapted from
[nf-core/spatialaxe](https://github.com/nf-core/spatialaxe)
([doi:10.5281/zenodo.20733817](https://doi.org/10.5281/zenodo.20733817)),
developed by Sameesh Kher, Dongze He, Florian Heyl and the nf-core/spatialaxe
team. Each file names its upstream source in a header comment.

| nf-xenium file | nf-core/spatialaxe source |
| --- | --- |
| `modules/local/baysor/run/main.nf` | `modules/local/baysor/run/main.nf` |
| `modules/local/segger/Dockerfile` | `modules/local/segger/Dockerfile` |
| `modules/local/segger/create_dataset/` (`main.nf`, `meta.yml`) | `modules/local/segger/create_dataset/` |
| `modules/local/segger/train/` (`main.nf`, `meta.yml`) | `modules/local/segger/train/` |
| `modules/local/segger/predict/` (`main.nf`, `meta.yml`) | `modules/local/segger/predict/` |
| `modules/local/segger/togeojson/meta.yml` | `modules/local/segger/predict/meta.yml` |
| `modules/local/spatialconverter/parquet_to_csv/main.nf` | `modules/local/spatialconverter/parquet_to_csv/main.nf` |
| `modules/local/spatialconverter/parquet_to_csv/templates/parquet_to_csv.py` | `modules/local/utility/spatialconverter/parquet_to_csv/templates/parquet_to_csv.py` |
| `subworkflows/local/proseg_subprocess.nf` | `subworkflows/local/proseg_preset_proseg2baysor/main.nf` |

nf-core/spatialaxe is distributed under the MIT License, Copyright (c) The
nf-core/spatialaxe team. Its license text is the same as this repository's
[LICENSE](LICENSE), and it applies to the files above.
