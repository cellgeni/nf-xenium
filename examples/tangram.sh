## if you're running OMERO import please set upe your credetnials before running as
## nextflow secrets set OMERO_USER "xx12"
## nextflow secrets set OMERO_PASS "password"

## run omero import and postanalysis integration with h5ad file 
## (specify features to be added) and save output as h5ad anndata 
nextflow run main.nf \
  -profile lsf \
  -entry RUN_TANGRAM \
  --bundle "/lustre/scratch127/cellgen/cellgeni/tickets/tic-4528/actions/tangram_integration/data_input_Koen/output-XETG00055__0027377__AT10-BRA-5-FO-1-S47-i__20241031__140902" \
  --ref_h5ad "/lustre/scratch127/cellgen/cellgeni/tickets/tic-4528/actions/tangram_integration/data_input_Koen/GBM_LEAP_annotations_v2.09_04_24__AT10.h5ad" \
  --cell_type_label "annotation_granular" \
  --tangram_num_epochs 500 \
  --tangram_learning_rate 0.05 \
  --tangram_subsample true \
  --tangram_max_cells 5000 \
  --add_imputed_genes true \
  --add_celltypes true \
  --save_format both \
  --outdir /lustre/scratch127/cellgen/cellgeni/tickets/tic-4528/actions/tangram_integration/workflow_out_2 \
  -resume

## skip omero import and add postanalysis integration with csv file 
## (specify columns for cell_id, and optionally columns to be added) and save as SD
#nextflow run main.nf \
#  -profile lsf \
#  -entry RUN_INTEGRATE_ANALYSIS_OMERO \
#  --outdir "/lustre/scratch127/cellgen/cellgeni/tickets/tic-4528/out_test" \
#  --output_type spatialdata \
#  --overwrite true \
#  --original "/nfs/team283/qz3/GBM/Rawdata/SGP274_GBO_5K_standard/20250806__132750__SGP274_RUN1/output-XETG00335__0056398__AT400-BRA-0-ORG-1B-3-S6__20250806__133208" \
#  --analysis "/lustre/scratch127/cellgen/cellgeni/tickets/tic-4528/actions/AT400-BRA-0-ORG-1B-3-S6_analysis.csv" \
#  --cell_id_col "cell_id" \
