## if you're running OMERO import please set upe your credetnials before running as
## nextflow secrets set OMERO_USER "xx12"
## nextflow secrets set OMERO_PASS "password"

## run omero import and postanalysis integration with h5ad file 
## (specify features to be added) and save output as h5ad anndata 
nextflow run main.nf \
  -profile lsf \
  -entry RUN_INTEGRATE_ANALYSIS_OMERO \
  --outdir "/lustre/scratch127/cellgen/cellgeni/tickets/tic-4528/out_test" \
  --features "['obsm/tangram_ct_pred']" \
  --output_type h5ad \
  --overwrite true \
  --original "/nfs/team283/qz3/GBM/Rawdata/SGP274_GBO_5K_standard/20250806__132750__SGP274_RUN1/output-XETG00335__0056398__AT400-BRA-0-ORG-1B-3-S6__20250806__133208" \
  --analysis "/lustre/scratch127/cellgen/cellgeni/tickets/tic-4276/actions/code_development/Tangram_output/tangram/AT400-BRA-0-ORG-1B-3-S6__tangram.h5ad" \
  --omero_image_id 93988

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
