nextflow run driver.nf \
  -profile lsf \
  --outdir "/lustre/scratch127/cellgen/cellgeni/tickets/tic-4276/actions/module_out" \
  --features "['obsm/tangram_ct_pred']" \
  --output_type h5ad \
  --overwrite true \
  --original "/nfs/team283/qz3/GBM/Rawdata/SGP274_GBO_5K_standard/20250806__132750__SGP274_RUN1/output-XETG00335__0056398__AT400-BRA-0-ORG-1B-3-S6__20250806__133208" \
  --analysis "/lustre/scratch127/cellgen/cellgeni/tickets/tic-4276/actions/code_development/Tangram_output/tangram/AT400-BRA-0-ORG-1B-3-S6__tangram.h5ad" \
  --resume