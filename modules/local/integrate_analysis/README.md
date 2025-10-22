## Description
This is a module to integrate most of analysis tools outputs (such as DOT, Tangram, CellCharter, NicheCompass etc) to existing "raw" xenium anndata object - either in  h5ad format or in xenium bundle

## Input parameters
**original_dataset** (mandatory): 
    - path to h5ad anndata object (*string*)
    - path to xenium bundle folder (*string*)
    - dictionary for mutliple input datasets: {"sample_name": "path_to_sample", ...} 

 **analysis_output** (mandatory):
    - path to h5ad anndata object (*string*)
    - path to csv dataframe (*string*)

 **out_folder**: path to output folder (*string*)
 
 **features**: 
    - list of features to be added: `["obsm/tangram_ct_probs",...]`
    - dictionary of features to be added with final destination: `["obsm/DOT_weights": "obsm/DOT_weights_new",...]`

 **sample_col**: name of column (either in adata.obs or in dataframe) to be used for sample filtering
 
 **output_type**: "h5ad", "spatial_data". Please note, spatial data available only for single datasets with **original_dataset** being xenium bundle!
 
 **cell_id_col**: column of cell ids to match with anndata (*string*). Only when you use csv file as **analysis_output**. If you don't specify any, it will use the first column as cell id column
 
 **csv_cols**: list of columns to be added to adata.obs (only when analysis_output is csv). "None" (default) means all columns will be added 
 
 **save_full_df_to**: destination where whole dataframe has to be saved in adata. Only when you use csv file as **analysis_output**. 
 **append_to_X**: *dict* - use only when you want write the dataframe matrix to X matrix in anndata! Then you will increase number of vars. It might be useful for celltype loadings especially for visualisation or for some type further analysis. Use next example to transfer data from `obsm/tangram_ct_pred`, and create additional column in  `adata.var['feature_type']` with "cell_type_loadings" marker (for segregation between gene expression and cell types), and in case you want to add any prefix to newly created vars: `append_to_X = {"obsm/tangram_ct_pred": {"var_prefix":"tangram_", "feature_type_new":"celltype_loadings"}}`


## Running module itself
**driver.nf** contains workflow with only one process "integrate_analysis". Please check **run_module_lsf.sh** and **run_module_local.sh** for examples of nextflow module running
