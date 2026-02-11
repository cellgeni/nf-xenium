from .add_to_anndata import integrate_postanalysis, add_dataframe_to_obs, xenium_to_anndata
import anndata as ad
import pandas as pd
import os
from .write_spatialdata import build_spatialdata_from_xenium
import fire



def open_original_dataset(original_dataset):
    if original_dataset.endswith('.h5ad'):
        original_data = ad.read_h5ad(original_dataset)
    elif os.path.isdir(original_dataset):
        original_data = xenium_to_anndata(original_dataset)
    else:
        raise ValueError("Original dataset paths can be only to the xenium bundle folders or h5ad anndata files!")
    return original_data

def filter_analysis_data(analysis_data, analysis_type, sample, sample_column):
    analysis_data_new = analysis_data.copy()
    if analysis_type == 'csv':
        analysis_data_new = analysis_data_new[analysis_data_new[sample_column] == sample]
    if analysis_type == 'h5ad':
        analysis_data_new = analysis_data_new[analysis_data_new.obs[sample_column] == sample]
    return analysis_data_new

def save_adata_h5ad(adata, out_folder, sample_name):
    os.makedirs(out_folder, exist_ok=True)
    
    # Use a safe temporary filename that won't conflict with input directories
    temp_filename = f"_temp_integrated_{os.getpid()}.h5ad"
    temp_path = os.path.join(out_folder, temp_filename)
    final_path = os.path.join(out_folder, f"{sample_name}.h5ad")
    
    # Write to temporary file first
    print(f"Writing integrated data to temporary file: {temp_path}")
    adata.write_h5ad(temp_path)
    
    # Force file system sync
    import subprocess
    subprocess.run(['sync'], check=False)
    
    # Verify the temp file has the expected content before renaming
    print(f"Verifying integrated data in temporary file...")
    verify_adata = ad.read_h5ad(temp_path)
    print(f"Temp file n_obs={verify_adata.n_obs}, n_var={verify_adata.n_vars}")
    print(f"Temp file obsm keys: {list(verify_adata.obsm.keys())}")
    
    # Move to final location
    import shutil
    if os.path.exists(final_path):
        print(f"Removing existing file: {final_path}")
        os.remove(final_path)
    
    shutil.move(temp_path, final_path)
    subprocess.run(['sync'], check=False)
    
    print(f"Anndata saved at path: {final_path}")
    return final_path

def write_adata(adata, output_type, out_folder, sample_name, original_dataset_path=None):
    if output_type == "h5ad":
        return save_adata_h5ad(adata, out_folder, sample_name)

    if output_type == "spatialdata":
        if original_dataset_path and os.path.isdir(original_dataset_path):
            print("[...] Writing spatial data from xenium bundle")
            os.makedirs(out_folder, exist_ok=True)
            write_path = os.path.join(out_folder, f"{sample_name}.zarr")
            build_spatialdata_from_xenium(adata, original_dataset_path, write_path)
            return write_path

        print("[!] To write spatialdata, original_dataset must be xenium bundle folder. Defaulting to h5ad.")
        return save_adata_h5ad(adata, out_folder, sample_name)

def main(original_dataset, analysis_output, out_folder, features = None,
         sample_col = 'sample', output_type = 'h5ad', cell_id_col = None,
         csv_cols = None, save_full_df_to = None, overwrite = False,
         append_to_X = None, sample_name = None):
    # original_dataset: 
    #    - path to h5ad anndata object (string)
    #    - path to xenium bundle folder (string)
    #    - dictionary for mutliple input datasets: {"sample_name": "path_to_sample", ...} 
    # analysis_output:
    #    - path to h5ad anndata object (string)
    #    - path to csv dataframe (string)
    # features: 
    #    - list of features to be added: ["obsm/tangram_ct_probs",...]
    #    - dictionary of features to be added with final destination: ["obsm/DOT_weights": "obsm/DOT_weights_new",...]
    # out_fodler: path to output folder
    # sample_col: name of column (either in adata.obs or in dataframe) to be used for sample filtering
    # output_type: "h5ad", "spatial_data". Please note, spatial data available only for single datasets with original_dataset being xenium bundle
    # cell_id_col: column of cell ids (to match with anndata) in case of csv analysis_output
    # csv_cols: list of columns to be added to adata.obs (only when analysis_output is csv). "None" means all columns will be added 
    # save_full_df_to: destination where whole dataframe has to be saved in adata - for analysis csv input only
    #get anndata from analysis
    # append_to_X: dictionary - use only when you want write the dataframe matrix to X matrix in anndata. Then you will increase number of vars.
    #it is useful for celltype loadings. Use next example to transfer data from obsm/tangram_ct_pred, and create additional column in 
    #adata.var['feature_type'] with "cell_type_loadings" marker (for segregation between gene expression and cell types), and in case you want to add any prefix to newly created vars:
    #{"obsm/tangram_ct_pred": {"var_prefix":"tangram_", "feature_type_new":"celltype_loadings"}}
    # sample_name: explicit sample name for output file (optional, will be derived from original_dataset if not provided)
    
    if analysis_output.endswith('.csv'):
        analysis_data = pd.read_csv(analysis_output)
        analysis_type = 'csv'
    elif analysis_output.endswith('.h5ad'):
        analysis_data = ad.read_h5ad(analysis_output)
        analysis_type = 'h5ad'
    else:
        raise ValueError("Analysis file paths can be only csv or h5ad!")
    #integration of datasets
    if isinstance(original_dataset,str):
        # we have one dataset only
        # Use provided sample_name, or derive from path if not provided
        if sample_name is None:
            if isinstance(original_dataset, str) and os.path.isdir(original_dataset):
                sample_name = os.path.basename(os.path.abspath(original_dataset))
            else:
                sample_name = os.path.splitext(os.path.basename(original_dataset))[0]
        
        print(f"Using sample name: {sample_name}")

        original_data = open_original_dataset(original_dataset)

        if analysis_type == "h5ad":
            adata_res = integrate_postanalysis(original_data, analysis_data, features,
                                            overwrite=overwrite, append_to_X=append_to_X)
        else:
            adata_res = add_dataframe_to_obs(original_data, analysis_data,
                                            cell_id_col=cell_id_col, columns=csv_cols,
                                            save_full_df_to=save_full_df_to)

        write_path = write_adata(adata_res, output_type, out_folder, sample_name, original_dataset_path=original_dataset)

    

    elif isinstance(original_dataset,dict):
        #we have multiple datasets as inputs and only one analysis output
        print('[!] Multiple input datasets: please make sure you specified sample column')
        for sample, sample_path in original_dataset.items():
            print('[...] Working on sample ' + str(sample))
            original_data = open_original_dataset(sample_path)
            
            analysis_data_sample = filter_analysis_data(analysis_data, analysis_type, sample, sample_col)
            if analysis_type == 'h5ad':
                adata_res = integrate_postanalysis(original_data, analysis_data_sample, features, overwrite=overwrite,  append_to_X=append_to_X)
            else:
                adata_res = add_dataframe_to_obs(original_data, analysis_data, cell_id_col = cell_id_col, columns = csv_cols, save_full_df_to = save_full_df_to)

            write_path = os.path.join(out_folder, sample + '.h5ad')
            adata_res.write_h5ad(write_path)
    else:
        raise ValueError("Original dataset paths can be parsed only as string or dictionary!")
    

if __name__ == "__main__":
    fire.Fire(main)