from .add_to_anndata import (
    integrate_postanalysis,
    add_dataframe_to_obs,
    xenium_to_anndata,
)
import anndata as ad
import pandas as pd
import os
from .write_spatialdata import build_spatialdata_from_xenium
import fire


def open_original_dataset(original_dataset):
    if original_dataset.endswith(".h5ad"):
        original_data = ad.read_h5ad(original_dataset)
    elif os.path.isdir(original_dataset):
        original_data = xenium_to_anndata(original_dataset)
    else:
        raise ValueError(
            "Original dataset paths can be only to the xenium bundle folders or h5ad anndata files!"
        )
    return original_data


def filter_analysis_data(analysis_data, analysis_type, sample, sample_column):
    analysis_data_new = analysis_data.copy()
    if analysis_type == "csv":
        analysis_data_new = analysis_data_new[
            analysis_data_new[sample_column] == sample
        ]
    if analysis_type == "h5ad":
        analysis_data_new = analysis_data_new[
            analysis_data_new.obs[sample_column] == sample
        ]
    return analysis_data_new


def save_adata_h5ad(adata, out_folder, sample_name):
    write_path = os.path.join(out_folder, sample_name + ".h5ad")
    adata.write_h5ad(write_path)
    print("Anndata saved at path: " + write_path)


def write_adata(adata, output_type, out_folder, original_dataset_path):
    try:
        sample_name = os.path.basename(original_dataset_path).split(".")[-2]
    except:
        sample_name = os.path.basename(original_dataset_path)
    if output_type == "h5ad":
        save_adata_h5ad(adata, out_folder, sample_name)
    if output_type == "spatialdata":
        if os.path.isdir(original_dataset_path):
            print("[...] Writing spatial data from xenium bundle")
            write_path = os.path.join(out_folder, sample_name + ".zarr")
            build_spatialdata_from_xenium(adata, original_dataset_path, write_path)
        else:
            print(
                "[!] To write spatialdata object, path to xenium bundle folder must be specified as original dataset. Defaulting to h5ad writing"
            )
            save_adata_h5ad(adata, out_folder, sample_name)


def main(
    original_dataset,
    analysis_output,
    out_folder,
    features=None,
    sample_col="sample",
    output_type="h5ad",
    cell_id_col=None,
    csv_cols=None,
    save_full_df_to=None,
    overwrite=False,
    append_to_X=None,
):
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
    # get anndata from analysis
    # append_to_X: dictionary - use only when you want write the dataframe matrix to X matrix in anndata. Then you will increase number of vars.
    # it is useful for celltype loadings. Use next example to transfer data from obsm/tangram_ct_pred, and create additional column in
    # adata.var['feature_type'] with "cell_type_loadings" marker (for segregation between gene expression and cell types), and in case you want to add any prefix to newly created vars:
    # {"obsm/tangram_ct_pred": {"var_prefix":"tangram_", "feature_type_new":"celltype_loadings"}}
    if analysis_output.endswith(".csv"):
        analysis_data = pd.read_csv(analysis_output)
        analysis_type = "csv"
    elif analysis_output.endswith(".h5ad"):
        analysis_data = ad.read_h5ad(analysis_output)
        analysis_type = "h5ad"
    else:
        raise ValueError("Analysis file paths can be only csv or h5ad!")
    # integration of datasets
    if isinstance(original_dataset, str):
        # we have one dataset only
        original_data = open_original_dataset(original_dataset)
        if analysis_type == "h5ad":
            adata_res = integrate_postanalysis(
                original_data,
                analysis_data,
                features,
                overwrite=overwrite,
                append_to_X=append_to_X,
            )
        else:
            adata_res = add_dataframe_to_obs(
                original_data,
                analysis_data,
                cell_id_col=cell_id_col,
                columns=csv_cols,
                save_full_df_to=save_full_df_to,
            )

        ## writing anndata for single dataset
        write_adata(adata_res, output_type, out_folder, original_dataset)

    elif isinstance(original_dataset, dict):
        # we have multiple datasets as inputs and only one analysis output
        print(
            "[!] Multiple input datasets: please make sure you specified sample column"
        )
        for sample, sample_path in original_dataset.items():
            print("[...] Working on sample " + str(sample))
            original_data = open_original_dataset(sample_path)

            analysis_data_sample = filter_analysis_data(
                analysis_data, analysis_type, sample, sample_col
            )
            if analysis_type == "h5ad":
                adata_res = integrate_postanalysis(
                    original_data,
                    analysis_data_sample,
                    features,
                    overwrite=overwrite,
                    append_to_X=append_to_X,
                )
            else:
                adata_res = add_dataframe_to_obs(
                    original_data,
                    analysis_data,
                    cell_id_col=cell_id_col,
                    columns=csv_cols,
                    save_full_df_to=save_full_df_to,
                )

            write_path = os.path.join(out_folder, sample + ".h5ad")
            adata_res.write_h5ad(write_path)
    else:
        raise ValueError(
            "Original dataset paths can be parsed only as string or dictionary!"
        )


if __name__ == "__main__":
    fire.Fire(main)
