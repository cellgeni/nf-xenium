#!/usr/bin/env python

import argparse
import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns


def plot_training_scores(adata_map, bins=10, alpha=0.7, save_path=None):
    """
    Plots the 4-panel training diagnosis plot. Adapted from Tangram's plot_utils.py.

    Args:
        adata_map (AnnData): Mapped AnnData object with training info in .uns["train_genes_df"]
        bins (int or string): Histogram bins for the training score distribution (default=10).
        alpha (float): Scatterplot opacity (0-1). Default = 0.7.
        save_path (str or None): If provided, save figure to this path.
    """
    if "train_genes_df" not in adata_map.uns:
        raise ValueError("No training info found in adata_map.uns['train_genes_df'].")

    df = adata_map.uns["train_genes_df"]

    fig, axs = plt.subplots(1, 4, figsize=(14, 3), sharey=True)
    axs_f = axs.flatten()

    axs_f[0].set_ylim([0.0, 1.0])
    for i in range(1, len(axs_f)):
        axs_f[i].set_xlim([0.0, 1.0])
        axs_f[i].set_ylim([0.0, 1.0])

    sns.histplot(data=df, y="train_score", bins=bins, ax=axs_f[0], color="coral")
    axs_f[0].set_title("Distribution of training scores")

    sns.scatterplot(
        data=df,
        y="train_score",
        x="sparsity_sc",
        ax=axs_f[1],
        alpha=alpha,
        color="coral",
    )
    axs_f[1].set_title("score vs sparsity (single cells)")

    sns.scatterplot(
        data=df,
        y="train_score",
        x="sparsity_sp",
        ax=axs_f[2],
        alpha=alpha,
        color="coral",
    )
    axs_f[2].set_title("score vs sparsity (spatial)")

    sns.scatterplot(
        data=df,
        y="train_score",
        x="sparsity_diff",
        ax=axs_f[3],
        alpha=alpha,
        color="coral",
    )
    axs_f[3].set_title("score vs sparsity (sp - sc)")

    plt.tight_layout()

    if save_path:
        fig.savefig(save_path, dpi=300, bbox_inches="tight")
        print(f"[Tangram] Saved training scores plot to: {save_path}")
    else:
        plt.show()


def main():
    parser = argparse.ArgumentParser(description="Plot Tangram training diagnostics.")
    parser.add_argument(
        "-i", "--input", required=True, help="Mapped AnnData (.h5ad) file"
    )
    parser.add_argument(
        "-o",
        "--output",
        default="training_scores.png",
        help="Output figure path (PNG/PDF)",
    )
    parser.add_argument(
        "--bins", type=int, default=10, help="Number of bins for histogram (default=10)"
    )
    parser.add_argument(
        "--alpha",
        type=float,
        default=0.7,
        help="Opacity for scatterplots (default=0.7)",
    )

    args = parser.parse_args()

    print(f"[Tangram] Reading mapped AnnData: {args.input}")
    adata_map = sc.read_h5ad(args.input)

    plot_training_scores(
        adata_map, bins=args.bins, alpha=args.alpha, save_path=args.output
    )


if __name__ == "__main__":
    main()
