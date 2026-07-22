import scanpy as sc
import seaborn as sns
import pandas as pd
import matplotlib.pyplot as plt

# -*- coding: utf-8 -*-
def run_paga(adata,thr = 0.35,cluster_key = "leiden"):
    
    sc.tl.paga(adata,groups=cluster_key)
    
    sc.pl.embedding(adata,
                basis="umap",
                color=[cluster_key],
                color_map="gnuplot2",
                save="_seurat_clusters.png")

    #presents ct score in plot
    sc.pl.embedding(adata,
                basis="umap",
                color=["CytoTRACE2_Relative"],
                color_map="gnuplot2",
                save="_ct.png")

    sc.pl.embedding(adata,
                basis="umap",
                color=["mean_ct_relative"],
                color_map="gnuplot2",
                save="_mean_ct.png")
    
    #code used taken from the scanpy tutoral on modyfing plots
    # Distribution of PAGA connectivities for determining the cutting threshold
    fig, axs = plt.subplots(1, 2, figsize=(6, 3))
    paga_conn = adata.uns["paga"]["connectivities"].toarray().ravel()
    a = axs[0].hist(paga_conn, bins=30)
    sns.violinplot(paga_conn, ax=axs[1], inner=None)
    sns.swarmplot(paga_conn, ax=axs[1], color="k", size=1)

    adata.uns['thr'] = thr
    _ = axs[1].axhline(thr, c="r")
    _ = axs[0].axvline(thr, c="r")
    fig.show()
    fig.savefig("figures/paga_violin.png")

    # Compare PAGA with and without prunning
    fig, axs = plt.subplots(1, 2, figsize=(6, 3))
    sc.pl.paga(adata, color=cluster_key ,ax=axs[0], title="PAGA", show=False)
    sc.pl.paga(adata, color=cluster_key ,ax=axs[1], title="PAGA - prunned", threshold=thr,save="_graphs.png")
    
    sc.pl.paga(adata, color=["mean_ct_relative"], threshold=thr,save="_mean_ct.png")

    # Define PAGA positions based on the UMAP layout -
    # for each cluster we use the mean of the UMAP positions from the cells in that cluster
    pos = pd.DataFrame(adata.obsm["X_umap"], index=adata.obs_names)
    pos["group"] = adata.obs[adata.uns["paga"]["groups"]]
    pos = pos.groupby("group", observed=True).mean()

    # Plot UMAP in the background
    ax = sc.pl.umap(adata,color="seurat_clusters", show=False)
    # Plot PAGA ontop of the UMAP
    sc.pl.paga(
        adata,
        color="mean_ct_relative",
        threshold=thr,
        node_size_scale=1,
        edge_width_scale=0.7,
        pos=pos.values,
        random_state=0,
        ax=ax,
        save= "_ct_umap.png"
        )


    
    
    return adata

