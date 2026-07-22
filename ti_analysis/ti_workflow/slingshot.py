# -*- coding: utf-8 -*-
import numpy as np
import pickle as pkl
import matplotlib.pyplot as plt
from pyslingshot import Slingshot


def run_slingshot(adata):
    
    cyto_initial_cluster = adata.uns["cyto_initial_cluster"]
    
    #runs seruat using inital_cluster as start cluster
    #set up matplot for debug figures
    fig, axes = plt.subplots(nrows=2, ncols=2,figsize=(10,10))

    #convert and save categorical cluster labels as integers
    adata.obs['int_seurat_clusters'] = [int(x) for x in adata.obs['seurat_clusters']]
    
    #construct slingshot object using cytotrace score
    slingshot_ct = Slingshot(adata, celltype_key="int_seurat_clusters",obsm_key="X_umap",start_node=int(cyto_initial_cluster), is_debugging=True)
    slingshot_ct.fit(num_epochs=10, debug_axes=axes)
    fig.savefig("figures/slingshot_debug_cytotrace.png")
    
    #plot slingshot on two graphs, one with slingshot pseudotime
    fig, ax = plt.subplots(figsize=(12, 4))
    ax.set_title('Clusters')
    slingshot_ct.plotter.curves(ax, slingshot_ct.curves)
    slingshot_ct.plotter.clusters(ax, labels=np.arange(slingshot_ct.num_clusters), s=4, alpha=0.5)
    fig.savefig("figures/slingshot_CT_clusters.png")

    x = [i[0] for i in adata.obsm['X_umap']]
    y = [i[1] for i in adata.obsm['X_umap']]

    fig, ax = plt.subplots(figsize=(6,4))
    ax.set_title("Slingshot and CT score")
    sct = ax.scatter(x,y, c = adata.obs['CytoTRACE2_Relative'],s=4,alpha=0.5)
    slingshot_ct.plotter.curves(ax,slingshot_ct.curves)
    fig.colorbar(sct,ax=ax)
    fig.savefig("figures/slingshot_CT.png")
    
    with open("slingshot_ct.pkl",'ab') as file:
        pkl.dump(slingshot_ct, file=file)

    return adata
