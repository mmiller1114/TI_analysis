# -*- coding: utf-8 -*-
import scanpy as sc
#overview
#calculates needed data for workflow
def calculate_neighbors(adata, **data):
    sc.pp.neighbors(adata,n_neighbors=data["n_neighbors"],n_pcs=data["n_pcs"])
    return adata

def calculate_clusters(adata, **data):
    sc.tl.leiden(adata, n_iterations=-1)
    return adata

def calculate_PCA(adata, **data):
    sc.pp.pca(adata)
    return adata

def calculate_diffmap(adata, **data):
    sc.tl.diffmap(adata)
    sc.pp.neighbors(adata, n_neighbors=data["n_neighbors"], use_rep="X_diffmap",)
    return adata

def calculate_UMAP(adata, **data):
    sc.tl.umap(adata)
    return adata


def calculate_data(available_data: dict,adata, n_neighbors = 40,  n_pcs = None):
    #if needed data is None, that means a full calculation of all needed data points is required
    funcs = {
        "calculate_neighbors":calculate_neighbors,
        "calculate_clusters":calculate_clusters,
        "calculate_PCA":calculate_PCA,
        "calculate_diffmap":calculate_diffmap,
        "calculate_UMAP":calculate_UMAP
        }
    for key,value in available_data.items():
        if value is None:
            funcs[f"calculate_{key}"](adata,n_neighbors = n_neighbors, n_pcs = n_pcs)
    return adata

