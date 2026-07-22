# -*- coding: utf-8 -*-
#overview: main controlling function for the workflow
from os import getcwd
from scanpy import write as sc_write
from ti_analysis.ti_workflow.loadData import load_data
from ti_analysis.ti_workflow.ti_analysis import ti_analysis


def main(sample,name = "adata",data_type = "anndata",output = getcwd()+"/outputs",
         min_cells = 30, min_genes = 500,
         use_user_data = False,cluster_key = None,neighbors_connectivities_key = None ,neighbors_distance_key = None, PCA_key = None, UMAP_key = None, diffmap_key = None,
         n_neighbors = 40, n_pcs = None,
         paga_thr = 0.35,
         ):
    
    if (use_user_data and data_type != "anndata"):
        use_user_data = False
        print("user defined data can only be used if the data_type is anndata")
        print("ignoring user defined data...")
    
    #load the data
    adata = load_data(sample,data_type)
    ti_analysis(adata,name,output,min_cells,min_genes,use_user_data,
                cluster_key,neighbors_connectivities_key,neighbors_distance_key,
                PCA_key,UMAP_key,diffmap_key,n_neighbors,n_pcs,paga_thr)
    
    sc_write("adata.h5ad",adata)