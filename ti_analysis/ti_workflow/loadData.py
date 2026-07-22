# -*- coding: utf-8 -*-
import scanpy as sc
from ti_analysis.ti_workflow.loadR import convert_seurat,convert_singleCellExperiment
from os import path


def load_anndata(src_path):
    adata = sc.read_h5ad(src_path)
    return adata

def load_cellranger_h5(src_path):
    adata = sc.read_10x_h5(src_path)
    return adata

def load_cellranger_mtx(src_path):
    adata = sc.read_10x_mtx(src_path)
    return adata

def load_seurat(src_path):
    adata = convert_seurat(src_path)
    return adata

def load_singleCellExperiment(src_path):
    adata = convert_singleCellExperiment(src_path)
    return adata

def load_loomy(src_path):
    adata = sc.read_loom(src_path)
    return adata

def invalid_data():
    print("not recognized data type! Please refer to the READ_ME.md for valid data types")
    exit()

loadable_datatypes = {
    "anndata":load_anndata,
    "cellranger_h5":load_cellranger_h5,
    "cellranger_mtx":load_cellranger_mtx,
    "seurat":load_seurat,
    "singlecellexperiment":load_singleCellExperiment,
    "loomy":load_loomy
}



def load_data(src_path = None, data_type = "anndata"):
    
    #checks if valid path
    if path.isfile(src_path):
        try:
            adata = loadable_datatypes[data_type.lower()](src_path)
        except KeyError:
            invalid_data()
    else:
        print(f"{src_path} does not exist. double check and try again")
        
    return adata