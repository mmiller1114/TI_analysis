# -*- coding: utf-8 -*-
#Overview: filtering and setting up the data for later processing
import scanpy as sc


def cytotrace_setup(adata):
    df = adata.to_df().T
    df.to_csv("CT2_input.txt",sep="\t")
    
def pre_process(adata,min_cells = 30, min_genes = 500):
    
    sc.pp.filter_cells(adata,min_genes=min_genes)
    sc.pp.filter_genes(adata,min_cells=min_cells)
    
    cytotrace_setup(adata)
    
    sc.pp.normalize_per_cell(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata)
    
    return adata
