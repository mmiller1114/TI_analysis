# -*- coding: utf-8 -*-
import scanpy as sc
import warnings
import anndata
from os import getcwd,chdir,mkdir,remove
from pathlib import Path
from ti_analysis.ti_workflow.checkData import check_data
from ti_analysis.ti_workflow.calculateData import calculate_data
from ti_analysis.ti_workflow.preProcess import pre_process
from ti_analysis.ti_workflow.cytotrace2 import run_cytotrace
from ti_analysis.ti_workflow.paga import run_paga
from ti_analysis.ti_workflow.slingshot import run_slingshot

def set_output(output):
    #tries to make output folder with parent directories
    #if already exists, simply moves to that directory
    try:
        Path(output).mkdir(parents=True,exist_ok=False) 
    except FileExistsError:
        chdir(output)
    return

def  find_name(name):
    i = 1
    name_attempt = name
    found_name = False
    while(not found_name):
        try:
            mkdir(name_attempt)
            found_name = True
        except FileExistsError:
            name_attempt = f"{name}_{i}"
            i += 1
    return name_attempt

def ti_analysis(adata,name  = "adata",output = getcwd()+"/outputs",
         min_cells = 30, min_genes = 500,
         use_user_data = False,cluster_key = None,neighbors_connectivities_key = None ,neighbors_distance_key = None, PCA_key = None, UMAP_key = None, diffmap_key = None,
         n_neighbors = 40, n_pcs = None,
         paga_thr = 0.35,
         ):
    
    #set eviroment variables for scanpy
    anndata.settings.allow_write_nullable_strings = True
    sc.settings.set_figure_params(frameon=False, dpi=100)
    warnings.simplefilter("ignore",category=UserWarning)
    
    set_output(output)
    selected_name = find_name(name)
    chdir(selected_name)
    mkdir("figures")
    avaliable_data = check_data(adata,use_user_data,cluster_key,neighbors_connectivities_key,neighbors_distance_key,PCA_key,UMAP_key,diffmap_key)
    adata = pre_process(adata,min_cells,min_genes)
    adata = calculate_data(avaliable_data,adata,n_neighbors,n_pcs)
    adata = run_cytotrace(adata)
    remove("CT2_input.txt")
    adata = run_paga(adata,paga_thr)
    adata = run_slingshot(adata)
    
    return adata