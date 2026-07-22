# -*- coding: utf-8 -*-
import anndata2ri
from rpy2.robjects import r
from rpy2.robjects.packages import PackageNotInstalledError
from rpy2.robjects.packages import importr
from rpy2.robjects.conversion import localconverter


def set_up_r(src_path):
    utils = importr('utils')

    try:
        importr("Seurat")
        importr("SingleCellExperiment")
    except PackageNotInstalledError:
        utils.install_packages("Seurat",contriburl = "http://cran.rstudio.com")
        utils.install_packages("BiocManager",contriburl = "http://cran.rstudio.com")
        r('BiocManager::install("SingleCellExperiment")')
        importr("Seurat")
        importr("SingleCellExperiment")
        
    #load .rds file into r object
    r(f'cell_data <- readRDS("{src_path}")')

#convert R objects to anndata using Reticulate
def convert_singleCellExperiment(src_path):
    
    #load seurat and the object into r environment
    set_up_r(src_path)
    
    with localconverter(anndata2ri.converter):
        adata = r('cell_data')
    
    return adata
    #return adata object

def convert_seurat(src_path):
    
    #load singlecell experiment into r environment
    set_up_r(src_path)
    
    with localconverter(anndata2ri.converter):
        adata = r('as.SingleCellExperiment(cell_data)')
    
    return adata
    #return adata object