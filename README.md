# Introduction
  This workflow was designed to predict how the cells in a single-cell sequencing sample have possibly developed over time based on transcriptional information present within said sample. To that end, the workflow takes a single-cell sequencing dataset of the sample, with the cells clustered based on their transcriptome, and predict three pieces of information: which clustered group best represent the “oldest” or initial state of development/mutation, the group that best represents the “youngest” or terminal state, and possible developmental pathways from the former to the latter through the remaining clusters present within the dataset.
# Required Software
- Python >= 3.11
- R and supporting packages
   - Seurat and SingleCellExperiment

# Installation:

#### UV:
- download the .whl file or tar.gz file from GitHub and install it with UV as a tool
		*uv tool install ti_analysis-0.1.0.tar.gz*

#### Containers:
 A tarballed docker image is available with ti_analysis and all supporting software already installed. It can be built directly from *ti_analysis.tar*, available in the container directory, with either podman or docker.

For use in apptainer, a common image format for HPC, you will need to follow the below steps:

1. download both *ti_analysis.tar* and *ti_analysis.def* from the *container* directory. Place both in the same directory in your system.
2. assign apptainer  a system directory for temporary files with the below command:
		*export APPTAINER_TMPDRI = {dir}*
3. run apptainer build using the ti_analysis.def file
		*apptainer build ti_analysis.sif ti_analysis.def*

#### Direct install:
- the workflow can also be installed in a python environment directly as a python package
*python pip install ti_analysis-0.1.0.tar.gz*
# Running

## CLI commands

The workflow can be run from the CLI using two sub-commands

#### Run:
- Run allows the user to run the workflow for a single sample
- __Syntax__
	- TI_analysis run -s/--sample -n/--name -d/--data_type -o/--output ---min_cells --min_genes --user_data --paga_thr --n_neighbors --n_pcs --cluster --pca --distances --connections --uman --diffmap
- __Parameters__:
	- -s/--sample: (No default, required parameter):
		- System path to the sample file
	- -n/--name: default = "adata"
		- Name of sample dataset, will be named of directory to contain the outputs of the workflow
	 - -d/--data_type: default = "anndata"
		 - The data format of the user inputted data
		 - Accepted formats:
			 - anndata
			 - Seurat
			 - SingleCellExperiment
			 - cellranger_h5
			 - cellranger_mtx
			 - loomy
	- -o/--output: default = \*/output
		- System path to directory where outputs will be placed under their defined -n/--name
	- --min_cells: default =30
		- Parameter used during preprocessing to filter genes by. It is the minimum number of cells a gene must be expressed in to pass filtering
	- --min_genes: default=500
		- Parameter used during preprocessing to filter cells by. It is the minimum number of gene counts a cell needs to pass filtering
	- --user_data: default = False
		- Boolean parameter to determine if the workflow will use user generated data for the workflow. Only usable if the data_type is anndata
	- --paga_thr: default = 0.35
		- Percent cutoff point for pruning weak paga connections. Of the total number of connections in the paga graph, paga_thr% of the weakest will be pruned.
	- --n_neighbors: default=40
		- Neighborhood size used for neighbors calculation for the dataset
	- --n_pcs: default = None
		- Number of principal components to use for neighbor calculation. A None value is a sentinel value to declare that the scanpy defaults for neighbors should be used
	- --cluster: default = None
		- Key name in anndata object that contains cluster labels for dataset. Can only be used if data_type is anndata
	- --pca: default = None
		- Key name in anndata object that contains PCA analysis. Can only be used if data_type is anndata
	- --distances: default = None
		- Key name in an anndata object that contains distances data from a neighborhood calculation. Can only be used if data_type is anndata
	- --connections: default = None
		- Key name in anndata object that contains connections data from a neighborhood calculation. Can only be used if data_type is anndata
	- --umap: default = None
		- Key name in anndata object that contains UMAP projection. Can only be used if data_type is anndata
	- --diffmap: default = None
		- Key name in anndata object that contains diffusion map data. Can only be used if data_type is anndata

#### Batch:
- allows the user to input a .csv file with multiple samples to be processed in sequence, rows correspond to samples, columns to parameters. Both columns and parameters must match the parameter names used under the *run* sub-command
- __Parameters__:
	- -f/--file:
		- system path to the .csv file that contains the samples, and their parameters, to be processed: rows are samples, columns are parameters as outline under the run sub-command.
# Python Function

- TI_analysis workflow can also be preformed in a python script
- __Import__:
	- *from ti_analysis import TI_analysis*
- __Function syntax__:
	- *TI_analysis(adata, name = "adata", output = getcwd()+"/outputs", min_cells = 30, min_genes = 500, use_user_data = False, cluster_key = None, neighbors_connectivities_key = None, neighbors_distance_key = None, PCA_key = None, UMAP_key = None, diffmap_key = None, n_neighbors = 40, n_pcs = None, paga_thr = 0.35,)*
