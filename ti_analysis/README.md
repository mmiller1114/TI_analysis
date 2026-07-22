
### Ti_analysis()
  __Purpose__: The main function initiates the full TI_analysis workflow
  
  __Parameters__:

- adata: (No default, required parameter):
		- Anndata object of sample data
-  name: default = "adata"
	- Name of sample dataset, will be named of directory to contain the outputs of the workflow
- output: default = \*/output
	- System path to directory where outputs will be placed under their defined -n/--name
- min_cells: default =30
	- Parameter used during preprocessing to filter genes by. It is the minimum number of cells a gene must be expressed in to pass filtering
- min_genes: default=500
	- Parameter used during preprocessing to filter cells by. It is the minimum number of gene counts a cell needs to pass filtering
- use_user_data: default = False
	- Boolean parameter to determine if the workflow will use user generated data for the workflow. Only usable if the data_type is anndata
- cluster_key: default = None
	- Key name in anndata object that contains cluster labels for dataset. Can only be used if data_type is anndata
- neighbors_connectives_key: default = None
	- Key name in anndata object that contains connections data from a neighborhood calculation. Can only be used if data_type is anndata
- neighbors_distance_key: default = None
	- Key name in an anndata object that contains distances data from a neighborhood calculation. Can only be used if data_type is anndata
- PCA_key: default = None
	- Key name in anndata object that contains PCA analysis. Can only be used if data_type is anndata
- UMAP_key: default = None
	- Key name in anndata object that contains UMAP projection. Can only be used if data_type is anndata
- diffmap_key: default = None
	- Key name in anndata object that contains diffusion map data. Can only be used if data_type is anndata
- n_neighbors: default=40
	- Neighborhood size used for neighbors calculation for the dataset
- n_pcs: default = None
	- Number of Principal components to use for neighbor calculation. A None value is a sentinel value to declare that the scanpy defaults for neighbors should be used
- paga_thr: default = 0.35
	- Percent cutoff point for pruning weak paga connections. Of the total number of connections in the paga graph, paga_thr% of the weakest will be pruned.

__Returns__:
- Anndata object
### pre_process()
  __Purpose__: Preprocessing step of the workflow: filters cells and genes, normalizes per cell, sets up cytotrace2 input, and calculates log1p and highly variable genes
  
  __Parameters__:
  - adata: (No default, required parameter):
		- Anndata object of sample data
- min_cells: default =30
	- Parameter used during preprocessing to filter genes by. it is the minimum number of cells a gene must be expressed in to pass filtering
- min_genes: default=500
	- Parameter used during preprocessing to filter cells by. It is the minimum number of gene counts a cell needs to pass filtering

__Returns__:
- Anndata object
### check_data()
  __Purpose__: Checks given anndata object to confirm if user provided data is in the correct spots, returns a dictionary of all available datum's key's, if a given datum is not available, the dictionary will have a None value to represent that for said datum. Using user data is only available if the data type of the user's sample is anndata
  
  __Parameters__:
   - adata: (No default, required parameter):
		- Anndata object of sample data
	use_user_data: default = False
	- Boolean parameter to determine if the workflow will use user generated data for the workflow. Only usable if the data_type is anndata
- cluster_key: default = None
	- Key name in anndata object that contains cluster labels for dataset. Can only be used if data_type is anndata
- neighbors_connectives_key: default = None
	- Key name in anndata object that contains connections data from a neighborhood calculation. Can only be used if data_type is anndata
- neighbors_distance_key: default = None
	- Key name in an anndata object that contains distances data from a neighborhood calculation. Can only be used if data_type is anndata
- PCA_key: default = None
	- Key name in anndata object that contains PCA analysis. Can only be used if data_type is anndata
- UMAP_key: default = None
	- Key name in anndata object that contains UMAP projection. Can only be used if data_type is anndata
- diffmap_key: default = None
	- Key name in anndata object that contains diffusion map data. Can only be used if data_type is anndata
__Returns__:
- available_data: dictionary
	- Dictionary of all possible data points, if a specific data point is acessible, the dictionary will be returned with the appropriate key for it, otherwise a None value.
### calculate_data()
  __Purpose__: Calculates any data points that is not provided by the user, or if the user inputted data is not originally of anndata
  
  __Parameters__:
- available_data: (No default, required parameter):
	- The dictionary of all available user provided data points and their keys. if no key is provided for a given data point (i.e. a None value) then that data point will be calculated by this function
- adata: (No default, required parameter):
		- Anndata object of sample data
- n_neighbors: default=40
	- Neighborhood size used for neighbors calculation for the dataset
- n_pcs: default = None
	- Number of principal components to use for neighbor calculation. A None value is a sentinel value to declare that the scanpy defaults for neighbors should be used
#### run_cytotrace()

__Purpose__: Initiates the cytotrace2 python workflow, calculates the mean cytotrace2 relative score for each cluster and outputs a collection of cytotrace related figures to the output folder

__Parameters__:
- adata: (No default, required parameter):
	- Anndata object off sample data
- input_file: default =  "CT2_inpuut.txt"
	- The sample data formatted as a csv and ready for input into the cytotrace2 workflow. This file is procured during preprocessing() automatically as part of the ti_analysis workflow
### run_paga()
  __Purpose__: Run paga graph portion of the workflow, and output a number of paga related figures to the output folder
  
  __Parameters__:
- adata: (No default, required parameter):
	- Anndata object off sample data
- paga_thr: default = 0.35
	- Percent cutoff point for pruning weak paga connections. Of the total number of connections in the paga graph, paga_thr% of the weakest will be pruned.
### run_slingshot()
  __Purpose__: Runs the slingshot trajectory inference section of the TI_analysis workflow. Outputs a pickled slingshot object along with multiple graphs displaying the calculated slingshot trajectories.
  
  __Parameters__:
  - adata: (No default, required parameter):
	- Anndata object off sample data
