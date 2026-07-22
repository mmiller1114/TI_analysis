# -*- coding: utf-8 -*-

#function used for checking the data provided by user to ensure all is present
#data avaliable to pass to workflow
#cluster
#neighbors
#PCA
#umap
#diffmap

#check only done if user provides key for adata in adata
#method only allowed if user already has data in anndata object
#specify to user to convert manually to anndata and place data in correct locations
#program expects the data to be assigned where scanpy places it's data
#checks if user provided keys lead data, if none: then process as would normally
def check_cluster(adata,key):
    try:
        adata.obs[key]
    except KeyError:
        key = None
    return key

def check_PCA(adata,key):
    try:
        adata.obsm[key]
    except KeyError:
        key = None
    return key

def check_neighbors(adata,key):
    try:
        adata.obsp[key[0]]
        adata.obsp[key[1]]
    except (KeyError,TypeError):
        key = None
    return key

def check_diffmap(adata,key):
    try:
        adata.obsm[key]
    except KeyError:
        key = None
    return key

def check_UMAP(adata,key):
    try:
        adata.obsm[key]
    except KeyError:
        key = None
    return key

def check_data(adata,use_user_data = False,cluster_key = None,neighbors_connectivities_key = None ,neighbors_distance_key = None, PCA_key = None, UMAP_key = None, diffmap_key = None):
    available_data = {
        "neighbors": (neighbors_connectivities_key,neighbors_distance_key),
        "clusters": cluster_key,
        "PCA": PCA_key,
        "diffmap": diffmap_key,
        "UMAP": UMAP_key
        }
    
    #checking if data is incomplete and replacing it with a more appropriate none value
    if (available_data["neighbors"][0] is None or available_data["neighbors"][1] is None):
        available_data["neighbors"] = None
    
    if(use_user_data):
        local_func = locals()
    
        #if None is assigned to a key, then assume no user provided data for that
        #if data is not there, replaces key with none and will not use that data
        for data_type,key in available_data.items():
            if key is not None:
                available_data[key] = local_func[f"check_{data_type}"](adata,key)
                
    return available_data