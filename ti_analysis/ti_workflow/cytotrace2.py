# -*- coding: utf-8 -*-
from ti_analysis.ti_workflow.review_markdown import create_report
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from cytotrace2_py.cytotrace2_py import cytotrace2
from os import listdir,getcwd


def run_cytotrace(adata,input_file = "CT2_input.txt"):
    current_dir = getcwd()
    sp = "human"
    
    
    if input_file not in listdir():
        print(f"{input_file} not found in {current_dir} exiting...")
        exit()
    
    cytotrace2(input_file,species = sp)
    
    #thresholds for differntiation states
    differentiated = 1/6
    unipotent = 2/6
    oligopotent = 3/6
    multipotent = 4/6
    pluripotent = 5/6
    totipotent = 1
    
    results_path = getcwd()+"/cytotrace2_results/cytotrace2_results.txt"
    CT2_results = pd.read_csv(results_path,sep="\t",index_col=0)
    
    CT2_results.reindex(adata.obs.index)

    #move data from CT2_results into adata for ease of access
    adata.obs['CytoTRACE2_Score'] = CT2_results.CytoTRACE2_Score
    adata.obs['CytoTRACE2_Potency'] = CT2_results.CytoTRACE2_Potency
    adata.obs['CytoTRACE2_Relative'] = CT2_results.CytoTRACE2_Relative
    adata.obs['preKNN_CytoTRACE2_Score'] = CT2_results.preKNN_CytoTRACE2_Score
    adata.obs['preKNN_CytoTRACE2_Potency'] = CT2_results.preKNN_CytoTRACE2_Potency
    
    #groups cyto score by seurat_cluster and determines mean realative cyto_score for each cluster
    #then sorts by minimum mean relative cyto score to determine which cluster best represent an initial population relative to all other clusters
    cyto_data = pd.concat([adata.obs['seurat_clusters'],CT2_results['CytoTRACE2_Relative']], axis = 1)
    mean_ct_score = cyto_data.groupby('seurat_clusters').mean()
    mean_ct_score = mean_ct_score.sort_values(by="CytoTRACE2_Relative")

    #write ct table as markdown file for records:
    ct_score_md = mean_ct_score.to_markdown()
    
    #initial_cluster determined using the cytotrace
    cyto_initial_cluster = mean_ct_score.idxmin()[0]
    adata.uns['cyto_initial_cluster'] = cyto_initial_cluster
    
    for i in range(pd.Series.nunique(adata.obs['seurat_clusters'])):
        cyto_data.loc[cyto_data.seurat_clusters == str(i),'mean_ct_score'] = mean_ct_score.iloc[i,0]
    
    adata.obs['mean_ct_relative'] = cyto_data.mean_ct_score

    #root cell of the cytotrace start point
    root_cell_cyto = cyto_data[cyto_data['seurat_clusters'] == cyto_initial_cluster].CytoTRACE2_Relative.idxmin()
    
    #assigns root cell to the adata object for when we are following cytotrace score
    adata.uns['iroot_cyto'] = cyto_data.index.get_loc(root_cell_cyto)
    
    create_report(ct_score_md, cyto_initial_cluster)
    
    differentiation = [differentiated,unipotent,oligopotent,multipotent,pluripotent,totipotent]
    diff_names = ['Differentiated','Unipotent','Oligopotent','Multipotent','Pluripotent','Totipotent']
    
    plt.clf()
    #scatterplot of CytoTRACE2_score sorted by their values
    y = np.array(adata.obs['CytoTRACE2_Score'].sort_values().to_list())
    x = np.arange(0,len(y))

    plt.scatter(x= x,y = y, s=0.10)
    plt.xlabel("Cells Sorted by Potency")
    plt.ylabel("CytoTRACE2_Score")

    for diff,diff_name in zip(differentiation,diff_names):
        plt.axhline(y=diff,color='r',linestyle='dashed')
        plt.text(0.5,diff-0.07,diff_name)
        
    plt.savefig("figures/CytoTRACE2_Score_Scatter.png")
    plt.show()

    #box and whisker plots of the differentiation states

    #oranize data based on it's type
    cyto_data = pd.concat([adata.obs['CytoTRACE2_Score'],adata.obs['CytoTRACE2_Potency']], axis = 1)

    #gest list of all stem cell types in sample
    found_types = cyto_data.CytoTRACE2_Potency.unique()

    #goes through each type in order and see if there is any

    data_stem = []
    data_names = []

    for stem in diff_names:

        #iterates if type not in dataset
        if stem not in found_types:
            continue

        #pull out relevent data into a list
        data = cyto_data[cyto_data['CytoTRACE2_Potency']==stem].CytoTRACE2_Score.to_list()

        #add data to lists
        data_stem.append(data)
        data_names.append(stem)

    #create box-plot
    plt.boxplot(x = data_stem)
    locs, labels = plt.xticks()
    plt.xticks(ticks=locs,labels=data_names,fontsize = 8)
    plt.xlabel("Differentiation State")
    plt.ylabel("CytoTRACE2 Score")
    plt.savefig("figures/CytoTRACE2_Score_boxplot.png")
    plt.show()
    
    return adata

    
    
