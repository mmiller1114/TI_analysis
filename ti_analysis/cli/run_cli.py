#usable parameter for cli function
# -s --sample. path to samples to proces
# -f --file. path to csv files with samples to process including params for each sample
# -i --index. rows of the index file to process
# --index_start. start index to process
# --index_end. end index to process (forms union with --index)
# if no index(s). run full file
# sample and file are mutually exclusive params
# any cli params given when using file will override the params on the file
import argparse
import pandas as pd
from os import getcwd
from ti_analysis.cli.main import main

def run(args):
    main(args.sample,
         args.name,
         args.data_type,
         args.output,
         args.min_cells,
         args.min_genes,
         args.user_data,
         args.cluster,
         args.connections,
         args.distances,
         args.pca,
         args.umap,
         args.diffmap,
         args.n_neighbors,
         args.n_pcs,
         args.paga_thr
         )

def batch(args):
    
    batch_samples = pd.read_csv(args.file)
    
    for row,sample  in batch_samples.iterrows():
        sample = sample.dropna()
        sample = sample.to_dict()
        main(**sample)

def cli_main():
    parser = argparse.ArgumentParser(prog="TI_analysis")
    
    subparser = parser.add_subparsers()
    
    run_parser = subparser.add_parser('run',help = "main function for directly running samples")
    run_parser.add_argument('-s','--sample')
    run_parser.add_argument('-n','--name',default="adata")
    run_parser.add_argument('-d','--data_type',default="anndata")
    run_parser.add_argument('-o','--output',default=getcwd()+"/output")
    run_parser.add_argument('--min_cells',default=30)
    run_parser.add_argument('--min_genes',default=500)
    run_parser.add_argument('--user_data',default=False)
    run_parser.add_argument('--paga_thr',default=0.35)
    run_parser.add_argument('--n_neighbors', default=40)
    run_parser.add_argument('--n_pcs', default = None)
    run_parser.add_argument('--cluster', default = None)
    run_parser.add_argument('--pca', default = None)
    run_parser.add_argument('--distances', default = None)
    run_parser.add_argument('--connections', default = None)
    run_parser.add_argument('--umap', default = None)
    run_parser.add_argument('--diffmap', default = None)
    run_parser.set_defaults(func = run)
    
    batch_parser = subparser.add_parser('batch', help = "main function for running samples from a .csv file")
    batch_parser.add_argument('-f','--file')
    batch_parser.set_defaults(func = batch)
    
    args = parser.parse_args()
    
    args.func(args)
    
if __name__ == "__main__":
    cli_main()