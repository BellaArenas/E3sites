#!/usr/bin/python3
import os, sys, argparse, glob
import pandas as pd

if __name__ == '__main__':
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--uid', required=True) # a model ID
    parser.add_argument('--savail', required=True) # in this file, add domain good/bad
    args = parser.parse_args()

    df_struct_avail = pd.read_csv(args.savail, sep='\t')
    
    # remove short peptides, redundant chains, NMR structures, low resolution structures
    df_struct_avail = df_struct_avail[ (df_struct_avail['Bioassembly ID'] == 1) | (df_struct_avail['Identical bioassembly for this PDB'] == False) ]
    df_struct_avail = df_struct_avail[ df_struct_avail['Gene full length'] * df_struct_avail['% Gene covered'] >= 30 ]
    df_struct_avail = df_struct_avail[ df_struct_avail['Experiment'] != "NMR" ]
    df_struct_avail = df_struct_avail[ df_struct_avail['Resolution'] < 3.5 ]

    df = df_struct_avail[df_struct_avail['Uniprot'] == args.uid]
    
    if df.shape[0] == 0:
        exit()
    
    # save this as a text file 
    with open("pdb_chain.txt", "w") as fh:
        for pdb_c in df['PDB_CHAIN'].tolist():
            fh.write(f"{args.uid},{pdb_c}\n")
        fh.write(f"{args.uid},AF-{args.uid}\n")


