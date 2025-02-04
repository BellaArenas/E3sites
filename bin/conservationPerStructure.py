#!/usr/bin/python3

import os, argparse
import pandas as pd

def residue_uniprot2pdb(model, uniprot_resnums):
    
    out_dict = {}

    if model.startswith('AF_'):
        fnum = int(model.split('_')[-1][1:])
        pdb_resnums = [num - (fnum-1)*200 for num in uniprot_resnums]
        for i, num in enumerate(pdb_resnums):
            out_dict[uniprot_resnums[i]] = num
    else:
        pdb, chain = model.split('_')
        if not (pdb, chain) in df_pdb2uniprot.index:
            return None
        
        df = df_pdb2uniprot.loc[(pdb, chain) , :]
        
        pdb_resnums = []
    
        for num in uniprot_resnums:
            try:
                row = df.loc[(df['SP_BEG'] <= num) & (df['SP_END'].astype(int) >= num), :]
                row = row.iloc[0, :]
                pdb_resnums.append(num - int(row['SP_BEG']) + int(row['PDB_BEG'])) # if PDB_BEG is not a number, will throw an exception
            except:
                pdb_resnums.append(None)
        
        for i, num in enumerate(pdb_resnums):
            if num != None:
                out_dict[uniprot_resnums[i]] = num
    
    return [out_dict[num] for num in uniprot_resnums if num in out_dict.keys()], [i for i, num in enumerate(uniprot_resnums) if num in out_dict.keys()]


if __name__ == "__main__":
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--df', required=True, help="e3site_structures.tsv")
    parser.add_argument('--conservation', required=True)
    parser.add_argument('--sift', default='/home/fzheng/work/PDB/external/SIFTS/uniprot_segments_observed.csv')
    parser.add_argument('--o', default='e3site_conservation.tsv')
    args = parser.parse_args()

    df_model = pd.read_csv(args.df, sep='\t')
    df_pdb2uniprot = pd.read_csv(args.sift, comment='#', index_col=['PDB', 'CHAIN'])
    df_conservation = pd.read_csv(args.conservation, sep='\t')
    
    df_conservation['mutations'].fillna("", inplace=True)
    df_conservation['mutated positions'].fillna("", inplace=True)
    
    records = []
    for _, row in df_conservation.iterrows():
        gene, uniprot_resnums, mutants = row['gene'], row['mutated positions'], row['mutations']
        mutants_split = mutants.split(',')
        df_s = df_model.loc[df_model['Symbol'] == gene, :]
        for _, row2 in df_s.iterrows():
            model = row2['Model']
            # print(gene, model)
            if uniprot_resnums == "":
                records.append([model, gene, row['organism'], "", ""])
            else:
                pdb_resnums, indices = residue_uniprot2pdb(model, [int(x) for x in uniprot_resnums.split(',')])
                # if len(indices) == 0:
                    # continue
                mutated_positions_pdb = ','.join([str(x) for x in pdb_resnums])
                mutants_pdb = ','.join([mutants_split[i] for i in indices])
                records.append([model, gene, row['organism'], mutated_positions_pdb, mutants_pdb])
    
    df_out = pd.DataFrame.from_records(records, columns=['model', 'gene', 'organism', 'mutated positions', 'mutants'])
    df_out.to_csv(args.o, sep='\t', index=False)
            
        
        
