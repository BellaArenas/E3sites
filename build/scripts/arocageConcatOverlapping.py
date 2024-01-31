import os, sys, glob, argparse, itertools, functools
import pandas as pd
import numpy as np
import networkx as nx

def residue_pdb2uniprot(model, resnums, source):
    # source can be 'RES' (rcsb) or 'PDB'(author)
    # here different choice of source should only affect resnums, because in SIFT, all chain ids are labeled by Auth
        
    assert source in ['RES', 'PDB']
    resnums = [int(x) for x in resnums.split(',')]
    
    if model.startswith('AF_'):
        fnum = int(model.split('_')[-1][1:])
        resnums = [x + 200 * (fnum-1) for x in resnums]
        uniprot_resnum = ','.join([str(x) for x in sorted(resnums)])
        return uniprot_resnum
    
    pdb, chain = model.split('_')
    if not (pdb, chain) in df_pdb2uniprot.index:
        return None
    
    df = df_pdb2uniprot.loc[(pdb, chain) , :]
    uniprot_resnum = []
    # print(df_sub)
    
    for i in range(len(resnums)):
        num = resnums[i]
        if source == 'RES':
            row = df.loc[(df['RES_BEG'] <= num) & (df['RES_END'] >=num), :]
            if row.shape[0] == 0:
                uniprot_resnum.append(None) # something is wrong
            else:
                row = row.iloc[0, :]
                uniprot_resnum.append((num - row['RES_BEG']) + row['SP_BEG'])
        else:
            try:
                row = df.loc[(df['PDB_BEG'].astype(int) <= num) & (df['PDB_END'].astype(int) >= num), :]
                row = row.iloc[0, :]
                uniprot_resnum.append((num - int(row['PDB_BEG'])) + row['SP_BEG'])
            except:
                uniprot_resnum.append(None)
        
    # uniprot_resnum.sort()
    uniprot_resnum = [n for n in uniprot_resnum if n != None]
 
    uniprot_resnum = ','.join([str(x) for x in sorted(uniprot_resnum)])
    return uniprot_resnum


if __name__ == "__main__":
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--df', required=True) # a model ID
    parser.add_argument('--uniprot')
    parser.add_argument('--sift_table', default='/home/fzheng/work/PDB/external/SIFTS/uniprot_segments_observed.csv')
    args = parser.parse_args()
    
    df = pd.read_csv(args.df, sep='\t')
    if args.uniprot != None:
        df = df[df['Uniprot'] == args.uniprot]
        
    df = df[df['Cavity blocked'].isnull()]
    if df.shape[0] == 0:
        exit(0)
    
    df.reset_index(inplace=True, drop=True)

    model_counts = df['Model ID'].value_counts()
    models_with_multihits = model_counts[model_counts>1].index.tolist()

    edge_list = []
    for m in models_with_multihits:
        df_sub = df[df['Model ID'] == m]
        for i, j in itertools.combinations(df_sub.index.tolist(), 2):
            res_i = df_sub.loc[i, 'Auth residue numbers ordered'].split(',')
            res_j = df_sub.loc[j, 'Auth residue numbers ordered'].split(',')
            if np.intersect1d(res_i, res_j).size > 1:
                # print(res_i, res_j)
                edge_list.append((i, j))
    net = nx.from_edgelist(edge_list)
    conncomp = list(nx.connected_components(net))
    # conncomp = list(nx.find_cliques(net))
    
    ## write to a new data frame
    records = []
    
    for cc in conncomp:
        df_sub = df.loc[sorted(cc), ]
        # print(df_sub)
        auth_res = sorted(functools.reduce(set.union, [set(map(int, x.split(','))) 
                                            for x in df_sub['Auth residue numbers ordered'].tolist()]))
        # uniprot_res = sorted(functools.reduce(set.union, [set(map(int, x.split(','))) 
        #                                     for x in df_sub['Uniprot residue numbers ordered'].tolist()]))
        auth_res = ','.join([str(x) for x in auth_res])
        # uniprot_res = ','.join([str(x) for x in uniprot_res])

        record = (df_sub['Model ID'].tolist()[0], df_sub['Gene name'].tolist()[0],
                 df_sub['Uniprot'].tolist()[0], df_sub['Source DB'].tolist()[0],
                 auth_res)
        records.append(record)

    df_merged = pd.DataFrame.from_records(records,
                                     columns = ['Model ID', 'Gene name', 'Uniprot', 'Source DB',
                                               'Auth residue numbers ordered'])
    
    single_idx = np.setdiff1d(df.index.tolist(), list(net.nodes))
    df_single = df.loc[single_idx, df_merged.columns]

    df_combine = pd.concat([df_merged, df_single], ignore_index=True)
    # add uniprot residue numbers
    df_pdb2uniprot = pd.read_csv(args.sift_table, comment='#', index_col=['PDB', 'CHAIN'])

    df_combine['Uniprot residue numbers ordered'] = df_combine.apply(lambda row: residue_pdb2uniprot(row['Model ID'], row['Auth residue numbers ordered'], 'PDB'), axis=1)
    df_combine = df_combine[df_combine['Uniprot residue numbers ordered'].notnull()]
    
    
    df_combine.sort_values(['Gene name', 'Model ID', 'Source DB', 'Uniprot residue numbers ordered'],
                           ascending=[True, True, False, True], inplace=True)
    
    
    df_combine.to_csv('arocageProcessedFinal.tsv', sep='\t', index=False)