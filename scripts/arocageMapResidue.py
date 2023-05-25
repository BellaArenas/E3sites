import os, sys, glob, argparse, re
import pandas as pd
import numpy as np

def label_to_auth(pdb, cids, resnums):
    
    cids = cids.split(',')
    resnums = resnums.split(',')
    auth_cids, auth_resnums = [], []
    
    if pdb.startswith('AF_'):
        return cids[0], ','.join(map(str, sorted(resnums)))
    
    try:
        for i in range(len(resnums)):
            key = cids[i] + ',' + resnums[i]
            value = dict_map[pdb][key]
            value = value.split(',') # will omit residues with insertion code, probably better for downstream
            auth_cids.append(value[0])
            auth_resnums.append(int(value[1]))
        assert len(set(auth_cids)) == 1
        
    except:
        # print(pdb, key)
        return None, None
    
    return auth_cids[0], ','.join(map(str, sorted(auth_resnums)))


def map2uniprot(row):
    model = row['Model ID']
    if model.startswith('AF_'):
        genename = None
        uniprot = model.split('_')[1]
        if uniprot in dic_uniprot2genename:
            genename = dic_uniprot2genename[uniprot]
        return uniprot, genename
    else:
        outstr_uniprot, outstr_genename = None, None
        if model in all_uniprots:
            outstr_uniprot = all_uniprots[model]
            if outstr_uniprot == '':
                outstr_uniprot = None
        if model in all_genenames:
            outstr_genename = all_genenames[model]
            if outstr_genename == '':
                outstr_genename = None
        return outstr_uniprot, outstr_genename


if __name__ == "__main__":
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--df', required=True) # a model ID
    parser.add_argument('--path_cif', default="/home/fzheng/work/PDB/processed/mmCIF_derived")
    parser.add_argument('--sift_table', default="/home/fzheng/work/PDB/external/SIFTS/uniprot_segments_observed.csv")
    parser.add_argument('--uniprot_table', default="/home/fzheng/work/PDB/external/UniProt/uniprot-human-reviewed-sequence.tsv")
    args = parser.parse_args()
    
    df = pd.read_csv(args.df, sep='\t')
    # if args.uniprot != None:
    #     df = df[df['Uniprot'].str.contains(args.uniprot)]
    
    df['Source DB'] = 'PDB'
    df.loc[df['PDB'].str.startswith('AF_'), 'Source DB'] = 'AF'
    df.loc[df['Source DB']=='PDB', 'PDB ID'] = df[df['Source DB']=='PDB']['PDB'].apply(lambda x:x.split('-')[0].lower())
    df.loc[df['Source DB']=='AF', 'PDB ID'] = df[df['Source DB']=='AF']['PDB'].apply(lambda x:x.replace('AF_AF', 'AF_').replace(re.search('F\d+-deposited', x).group(0), '_'+ re.search('F\d+-deposited', x).group(0).replace('-deposited', '')) )
    
    df['_bioassembly'] = 1
    
    df.loc[df['Source DB'] == 'PDB', '_bioassembly'] = df[df['Source DB'] == 'PDB']['PDB'].apply(lambda x:int(x.split('-')[1])) # keep only the 1st bioassembly
    df = df[df['_bioassembly'] == 1]
    
    df['_numchain'] = df['Chain IDs'].apply(lambda x:len(set(x.split(','))))
    df = df[df['_numchain']==1]
    df['Chain'] = df['Chain IDs'].apply(lambda x:x.split(',')[0])
    
    
    df['Residue numbers ordered'] = df['Residue numbers'].apply(lambda x: 
                                                                ','.join(list(map(str, sorted([int(y) for y in x.split(',')]))))
                                                                      ) # order residues
    df.sort_values('RMSD', inplace=True)
    df['PDB_Residue'] = df.apply(lambda row: f'{row["PDB ID"]} {row["Chain"]} {row["Residue numbers ordered"]}', axis=1)
    df.drop_duplicates('PDB_Residue', inplace=True)
    df.reset_index(inplace=True, drop=True)
    print('{} unique hits from motif search'.format(df.shape[0]))
    
    # map RCSB residue numbers to Author residue numbers. Info can be found in mmCIF files
    all_pdbs = [x.lower() for x in df['PDB ID'].unique() if not x.startswith('AF_')]
    all_pdbs.sort()
    dict_map = {}
    for x in all_pdbs:
        f_map = f'{args.path_cif}/{x[1:3]}/{x}.seq_id_map.tsv'
        if os.path.isfile(f_map):
            df_tmp = pd.read_csv(f_map, sep='\t', index_col=0)
            dict_map[x] = { f'{row["_atom_site.label_asym_id"]},{row["_atom_site.label_seq_id"]}' : f'{row["_atom_site.auth_asym_id"]},{row["_atom_site.auth_seq_id"]}' for _, row in df_tmp.iterrows()}
    
    
    maps = df.apply(lambda row:label_to_auth(row['PDB ID'], row['Chain IDs'], row['Residue numbers']), axis=1)
    df['Auth chain'] = np.array([x[0] for x in maps])
    df['Auth residue numbers ordered'] = np.array([x[1] for x in maps])

    df = df[df['Auth chain'].notnull() & df['Auth residue numbers ordered'].notnull()]
    print('{} unique hits successfully mapped to author residue identifiers\n'.format(df.shape[0]))
    
    # build Model ID string. This should be consistent throughout the pipeline
    df['Model ID'] = df['PDB ID']
    df.loc[df['Source DB']=='PDB', 'Model ID'] =  df.loc[df['Source DB']=='PDB', 'PDB ID'] + '_' +  df.loc[df['Source DB']=='PDB', 'Chain']
    
    # add gene names, uniprot; some hits will be further removed, as they share PDB entries with E3 but the chains are actually from other proteins
    df_pdb2uniprot = pd.read_csv(args.sift_table, comment='#', index_col=['PDB', 'CHAIN'])
    df_uniprot_hs = pd.read_csv(args.uniprot_table, sep='\t')
    dic_uniprot2genename = {row['Entry']:row['Gene Names (primary)'] for _, row in df_uniprot_hs.iterrows()}
    
    all_uniprots = {}
    all_genenames = {}
    
    for pdb_c in df.loc[df['Source DB'] == 'PDB', 'Model ID'].unique():
        pdb = pdb_c.split('_')[0].lower()
        c = pdb_c.split('_')[1]
        if (pdb, c) in df_pdb2uniprot.index:
            tmp = df_pdb2uniprot.loc[(pdb, c), :]
            all_uniprots[pdb_c] = sorted(list(set(tmp['SP_PRIMARY'].tolist())))
            all_uniprots[pdb_c] = [x for x in all_uniprots[pdb_c] if x in dic_uniprot2genename] # still possible to get multiple, this line will also select for human
            all_genenames[pdb_c] = [dic_uniprot2genename[x] for x in all_uniprots[pdb_c]]
            all_uniprots[pdb_c] = ','.join(all_uniprots[pdb_c])
            all_genenames[pdb_c] = ','.join(all_genenames[pdb_c])
     
    maps = df.apply(lambda row: map2uniprot(row), axis=1)
    df['Uniprot'] = np.array([m[0] for m in maps]) # still there can be ambiguous mapping
    df['Gene name'] = np.array([m[1] for m in maps])
    df = df[df['Uniprot'].notnull() & df['Gene name'].notnull()]
    df = df[df['Uniprot'].str.contains(',') == False] # remove ambiguous mapping
    
    print('{} hits were successfully mapped to human genes'.format(df.shape[0]))
    # save files, this is what needed by database
    df.to_csv('arocageProcessed_map.tsv', sep='\t', index=False)