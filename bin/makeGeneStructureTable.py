#!/usr/bin/python3

import argparse
import numpy as np
import pandas as pd

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--uniprot', required=True)
    parser.add_argument('--savail', required=True)
    parser.add_argument('--sm', required=True)
    parser.add_argument('--dom', required=True)
    parser.add_argument('--md_attempt', required=True)
    parser.add_argument('--pdb_attempt', required=True)
    args = parser.parse_args()

    ### read inputs ###

    df_uids = pd.read_csv(args.uniprot, sep='\t', comment='#')
    for s in ['Uniprot', 'Symbol', 'Ubihub score']:
        assert s in df_uids.columns
    dict_uid_2_symbol = {row['Uniprot']:row['Symbol'] for _, row in df_uids.iterrows()}

    df_savail = pd.read_csv(args.savail, sep='\t')
    df_savail = df_savail[df_savail['Experiment'].isin(['diffraction', 'EM']) & (df_savail['Bioassembly ID'] ==1)]
    df_sm = pd.read_csv(args.sm, sep='\t')
    df_dom = pd.read_csv(args.dom, sep='\t')
    df_pdb_attempted = pd.read_csv(args.pdb_attempt, sep='\t')

    ### create the dataframe ###

    records_struct = []

    for u in dict_uid_2_symbol.keys():
        models_pdb = sorted(df_savail[df_savail['Uniprot']==u]['PDB_CHAIN'])
        
        # this is for backward compatibility; for long proteins with multiple AF models, the portal knows it exists, but there won't be associated analysis
        models_af = sorted(np.unique(df_dom[(df_dom['Uniprot']==u) & (df_dom['Model ID'].str.startswith('AF_'))]['Model ID'])) 
        
        if len(models_af) == 0:
            models_af = [f'AF_{u}_F1']
        models = models_af + models_pdb
        source_db = ['AF' for m in models_af] + ['PDB' for m in models_pdb]
        
        for i in range(len(source_db)):
            records_struct.append((models[i], u, dict_uid_2_symbol[u], source_db[i]))

    df_struct = pd.DataFrame.from_records(records_struct,
                                            columns=['Model', 'Uniprot', 'Symbol', 'Source DB'])

        
    ## count number of sites; sort models descendingly ## 

    df_struct['No. sites'] = df_struct['Model'].apply(lambda x: np.sum(df_sm['Model ID']==x) )

    uniprotIds_attempted = [l.strip().split('_')[1] for l in open(args.md_attempt).readlines()]

    df_struct.loc[ (df_struct['No. sites']==0) & (~df_struct['Uniprot'].isin(uniprotIds_attempted)),
                    'No. sites'] = 'No data'

    df_struct.loc[ (~df_struct['Model'].isin(df_pdb_attempted['PDB_CHAIN'])) & (df_struct['Source DB'] == 'PDB'), 'No. sites'] = 'No data'

    df_struct.sort_values(['Source DB', 'No. sites', 'Model'], # AF model will be on the top
                            ascending=[True, False, True], inplace=True)
    df_struct = df_struct[(df_struct['No. sites'] != "No data") ]

    df_struct.reset_index(inplace=True, drop=True)
    df_struct.to_csv('e3site_structures.tsv', sep='\t', index=False)

    ### make gene table ###

    df_gene = df_uids.copy()
    df_gene['No. structures'] = df_gene['Uniprot'].apply(lambda x: df_struct[df_struct['Uniprot']==x].shape[0])
    df_gene['No. site groups'] = df_gene['Uniprot'].apply(lambda x: df_sm.loc[df_sm['Uniprot']==x, "Hotspot"].unique().size)

    df_gene['showcase'] = (df_gene['Symbol'].isin(['CRBN', 'DCAF15', 'VHL']))
    
    # create a gene score with the "composite score" in the site table

    df_gene.sort_values(['showcase', 'Ubihub score', 'E3_subfamily', 'Symbol'], ascending=[False, False, True, True], inplace=True)
    df_gene.reset_index(inplace=True, drop=True)
    df_gene.drop(['showcase'], axis=1, inplace=True)
    df_gene.to_csv('e3site_genes.tsv', sep='\t', index=False)