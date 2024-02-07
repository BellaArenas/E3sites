import os, argparse, glob
import numpy as np
import pandas as pd

def summaryKnownLigand(ligand_text, pdb_chains_order, top=3):
    if ligand_text == "":
        return None
    pdb_chains = [x.split(":")[0] for x in ligand_text.split("|")]
    for x in pdb_chains:
        if not x in pdb_chains_order:
            pdb_chains_order.append(x)
    pdb_chains = sorted(pdb_chains, key=lambda x: pdb_chains_order.index(x))
    pdb_chains = list(set([x.split("_")[0] for x in pdb_chains]))
    pdb_chains_top = pdb_chains[:top]
    n = len(pdb_chains)
    
    return f"{n} chains from {','.join(pdb_chains_top)} ..."

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--uniprot', required=True)
    parser.add_argument('--savail', required=True)
    parser.add_argument('--aro', required=True)
    parser.add_argument('--sm', required=True)
    parser.add_argument('--dom', required=True)
    parser.add_argument('--domdef', required=True)
    parser.add_argument('--geo', required=True)
    parser.add_argument('--md_attempt', required=True)
    parser.add_argument('--pdb_attempt', required=True)
    args = parser.parse_args()
    
    # read inputs
    df_uids = pd.read_csv(args.uniprot, sep='\t', comment='#')
    for s in ['Uniprot', 'Symbol', 'Ubihub score']:
        assert s in df_uids.columns
    dict_uid_2_symbol = {row['Uniprot']:row['Symbol'] for _, row in df_uids.iterrows()}
    
    df_savail = pd.read_csv(args.savail, sep='\t')
    df_savail = df_savail[df_savail['Experiment'].isin(['diffraction', 'EM']) & (df_savail['Bioassembly ID'] ==1)]
    high_resolu = df_savail[df_savail['Resolution'] < 3]['PDB_CHAIN']
    
    df_aro = pd.read_csv(args.aro, sep='\t')
    df_aro.loc[df_aro['Source DB']=='PDB', 'Model ID'] = df_aro[df_aro['Source DB']=='PDB']['Model ID'].apply(lambda x:x.split('_')[0].lower() +'_'+ x.split('_')[1])
    
    
    cur, count = '', 0
    aro_indices = []
    for i, row in df_aro.iterrows():
        if row['Model ID'] != cur:
            count = 1
            cur = row['Model ID']
        else:
            count += 1
        aro_indices.append(count)
        
    df_aro['Hotspot Index'] = np.array(aro_indices)
    
    df_sm = pd.read_csv(args.sm, sep='\t')
    df_dom = pd.read_csv(args.dom, sep='\t')
    df_domdef = pd.read_csv(args.domdef, sep='\t')
    
    good_dom = df_domdef[df_domdef['type']=='recetpr']['database_ID'].tolist()
    bad_dom = df_domdef[df_domdef['type']=='adaptor']['database_ID'].tolist()
    
    # assign tier1, tier2 to df_geo
    df_geo = pd.read_csv(args.geo, sep='\t')
    df_geo['Domain_flag'] = None
    df_geo.loc[df_geo['InterPro_Accession'].isin(bad_dom), 'Domain_flag'] = 'Bad'
    df_geo.loc[df_geo['InterPro_Accession'].isin(good_dom), 'Domain_flag'] = 'Good'
    
    df_geo1 = df_geo[(df_geo['MinMedianDist_Arocage'] < 5.5) & 
                     (df_geo['MinDist_Arocage_perRes_first3_variance'] < 0.2) &
                       (df_geo['MinMedianDist_Masif_0.6up'] < 5.5) & 
                       (df_geo['Domain_flag'] != 'Bad')]
    df_geo2 = df_geo[(df_geo['MinMedianDist_Masif_0.6up'] < 5.5) & 
                       (df_geo['Domain_flag'] != 'Bad')]
    df_geo_1_1 = df_geo[(df_geo['MinDist_Arocage'] < 3.0) &
                        (df_geo['MinDist_Arocage_perRes_first3_variance'] < 0.2) & 
                       (df_geo['Domain_flag'] != 'Bad')]
    
    # assign aro, sitemap tables with tier

    site_aro_t2 =  np.array(df_geo2[df_geo2['SiteType']=='AroCage']['Model ID'] + '_' + df_geo2[df_geo2['SiteType']=='AroCage']['FeatureIndex'].astype(str))
    
    site_aro_near_sitemap = df_geo_1_1[df_geo_1_1['SiteType']=='SiteMap']['Model ID'] + '_' + df_geo_1_1[df_geo_1_1['SiteType']=='SiteMap']['MinDist_Arocage_index'].astype(int).astype(str)
    
    site_aro_t1 = np.intersect1d(site_aro_t2, site_aro_near_sitemap)
    
    df_aro_tier = df_aro.copy()
    df_aro_tier['Site ID'] = np.array(df_aro_tier['Model ID'] + '_' + df_aro_tier['Hotspot Index'].astype(str))
    df_aro_tier['Tier'] = None
    df_aro_tier.loc[df_aro_tier['Site ID'].isin(site_aro_t1), 'Tier'] = 1
    
    df_aro_tier.to_csv('arocage_indexed_Tier.tsv', sep='\t', index=False)
    
    
    site_sm_t1 =  np.array(df_geo1[df_geo1['SiteType']=='SiteMap']['Model ID'] + '_' + df_geo1[df_geo1['SiteType']=='SiteMap']['FeatureIndex'].astype(str))
    site_sm_t2 =  np.array(df_geo2[df_geo2['SiteType']=='SiteMap']['Model ID'] + '_' + df_geo2[df_geo2['SiteType']=='SiteMap']['FeatureIndex'].astype(str))
    # print(len(site_sm_t2))
    site_sm_t2 = np.setdiff1d(site_sm_t2, site_sm_t1)
    # print(len(site_sm_t2))
    
    df_sm_tier = df_sm.copy()
    df_sm_tier['Site ID'] = np.array(df_sm_tier['Model ID'] + '_' + df_sm_tier['Hotspot Index'].astype(str))
    df_sm_tier['Tier'] = None
    df_sm_tier.loc[df_sm_tier['Site ID'].isin(site_sm_t1), 'Tier'] = 1
    df_sm_tier.loc[df_sm_tier['Site ID'].isin(site_sm_t2), 'Tier'] = 2
    
    # also check if hotspot is connected to a bona fide binding site
    df_pdb_attempted = pd.read_csv(args.pdb_attempt, sep='\t')
    df_pdb_attempted["site_group"] = df_pdb_attempted["Uniprot"] + ";" + df_pdb_attempted["AF_hotspot_id"]
    df_sm_tier["Known ligand"] = ""
    
    # auxiliary: order PDB chains by number of sites
    pdb_chains_order = df_sm_tier[df_sm_tier["Source DB"]=="PDB"]["Model ID"].value_counts().index.tolist()
    
    for gr in df_pdb_attempted["site_group"].unique():
        df_tmp = df_pdb_attempted[df_pdb_attempted["site_group"]==gr]
        df_tmp = df_tmp[df_tmp["liganded"].notnull()]
        if not df_tmp.shape[0]:
            continue
        else:
            gr_uniprot, gr_hotspot_id = gr.split(";")
            all_ligs = df_tmp.apply(lambda row: row["PDB_CHAIN"] + ": " + row["liganded"], axis=1)
            df_sm_tier.loc[(df_sm_tier["Uniprot"]==gr_uniprot) & (df_sm_tier["Hotspot"]==gr_hotspot_id), "Known ligand"] = "|".join(all_ligs)
    
    # write a ligand summary
    df_sm_tier["Liganded (related structures)"] = df_sm_tier.apply(lambda row: summaryKnownLigand(row["Known ligand"], pdb_chains_order), axis=1)
    df_sm_tier["Liganded (this structure)"] = df_sm_tier.apply(lambda row: (row["Model ID"] +':') in row["Known ligand"], axis=1) # this couldn't be true for all AF models
    
    # sort this
    df_sm_tier.sort_values(["Uniprot", "Model ID", "Hotspot"], inplace=True)
    df_sm_tier.to_csv('compchem_hotspots_indexed_Tier.tsv', sep='\t', index=False)
    
    
    # also create a table which concatenate all features (arocage + compchem + domains)
    df_aro_tier['Feature'] = 'Arocage'
    df_sm_tier['Feature'] = 'SiteMap'
    df_dom['Feature'] = 'Domain'
    
    df_aro_tier.rename(columns = {"Auth residue numbers ordered" : "Author indices",
                                 "Uniprot residue numbers ordered" : "Uniprot indices"},
                       inplace=True)
    df_dom.rename(columns = {"name" : "Domain name",
                            "Annotation start/end in structure (PDB index)" : "Author indices",
                            "Annotation start/end in structure (Uniprot index)" : "Uniprot indices"},
                 inplace=True)
    df_dom.sort_values('InterPro acc', inplace=True)
    df_dom['Hotspot Index'] = None
    
    df_feature = pd.concat([df_sm_tier, df_aro_tier, df_dom])
    
    feature_cols = [
      'Model ID', 'Feature', 'Tier', 'Author indices', 'Uniprot indices', 
      'Domain name', 'InterPro acc', 
      'Known ligand', 'Hotspot Index', 'Hotspot', "Liganded (related structures)", "Liganded (this structure)",
      'SiteScore', 'Dscore', 'volume', 'size']
    df_feature = df_feature[feature_cols]
    
    
    df_feature.to_csv('e3site_features.tsv', sep='\t', index=False)
    
    # make structure tables
    
    records_struct = []
    for u in dict_uid_2_symbol.keys():
        models_pdb = sorted(df_savail[df_savail['Uniprot']==u]['PDB_CHAIN'])
        models_af = sorted(np.unique(df_dom[(df_dom['Uniprot']==u) & (df_dom['Model ID'].str.startswith('AF_'))]['Model ID']))
        if len(models_af) == 0:
            models_af = [f'AF_{u}_F1']
        models = models_af + models_pdb
        source_db = ['AF' for m in models_af] + ['PDB' for m in models_pdb]
        
        for i in range(len(source_db)):
            records_struct.append((models[i], u, dict_uid_2_symbol[u], source_db[i]))
    
    df_struct = pd.DataFrame.from_records(records_struct,
                                         columns=['Model', 'Uniprot', 'Symbol', 'Source DB'])
    
        
    ## count number of each feature type; at this moment, there is no way to distinguish zero or NA for SiteMap
    df_struct['No. aromatic cages'] = df_struct['Model'].apply(lambda x: np.sum(df_aro['Model ID']==x) )
    df_struct['No. SiteMap sites'] = df_struct['Model'].apply(lambda x: np.sum(df_sm['Model ID']==x) )
    df_struct['No. T1 sites'] = df_struct['Model'].apply(lambda x: 
                                                         np.sum(df_aro_tier[df_aro_tier['Tier'] == 1]['Model ID']==x)
                                                        + np.sum(df_sm_tier[df_sm_tier['Tier'] == 1]['Model ID']==x)) #TODO
    df_struct['No. T1, T2 sites'] = df_struct['Model'].apply(lambda x: 
                                                             np.sum(df_geo2['Model ID']==x) )
    
    # uniprotIds_failed = [l.strip().split('_')[1] for l in open(args.md_failed).readlines()]
    uniprotIds_attempted = [l.strip().split('_')[1] for l in open(args.md_attempt).readlines()]
    
    
    
    # df_struct.loc[ (df_struct['No. SiteMap sites']==0) & 
    #               df_struct['Uniprot'].isin(uniprotIds_failed) & 
    #               (~df_struct['Uniprot'].isin(df_pdb_attempted['Uniprot'])),
    #               'No. SiteMap sites'] = 'No data'
    df_struct.loc[ (df_struct['No. SiteMap sites']==0) & (~df_struct['Uniprot'].isin(uniprotIds_attempted)),
                 'No. SiteMap sites'] = 'No data'

    # df_struct.loc[ (df_struct['No. aromatic cages']==0) & df_struct['Uniprot'].isin(uniprotIds_failed), 
    #               'No. aromatic cages'] = 'No data'
    # df_struct.loc[ (df_struct['No. aromatic cages']==0) & (~df_struct['Uniprot'].isin(uniprotIds_attempted)),
    #              'No. aromatic cages'] = 'No data'
    # df_struct.loc[(df_struct['No. aromatic cages']==0) & (df_struct['Source DB']!='AF') & (df_struct['Model'].isin(high_resolu)==False), 'No. aromatic cages'] = 'No data'
    
    df_struct.loc[ (~df_struct['Model'].isin(df_pdb_attempted['PDB_CHAIN'])) & (df_struct['Source DB'] == 'PDB'), 'No. SiteMap sites'] = 'No data'
    
    df_struct.loc[df_struct['No. SiteMap sites'] == 'No data', 'No. aromatic cages'] = 'No data'

    df_struct.sort_values(['No. T1 sites', 'No. T1, T2 sites', 'No. SiteMap sites'], 
                          ascending=[False, False, False], inplace=True)
    df_struct = df_struct[(df_struct['No. SiteMap sites'] != "No data") ]
    # uniprotIds_missing = np.unique(df_struct.loc[df_struct['No. SiteMap sites'] == "No data", 'Uniprot'])

    df_struct.reset_index(inplace=True, drop=True)
    df_struct.to_csv('e3site_structures.tsv', sep='\t', index=False)
    
    
    # make gene tables
    df_gene = df_uids.copy()
    df_gene['Best site tier'] = '3'
    df_gene['Has T1 sites'] = df_gene['Uniprot'].apply(lambda x: df_struct[df_struct['Uniprot']==x]['No. T1 sites'].sum()>0)
    df_gene['Has T2 sites'] = df_gene['Uniprot'].apply(lambda x: df_struct[df_struct['Uniprot']==x]['No. T1, T2 sites'].sum()>0)
    df_gene['No. structures'] = df_gene['Uniprot'].apply(lambda x: df_struct[df_struct['Uniprot']==x].shape[0])
    df_gene.loc[df_gene['Has T2 sites'], 'Best site tier'] = '2'
    df_gene.loc[df_gene['Has T1 sites'], 'Best site tier'] = '1'
    
    # if genes have sitemap missing data, add a star
    
    # df_gene.loc[df_gene['Uniprot'].isin(uniprotIds_missing), 'Best site tier'] += '*'

    df_gene['showcase'] = (df_gene['Symbol'] == 'CRBN')
    
    df_gene.sort_values(['showcase', 'Best site tier', 'Ubihub score', 'No. structures'], ascending=[False, True, False, False], inplace=True)
    df_gene.reset_index(inplace=True, drop=True)
    df_gene.drop(['showcase', 'Has T1 sites', 'Has T2 sites'], axis=1, inplace=True)
    df_gene.to_csv('e3site_genes.tsv', sep='\t', index=False)
    
    
