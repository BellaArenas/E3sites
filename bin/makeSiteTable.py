#!/usr/bin/python3

import argparse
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
    parser.add_argument('--sm', required=True)
    parser.add_argument('--geo', required=True)
    parser.add_argument('--domdef', required=True)
    parser.add_argument('--pdb_attempt', required=True)
    parser.add_argument('--pesto_dynamic')
    parser.add_argument('--mxmd_score')
    args = parser.parse_args()
    
    ### read inputs ###

    df_uids = pd.read_csv(args.uniprot, sep='\t', comment='#')
    for s in ['Uniprot', 'Symbol', 'Ubihub score']:
        assert s in df_uids.columns
    dict_uid_2_symbol = {row['Uniprot']:row['Symbol'] for _, row in df_uids.iterrows()}
    
    df_savail = pd.read_csv(args.savail, sep='\t')
    df_savail = df_savail[df_savail['Experiment'].isin(['diffraction', 'EM']) & (df_savail['Bioassembly ID'] ==1)]
    # high_resolu = df_savail[df_savail['Resolution'] < 3]['PDB_CHAIN']
    
    df_sm = pd.read_csv(args.sm, sep='\t')
    df_sm['Site ID'] = np.array(df_sm['Model ID'] + '_' + df_sm['Hotspot Index'].astype(str))
    df_sm['Symbol'] = np.array([dict_uid_2_symbol[uid] if uid in dict_uid_2_symbol else None for uid in df_sm['Uniprot'].tolist()])

    df_domdef = pd.read_csv(args.domdef, sep='\t')
    
    good_dom = df_domdef[df_domdef['type']=='recetpr']['database_ID'].tolist()
    bad_dom = df_domdef[df_domdef['type']=='adaptor']['database_ID'].tolist()
    
    df_geo = pd.read_csv(args.geo, sep='\t')

    ### add annotations (domain types; masif support); aromatic cage ###

    good_dom = df_domdef[df_domdef['type']=='recetpr']['database_ID'].tolist()
    bad_dom = df_domdef[df_domdef['type']=='adaptor']['database_ID'].tolist()

    df_geo['Domain_flag'] = None
    df_geo.loc[df_geo['InterPro_Accession'].isin(bad_dom), 'Domain_flag'] = 'Bad'
    df_geo.loc[df_geo['InterPro_Accession'].isin(good_dom), 'Domain_flag'] = 'Good'
    site_dom_bad = df_geo[df_geo['Domain_flag'] == 'Bad'].apply(lambda x: x['Model ID'] + '_' + str(x['FeatureIndex']) , axis=1)
    site_dom_good = df_geo[df_geo['Domain_flag'] == 'Good'].apply(lambda x: x['Model ID'] + '_' + str(x['FeatureIndex']) , axis=1)

    df_sm['Domain_flag'] = None
    df_sm.loc[df_sm['Site ID'].isin(site_dom_bad), 'Domain_flag'] = 'Bad'
    df_sm.loc[df_sm['Site ID'].isin(site_dom_good), 'Domain_flag'] = 'Good'
                       
    # masif support
    site_masif_support = df_geo[df_geo['MinMedianDist_Masif_0.6up'] < 5.5].apply(lambda x: x['Model ID'] + '_' + str(x['FeatureIndex']) , axis=1)
    df_sm['Masif support'] = False
    df_sm.loc[df_sm['Site ID'].isin(site_masif_support), 'Masif support'] = True

    # write aromatic cage, pesto score (static)
    for c in ["Has aromatic cage", "Aromatic cage residues", "Pesto PPI score"]:
        df_sm[c] = df_sm.apply(lambda row: df_geo.loc[(df_geo["Model ID"] == row["Model ID"]) & (df_geo["FeatureIndex"] == row["Hotspot Index"]), c].tolist()[0], axis=1)
  

    ### also check if hotspot is connected to a bona fide binding site ###

    df_pdb_attempted = pd.read_csv(args.pdb_attempt, sep='\t')
    df_pdb_attempted["site_group"] = df_pdb_attempted["Uniprot"] + ";" + df_pdb_attempted["AF_hotspot_id"]
    df_sm["Known ligand"] = ""
    
    # auxiliary: order PDB chains by number of sites
    pdb_chains_order = df_sm[df_sm["Source DB"]=="PDB"]["Model ID"].value_counts().index.tolist()
    
    for gr in df_pdb_attempted["site_group"].unique():
        df_tmp = df_pdb_attempted[df_pdb_attempted["site_group"]==gr]
        df_tmp = df_tmp[df_tmp["liganded"].notnull()]
        if not df_tmp.shape[0]:
            continue
        else:
            gr_uniprot, gr_hotspot_id = gr.split(";")
            all_ligs = df_tmp.apply(lambda row: row["PDB_CHAIN"] + ": " + row["liganded"], axis=1)
            df_sm.loc[(df_sm["Uniprot"]==gr_uniprot) & (df_sm["Hotspot"]==gr_hotspot_id), "Known ligand"] = "|".join(all_ligs)
    
    # write a ligand summary
    df_sm["Liganded (related structures)"] = df_sm.apply(lambda row: summaryKnownLigand(row["Known ligand"], pdb_chains_order), axis=1)
    df_sm["Liganded (this structure)"] = df_sm.apply(lambda row: (row["Model ID"] +':') in row["Known ligand"], axis=1) # this couldn't be true for all AF models
    
    ### join with pesto_dynamic and mxmd_score ###
    df_sm['Site ID'] = np.array(df_sm['Uniprot'] + '-' + df_sm['Hotspot'].astype(str))

    if args.pesto_dynamic != None:
        df_pesto_dy = pd.read_csv(args.pesto_dynamic, sep="\t", index_col="unique_id")
        pesto_dict = ( df_pesto_dy['Mean'].to_dict(), df_pesto_dy['Weight'].to_dict(), df_pesto_dy['Explainability'] )
        for i, c in enumerate(['Pesto PPI score (dynamic)', 'Pesto state prob.', 'Pesto explainability']):
            df_sm[c] = np.array([ pesto_dict[i][s] if s in pesto_dict[i] else None for s in df_sm['Site ID'].tolist() ])


    if args.mxmd_score != None:
        df_mxmd = pd.read_csv(args.mxmd_score, sep="\t", index_col="unique_id")
        mxmd_dict = ( df_mxmd['Norm MXMD score'].to_dict(), df_mxmd["MXMD score"].to_dict(), df_mxmd['Volume'].to_dict() )
        for i, c in enumerate(["Norm. MxMD score", "MxMD score", "MxMD volume"]):
            df_sm[c] = np.array([ mxmd_dict[i][s] if s in mxmd_dict[i] else None for s in df_sm['Site ID'].tolist() ])

    # sort this
    df_sm.sort_values(["Uniprot", "Model ID", "Hotspot"], inplace=True)
    df_sm['Source'] = 'PDB'
    df_sm.loc[df_sm['Model ID'].str.startswith('AF'), 'Source'] = 'AF'

    feature_cols = [
      'Model ID', 'Symbol', 'Uniprot', 'Source', # Source indicate AF vs. PDB
      'Hotspot Index', 'Hotspot', # Hotspot index only covers those kept in SiteMap (sorted by volume); hotspot is the unique ID inherited from MxMD
      'Domain_flag',
    #   'Composite score', # Composite score may be hidden in portal
      'Pesto PPI score', 'Pesto PPI score (dynamic)', 'Pesto state prob.', 'Pesto explainability', 'Masif support',
      'Norm. MxMD score', 'MxMD score', "MxMD volume",
      'Has aromatic cage', 'Aromatic cage residues', 
      'Known ligand', "Liganded (related structures)", "Liganded (this structure)",
      'SiteScore', 'Dscore', 'volume', 'size', 
      'exposure', 'enclosure', 'contact', 'phobic', 'philic', 'balance', 'don/acc']
    
    df_sm = df_sm[[c for c in feature_cols if c in df_sm.columns]]
    
    df_sm.to_csv('e3site_features.tsv', sep='\t', index=False)