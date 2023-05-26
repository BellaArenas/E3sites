import os, sys, glob, argparse
import numpy as np
import pandas as pd

from prody import *
from scipy.spatial.distance import cdist


if __name__ == '__main__':
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--model', required=True) # a model ID
    parser.add_argument('--table', required=True, help='this is a summary table from Sitemap')
    parser.add_argument('--struct', nargs ='+')
    parser.add_argument('--original', nargs=2, 
                       default=['/home/fzheng/work/PDB/processed/pdb_single_chain', 
                               '/home/fzheng/work/public_data/Alphafold/homo_sapiens_v3/pdb_cif'])
    parser.add_argument('--masif_path', default="/home/fzheng/work/projects/masif")
    args = parser.parse_args()
    model = args.model
    Path_masif = args.masif_path + '/output'
    
    df_desc = pd.read_csv(args.table, sep='\t')
    df_desc = df_desc[df_desc['SiteScore'].notnull()]
    df_desc_sub = df_desc[df_desc['Model ID'] == model]
    assert 'Hotspot' in df_desc.columns
    
#     src_pdb = [f for f in args.struct if not f.endswith('volpts.pdb')]
#     assert len(src_pdb) == 1
#     src_pdb = src_pdb[0]
    
    records = []
    src_db = 'PDB'
    if model.startswith('AF'):
        src_db = 'AF'
        src_pdb = f'{args.original[1]}/{model.replace("_", "-")}-model_v3.pdb'
    else:
        src_pdb = f'{args.original[0]}/{model[1:3]}/{model}.pdb'
    
    for f in args.struct:
        if (not os.path.basename(f).startswith(model)) or (not f.endswith('volpts.pdb')):
            continue
    
        hotspot_id = os.path.basename(f).split('.')[1].replace('_volpts', '')
        
        records.append((model, src_db, hotspot_id, f))
    
    df = pd.DataFrame.from_records(records, columns = ['Model ID', 'Source DB', 'Hotspot', 'File'])
    df = df.merge(df_desc_sub, on='Hotspot', how='outer', suffixes = [None, '_y'])
    df = df[[c for c in df.columns if not c.endswith('_y')]]
    
    df['Keep'] = False
    df['Hotspot Index'] = None

    # remove sites that are redundant:
    # sort by volume
    df.sort_values('volume', ascending=False, inplace=True)
    vols = [parsePDB(x) for x in df['File']]
    keepsite = [True for i in range(len(vols))]
    for i in range(1, len(vols)):
        for j in range(i):
            if not keepsite[j]:
                continue
            dists = cdist(vols[i].getCoords(), vols[j].getCoords())
            if np.percentile(dists.min(axis=1), 0.75) < 2:
                keepsite[i] = False
                break
    df['Keep'] = np.array(keepsite)

    df = df[df['Keep']]
    df.reset_index(drop=True, inplace=True)
    
    
    # create merged structure
    
    # merge without MASIF
    
    df['Hotspot Index'] = np.arange(1, df.shape[0]+1)
    df.to_csv(f'{model}.site_reindexed.tsv', sep='\t', index=False)

    fs = df['File'].tolist()
    sites = [parsePDB(f) for f in fs]
    
    combined = parsePDB(src_pdb)
    
    chids_in_main = np.unique(combined.getChids())
    new_chid = ord('A')
    while chr(new_chid) in chids_in_main:
        new_chid += 1
    new_chid = chr(new_chid)

    
    resnum_start=1
    for i in range(len(sites)):
        sites[i].setNames('H')
        sites[i].setElements('H') # this will suppress auto-looking for bonds, otherwise loading time too much
        sites[i].setChids(new_chid)
        
        # sites[i].setResnums(np.arange(resnum_start, resnum_start+len(sites[i])))
        # resnum_start += len(sites[i])
        
        sites[i].setResnums(resnum_start)
        resnum_start += 1
        combined = combined + sites[i]
    
    outpdb = f'{model}.src_volpts_only.pdb'
    writePDB(outpdb, combined)
    
    # merge with MASIF
    
    if src_db == 'AF':
        uniprot = model.split('_')[1]
        masif_src = glob.glob(f'{Path_masif}/{uniprot}-domain*_A/pointcloud.pdb')
        masif_src.sort()
        if len(masif_src) == 0:
            exit(0)
    else:
        pdb, chain = model.split('_')
        masif_src = [f'{Path_masif}/{pdb}{chain}_{chain}/pointcloud.pdb']
        if not os.path.isfile(masif_src[0]):
            exit(0)
            
    for i in range(len(masif_src)):
        coordPDB = parsePDB(masif_src[i])
        new_chid = chr(ord(new_chid)+1)

        coordPDB.setChids(new_chid)
        coordPDB.setResnums(i+1)
        combined = combined + coordPDB

    outpdb = f'{model}.src_volpts_masif.pdb'
    writePDB(outpdb, combined)
    
