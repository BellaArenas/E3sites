#!/usr/bin/python3

import os, sys, glob, argparse
import numpy as np
import pandas as pd

from prody import *
from scipy.spatial.distance import cdist


if __name__ == '__main__':
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--model', required=True) # a model ID
    parser.add_argument('--table', required=True, help='this is a summary table from Sitemap')
    parser.add_argument('--struct', nargs ='+') # both masif and volpts
    args = parser.parse_args()
    model = args.model
    
    df_desc = pd.read_csv(args.table, sep='\t')
    df_desc = df_desc[df_desc['SiteScore'].notnull()]
    df_desc_sub = df_desc[df_desc['Model ID'] == model]
    assert 'Hotspot' in df_desc.columns
    
#     src_pdb = [f for f in args.struct if not f.endswith('volpts.pdb')]
#     assert len(src_pdb) == 1
#     src_pdb = src_pdb[0]
    
    src_db = 'PDB'
    if model.startswith('AF'):
        src_db = 'AF'
    
    records = []
    for f in args.struct:
        if not os.path.basename(f).startswith(model):
            continue
        if f.endswith('add_masif.pdb'):
            src_pdb = f
        else:
            hotspot_id = os.path.basename(f).split('.')[1].replace('_volpts', '')
        
            records.append((model, src_db, hotspot_id, f))
    
    if len(records) == 0: # no site found
        os.system(f'cp {f} {model}.src_volpts_masif.pdb')# still create a structure        
        os.system(f'touch {model}.site_reindexed.tsv')
        exit(0)
    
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
    
    outpdb = f'{model}.src_volpts_masif.pdb'
    writePDB(outpdb, combined, hybrid36=True)
    
