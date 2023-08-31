# use $SCHRODINGER/run {script}.py

import os, sys
import numpy as np
import pandas as pd
import glob
from schrodinger import structure
from schrodinger.structutils import transform

hotspots = glob.glob('*/hotspot*.mae')
hotspots.sort()


records = []


for hotspot in hotspots:
    protein = hotspot.split('/')[-2].replace('_results', '')
    uniprot, dom = protein.split("-")
    model_id = f'AF_{uniprot}_F1'
    hotspot_index = os.path.basename(hotspot).replace('.mae', '').split('_')[1]
    hotspot_id = f'{dom}_{hotspot_index}'

    centroids = []

    with structure.StructureReader(hotspot) as reader:
        for st in reader:
            #print(st.mol_total)
            centroid = transform.get_centroid(st)
            centroids.append(centroid)

    xcrd = str(f'{centroids[0][0]:.3f}')
    ycrd = str(f'{centroids[0][1]:.3f}')
    zcrd = str(f'{centroids[0][2]:.3f}')


    # print(xcrd, ycrd, zcrd)
    volpts_pdb = os.path.dirname(hotspot) + f'/{protein}_hotspot_{hotspot_index}_site_1_volpts.pdb'
    # print(volpts_pdb)

    if os.path.isfile(volpts_pdb):
        logf =  os.path.dirname(hotspot) + f'/{protein}_hotspot_{hotspot_index}.log'
        # print(logf)
        with open(logf) as fh:
            listen = False
            for l in fh:
                if listen:
                    nums = l.strip().split()
                    # print(nums)
                    records.append([model_id, uniprot, 'AF', hotspot_id, xcrd, ycrd, zcrd] + nums)
                    listen=False
                    break
                if l.startswith('SiteScore'):
                    listen=True
    else:
        records.append([model_id, uniprot, 'AF', hotspot_id, xcrd, ycrd, zcrd])
        
df_out = pd.DataFrame.from_records(records, 
                                      columns = ['Model ID', 'Uniprot', 'Source DB', 'Hotspot', 'X', 'Y', 'Z', 'SiteScore', 'size', 'Dscore', 'volume', 'exposure', 'enclosure', 'contact', 'phobic', 'philic', 'balance', 'don/acc', 'refdist', 'refmin', 'refavg', 'sitemin'])
df_out.to_csv('sitemap_hotspots_AF.tsv', sep='\t', index=False)
