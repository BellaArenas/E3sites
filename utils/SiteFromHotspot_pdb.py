# use $SCHRODINGER/run {script}.py

import os, sys
import numpy as np
import pandas as pd
import glob


df = pd.read_csv(sys.argv[1], sep='\t') # the "transferred file"

records = []
lastPDB = ""
for _, row in df.iterrows():
  if row["PDB_CHAIN"] != lastPDB:
    idx = 1
  else:
    idx += 1
  
  f_volpts = f"volpts/{row['PDB_CHAIN']}.{idx}_site_1_volpts.pdb"
  lastPDB = row["PDB_CHAIN"]
  if not os.path.exists(f_volpts):
    continue
  
  f_log = f"volpts/{row['PDB_CHAIN']}.{idx}.log"
  
  with open(f_log) as fh:
    listen = False
    for l in fh:
      if listen:
        nums = l.strip().split()
        # print(nums)
        records.append([row['PDB_CHAIN'], row["Uniprot"], "PDB", idx, row["X"], row["Y"], row["Z"]] + nums)
        listen=False
        break
      if l.startswith('SiteScore'):
          listen=True
  
# for all the volpts files, read the corresponding log file, extract the sitemap descriptors

df_out = pd.DataFrame.from_records(
  records,
  columns = ['Model ID', 'Uniprot', 'Source DB', 'Hotspot', 'X', 'Y', 'Z', 'SiteScore', 'size', 'Dscore', 'volume', 'exposure', 'enclosure', 'contact', 'phobic', 'philic', 'balance', 'don/acc']
  )
  
# merge with the transferred file; remove rows without sitemap descriptors


df_out.to_csv('sitemap_hotspots_pdb.tsv', sep='\t', index=False)
