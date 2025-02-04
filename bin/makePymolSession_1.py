#!/usr/bin/python3

import os, sys, json, argparse
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument('--pdb', required=True)
parser.add_argument('--df', required=True)
args = parser.parse_args()

pdb = args.pdb
model = os.path.basename(pdb).split('.')[0]
outfile = model + '.pse'

dic = {'pdb': pdb,
      'outfile': outfile}

df = pd.read_csv(args.df, sep='\t')
df_filtered = df[df['Model ID'] == model]

df_sm_filtered = df_filtered[df_filtered['Feature'] == 'SiteMap']
df_dom_filtered = df_filtered[df_filtered['Feature'] == 'Domain']
df_sm_filtered['Aromatic cage residues'].fillna('', inplace=True)
dic['arocage'] = df_sm_filtered['Aromatic cage residues'].astype(str).tolist()
dic['sitemap'] = [str(int(x)) for x in df_sm_filtered['Hotspot Index'].tolist()]
dic['domain_range'] = df_dom_filtered['Author indices'].tolist()
dic['domain_name'] = df_dom_filtered['Domain name'].tolist()

file_path = 'params.json'

with open(file_path, "w") as json_file:
    json.dump(dic, json_file)
