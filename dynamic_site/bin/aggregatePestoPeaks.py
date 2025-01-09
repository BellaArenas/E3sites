#!/usr/bin/python3

import os, glob
import subprocess as sp
import pandas as pd

def parseExplainability(domain, site_id):
    # the third element of the last line
    nmd_file = f"{domain}.{site_id}.pesto.nmd"

    if not os.path.exists(nmd_file):
        return None
    
    out = sp.run(f"tail -n 1 {nmd_file}", shell=True, stdout=sp.PIPE)
    val = float(out.stdout.split()[2])
    return val # Read the last line and decode it

tsvFiles = sorted(glob.glob("*.tsv"))

dfs = []
for f in tsvFiles:
    domain = f.split('.')[0]
    df = pd.read_csv(f, sep="\t")
    # only keeps those that are the maximum peak
    df = df[df['Max_peak']]
    df['unique_id'] = df['Domain'] + '_' + df['Site'].astype(str)
    df.drop('Max_peak', inplace=True, axis=1)
    dfs.append(df)

big_df = pd.concat(dfs)
big_df['Explainability'] = big_df.apply(lambda row: parseExplainability(row['Domain'], row['Site']), axis=1)

big_df.to_csv("pesto_peaks_aggregated.tsv", sep="\t", index=False)