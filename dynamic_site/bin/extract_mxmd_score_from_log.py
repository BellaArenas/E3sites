#!/usr/bin/python3

import sys
import re
import pandas as pd

f = sys.argv[1]
records = []
domain = f.replace("_multisim.log", "")
uniprot = domain.split("-")[0]
domain_id = domain.split("-")[1].replace("D", "")

with open(f) as fh:
    for l in fh:
        l = l.strip()
        if not "Hotspot" in l:
            continue
        else:
            numbers = re.findall(r'\b\d+\.\d+\b|\b\d+\b|\b\.\d+\b', l)
            numbers[1] =  float(numbers[3])/float(numbers[2]) 
            # print(numbers, float(numbers[3])/float(numbers[2]))
            unique_id = domain + "_" + str(numbers[0])
            records.append([unique_id, unique_id, domain_id] + numbers)

df_out = pd.DataFrame.from_records(records, 
                                   columns=["unique_id", "uniprot", "domain_id",
                                       "Hotspot_id", "Norm MXMD score", "Volume", "MXMD score"])
df_out["Norm MXMD score"] = df_out["Norm MXMD score"].round(3)

df_out.to_csv(f"{domain}.mxmd_score.tsv", sep="\t", index=False)