# run this in "volpts"
import os, sys
import pandas as pd
import numpy as np
import glob
from time import sleep

inputcsv = sys.argv[1]
prot_path = "../mae_files"
SITEMAP = os.path.join(os.environ["SCHRODINGER"],"sitemap")

df = pd.read_csv(inputcsv, sep="\t")
for c in ["X", "Y", "Z"]:
  df[c] = df[c].astype(str)

for _, row in df.iterrows():
  
  job = row["PDB_CHAIN"] + "." + row["AF_hotspot_id"]
  if os.path.exists(job + ".log"):
    continue
  cmd = [
    "$SCHRODINGER/sitemap", 
    "-j", job, 
    "-prot", prot_path + "/" + row["PDB_CHAIN"] + ".mae",
    "-xcent", row["X"], "-ycent", row["Y"], "-zcent", row["Z"],
    "-sitebox","6","-maxsites","1",
    "-reportsize","10",
    "-keepvolpts","yes","-cleanup","yes","-writestructs","no","-writevis","no","-writegrids","no",
    "-HOST cpu-4core-ondemand"
    ]
  cmd = " ".join(cmd)
  os.system(cmd)
