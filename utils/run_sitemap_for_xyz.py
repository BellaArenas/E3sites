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

lastPDB = ""
for _, row in df.iterrows():
  if row["PDB_CHAIN"] != lastPDB:
    idx = 1
  else:
    idx += 1
  
  job = row["PDB_CHAIN"] + "." + str(idx)
  lastPDB = row["PDB_CHAIN"]
  cmd = [
    "$SCHRODINGER/sitemap", 
    "-j", job, 
    "-prot", prot_path + "/" + row["PDB_CHAIN"] + ".mae",
    "-xcent", row["X"], "-ycent", row["Y"], "-zcent", row["Z"],
    "-sitebox","6","-maxsites","1",
    "-reportsize","10",
    "-keepvolpts","yes","-cleanup","yes","-writestructs","no","-writevis","no","-writegrids","no"
    ]
  cmd = " ".join(cmd)
  os.system(cmd)
  sleep(1)
