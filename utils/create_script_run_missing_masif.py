import os, sys
import pandas as pd

# run this in masif project directory

masif_script_path = "/home/fzheng/work/projects/masif/code"

af_site_list = sys.argv[1]
pdb_site_list = sys.argv[2]
out_script = sys.argv[3]

af_site_df = pd.read_csv(af_site_list, sep='\t')
pdb_site_df = pd.read_csv(pdb_site_list, sep='\t')

# list all AF domains
af_site_df["domains"] = af_site_df.apply(lambda row: f"{row['Uniprot']}-domain{row['Hotspot'].split('_')[0][1:]}",
                                         axis=1)
af_domains = af_site_df["domains"].unique()

# list all PDB chains
pdb_chains = pdb_site_df["Model ID"].unique()

# write the script
with open(out_script, "w") as fh:
  for x in af_domains:
    uid, did = x.split("-")
    checkexist = f"output/{x}_A/pointcloud.pdb"
    if not os.path.exists(checkexist):
      fh.write(f"[ -f output/{x}_A/pointcloud.pdb ] || python3 code/masif_site_single.py input/source_afdom/AF-{uid}-V3-{did}.pdb A {uid}-{did} \n")
  for x in pdb_chains:
    pid, cid = x.split("_")
    checkexist = f"output/{pid}{cid}_{cid}/pointcloud.pdb"
    if not os.path.exists(checkexist):
      fh.write(f"[ -f output/{pid}{cid}_{cid}/pointcloud.pdb ] || python3 code/masif_site_single.py input/source_pdb/{pid[1:3]}/{pid}_{cid}.pdb {cid} {pid}{cid}\n")

