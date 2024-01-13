import os, sys, glob, argparse
import pandas as pd
import numpy as np
from prody import *

def evaluate_compatibility(hotspot_mol, protein_mol, dcut=1.5):
    dis_mat = buildDistMatrix(hotspot_mol, protein_mol)
    # print(dis_mat.min(axis=0).shape)
    n_clash = np.sum(dis_mat.min(axis=0) < dcut)
    # print(n_clash)
    return n_clash

def residues_around_pocket(hotspot_mol, protein_mol, dcut=5.0):
    dis_mat = buildDistMatrix(hotspot_mol, protein_mol)
    
    # determine the atoms that are within the cutoff
    
    return np.unique(np.where(dis_mat.min(axis=0) < dcut)[0])

hotspot_files = sorted(glob.glob("hotspot_*.pdb"))
md_snapshot_files = ["acetone.pdb", "isopropanol.pdb", "pyridine.pdb"]
n_traj = 5

md_snapshot_mols = {
    "ACN": [ parsePDB("acetone.pdb", model=i+1).select("heavy") for i in range(n_traj) ],
    "IPA": [ parsePDB("isopropanol.pdb", model=i+1).select("heavy") for i in range(n_traj) ],
    "PYR": [ parsePDB("pyridine.pdb", model=i+1).select("heavy") for i in range(n_traj) ]
}

hotspot_best = []
for hotspot_file in hotspot_files:
    count_file = hotspot_file.replace(".pdb", "_count.txt")
    assert os.path.exists(count_file)
    counts = []
    with open(count_file, "r") as f:    
        for l in f.readlines():
            counts.append(int(l.strip().split()[1]))
        assert len(counts) == 3
    major_solv = ['ACN', 'IPA', 'PYR'][counts.index(max(counts))]
    hotspot_mol = parsePDB(hotspot_file).select("heavy")
    clashes = []
    
    for i in range(n_traj):
        clashes.append(
            evaluate_compatibility(hotspot_mol, md_snapshot_mols[major_solv][i])
            )
    best_model = clashes.index(min(clashes))
    
    # write the best_model to pdb file (if not already)
    best_model_file = f"{major_solv}_{best_model+1}.pdb"
    if not os.path.exists(best_model_file):
        writePDB(best_model_file, md_snapshot_mols[major_solv][best_model])
    
    # keep track of the best model
    hotspot_best.append([ int(hotspot_file.replace(".pdb", "").split("_")[1]), best_model_file ])


df_out = pd.DataFrame.from_records(hotspot_best)
df_out.sort_values(by=0, inplace=True)
df_out.to_csv("hotspot_best.csv", index=False, header=False)
            
