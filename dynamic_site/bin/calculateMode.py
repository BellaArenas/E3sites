#!/usr/bin/python3
# use PLS to calculate a component that explain the most of PPI score, and write a NMD file for VMD visualization

import os
import numpy as np
import pandas as pd
import glob
from prody import *
from sklearn.cross_decomposition import PLSRegression

fs = sorted(glob.glob("*.pdb"))
mols = [ parsePDB(f).select("heavy") for f in fs ]
ensemble = buildPDBEnsemble(mols, title="md_ensemble")
ensemble.iterpose()

flat_coords = np.reshape(ensemble.getCoordsets(),  (ensemble.numCoordsets(), -1))

pesto_fs = sorted(glob.glob("*.tsv"))
out_fs = [f.replace(".tsv", ".nmd") for f in pesto_fs]

# need to run a PCA with prody - this is to generate a NMD file template with vectors that we can replace
pca = PCA("svd")
pca.performSVD(ensemble)
writeNMD("test.nmd", pca[:1], mols[0])
nmd_ls = []
with open("test.nmd") as fh:
    for l in fh:
        nmd_ls.append(l.strip())

for i, f in enumerate(pesto_fs):
    df = pd.read_csv(f, sep="\t")
    dic = {}
    for _, row in df.iterrows():
        filename = row["file"]
        sc = float(row["pesto_score"])
        dic[filename] = sc
    y = np.array([dic[f] for f in fs])

    # run PLSregression against y, extract 1 component that most explain the pesto score
    pls = PLSRegression(n_components=1).fit(flat_coords, y)
    coef = np.corrcoef(pls.x_scores_[:,0], y)[0,1]
    print(f"PLS1 R2: {pls.score(flat_coords, y):.2f}")
    print(f"PLS1 Pearson r: {coef:.2f}")

    loadings = pls.x_loadings_
    if coef < 0:
        loadings = -loadings
    
    # write an NMD file that can be visualized in VMD
    outf = out_fs[i]

    with open(outf, "w") as fw:
        for l in nmd_ls:
            if l.startswith("nmwiz_load"):
                fw.write(f"nmwiz_load {outf}\n")
            elif not l.startswith("mode"):
                fw.write(l + "\n")
            else:
                info = l.split()
                info[2] = f"{pls.score(flat_coords, y):.2f}"
                fw.write(" ".join(info[:3]) + " " + " ".join(loadings.round(3).flatten().astype(str)) + "\n")

os.remove("test.nmd")