import os, sys, argparse
import numpy as np
import pandas as pd
from prody import *
import matplotlib.pyplot as plt
import seaborn as sns
import networkx as nx
from scipy.spatial.distance import cdist
confProDy(verbosity="warning")


def readSiteMapPointCloud(mol):
    vpt = mol.select('resname vpt')
    arr_list = []
    if vpt == None:
        return arr_list
    
    for n in np.unique(vpt.getResnums()):
        vptres = vpt.select(f'resnum {n}')
        arr_list.append(vptres.getCoords())
    
    return np.vstack(arr_list)


def sitePestoScore(arr, mol, dist1_SiteCA = 15.0, dist2_SiteCA=35.0, maxDist_CACA = 8.0, minBonusScore=0.35):
    # for each site, extend a residue network satisfy minScore, and see the size and magnitude of the patch
    
    # construct a residue network
    res_ca_atoms = mol.select("protein and ca")
    
    G = nx.Graph()
    for i in range(len(res_ca_atoms)-1):
        for j in range(i+1, len(res_ca_atoms)):
            at1, at2 = res_ca_atoms[i], res_ca_atoms[j]
            if calcDistance(at1, at2) < maxDist_CACA:
                if (at1.getOccupancy() > minBonusScore) and (at2.getOccupancy() > minBonusScore):
                    G.add_edge(i, j)
    patches = list(nx.connected_components(G))
    
    # select seed residues, which are the closest to the site
    
    site_res = []
    for i in range(len(res_ca_atoms)):
        res = mol.select(f"resindex {i}")
        if np.median(cdist(arr, res.getCoords())) < dist1_SiteCA:
            site_res.append(i)
    
    local_score = np.mean([res_ca_atoms[k].getOccupancy() for k in site_res])
    
    # print(site_res)
    # find all patches that contain the seed residues

    bonus_score_best = 0
    bonus_score_best_mean = 0
    for p in patches:
        bonus_score = 0
        p_res = np.array(list(p))
        for pi in p_res:
            res = mol.select(f"resindex {pi}")
            if np.median(cdist(arr, res.getCoords())) < dist2_SiteCA:
                if res_ca_atoms[pi].getOccupancy() > minBonusScore:
                    bonus_score += (res_ca_atoms[pi].getOccupancy() - minBonusScore)
        
        if bonus_score > bonus_score_best:
            bonus_score_best = bonus_score
            bonus_score_best_mean = bonus_score / p_res.size
    
    site_pesto_score = local_score + bonus_score_best_mean
    # print(local_score, bonus_score_best_mean)
    return site_pesto_score

parser= argparse.ArgumentParser(description="calculate pesto score for the site, for an ensemble of structures")
parser.add_argument("-i", "--input", required=True, help="Input tsv file") # output of selectStructuresFromAF.py
parser.add_argument("-s", "--site", required=True, help="the sitemap volpts file")
args= parser.parse_args()

df = pd.read_csv(args.input, sep="\t")
outdir = os.path.dirname(args.input)

arr_list = readSiteMapPointCloud(parsePDB(args.site))

dic_pesto_score = {}
for i, row in df.iterrows():
    pdb_file = row["filename"]
    pesto_file = pdb_file.replace(".pdb", "_i0.pdb")
    pesto_score = sitePestoScore(arr_list, parsePDB(pesto_file))
    dic_pesto_score[i] = pesto_score

df["site_pesto_score"] = pd.Series(dic_pesto_score).round(2)

# make a plot
plt.figure(figsize=(7,5))
sns.scatterplot(
    data=df, x='PC1', y='PC2', 
    size='plddt_at_site', hue='site_pesto_score', style='selected',
    markers=["X", "P"],
    sizes=(20, 100), 
    palette="viridis_r"
)
plt.legend(bbox_to_anchor=(1,1), frameon=False)
plt.tight_layout()
plt.savefig(os.path.join(outdir, "pca_pesto.png"), bbox_inches='tight')

df.to_csv(os.path.join(outdir, "model_selection_pesto.tsv"), sep="\t", index=False)
