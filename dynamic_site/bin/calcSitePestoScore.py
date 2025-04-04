#!/usr/bin/python3
# because the sitemap volume point is in the frame of AF structure, and the MXMD frames have drifted from it. We need to align them.

import os, sys, glob
import numpy as np
from prody import *
import networkx as nx
import pandas as pd
from scipy.spatial.distance import cdist
confProDy(verbosity="warning")


def extract_site_id(sf):
    """
    Extracts the site ID from the given filename, stripping leading zeroes if there are any.
    """
    site_id = sf.replace(".pdb", "").split("_")[1]
    return "0" if site_id in ["0", "00", "000"] else site_id.lstrip("0")

    
def getSiteResidues(site: np.ndarray, refmol, distance = 5.0):
    """
    Get the residues around the site
    """
    refmol = refmol.select('protein')
    refresnums = refmol.select('name CA').getResnums()
    site_residues = []
    for i, res in enumerate(refresnums):
        res_coord= refmol.select(f"resnum {res}").getCoords()
        if np.min(cdist(site, res_coord)) < distance:
            site_residues.append(refresnums[i])
    return site_residues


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

  
# ref_f = glob.glob("AF*_pesto.pdb")
# assert len(ref_f) == 1
# ref_f = ref_f[0]
# refmol = parsePDB(ref_f)

# hotspot_fs =  sorted(glob.glob("*_volpts.pdb")) # note, in the latest pipeline, only one volpts file is received
hotspot_fs = sorted(glob.glob("hotspot_*.pdb"))

pesto_fs = sorted(glob.glob("*_i0_reindex.pdb"))
domain_id = pesto_fs[0].split('.')[0]

f_info = domain_id + ".info.csv"
df_info = pd.read_csv(f_info)
subsampling = int(df_info.shape[0]/len(pesto_fs)) # if the result is 4, then pesto was calculated for every 4 frame. 

for sf in hotspot_fs:
    # site_id = sf.split("_")[-2]
    # print(site_id)
    # site_coords = readSiteMapPointCloud(parsePDB(sf))
    ref_f = "rec_" + sf
    refmol = parsePDB(ref_f)

    site_id = extract_site_id(sf)

    site_coords = parsePDB(sf).select('heavy').getCoords()

    site_residues = getSiteResidues(site_coords, refmol)
    site_residues = list(map(str, site_residues))
    # print(" ".join(site_residues))
    # align according to site residues

    # in rare cases, atoms are deprecated in the frame pdb files extracted from Schrodinger, seems to associate with His
    # thus, we only select residues where the number of backbone items are identical; otherwise, alignment will throw an error
    # ref_bb_atom_counts = np.unique(refmol.select("heavy and backbone and icode _").getResnums(), return_counts=True)
    # p_bb_atom_counts = np.unique(p_mol.select("heavy and backbone and icode _").getResnums(), return_counts=True)
    # ref_bb_res_ok = ref_bb_atom_counts[0][np.where(ref_bb_atom_counts[1]==4)[0]]
    # p_bb_res_ok = p_bb_atom_counts[0][np.where(p_bb_atom_counts[1]==4)[0]]
    # used_residues = np.intersect1d(ref_bb_res_ok, p_bb_res_ok).astype(str)

    p_mol = parsePDB(pesto_fs[0])
    used_residues = []
    for r in site_residues:
        if p_mol.select(f"heavy and backbone and icode _ and resnum {r}").numAtoms() != 4:
            continue
        elif refmol.select(f"heavy and backbone and icode _ and resnum {r}").numAtoms() != 4:
            continue
        else:
            used_residues.append(r)
    used_residues = " ".join(used_residues)
    records =[]

    for pf in pesto_fs:
        # print(pf)
        frame_id = int(pf.split("_")[1])
        real_frame_id = frame_id * subsampling
        p_mol = parsePDB(pf)

        trans = calcTransformation(
            p_mol.select("heavy and backbone and resnum " + used_residues + " and icode _"), # hopefully there is no caps
            refmol.select("heavy and backbone and resnum " + used_residues)
        )
        p_mol1 = applyTransformation(trans, p_mol)
        rmsd = calcRMSD(
            p_mol1.select("heavy and backbone resnum " + used_residues + " and icode _"),
            refmol.select("heavy and backbone resnum " + used_residues)
        )
        # calculate pesto score with the transformed structure
        pesto_score = sitePestoScore(site_coords, p_mol1)
        records.append([real_frame_id, frame_id, pesto_score, rmsd, pf])

    df_out = pd.DataFrame(records, columns=["real_frame_id", "frame_id", "pesto_score", "site_rmsd", "file"])
    df_out.sort_values("frame_id", inplace=True)
    df_out["pesto_score"] = round(df_out["pesto_score"], 2)
    df_out["site_rmsd"] = round(df_out["site_rmsd"], 2)

    df_out = df_out.merge(df_info, left_on="real_frame_id", right_on="Frame")
    outf = f"{domain_id}.{site_id}.pesto.tsv"
    df_out.to_csv(outf, index=False, sep="\t")


