#!/usr/bin/python3

# Since MxMD may cause drift of structures from the initial AF input, to identify the residues in proximity of the MxMD solvent cluster, it is better to use a structure from the MxMD output
# MxMD generates outputs like "acetone.pdb" (depending on solvent names), each has a few models (equal to the number of simulation). 
# We want to identify a model that is the most compatible with the solvent cluster, and carry it along to downstream analyses
# Compatiblity is measured by the number of solvents whose mininum distance to the protein within d1 and d2.  

# TODO: this script now assumes the solvents. make this more general?

import os, sys, glob, argparse
import pandas as pd
import numpy as np
from prody import *

def evaluate_compatibility(hotspot_mol, protein_mol, d1 = 1.5, d2 = 5.0):
    # I want to calculate per solvent molecule, not per atom; but it is impossible. multiple molecules share the same resnum
    dis_mat = buildDistMatrix(hotspot_mol, protein_mol)
    # print(dis_mat.min(axis=0).shape)
    n_clash = np.sum(dis_mat.min(axis=1) < d1)
    n_far = np.sum(dis_mat.min(axis=1) > d2)
    n_all = dis_mat.shape[0]
    print(n_clash, n_far, n_all)
    p_good = 1.0* (n_all - n_clash - n_far) / n_all
    # print(n_clash)
    return p_good


hotspot_files = sorted(glob.glob("hotspot_*.pdb"))

# All solvents are defined here: https://learn.schrodinger.com/private/edu/release/2024-3/Documentation/html/mxmd/mxmd_command_reference/mxmd_probes.html
# In the document, sometimes there are solvents with spaces or dashes. Also should look at the output of $SCHRODINGER/mxmd -h

md_snapshot_files = { # the first 3 were used in the ligase precomputed dataset.
    "ACN": "acetone.pdb",
    "IPA": "isopropanol.pdb", # schrodinger default
    "PYR": "pyridine.pdb",

    "ACD": "acetaldehyde.pdb",
    "ACM": "acetamide.pdb",
    "ACY": "aceticacid.pdb",
    "HAE": "acetohydroxamicacid.pdb",
    "CCN": "acetonitrile.pdb", # schrodinger default
    "DME": "diethylamine.pdb",
    "DMS": "dimethylsulfoxide.pdb",
    "EOH": "ethanol.pdb",
    "ARF": "formamide.pdb",
    "GOL": "glycerol.pdb",
    "IMD": "imidazole.pdb",
    "ISP": "isopropylamine.pdb",
    "NME": "methylamine.pdb",
    "7SU": "methylsulfonylmethane.pdb",
    "6LR": "morpholine.pdb",
    "NML": "nmethylacetamide.pdb",
    "OXZL": "oxazole.pdb", # will this work?
    "OX9": "oxiranemethanol.pdb",
    "PIP": "piperidine.pdb",
    "1P4": "pyrazine.pdb",
    "1P2": "pyridazine.pdb",
    "P1R": "pyrimidine.pdb", # schrodinger default
    "RCO": "resorcinol.pdb",
    "FUS": "sulfamide.pdb",
    "THZL": "thiazole.pdb", # will this work?
    "TFE": "triethylamine.pdb",
    "TME": "trifluoroethanol.pdb",
    "URE": "urea.pdb"
}
sol_missing = []
for k in md_snapshot_files.keys():
    if not os.path.exists(md_snapshot_files[k]):
        sol_missing.append(k)
for k in sol_missing:
    del md_snapshot_files[k]


md_snapshot_ntraj = { k: parsePDB(v).numCoordsets() for k, v in md_snapshot_files.items() }
md_snapshot_mols = { k: [ parsePDB(md_snapshot_files[k], model=i+1).select("heavy") for i in range(v) ] for k, v in md_snapshot_ntraj.items() }

hotspot_best = []
for hotspot_file in hotspot_files:

    hotspot_mol = parsePDB(hotspot_file).select("heavy")

    # major_solvent = None
    # max_count = 0
    # for k in md_snapshot_files.keys():
    #     count = np.unique(hotspot_mol.select("resname " + k).getResnums()).size # this won't work! sometimes multiple molecules share the same resname
    #     if count > max_count:
    #         major_solvent = k

    max_p_good_solvent = 0
    best_model = None
    
    for s in md_snapshot_mols.keys():
        for i in range(len(md_snapshot_mols[s])):
            p_good_solvent = evaluate_compatibility(hotspot_mol, md_snapshot_mols[s][i])
            print(f"model {s}_{i+1}: compatibility {p_good_solvent:.2f}")
            if p_good_solvent > max_p_good_solvent:
                max_p_good_solvent = p_good_solvent
                best_model = md_snapshot_mols[s][i]
    
    # write the best_model to pdb file
    best_model_file = f"rec_{hotspot_file}"
    writePDB(best_model_file, best_model)
    

            
