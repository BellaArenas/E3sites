#!/usr/bin/python3

import os, sys, glob, argparse
import numpy as np
import pandas as pd

from prody import *

    
if __name__ == '__main__':
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--model', required=True) # a model ID
    parser.add_argument('--original', type = str)
    parser.add_argument('--masif_path', type=str)
    parser.add_argument('--pesto_path', type=str)
    args = parser.parse_args()
    
    model = args.model
    print("Model:", model)
    original = args.original
    print("Original:", original)
    Path_masif = args.masif_path
    print("MASIF path:", Path_masif)
    Path_pesto = args.pesto_path
    print("Pesto path:", Path_pesto)
    
    src_db = 'PDB'
    if model.startswith('AF'):
        src_db = 'AF'
        src_pdb = original
        #src_pdb = f'{args.original[0]}/{model.replace("_", "-")}-model_v3.pdb'
        print("source AF pdb:", src_pdb)
    else:
        src_pdb = original
        #src_pdb = f'{args.original[1]}/{model[1:3]}/{model}.pdb'
        print("source PDB pdb:", src_pdb)
    print("source db:", src_db)
    
    if src_db == 'AF':
        uniprot = model.split('_')[1]
        #masif_src = sorted(glob.glob(f'{Path_masif}/{uniprot}-domain*_A/pointcloud.pdb'))
        masif_src = Path_masif
        print('Uniprot ID:', uniprot)
        #pesto_src = f'{Path_pesto[0]}/{uniprot}/AF-{uniprot}-V3_pesto.pdb'
        pesto_ppi_src = Path_pesto
        # if os.path.isfile(pesto_src):
        #     src_pdb = pesto_src
        #     print(f'Using pesto source: {src_pdb}')
        pdb = uniprot
        chain = 'A'
    else:
        pdb, chain = model.split('_')
        print('PDB, chain:', pdb, chain)
        #masif_src = [f'{Path_masif}/{pdb}{chain}_{chain}/pointcloud.pdb']
        masif_src = [Path_masif]
        #pesto_ppi_src = f'{Path_pesto[1]}/{pdb}_{chain}_i0.pdb'
        pesto_ppi_src = Path_pesto
        print(f'Using pesto source: {pesto_ppi_src}')
        pesto_lig_src = f'{Path_pesto[1]}/{pdb}_{chain}_i3.pdb' 
    
    # if len(masif_src) == 0:
    #     os.system(f'cp {src_pdb} {model}.add_masif.pdb') # still create a structure for downstream, but won't have MASIF cloud
    #     exit(0)
            
    combined = parsePDB(src_pdb, model=1)

    combined = combined.select('not element H').toAtomGroup()
    
    # add pesto potential in b-factor and occupancies (only for PDB; AF already done)
    
    if src_db == 'PDB':
        
        if os.path.isfile(pesto_ppi_src):
            pesto = parsePDB(pesto_ppi_src)
            try:
                combined.setOccupancies(pesto.getOccupancies())
            except:
                combined.setOccupancies(0)
                print(f'Warning: {model} pesto potential has different number of atoms')
                
        if os.path.isfile(pesto_lig_src):
            pesto = parsePDB(pesto_lig_src)
            try:
                combined.setBetas(pesto.getBetas())
            except:
                combined.setBetas(0)
                print(f'Warning: {model} pesto potential has different number of atoms')
            
        
    # add MASIF point clouds
    # chids_in_main = np.unique(combined.getChids())
    # new_chid = ord('A')
    # while chr(new_chid) in chids_in_main:
    #     new_chid += 1
    # # new_chid = chr(new_chid)
    
    # for i in range(len(masif_src)):
    #     if not os.path.isfile(masif_src[i]): 
    #         continue
    #     coordPDB = parsePDB(masif_src[i])
    #     natoms = len(coordPDB)

    #     coordPDB.setChids(chr(new_chid))
    #     masif_resnums = np.arange(1, natoms+1) /10000
    #     masif_resnums = masif_resnums.astype(int) + 1
    #     coordPDB.setResnums(masif_resnums)
    #     combined = combined + coordPDB
    #     new_chid += 1

    # outpdb = f'{model}.add_masif.pdb'


        # Add MASIF point clouds
    chids_in_main = np.unique(combined.getChids())
    new_chid = ord('A')
    while chr(new_chid) in chids_in_main:
        new_chid += 1
    
    masif_added = False  # Track if any MaSIF point clouds were added
    
    for i in range(len(masif_src)):
        if not os.path.isfile(masif_src[i]): 
            print(f"Warning: MaSIF source file not found: {masif_src[i]}")
            continue
        try:
            coordPDB = parsePDB(masif_src[i])
            natoms = len(coordPDB)
    
            if natoms == 0:
                print(f"Warning: MaSIF source file {masif_src[i]} has no atoms. Skipping.")
                continue
    
            coordPDB.setChids(chr(new_chid))
            masif_resnums = np.arange(1, natoms + 1) / 10000
            masif_resnums = masif_resnums.astype(int) + 1
            coordPDB.setResnums(masif_resnums)
            combined = combined + coordPDB
            new_chid += 1
            masif_added = True  # Mark that MaSIF was successfully added
        except Exception as e:
            print(f"Error: Failed to process MaSIF source file {masif_src[i]}: {e}")
    
    # Check if MaSIF was added
    if not masif_added:
        print(f"Warning: No MaSIF point clouds were added to the structure for model {model}.")
        print(f"Creating a copy of the original structure as {model}.add_masif.pdb for downstream compatibility.")
        os.system(f'cp {src_pdb} {model}.add_masif.pdb')
        sys.exit(0)
    
    # Verify that the output structure is different from the original
    if len(combined) == len(parsePDB(src_pdb, model=1)):
        print(f"Error: The output structure is identical to the original structure for model {model}.")
        sys.exit(1)
    
    # Write the output PDB file
    outpdb = f'{model}.add_masif.pdb'
    writePDB(outpdb, combined, hybrid36=True)
    print(f"Output PDB file written: {outpdb}")