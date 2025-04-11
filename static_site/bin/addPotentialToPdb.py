#!/usr/bin/python3

import os, sys, glob, argparse
import numpy as np
import pandas as pd

from prody import *

# append S3 path to the input file if not originally found
def S3lookup(path):
    if not os.path.isfile(path):
        path = f's3:/{path}'
        if not os.path.isfile(path):
            print(f'Warning: {path} not found')
            return None
    return path


    
import boto3
from botocore.exceptions import NoCredentialsError, PartialCredentialsError

def s3_file_exists(s3_path):
    """Check if a file exists in S3 using boto3."""
    try:
        s3 = boto3.client('s3')
        bucket, key = s3_path.replace("s3://", "").split("/", 1)
        s3.head_object(Bucket=bucket, Key=key)
        return True
    except (NoCredentialsError, PartialCredentialsError):
        print("Error: AWS credentials not configured.")
        return False
    except Exception as e:
        print(f"Warning: {s3_path} not found. {e}")
        return False
    
   

if __name__ == '__main__':
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--isAF', required=True)
    parser.add_argument('--model', required=True) # a model ID
    parser.add_argument('--original')
    parser.add_argument('--masif_path', type=str)
    parser.add_argument('--pesto_path', type=str)
    args = parser.parse_args()
    
    model = args.model

    AF = args.isAF

    src_pdb = args.original

    masif_path = args.masif_path
    pesto_path = args.pesto_path
    
    src_db = 'PDB' if AF == 'False' else 'AF'
    # if model.startswith('AF'):
    #     src_db = 'AF'
        #src_pdb = f'{args.original[0]}/{model.replace("_", "-")}-model_v3.pdb'
    #else:
        #src_pdb = f'{args.original[1]}/{model[1:3]}/{model}.pdb'
    
     # Example usage
    src_pdb = "s3://neomorph/nextflow-staging/e3sites/76/942107b2ea7725887f735294507451/8tnr_B_i0.pdb"
    
    if s3_file_exists(src_pdb):
        print(f"File exists: {src_pdb}")
    else:
        print(f"File not found: {src_pdb}")

    masif_src = S3lookup(masif_path)
    pesto_src = S3lookup(pesto_path)
    pesto_ppi_src = S3lookup(pesto_path)
    if src_db == 'AF':
        uniprot = model #.split('_')[1]
        print(uniprot)
        # masif_src = sorted(glob.glob(f'{Path_masif}/{uniprot}-domain*_A/pointcloud.pdb'))
        # pesto_src = f'{Path_pesto[0]}/{uniprot}/AF-{uniprot}-V3_pesto.pdb'
        if os.path.isfile(pesto_src):
            src_pdb = pesto_src
            print(f'Using pesto source: {src_pdb}')
        else:
            print(f'Warning: {pesto_src} not found')
    else:
        base_name = pesto_src.split('_i')[0]
        pdb, chain = model.split('_')
        folder = f'{pdb[1:3]}/{pdb}'
        print(pdb, chain)
        src_pdb = f's3://neomorph-seqera/PDB_processing/outputs/test_1/pdb_single_chain/' + folder
        print(src_pdb)
        #masif_src = [f'{Path_masif}/{pdb}{chain}_{chain}/pointcloud.pdb']
        #pesto_ppi_src = f'{Path_pesto[1]}/{pdb}_{chain}_i0.pdb'
        # masif src = masif_path
        # pesto_ppi_src = pesto_path
        #pesto_lig_src = f'{Path_pesto[1]}/{pdb}_{chain}_i3.pdb'
    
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
                
        # if os.path.isfile(pesto_lig_src):
        #     pesto = parsePDB(pesto_lig_src)
        #     try:
        #         combined.setBetas(pesto.getBetas())
        #     except:
        #         combined.setBetas(0)
        #         print(f'Warning: {model} pesto potential has different number of atoms')
            
        
    # add MASIF point clouds
    chids_in_main = np.unique(combined.getChids())
    new_chid = ord('A')
    while chr(new_chid) in chids_in_main:
        new_chid += 1
    # new_chid = chr(new_chid)
    
    for i in range(len(masif_src)):
        if not os.path.isfile(masif_src[i]): 
            continue
        coordPDB = parsePDB(masif_src[i])
        natoms = len(coordPDB)

        coordPDB.setChids(chr(new_chid))
        masif_resnums = np.arange(1, natoms+1) /10000
        masif_resnums = masif_resnums.astype(int) + 1
        coordPDB.setResnums(masif_resnums)
        combined = combined + coordPDB
        new_chid += 1

    outpdb = f'{model}.add_masif.pdb'
    writePDB(outpdb, combined, hybrid36=True)
