import os, sys, argparse, json
import numpy as np
import pandas as pd
from prody import *
from scipy.spatial.distance import cdist


def parseTMalignRotationMatrix(f):
    mat = []
    with open(f) as fh:
        for l in fh:
            if l[0] in ['0', '1', '2']:
                l = l.strip().split()
                mat.append([float(x) for x in l[1:]])
    mat = np.array(mat)
    return mat[:, 1:], mat[:, 0].ravel()

# need to remove points that are outside of the corresponding PDB

def isCoordinateInStructure(vs, pdb, cut=10.0):
    # if there's no atoms from structure within 10A of the origin, remove this origin
    
    mol = parsePDB(pdb)
    dists = cdist(vs, mol.getCoords())
    dists_min = dists.min(axis=1)
    return dists_min < cut

  
def isCoordinateNearLigand(vs, json_path, cut=10.0):
    
    # read the json file
    with open(json_path) as fh:
        ligand_info = json.load(fh)
    
    ligand_center_coords = []
    lig_names, lig_chains, lig_resnums = [], [], []
    
    for lig in ligand_info:
        ligand_center_coords.append(
            [float(x) for x in lig['ligand_centroid'].split(',')]
            )
        lig_names.append(lig['ligand_name'])
        lig_chains.append(lig['ligand_chain'])
        lig_resnums.append(lig["ligand_resnum"])
          
    ligand_center_coords = np.array(ligand_center_coords)
    dists = cdist(vs, ligand_center_coords)
    
    lig_near_out = []
    for i in range(dists.shape[0]):
        lig_near_idx =  np.where(dists[i] < cut)[0]
        if len(lig_near_idx) > 0:
            lig_near_info = []
            for j in lig_near_idx:
                lig_near_info.append(
                    f"{lig_chains[j]}_{lig_resnums[j]}_{lig_names[j]}"
                )
            lig_near_info = ";".join(lig_near_info)
            lig_near_out.append(lig_near_info)
        else:
            lig_near_out.append(None)
    
    return lig_near_out
  
    
if __name__ == '__main__':
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--sitemap', required=True)
    parser.add_argument('--model', required=True)
    parser.add_argument('--tmfiles', nargs='+')
    parser.add_argument('--tm_cut', type=float, default=0.8)
    parser.add_argument('--pdb_path', default="/home/fzheng/work/PDB/processed/pdb_single_chain")
    parser.add_argument('--ligand_info_path', default="/home/fzheng/work/PDB/processed/mmCIF_derived")
    args = parser.parse_args()
    
    df_site = pd.read_csv(args.sitemap, sep='\t')
    for c in ['X', 'Y', 'Z', 'Uniprot']:
        assert c in df_site.columns.tolist()
    df_site = df_site[df_site['Model ID']=='AF_' + args.model] 
    
    if df_site.shape[0] == 0:
        exit()
    
    origins, hotspot_id = [], []
    for _, row in df_site.iterrows():
        origin = np.array([row['X'], row['Y'], row['Z']])
        origins.append(origin)
        hotspot_id.append(row['Hotspot'])
    
    
    outf = f'transformed_points_{args.model}.tsv'
    
    fs_tm = sorted([f for f in args.tmfiles if f.endswith('TMalign.txt')])
    fs_mat = sorted([f for f in args.tmfiles if f.endswith('matrix.txt')])
    assert len(fs_tm) == len(fs_mat)
    
    dfs_tm = [pd.read_csv(f, sep='\t') for f in fs_tm]
    
    records = []
    
    for i in range(len(dfs_tm)):
        
        # remove if TM score too low
        
        tm1, tm2 = dfs_tm[i].loc[0, 'TM1'], dfs_tm[i].loc[0, 'TM2']
        if max(tm1, tm2) < 0.8:
            continue
        
        uid = fs_tm[i].split('.')[0].split('_')[0]
        pdb_chain = fs_tm[i].split('.')[1]
        
        
        # load the transformation matrix for this PDB
        f_mat = fs_mat[i]
        
        u, t = parseTMalignRotationMatrix(f_mat)
        
        for j in range(len(origins)):
            v, hotspot = origins[j], hotspot_id[j]
            
            V = np.zeros(3,)
            V[0] = t[0] + v[0]*u[0,0] + v[1]*u[0,1] + v[2]*u[0,2]
            V[1] = t[1] + v[0]*u[1,0] + v[1]*u[1,1] + v[2]*u[1,2]
            V[2] = t[2] + v[0]*u[2,0] + v[1]*u[2,1] + v[2]*u[2,2]
            records.append([args.model, uid, hotspot, pdb_chain, V[0], V[1], V[2]])
        
    
    df_out = pd.DataFrame.from_records(records,
                                      columns = ['Model ID', 'Uniprot', 'AF_hotspot_id', 'PDB_CHAIN', 'X', 'Y', 'Z'])
    df_out['pass'] = False
    
    pdb_chain = df_out['PDB_CHAIN'].unique()
    for x in pdb_chain:
        coords = np.array(df_out.loc[df_out['PDB_CHAIN'] == x, ['X', 'Y', 'Z']])
        pdb = f'{args.pdb_path}/{x[1:3]}/{x}.pdb'
        df_out.loc[df_out['PDB_CHAIN'] == x, 'pass'] = isCoordinateInStructure(coords, pdb)
    
    # print(df_out['pass'].tolist())
    
    df_out = df_out[df_out['pass']]
    
    # see if there is a bona fide ligand around here
    df_out['liganded'] = None
    for x in pdb_chain:
        pdbid = x.split("_")[0]
        coords = np.array(df_out.loc[df_out['PDB_CHAIN'] == x, ['X', 'Y', 'Z']])
        lig_json_file = f'{args.ligand_info_path}/{x[1:3]}/{pdbid}.ligand.json'
        if os.path.exists(lig_json_file):
            df_out.loc[df_out['PDB_CHAIN'] == x, 'liganded'] = isCoordinateNearLigand(coords, lig_json_file)
    
    for c in ['X', 'Y', 'Z']:
        df_out[c] = round(df_out[c], 2)
        
    df_out.drop('pass', axis=1, inplace=True)
    df_out.to_csv(outf, sep='\t', index=False)
            
        
        
        
        
        
    
    
    
    
        
