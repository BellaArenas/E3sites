import os, sys, glob, argparse
import pandas as pd
import numpy as np
from multiprocesspandas import applyparallel
import itertools
from prody import *

def findBlockedCavity(row):
    '''
    Some aromatic cage hits are false positive because the cavity outlined by the aromatic residues are actually occupied by another (often hydrophobic) residue. To remove these cases, we use the following method.
    '''
    cage_res_nums = list(map(int, row['Auth residue numbers ordered'].split(',')))
    
    pdbs = [mol.select('protein') for mol in loadedPDB[row['Model ID']]]
    
    blocking_residues_allmodels = []
    
    for pdb in pdbs:
        cage_res_centers = []
        wrong_file = False
        for r in cage_res_nums:
            res_atoms = pdb.select(f'resnum {r} and sidechain and (not hydrogen)')
            if res_atoms == None:
                wrong_file=True
                break
            cage_res_centers.append(calcCenter(res_atoms, weights = res_atoms.getMasses()))
        
        if wrong_file:
            continue
        
        cage_res_mean_dist = np.mean([np.linalg.norm(x[0] - x[1]) for x in itertools.combinations(cage_res_centers, 2)])

        nearby_selstr = ' or '.join([f'(within 5 of resnum {r})' for r in cage_res_nums])
        nearby_res = pdb.select(nearby_selstr)
        nearby_res_nums = np.setdiff1d(np.unique(nearby_res.getResnums()), cage_res_nums)
        
        blocking_residues = []

        for r in nearby_res_nums:
            
            res_atom_groups = [pdb.select(f'resnum {r} and (not hydrogen)'), pdb.select(f'resnum {r} and sidechain and (not hydrogen)')]
            # new: doesn't count if the nearby residue is also aromatic
            if res_atom_groups[0].getResnames()[0] in ['HIS', 'PHE', 'TYR', 'TRP']:
                continue
            
            for res_atoms in res_atom_groups:
                if res_atoms == None:
                    continue
                res_center = calcCenter(res_atoms, weights = res_atoms.getMasses())
                max_dist_2_cage = np.max([np.linalg.norm(res_center - x) for x in cage_res_centers])
                if max_dist_2_cage < cage_res_mean_dist:
                    blocking_residues.append(r)
                    break
        
        blocking_residues_allmodels.append(blocking_residues)
    
    # select the most permissive solution
    blocking_residues_size = [len(l) for l in blocking_residues_allmodels]
    
    blocking_residues_final = blocking_residues_allmodels[np.argmin(blocking_residues_size)]
    
    return ','.join(list(map(str, sorted(set(blocking_residues_final)))))


def load_structure(row):
    m = row['Model ID']
    
    if row['Source DB'] == 'PDB':
        pdb_file = f'{args.path_struct[0]}/{m[1:3]}/{m}.pdb'
        files = [pdb_file]
    else:
        uid = m.split('_')[1]
        files = glob.glob(f'{args.path_struct[2]}/AF-{uid}-*.pdb')
        files.append(f'{Pargs.path_struct[1]}/{m.replace("_", "-")}-model_v3.pdb')

    return [parsePDB(f) for f in files if os.path.isfile(f)]


if __name__ == "__main__":
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--df', required=True) # a model ID
    parser.add_argument('--uniprot')
    parser.add_argument('--path_struct', nargs=3, 
                        default = ['/home/fzheng/work/PDB/processed/pdb_single_chain',
                                  '/home/fzheng/work/public_data/Alphafold/homo_sapiens_v3/pdb_cif',
                                  '/home/fzheng/work/projects/degron_search/AF_domains_v2_cleaned/pdb'])
    args = parser.parse_args()
    
    df = pd.read_csv(args.df, sep='\t')
    
    if args.uniprot != None:
        df = df[df['Uniprot'] == args.uniprot]
        
    ## loading PDB structures to be used

    loadedPDB = {}
    df_model = df.drop_duplicates('Model ID')[['Model ID', 'Source DB']]
    df_model.reset_index(drop=True, inplace=True)

    for i, row in df_model.iterrows():
        loadedPDB[row['Model ID']] = load_structure(row)

        
    ## calculating whether cavity is occupied
    
    df['Cavity blocked'] = np.array(df.apply_parallel(findBlockedCavity))
    df.to_csv('arocageProcessed_fo.tsv', sep='\t', index=False)
    print(f'{(df["Cavity blocked"] == "").sum()} rows have unblocked cavities ...')
    

    
    