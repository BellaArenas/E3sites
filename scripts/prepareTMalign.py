import os, sys, argparse, glob
import pandas as pd

af_path = '/home/fzheng/work/public_data/Alphafold/homo_sapiens_v3/pdb_cif'
pdb_singlechain_path = '/home/fzheng/work/public_data/PDB_singlechain'
TMalign = '/home/fzheng/work/tools/zhang-Umich/TMalign'
# TMalign = '/home/fzheng/bin/TMalign'


if __name__ == '__main__':
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--uid', required=True) # a model ID
    parser.add_argument('--savail', required=True) # in this file, add domain good/bad
    args = parser.parse_args()
    
    
    df_struct_avail = pd.read_csv(args.savail, sep='\t')
    
    # remove short peptides and redundant chains
    df_struct_avail = df_struct_avail[ (df_struct_avail['Bioassembly ID'] == 1) | (df_struct_avail['Identical bioassembly for this PDB'] == False) ]
    df_struct_avail = df_struct_avail[ df_struct_avail['Gene full length'] * df_struct_avail['% Gene covered'] >= 30 ]
    
    df = df_struct_avail[df_struct_avail['Uniprot'] == args.uid]
    
    if df.shape[0] == 0:
        exit()
    
    pdb_chains = df['PDB_CHAIN'].tolist()
    
    # pair all PDB with its AlphaFold structure
    af_files = glob.glob(f'{af_path}/AF-{args.uid}-F*-model_v3.pdb')
        
    if len(af_files) == 0:
        exit()
        
    for af in af_files:
        af_id = '_'.join(os.path.basename(af).split('-')[1:3])
        for x in pdb_chains:
            pdbf = f'{pdb_singlechain_path}/{x[1:3]}/{x}.pdb'
            if not os.path.isfile(pdbf):
                continue

            cmd = f'{TMalign} {af} {pdbf} -m {af_id}.{x}.matrix.txt -outfmt 2 | grep -v CPU > {af_id}.{x}.TMalign.txt'
            os.system(cmd)
    