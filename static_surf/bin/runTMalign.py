#!/usr/bin/python3

import os, argparse

if __name__ == '__main__':
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--af', required=True) 
    parser.add_argument('--pdb', nargs='+', required=True) 
    
    args = parser.parse_args()
    af_id = '_'.join(os.path.basename(args.af).split('-')[1:3])
    print(f"AF ID: {af_id}")

    for pdbf in args.pdb:
        print(f"Running TMalign for {pdbf}")
        pdb_c = os.path.basename(pdbf).replace(".pdb", "")
        print(f"Running TMalign for {pdb_c}")
        cmd = f'TMalign {args.af} {pdbf} -m {af_id}.{pdb_c}.matrix.txt -outfmt 2 | grep -v CPU > {af_id}.{pdb_c}.TMalign.txt'
        os.system(cmd)
    
