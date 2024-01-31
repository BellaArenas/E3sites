import os, sys, glob, argparse
import pandas as pd
import numpy as np

sa_rel_factor = {'H':195.0, 'F':210.0, 'Y':230.0, 'W':255.0}


def parse_dssp(dssp_f):
    if not os.path.isfile(dssp_f):
        return None
    dssp = open(dssp_f)
    for l in dssp:
        if l.startswith('  #  RESIDUE'):
            break
    resacc = {}
    for l in dssp:
        if l[13] == '!':
            continue
        res = l[5:11].strip() # chain ID ignored
        resname = l[13]
        acc = int(l[35:38])
        if resname in sa_rel_factor:
            resacc[res] = acc/sa_rel_factor[resname]
    return resacc


if __name__ == "__main__":
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--df', required=True) # a model ID
    parser.add_argument('--dssp',  nargs=3, help='pdb, af-full, af-dom', 
                       default = ['/home/fzheng/work/PDB/processed/pdb_single_chain_derived',
                                 '/home/fzheng/work/public_data/Alphafold/homo_sapiens_v3/dssp',
                                 '/home/fzheng/work/projects/degron_search/AF_domains_v2_cleaned/dssp'])
    parser.add_argument('--uniprot')
    args = parser.parse_args()
    
    df = pd.read_csv(args.df, sep='\t')
    if args.uniprot != None:
        df = df[df['Uniprot'] == args.uniprot] # okay if being empty
    
    dict_dssp = {}
    
    models = df['Model ID'].unique()
    
    for model in models:
        if model.startswith('AF_'):
            uid = model.split('_')[1]
            dssp_fs = glob.glob(args.dssp[2] + f'/AF-{uid}-*.dssp')
            dssp_fs.append(args.dssp[1] + '/' + model.replace('_', '-') + '-model_v3.dssp')
            dssp_fs_dic = [parse_dssp(f) for f in dssp_fs]
            dssp_fs_dic = [x for x in dssp_fs_dic if x != None]
            dssp_fs_dic_max = {}
            if len(dssp_fs_dic) > 0:
                for dic in dssp_fs_dic:
                    residues = dic.keys()
                    for r in residues:
                        if not r in dssp_fs_dic_max:
                            dssp_fs_dic_max[r] = dic[r]
                        elif dic[r] > dssp_fs_dic_max[r]:
                            dssp_fs_dic_max[r] = dic[r]
                dict_dssp[model] = dssp_fs_dic_max
        else:
            dssp_f = f'{args.dssp[0]}/{model[1:3]}/{model}.dssp'
            if os.path.isfile(dssp_f):
                dict_dssp[model] = parse_dssp(dssp_f)
    
    
    dict_resrsa = {}
    for i, row in df.iterrows():
        model = row['Model ID']
        if not model in dict_dssp:
            continue
        # print(model, row['Auth residue numbers ordered'])
        author_index = row['Auth residue numbers ordered'].split(',')
        rsa_vals = [dict_dssp[model][x] if x in dict_dssp[model] else 0 for x in author_index ]
        dict_resrsa[i] = np.array(rsa_vals)
    
    dict_resrsa_max = {k:max(v) for k, v in dict_resrsa.items()}
    dict_resrsa_min = {k:min(v) for k, v in dict_resrsa.items()}

    df['Max RSA'] = pd.Series(dict_resrsa_max)
    df['Min RSA'] = pd.Series(dict_resrsa_min)

    max_rsa_cut = 0.15
    df = df[df['Max RSA'].notnull()]
    print('{} hits with successful RSA calculation\n'.format(df.shape[0]))
    
    df = df[df['Max RSA']>max_rsa_cut]
    df['Max RSA'] = round(df['Max RSA'], 2)
    df['Min RSA'] = round(df['Min RSA'], 2)
    print('{} hits after requiring max RSA higher than {}\n'.format(df.shape[0], max_rsa_cut))
    
    df.to_csv('arocageProcessed_fb.tsv', sep='\t', index=False)