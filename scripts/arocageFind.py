import os, sys, argparse, json
import pandas as pd
import networkx as nx

aromatic_residues = ['PHE', 'HIS', 'TYR', 'TRP']

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--conf', required=True, help='a file output by confind (only keep the "contact" rows)')
    parser.add_argument('--min_prob', type=float, default=0.001, help='the minimum confind probability to draw an edge')
    parser.add_argument('--max_prob', type=float, default=1, help='the maximum confind probability to draw an edge')
    parser.add_argument('--model', required=True)
    parser.add_argument('--pdb')
    args = parser.parse_args()
    
    assert args.min_prob < args.max_prob
    
    df = pd.read_csv(args.conf, sep='\t', header=None)
    df = df.iloc[:, 1:]
    df.columns = ['Residue_1', 'Residue_2', 'Prob', 'AA_1', 'AA_2']
    
    dic_r2type = {}
    for _, row in df.iterrows():
        r1, r2 = row['Residue_1'], row['Residue_2']
        if not r1 in dic_r2type:
            dic_r2type[r1] = row['AA_1']
        if not r2 in dic_r2type:
            dic_r2type[r2] = row['AA_2']
    
    df = df[(df['AA_1'].isin(aromatic_residues)) & (df['AA_2'].isin(aromatic_residues))]
    df = df[(df['Prob'] > args.min_prob) & (df['Prob'] < args.max_prob)]
    
    G = nx.from_pandas_edgelist(df, 'Residue_1', 'Residue_2')
    
    # find k-cliques, k=3
    Clist = list(nx.community.k_clique_communities(G, 3)) # caveat; filtered residue will be confused
    
    # find all triangles (for backward compatibilty)
    
    Tlist = list([c for c in nx.enumerate_all_cliques(G) if len(c)==3])
    
    # write communities to dataframe
    
    records = []
    arocage_residues = []
    
    for c in Clist:
        res_sort = sorted(c)
        arocage_residues.extend(res_sort)
        contained_triangles = [';'.join(t).replace(',', '_').replace(';', ',') for t in Tlist if len(set(t).intersection(c)) > 0 ]
        records.append((args.model, 
                        ','.join([r.split(',')[0] for r in res_sort]),
                        ','.join([r.split(',')[1] for r in res_sort]),
                        ','.join([dic_r2type[r] for r in res_sort]),
                        ','.join([r.replace(',', '_') for r in res_sort]),
                        '|'.join(contained_triangles)
                       ))
    arocage_residues = sorted(set(arocage_residues))
    
    df_out = pd.DataFrame.from_records(records, 
                                      columns = ['Model ID', 'Chain IDs', 'Residue numbers', 'Residue types', 'Residue reordered', 'Triangles'])
    df_out.to_csv(args.model + '.arocage.tsv', sep='\t', index=False)
    
    # optional: create a json file to display the contact graph
    if args.pdb != None:

        json_dict = {
            "pdb": args.pdb,
            "confind": args.conf,
            "minprob": args.min_prob,
            "maxprob": args.max_prob,
            "outfile": args.pdb.replace(".pdb", "_confind.pse"),
            "arocage_residues": arocage_residues
        }
        json.dump(json_dict, open(args.pdb.replace(".pdb", "_confind.json"), 'w'))
    