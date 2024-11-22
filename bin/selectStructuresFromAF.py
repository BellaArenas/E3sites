# in the last script - alignSites.py, rmsd to reference was calculated. 
# However, need pairwise rmsd between all structures in the ensemble to cluster them

import os, sys, argparse
import itertools
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA as sklearnPCA
from sklearn.cluster import DBSCAN, HDBSCAN
import umap
from prody import *
confProDy(verbosity="warning")

def calc_distance_matrix(models, residues=None):
    """
    assume models are already aligned
    """
    n_models = len(models)
    distances = np.zeros((n_models, n_models))
    for i, j in itertools.combinations(range(n_models), 2):
        if residues is not None:
            # trans = calcTransformation(
            #     models[i].select("backbone and resnum " + " ".join(residues)), 
            #     models[j].select("backbone and resnum " + " ".join(residues))
            # )
            rmsd = calcRMSD(
                models[i].select("heavy and resnum " + " ".join(residues)), 
                models[j].select("heavy and resnum " + " ".join(residues))
            ) # here side chain is also included in RMSD, because side chain atoms are likely of interest
        else:
            rmsd = calcRMSD(
                models[i].select("backbone"), 
                models[j].select("backbone")
            )
        distances[i, j] = rmsd
        distances[j, i] = distances[i, j]
    return distances


parser= argparse.ArgumentParser(description="select representative structures from an ensemble")
parser.add_argument("-i", "--input", required=True, help="Input tsv file") # need to make sure all have the same number of residues
parser.add_argument("-o", "--outdir", required=True, help="Write output to this directory")
parser.add_argument("--min_plddt", help="Minimum pLDDT score to consider (default: %(default)s)", type=float, default=70.0)
parser.add_argument("--min_rmsd", help="Require selected models to be apart from each other by this value (default: %(default)s)", type=float, default=1.0)
parser.add_argument("--max_rmsd", help="Maximum RMSD to the reference structure. If -1, filter is not applied. To prevent the site from too much morphing, set it to around 5 (default: %(default)s)", type=float, default=-1)
parser.add_argument("--n_models", help="Number of models to select (default: %(default)s)", type=int, default=5) # the actual number of models selected may be less than this if the criteria are not met
parser.add_argument("--min_per_cluster", help="Minimum number of models per cluster (default: %(default)s)", type=int, default=1) # the actual number may be also less
# parser.add_argument("--dbscan_eps", type=float, default=2.0, help="(default: %(default)s)") # the unit is RMSD
parser.add_argument("--dbscan_min_samples", type=int, default=3, help="(default: %(default)s)")
args = parser.parse_args()

# load input data frame
df_in = pd.read_csv(args.input, sep="\t")

# Load structures
model_files = df_in["aligned_model_file"].tolist()
models = [parsePDB(p) for p in model_files]
df = pd.DataFrame(model_files, index=np.arange(len(models)), columns=["filename"])

site_residues = df_in["site_residue"].tolist()[0].split(",")
df['plddt_at_site'] = [models[i].select("name CA and resnum " + " ".join(site_residues)).getBetas().mean() for i in range(len(models))]
df['plddt_at_site'] = df['plddt_at_site'].round(2)
dist_mat = calc_distance_matrix(models, site_residues)

# max_rmsd filter needs to be applied before clustering
if args.max_rmsd > 0:
    df_in['rmsd_to_af_db'] = df_in['rmsd_to_af_db'].round(2)
    df = df.join(df_in['rmsd_to_af_db'])
    df = df[df['rmsd_to_af_db'] < args.max_rmsd]
    dist_mat = dist_mat[df.index, :][:, df.index]
    used_indices = df.index.tolist()

# DBSCAN clustering
# if all models are very similar, DBSCAN will return a single cluster
# if all models are distant, DBSCAN will return 0 clusters

# db = DBSCAN(eps=args.dbscan_eps, min_samples=args.dbscan_min_samples, metric="precomputed").fit(dist_mat)
db = HDBSCAN(min_cluster_size=args.dbscan_min_samples, allow_single_cluster=False, metric="precomputed").fit(dist_mat)
db.labels_
df['cluster'] = db.labels_

# select n_models, with at least min_per_cluster models per cluster
df_sel = df[(df['cluster'] != -1) & (df['plddt_at_site'] > args.min_plddt)]
df_sel = df_sel.sort_values(by='plddt_at_site', ascending=False)

print(f"{df_sel.shape[0]} out of {df.shape[0]} models considered")

selected = {}
ntot = 0
# make sure minimum number per cluster is met
for cid in df['cluster'].unique():
    selected[cid] = []
    df_cur = df_sel[df_sel['cluster'] == cid]
    n = 0
    for i, _ in df_cur.iterrows():
        # check if too similar to already selected models
        too_similar = False
        for j in selected[cid]:
            if args.max_rmsd > 0:
                if dist_mat[used_indices.index(i), used_indices.index(j)] < args.min_rmsd:
                    too_similar = True
                    break
            else:
                if dist_mat[i, j] < args.min_rmsd:
                    too_similar = True
                    break
        if too_similar:
            continue
        selected[cid].append(i)
        print(f"Model {i} from cluster {cid} selected")
        n += 1
        ntot += 1
        if n >= args.min_per_cluster:
            break # end the current cluster

# select more models to meet n_models:
for i, row in df_sel.iterrows():
    cid = row['cluster']
    # check if too similar to already selected models
    if i in selected[cid]:
        continue
    too_similar = False
    for j in selected[cid]:
        if args.max_rmsd > 0:
            if dist_mat[used_indices.index(i), used_indices.index(j)] < args.min_rmsd:
                too_similar = True
                break
        else:
            if dist_mat[i, j] < args.min_rmsd:
            # if dist_mat[i, j] < 0.25:
                too_similar = True
                break
    if too_similar:
        continue
    selected[cid].append(i)
    print(f"Model {i} from cluster {cid} selected")
    ntot += 1
    if ntot >= args.n_models:
        break

df['selected'] = False
for key, val in selected.items():
    for i in val:
        df.loc[i, 'selected'] = True

# calculate PCA
umapfit = umap.UMAP(metric='precomputed')
embed_result = umapfit.fit_transform(dist_mat)
# pca = sklearnPCA(n_components=2)
# embed_result = pca.fit_transform(dist_mat)
df['x'] = embed_result[:, 0]
df['y'] = embed_result[:, 1]
df['x'] = df['x'].round(2)
df['y'] = df['y'].round(2)

# add reference structures if provided
dist_to_ref = np.array([df_in["rmsd_to_af_db"].tolist()])
if args.max_rmsd > 0:
    dist_to_ref = dist_to_ref[:, used_indices]

# write output
plt.figure(figsize=(7,5))
palette = sns.color_palette("tab10", n_colors=len(df['cluster'].unique()))
if -1 in df['cluster'].unique():
    palette = ["lightgrey"] + palette[:-1]
sns.scatterplot(
    data=df, x='x', y='y', 
    size='plddt_at_site', hue='cluster', style='selected',
    markers=["X", "s"],
    sizes=(20, 60),
    palette=palette
)
# add reference structures
ref_embed = umapfit.transform(dist_to_ref)
plt.scatter(ref_embed[:, 0], ref_embed[:, 1], marker='*', color='black', s=100, label="Ref AF")
plt.legend(bbox_to_anchor=(1,1), frameon=False)
plt.tight_layout()

os.makedirs(args.outdir, exist_ok=True)
plt.savefig(os.path.join(args.outdir, "umap.png"), bbox_inches='tight')
df.to_csv(os.path.join(args.outdir, "model_selection.tsv"), sep="\t", index=False)

# copy the selected models
for i, row in df.iterrows():
    if row['selected']:
        os.system(f'cp {row["filename"]} {args.outdir}')
