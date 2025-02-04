#!/usr/bin/python3
# use Gaussian mixture inference to determine the number of Gaussian and the peak of each

import os, glob
import numpy as np
import pandas as pd
from sklearn.mixture import GaussianMixture

fs = sorted(glob.glob("*.pesto.tsv"))
domain_id = fs[0].split(".")[0]
outf = f"{domain_id}.peaks.tsv"
records = []

for f in fs:
    site_id = int(f.split(".")[1])
    df = pd.read_csv(f, sep="\t")
    X = np.array(df["pesto_score"])
    X = X.reshape(-1,1)
    np.random.shuffle(X)

    best_model = None
    best_bic = np.Inf
    for i in range(1, 7):
        gmm = GaussianMixture( n_components=i, n_init=20 ) # default n_init is 1 and not stable, often suggest different optimal i
        gmm.fit(X)
        bic = gmm.bic(X)
        print(f"n_components: {i}; BIC score: {bic:.2f}")
        if gmm.bic(X) < best_bic:
            best_model = gmm
            best_bic = bic
    
    means = best_model.means_.flatten()
    weights = best_model.weights_
    max_peak = np.argmax(best_model.means_)
    print(f"Select {len(means)} components; the maximum peak is {np.max(best_model.means_):.2f}")

    for j in range(len(means)):
        if j == max_peak:
            records.append( [ domain_id, site_id, means[j], weights[j], True ])
        else:
            records.append( [ domain_id, site_id, means[j], weights[j], False ] )

df_out = pd.DataFrame.from_records(records, columns=["Domain", "Site", "Mean", "Weight", "Max_peak"])
df_out.sort_values(["Site", "Mean"], inplace=True)
df_out["Mean"] = df_out["Mean"].round(3)
df_out["Weight"] = df_out["Weight"].round(3)
df_out.to_csv(outf, sep="\t", index=False)