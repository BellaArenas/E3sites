
- [Analyze ligandability metrics for ranking
  sites](#analyze-ligandability-metrics-for-ranking-sites)
  - [Load information about sites](#load-information-about-sites)
  - [Site-scoring metrics](#site-scoring-metrics)
    - [SiteMap score](#sitemap-score)
    - [MxMD score](#mxmd-score)
  - [AUC Plot](#auc-plot)
  - [Control on volumes](#control-on-volumes)
  - [Individual data points](#individual-data-points)
  - [Summary](#summary)

# Analyze ligandability metrics for ranking sites

In this notebook, we will analyze some metrics for ranking sites based
on their ligandability. First, we should define some sites as ligandable
and non-ligandable. We will experiment a few different definitions here.

``` r
library(reticulate)
library(tidyverse)
library(ggplot2)
library(magrittr)
library(pROC)
library(ggrepel)
```

## Load information about sites

One way to define <u>ligandable sites</u> is to use an internal curated
list, for which we have some experimental data to verify their
ligandability. Another is to use all the known liganded sites in the PDB
for the E3 ligases in the scope of our analysis. Now, we will load data
for both of these definitions.

``` r
df_pos_site_internal <- read_csv("inputs/positive_sites_internal.csv", col_names = F)
names(df_pos_site_internal) = c("symbol", "uniprot", "domain_id", "site_id")
df_pos_site_internal$source = "curated"
sprintf("Loaded %d curated positive sites", nrow(df_pos_site_internal))
```

    [1] "Loaded 14 curated positive sites"

``` r
df_e3_site <- read_tsv("inputs/e3site_features.tsv") %>%
  filter(Feature=="SiteMap") 

# this table does not have gene names, do some mapping
df_e3_struct <- read_tsv("inputs/e3site_structures.tsv")
df_e3_site$symbol = df_e3_struct$Symbol[match(df_e3_site$`Model ID`, df_e3_struct$Model)]

df_e3_site %<>%
  mutate(
    domain_id = as.numeric(str_replace(str_split_i(Hotspot, "_", 1), "D", "")),
    site_id = as.numeric(str_split_i(Hotspot, "_", 2))
  ) %>% 
  mutate(
    unique_id = paste(symbol, domain_id, site_id, sep = "_")
  )
```

Each site may have multiple structures. Ideally, should only use the AF
structures to ensure fair comparison between SiteMap scores and MxMD
scores. However, 4 out of 14 curated sites are not represented in the AF
structures - thus no SiteMap scores were recorded. Therefore we use the
AF structure when possible, otherwise use the maximum value of SiteMap
scores from all structures.

``` r
df_e3_site$source = "PDB"
df_e3_site$source[str_starts(df_e3_site$`Model ID`, "AF")] = "AF"

df_e3_site %<>% 
  arrange(source, desc(SiteScore)) %>% 
  distinct(unique_id, .keep_all = T)

sprintf("There are %d site groups for all E3", nrow(df_e3_site))
```

    [1] "There are 3743 site groups for all E3"

``` r
df_pos_site_pdb<- df_e3_site %>%
  filter(
    !is.na(`Liganded (related structures)`)
    ) %>%
  select(
    `symbol`, `domain_id`, `site_id`
  )
df_pos_site_pdb$source = "automatic"

sprintf("There are %d site groups with known ligands", nrow(df_pos_site_pdb))
```

    [1] "There are 37 site groups with known ligands"

``` r
df_pos_site_extend <- df_pos_site_internal %>%
  bind_rows(df_pos_site_pdb) %>% 
  distinct(symbol, domain_id, site_id, .keep_all = T) %>%
  mutate(
    unique_id = paste(symbol, domain_id, site_id, sep = "_")
  )

df_pos_site_internal = df_pos_site_extend %>% filter(source == "curated")
```

Summary statistics:

``` r
n_ligase = df_pos_site_extend %>% distinct(symbol) %>% nrow()
n_site = df_pos_site_extend %>% nrow()
n_site_internal = df_pos_site_internal %>% nrow()

sprintf("Found %d liganded sites from %d ligases, %d sites from internal curation", n_site, n_ligase, n_site_internal)
```

    [1] "Found 45 liganded sites from 28 ligases, 14 sites from internal curation"

The internally curated ones may be of higher quality. For example, CRBN
1_4 and 1_14 is quite close to but not overlap very well with the ligand
in a few structures. The automatic classifier may be too permissive and
has a few positives.

For now, the automatic definition has other caveats such as not able to
determine sites bound by peptide ligands. Only small molecule ligands
are considered for now. Also, the statistics will certainly change if
considering the new updates in the PDB.

How to define a site as non-ligandable? The question is more difficult,
as it is hard to prove that a site is really not ligandable vs. the
ligand has not been discovered.

One approach is to use all the sites that are not in the positive set as
the background; the other is to use all the non-positive sites drawn
from the same ligases of the positive sites. The assumption of the
latter is that discovering one binding site in a protein may negatively
correlate with the presence of other binding sites in the same protein.

We use the previously loaded data frame to construct the negative set:

``` r
# contrast 1 and 2 are two different definition of negative backround
# int vs. ext are two different definitions of positive sites: using only curated ones vs. using additional liganded sites in the PDB

df_e3_site$contrast1.curated = NA
df_e3_site$contrast2.curated = NA

df_e3_site$contrast1.curated[ df_e3_site$unique_id %in% df_pos_site_internal$unique_id ] = 1
df_e3_site$contrast1.curated[ ! df_e3_site$unique_id %in% df_pos_site_internal$unique_id ] = 0

df_e3_site$contrast2.curated[ df_e3_site$unique_id %in% df_pos_site_internal$unique_id ] = 1
df_e3_site$contrast2.curated[ 
  (df_e3_site$symbol %in% df_pos_site_internal$symbol) &
  (! df_e3_site$unique_id %in% df_pos_site_internal$unique_id) 
  ] = 0

df_e3_site$contrast1.extended = NA
df_e3_site$contrast2.extended = NA

df_e3_site$contrast1.extended[ df_e3_site$unique_id %in% df_pos_site_extend$unique_id ] = 1
df_e3_site$contrast1.extended[ ! df_e3_site$unique_id %in% df_pos_site_extend$unique_id ] = 0

df_e3_site$contrast2.extended[ df_e3_site$unique_id %in% df_pos_site_extend$unique_id ] = 1
df_e3_site$contrast2.extended[ 
  (df_e3_site$symbol %in% df_pos_site_extend$symbol) &
  (! df_e3_site$unique_id %in% df_pos_site_extend$unique_id) 
  ] = 0
```

For clarity, here we print the number of positives and negatives in each
contrast:

``` r
# Use do.call to dynamically pass the vector values to sprintf
t1<- do.call(sprintf, c("All negatives %d; internally curated positives %d.", as.list(table(df_e3_site$contrast1.curated))))
t2<- do.call(sprintf, c("Same-gene negatives %d; internally curated positives %d.", as.list(table(df_e3_site$contrast2.curated))))
t3<- do.call(sprintf, c("All negatives %d; extended positives %d.", as.list(table(df_e3_site$contrast1.extended))))
t4<- do.call(sprintf, c("Same-gene negatives %d; extended positives %d.", as.list(table(df_e3_site$contrast2.extended))))

cat("No. positives/negatives in each setting:\n" ,t1, "\n", t2, "\n", t3, "\n", t4, "\n")
```

    No. positives/negatives in each setting:
     All negatives 3729; internally curated positives 14. 
     Same-gene negatives 102; internally curated positives 14. 
     All negatives 3698; extended positives 45. 
     Same-gene negatives 213; extended positives 45. 

## Site-scoring metrics

``` r
# here we define a function to calculate AUROC
calcAUROC <- function(df, score_col, contrast_col) {
  df <- df %>% filter(!is.na(.data[[score_col]])) %>% filter(!is.na(.data[[contrast_col]]))
  roc_curve <- roc(df[[contrast_col]], df[[score_col]])
  auroc_value <- auc(roc_curve)
  return(
    list(roc_data = roc_curve, auroc_value = auroc_value)
  )
}
```

### SiteMap score

A naive way to score sites is to use the SiteMap scores, which is
calculated by the Schrodinger SiteMap program. The two main scores are
“SiteScore” and “Dscore”. Both are highly affected by site volumes. See
details
[here](https://learn.schrodinger.com/private/edu/release/2023-4/Documentation/html/sitemap/sitemap_user_manual/sitemap_methodology_evaluate_sites.htm).

### MxMD score

The MxMD score is calculated by the MxMD program; they can be found in
the log files. The MxMD score can be easily normalized to remove the
effect of site volumes. The normalized MxMD score is basically the same
as “solvent density”. See
[here](https://learn.schrodinger.com/private/edu/release/2023-4/Documentation/html/mxmd/mxmd_command_reference/mxmd_analysis.html?Highlight=mxmd)
for the details.

Now parse the MxMD scores from some precomputed data; we can calculate
AUROC for both of raw and normalized MxMD scores.

``` r
df_mxmd = read_tsv("inputs/mxmd_score_all.tsv") %>% 
  mutate(symbol = df_e3_struct$Symbol[match(uniprot, df_e3_struct$Uniprot)]) %>%
  mutate(unique_id = paste(symbol, domain_id, Hotspot_id, sep = "_"))


df_e3_site$mxmd_score = df_mxmd$`MXMD score`[match(df_e3_site$unique_id, df_mxmd$unique_id)]
df_e3_site$norm_mxmd_score = df_mxmd$`Norm MXMD score`[match(df_e3_site$unique_id, df_mxmd$unique_id)]
df_e3_site$mxmd_volume = df_mxmd$Volume[match(df_e3_site$unique_id, df_mxmd$unique_id)]
```

Now we calculate AUROC for all combinations of scores and
positive/negative settings:

``` r
scores = c("SiteScore", "Dscore", "mxmd_score", "norm_mxmd_score")
contrast = c("contrast1.curated", "contrast2.curated", "contrast1.extended", "contrast2.extended")
grid = expand.grid(scores, contrast)
```

``` r
all_roc_data = list()
for (i in 1:nrow(grid)) {
  score_col = as.character(grid[i, 1])
  contrast_col = as.character(grid[i, 2])
  all_roc_data[[paste(score_col, contrast_col, sep=".")]] = calcAUROC(df_e3_site, score_col, contrast_col)
}
```

## AUC Plot

Now make a plot to compare the AUROC values of different scores.

``` r
all_auroc_value = sapply(all_roc_data, function(x) x$auroc_value)
df_auroc_value = data.frame(
  id = names(all_auroc_value),
  auroc = all_auroc_value
)

df_auroc_value$Score = NA
df_auroc_value$Score[grep("SiteScore", df_auroc_value$id)] = "SiteScore"
df_auroc_value$Score[grep("Dscore", df_auroc_value$id)] = "Dscore"
df_auroc_value$Score[grep("mxmd", df_auroc_value$id)] = "MxMD score"
df_auroc_value$Score[grep("norm_mxmd", df_auroc_value$id)] = "Normalized MxMD score"

df_auroc_value$Positives = "extended"
df_auroc_value$Negatives = "all"

df_auroc_value$Positives[grep("curated", df_auroc_value$id)] = "curated"
df_auroc_value$Negatives[grep("contrast2", df_auroc_value$id)] = "same-gene"

df_auroc_value$positive.negative = paste(df_auroc_value$Positives, df_auroc_value$Negatives, sep = "\n")
```

``` r
plot <- ggplot(df_auroc_value, aes(x = positive.negative, y = auroc, color = Score, group = Score)) +
  geom_line() +
  geom_point() +
  labs(
    x = "Settings of P/N",
    y = "AUROC",
    color = "Score"
  ) +
  theme_minimal()
plot
```

![](site_analysis_files/figure-commonmark/unnamed-chunk-14-1.png)

From the above, we can see that MxMD score may be the best score in most
of the settings; however, SiteScore also has decent performance.
Normalized MxMD score (solvent density) is not doing well, indicating
the site volume is still a critical feature to distinguish positive
sites.

Check the shape of the AUROC curves:

``` r
plot.roc(
  all_roc_data[["SiteScore.contrast2.curated"]]$roc_data, main = "ROC Curve with AUROC", col="magenta",
)
lines.roc(all_roc_data[["mxmd_score.contrast2.curated"]]$roc_data,col="forestgreen", print.auc=T)
lines(all_roc_data[["norm_mxmd_score.contrast2.curated"]]$roc_data,col="blue")
legend("bottomright", legend = c("Site score", "MxMD score", "Normalized MxMD score"),
       col = c("magenta", "forestgreen", "blue"), lty = 2)
```

![](site_analysis_files/figure-commonmark/unnamed-chunk-15-1.png)

## Control on volumes

It may be possible the AUC favors metrics that are correlated with
volumes, because the negative data contains a lot of sites with small
volumes. It is worth checking if the ranking of the metrics is
consistent when we only consider the sites whose volumes are above a
certain threshold.

First, figure out the volumes of positive sites:

``` r
df_score_curate = df_e3_site[df_e3_site$contrast1.curated==1,c("unique_id", "volume", "mxmd_volume", "SiteScore", "Dscore", "mxmd_score", "norm_mxmd_score")]

df_e3_site_v = df_e3_site %>% 
  filter(
    ( volume >= min(df_score_curate$volume) ) &
    ( mxmd_volume >= min(df_score_curate$mxmd_volume) )
  )
sprintf("Number of sites after filtering: %d", nrow(df_e3_site_v))
```

    [1] "Number of sites after filtering: 2726"

``` r
all_roc_data_v = list()
for (i in 1:nrow(grid)) {
  score_col = as.character(grid[i, 1])
  contrast_col = as.character(grid[i, 2])
  all_roc_data_v[[paste(score_col, contrast_col, sep=".")]] = calcAUROC(df_e3_site_v, score_col, contrast_col)
}
```

``` r
all_auroc_value = sapply(all_roc_data_v, function(x) x$auroc_value)
df_auroc_value = data.frame(
  id = names(all_auroc_value),
  auroc = all_auroc_value
)

df_auroc_value$Score = NA
df_auroc_value$Score[grep("SiteScore", df_auroc_value$id)] = "SiteScore"
df_auroc_value$Score[grep("Dscore", df_auroc_value$id)] = "Dscore"
df_auroc_value$Score[grep("mxmd", df_auroc_value$id)] = "MxMD score"
df_auroc_value$Score[grep("norm_mxmd", df_auroc_value$id)] = "Normalized MxMD score"

df_auroc_value$Positives = "extended"
df_auroc_value$Negatives = "all"

df_auroc_value$Positives[grep("curated", df_auroc_value$id)] = "curated"
df_auroc_value$Negatives[grep("contrast2", df_auroc_value$id)] = "same-gene"

df_auroc_value$positive.negative = paste(df_auroc_value$Positives, df_auroc_value$Negatives, sep = "\n")
```

``` r
plot <- ggplot(df_auroc_value, aes(x = positive.negative, y = auroc, color = Score, group = Score)) +
  geom_line() +
  geom_point() +
  labs(
    x = "Settings of P/N",
    y = "AUROC",
    color = "Score"
  ) +
  theme_minimal()
plot
```

![](site_analysis_files/figure-commonmark/unnamed-chunk-19-1.png)

Normalized MxMD score (solvent density) still does not look good.

## Individual data points

Now, make plots to show values for individual scores for the curated
positive examples, to look for tie-breakers (e.g. folks may favor a
metric that prefer CRBN to DCAF15).

``` r
p <- ggplot(df_score_curate, aes(x = mxmd_score, y = SiteScore)) +
  geom_point() +
    geom_smooth(method = "lm", se = F, color = "grey", linetype = "dashed") +
  geom_text_repel(aes(label = unique_id)) +
  labs(
    x = "MxMD score",
    y = "SiteScore"
  ) + theme_bw()
p
```

![](site_analysis_files/figure-commonmark/unnamed-chunk-20-1.png)

Both metrics believe CRBN is better than DCAF15. The correlation between
the two metrics is not very strong, so it is possible that the two
metrics are capturing different aspects of the binding sites.

SiteScore does not like VHL (how is the binary affinity of the VHL
ligands?). MxMD score does not think FEM1C and ZYG11B are very
promising, which could be wrong.

## Summary

Overall, it seems the SiteScore is still a good metric to represent the
ligandability of the binding sites. Normalized MxMD score (solvent
density) is not doing well, indicating the site volume is still a
critical feature to distinguish positive sites. The correlation between
SiteScore and MxMD score is not very strong, so it is possible that the
two metrics are capturing different aspects of the binding sites. MxMD
score performs slightly better than SiteScore according to AUROC, but
the difference is not very significant.

It is worth to point out the SiteScore values are based on the
volumetric constraints determined by MxMD results. In the past we have
shown simply running SiteMap on static structures would not give very
good results - known by many computational chemists - that is, sites are
often in weird shapes and the maximum number of sites in a structure
needs to be set arbitrarily, which is not correct.
