---
name: profile-clustering
description: >
  Trend clustering of protein (or phosphosite) profiles across ordered conditions
  such as a time course, dose series or developmental stages: fuzzy c-means
  (Mfuzz-style soft clustering with membership scores), k-means, or hierarchical
  clustering cut into k clusters. Use when a paper groups proteins by the shape of
  their profile and shows panels of cluster profiles. Standardises each profile
  (z-score), estimates the fuzzifier m (Schwammle & Jensen), can choose the number
  of clusters by silhouette and minimum centroid distance, and writes the
  membership table, the centroids and cluster profile panels with lines shaded by
  membership.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "clusters.csv"
  - "cluster_profiles.csv"
  - "cluster_centroids.csv"
  - "cluster_profiles.png"
  - "k_selection.csv"
  - "k_selection.png"
parameters:
  - name: input
    type: string
    description: Matrix with identifier columns and one numeric column per sample (log2 intensities or log ratios), usually already filtered to the proteins that change
    required: true
  - name: output_dir
    type: string
    description: Folder for the tables and plots
    required: true
  - name: method
    type: enum
    values: ["fuzzy", "kmeans", "hierarchical"]
    description: fuzzy = fuzzy c-means (Mfuzz, soft memberships); kmeans; hierarchical = tree cut into n_clusters
    default: "fuzzy"
  - name: n_clusters
    type: integer
    description: Number of clusters; 0 chooses the k with the highest silhouette between 2 and k_max
    default: "0"
  - name: k_max
    type: integer
    description: Largest number of clusters tried when choosing k
    default: "12"
  - name: scan_k
    type: boolean
    description: Write the k selection table and plot even when n_clusters is given
    default: "false"
  - name: group_dict
    type: string
    description: JSON of condition name to its replicate columns, conditions in order, e.g. {"0h":["a1","a2"],"2h":["b1","b2"],"8h":["c1","c2"]}. Replicates are averaged and the means are clustered
  - name: sample_order
    type: string
    description: Sample columns in order (comma- or space-separated), used when there is no group_dict; default is every numeric column in table order
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated
    default: "Protein Gene"
  - name: standardize
    type: enum
    values: ["zscore", "center", "none"]
    description: Per profile. zscore = mean 0 and SD 1 (Mfuzz standardise), center = subtract the mean, none = as given
    default: "zscore"
  - name: missing
    type: enum
    values: ["complete", "row_mean"]
    description: complete = only profiles with a value in every condition; row_mean = fill a profile's gaps with its own mean
    default: "complete"
  - name: min_sd
    type: number
    description: Drop profiles whose SD across the conditions is not above this (Mfuzz filter.std)
    default: "0"
  - name: fuzzifier
    type: number
    description: Fuzzifier m of fuzzy c-means (above 1); 0 estimates it from the size of the data (Schwammle & Jensen 2010, Mfuzz mestimate)
    default: "0"
  - name: min_membership
    type: number
    description: Membership from which a protein is marked a core member of its cluster (Mfuzz acore)
    default: "0.5"
  - name: linkage
    type: enum
    values: ["ward", "average", "complete"]
    description: Linkage of the hierarchical method
    default: "ward"
  - name: distance
    type: enum
    values: ["euclidean", "correlation"]
    description: Distance of the hierarchical method (ward needs euclidean)
    default: "euclidean"
  - name: seed
    type: integer
    description: Random seed for the starting centres
    default: "0"
  - name: title
    type: string
    description: Title above the panels
---

# Profile clustering

Groups proteins whose abundance moves the same way across ordered conditions, and draws one
panel per cluster.

```bash
python scripts/profile_clustering.py --input significant_log2.csv --output_dir clusters \
  --group_dict '{"0h":["a1","a2","a3"],"2h":["b1","b2","b3"],"8h":["c1","c2","c3"],"24h":["d1","d2","d3"]}' \
  --method fuzzy --n_clusters 6
```

## What it does

- **Conditions**: with `--group_dict`, the mean of each condition's replicates (missing values
  ignored), in the order written; otherwise the columns of `--sample_order`, or every numeric
  column in table order. At least three conditions.
- **Missing values**: `complete` or `row_mean`, stated in the log. Profiles that do not vary are
  dropped (they cannot be z-scored).
- **Standardisation**: z-score per profile by default, as `Mfuzz::standardise`.
- **fuzzy**: fuzzy c-means of Bezdek, written in numpy; five random starts from `--seed`, the
  one with the lowest objective is kept. The fuzzifier is `Mfuzz::mestimate` unless given. Each
  protein goes to the cluster of its highest membership; `core` marks membership ≥
  `--min_membership`.
- **kmeans**: scikit-learn `KMeans`, 10 starts. **hierarchical**: scipy `linkage` and a cut into
  `n_clusters`.
- **Choice of k** (`--n_clusters 0` or `--scan_k`): for each k from 2 to `k_max` the mean
  silhouette (of the hard assignment; on at most 2000 profiles) and the minimum distance between
  two centroids (Schwammle & Jensen; Euclidean, as `Mfuzz::Dmin`). The k with the highest
  silhouette is used when none is given; the minimum centroid distance is for you to read (look
  for the k after which it drops).
- Clusters are numbered by size, 1 the largest.

## Output files (in `output_dir`)

- `clusters.csv` — identifier columns, `cluster`, `membership` (1 for the hard methods), `core`,
  and for fuzzy `membership_1` … `membership_k`.
- `cluster_profiles.csv` — the same proteins with `cluster`, `membership`, `core` and their
  standardised values per condition (the plotted lines).
- `cluster_centroids.csv` — `cluster`, `n_proteins`, `n_core`, and the centre per condition
  (a matrix `profile-line-plot` can draw with `--id_columns "cluster n_proteins n_core"`).
- `cluster_profiles.png` — one panel per cluster, lines shaded by membership, centre in black.
- `k_selection.csv`, `k_selection.png` — `k`, `silhouette`, `min_centroid_distance`, `chosen`.

## How it differs from the original programs

- Mfuzz (e1071 `cmeans`) runs one random start and stops on the change of the objective; here
  five starts are run and iteration stops when no centre moves by more than 1e-8, so memberships
  agree with Mfuzz up to the local optimum reached and the numbering of clusters.
- `cluster::fanny` (used by some papers for "fuzzy c-means") is a different algorithm with a
  default exponent of 2; use `--fuzzifier 2` to come close, not to reproduce it.
- Mfuzz fills missing values by k-nearest neighbours (`fill.NA`); here only `row_mean`.

## What it does not do

- It does not test which proteins change: filter first (`statistical-testing` ANOVA,
  `filter-table`), since clustering every protein mostly clusters noise.
- No enrichment of the clusters (`pathway-enrichment` on each cluster's proteins), no heatmap
  (`deg-heatmap`), no self-organising maps, no automatic reading of the minimum centroid distance.
