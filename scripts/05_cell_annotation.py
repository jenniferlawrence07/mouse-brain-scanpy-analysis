
import pandas as pd
import scanpy as sc

sc.settings.figdir = "figures"

#Load clustered AnnData object
adata = sc.read_h5ad("results/adata_clustered.h5ad")

#Verify required annotations
print(adata.obs["leiden_0.5"].value_counts())
print(adata.var[["gene_symbol"]].head())

#Identify marker genes for each Leiden cluster
#Assumes adata.X contains log-normalized expression
sc.tl.rank_genes_groups(
    adata,
    groupby="leiden_0.5",
    method="wilcoxon",
    use_raw=False,
)

#Visualize the top three ranked genes per cluster
sc.pl.rank_genes_groups_dotplot(
    adata,
    n_genes=3,
    gene_symbols="gene_symbol",
    standard_scale="var",
    use_raw=False,
    show=False,
    save="_ranked_markers.png",
)

#Examine the top ranked genes for cluster 0
cluster_0 = sc.get.rank_genes_groups_df(
    adata,
    group="0",
    gene_symbols="gene_symbol",
)

print(cluster_0.head(10))

#Export ranked marker genes for all clusters
all_markers = []

for cluster in adata.obs["leiden_0.5"].cat.categories:
    markers = sc.get.rank_genes_groups_df(
        adata,
        group=cluster,
        gene_symbols="gene_symbol",
    )

    markers["cluster"] = cluster
    all_markers.append(markers)

all_markers = pd.concat(all_markers, ignore_index=True)

all_markers.to_csv(
    "results/leiden_0.5_ranked_markers.csv",
    index=False,
)

#Reference markers for mouse-brain cell populations
marker_genes = {
    "Glutamatergic": ["Slc17a7", "Slc17a6"],
    "GABAergic": ["Gad1", "Gad2", "Slc32a1"],
    "Glycinergic": ["Slc6a5", "Slc32a1", "Slc6a9"],
    "Cholinergic": ["Chat", "Slc18a3"],
    "Dopaminergic": ["Th", "Ddc", "Slc6a3"],
    "Serotonergic": ["Tph2", "Slc6a4"],
    "Purkinje": ["Pcp2", "Calb1", "Grid2"],
}

#Check whether the reference markers exist in the dataset
available = set(adata.var["gene_symbol"].dropna())

marker_genes = {
    cell_type: [gene for gene in genes if gene in available]
    for cell_type, genes in marker_genes.items()
}

marker_genes = {
    cell_type: genes
    for cell_type, genes in marker_genes.items()
    if genes
}

#Visualize expression of known cell-type markers
sc.pl.dotplot(
    adata,
    marker_genes,
    groupby="leiden_0.5",
    gene_symbols="gene_symbol",
    use_raw=False,
    standard_scale="var",
    show=False,
    save="_neuronal_markers.png",
)

#Examine anatomical composition of Leiden clusters
region_composition = pd.crosstab(
    adata.obs["leiden_0.5"],
    adata.obs["anatomical_division_label"],
    normalize="index",
)

print(region_composition.round(2))

#Export anatomical composition
region_composition.to_csv(
    "results/leiden_0.5_region_composition.csv"
)

#Save AnnData object with marker analysis results
adata.write_h5ad("results/adata_markers.h5ad")

print("Cell marker analysis complete.")
