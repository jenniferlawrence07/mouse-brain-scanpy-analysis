import scanpy as sc

adata = sc.read_h5ad("data/WMB-10XMulti-raw.h5ad")

#Neighborhood graph and clustering
sc.pp.neighbors(adata)
sc.tl.umap(adata)

sc.pl.umap(
    adata,
    color="library_label",
    # Setting a smaller point size to get prevent overlap
    size=2,
)

#Clustering using Leiden algorithm

# Using the igraph implementation and a fixed number of iterations can be significantly faster,
# especially for larger datasets
sc.tl.leiden(adata, flavor="igraph", n_iterations=2)
sc.pl.umap(adata, color=["leiden"])

#Reassess quality of clusters by plotting QC metrics on UMAP
sc.pl.umap(
    adata,
    color=["leiden", "predicted_doublet", "doublet_score"],
    # increase horizontal space between panels
    wspace=0.5,
    size=3,
)

sc.pl.umap(
    adata,
    color=["leiden", "log1p_total_counts", "pct_counts_mt", "log1p_n_genes_by_counts"],
    wspace=0.5,
    ncols=2,
)
