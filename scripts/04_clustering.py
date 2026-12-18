import scanpy as sc

adata = sc.read_h5ad("results/adata_preprocessed.h5ad")

#Neighborhood graph and clustering
sc.pp.neighbors(adata, n_pcs=20, use_rep="X_pca") #can use variance plot to help determine number of PCs to use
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
    color=["library_label", "leiden"],
    # increase horizontal space between panels
    wspace=0.5,
    size=3,
)

sc.pl.umap(
    adata,
    color=["leiden", "library_label", "n_genes_by_counts", "total_counts"],
    wspace=0.5,
    ncols=2,
)

adata.write_h5ad("results/adata_clustered.h5ad")

