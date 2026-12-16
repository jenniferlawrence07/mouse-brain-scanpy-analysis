import scanpy as sc

adata = sc.read_h5ad("data/WMB-10XMulti-raw.h5ad")

#Doublet detection using scrublet
sc.pp.scrublet(adata, batch_key="sample")

#Normalization and log transformation

# Saving count data
adata.layers["counts"] = adata.X.copy()
# Normalizing to median total counts
sc.pp.normalize_total(adata)
# Logarithmize the data
sc.pp.log1p(adata)

#Feature selection and scaling
# Identify highly variable genes
sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="sample")
sc.pl.highly_variable_genes(adata)

#Dimensionality reduction and clustering
sc.tl.pca(adata)

#Test for the number of PCs to use
sc.pl.pca_variance_ratio(adata, n_pcs=50, log=True)

#Plot PCA
sc.pl.pca(
    adata,
    color=["sample", "sample", "pct_counts_mt", "pct_counts_mt"],
    dimensions=[(0, 1), (2, 3), (0, 1), (2, 3)],
    ncols=2,
    size=2,
)

#Neighborhood graph and clustering
sc.pp.neighbors(adata)
sc.tl.umap(adata)
sc.pl.umap(
    adata,
    color="sample",
    # Setting a smaller point size to get prevent overlap
    size=2,
)

#Clustering using Leiden algorithm

# Using the igraph implementation and a fixed number of iterations can be significantly faster,
# especially for larger datasets
sc.tl.leiden(adata, flavor="igraph", n_iterations=2)
sc.pl.umap(adata, color=["leiden"])
