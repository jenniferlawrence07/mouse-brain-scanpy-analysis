import scanpy as sc

adata = sc.read_h5ad("data/WMB-10XMulti-raw.h5ad")

#Doublet detection using scrublet
#sc.pp.scrublet(adata, batch_key="sample")

#Normalization and log transformation

# Saving count data
adata.layers["counts"] = adata.X.copy()
# Normalizing to median total counts
sc.pp.normalize_total(adata)
# Logarithmize the data
sc.pp.log1p(adata)

#Feature selection and scaling
# Identify highly variable genes
sc.pp.highly_variable_genes(adata, n_top_genes=2000)
sc.pl.highly_variable_genes(adata)

#Dimensionality reduction and clustering
sc.tl.pca(adata)

#Test for the number of PCs to use
sc.pl.pca_variance_ratio(adata, n_pcs=50, log=True)

#Plot PCA
sc.pl.pca(
    adata,
    color=["library_label", "library_label"],
    dimensions=[(0, 1), (2, 3)],
    ncols=2,
    size=2,
)

print(adata.obs["library_label"].value_counts())

sc.tl.pca(adata)

adata.write_h5ad("results/adata_preprocessed.h5ad")
