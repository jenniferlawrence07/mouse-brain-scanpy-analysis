import scanpy as sc

sc.settings.figdir = "figures"

adata = sc.read_h5ad("results/adata_qc.h5ad")

#Normalization and log transformation

#Preserve unnormalized counts
adata.layers["counts"] = adata.X.copy()

#Normalize to median total counts
sc.pp.normalize_total(adata)

#Log transformation
sc.pp.log1p(adata)

#Feature selection
sc.pp.highly_variable_genes(adata, n_top_genes=2000)

sc.pl.highly_variable_genes(
    adata,
    show=False,
    save="_highly_variable_genes.png",
)

#Dimensionality reduction
sc.tl.pca(adata)

#Examine variance explained by principal components
sc.pl.pca_variance_ratio(
    adata,
    n_pcs=50,
    log=True,
    show=False,
    save="_.png",
)

#Examine PCA by sequencing library
sc.pl.pca(
    adata,
    color="library_label",
    size=12,
    legend_fontsize=6,
    show=False,
    save="_library_label.png",
)

#Examine PCA by anatomical division
sc.pl.pca(
    adata,
    color="anatomical_division_label",
    size=12,
    show=False,
    save="_anatomical_division.png",
)

#Examine the number of nuclei per sequencing library
print(adata.obs["library_label"].value_counts())

#Save preprocessed AnnData object
adata.write_h5ad("results/adata_preprocessed.h5ad")