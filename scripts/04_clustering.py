import scanpy as sc

sc.settings.figdir = "figures"

adata = sc.read_h5ad("results/adata_preprocessed.h5ad")

#Neighborhood graph and UMAP
sc.pp.neighbors(adata, n_pcs=20, use_rep="X_pca")
sc.tl.umap(adata)

#Examine sequencing libraries
sc.pl.umap(
    adata,
    color="library_label",
    size=12,
    legend_fontsize=6,
    show=False,
    save="_library_label.png",
)

#Clustering using Leiden algorithm and different resolutions
for resolution in [0.2, 0.5, 1.0]:
    sc.tl.leiden(
        adata,
        resolution=resolution,
        key_added=f"leiden_{resolution}",
        flavor="igraph",
        n_iterations=2,
        random_state=42,
    )

#Compare clustering resolutions
sc.pl.umap(
    adata,
    color=["leiden_0.2", "leiden_0.5", "leiden_1.0"],
    legend_loc="on data",
    size=12,
    show=False,
    save="_clustering_resolutions.png",
)

#Visualize anatomical divisions
sc.pl.umap(
    adata,
    color="anatomical_division_label",
    size=12,
    show=False,
    save="_anatomical_division.png",
)

#Reassess quality of clusters by plotting QC metrics on UMAP
sc.pl.umap(
    adata,
    color=[
        "leiden_1.0",
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt",
    ],
    wspace=0.5,
    ncols=2,
    size=12,
    show=False,
    save="_quality_control.png",
)

#Save clustered AnnData object
adata.write_h5ad("results/adata_clustered.h5ad")