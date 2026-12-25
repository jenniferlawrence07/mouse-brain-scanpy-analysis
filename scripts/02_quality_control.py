import scanpy as sc
sc.settings.figdir = "figures"
adata = sc.read_h5ad("data/WMB-10XMulti-raw.h5ad")

#Mitochondrial genes
adata.var["mt"] = adata.var["gene_symbol"].str.startswith("mt-")

#Ribosomal genes
adata.var["ribo"] = adata.var["gene_symbol"].str.startswith(
    ("Rps", "Rpl")
)

#Hemoglobin genes
adata.var["hb"] = adata.var["gene_symbol"].str.startswith(
    ("Hba", "Hbb")
)
#Calculate QC metrics
sc.pp.calculate_qc_metrics(
    adata, qc_vars=["mt", "ribo", "hb"], inplace=True, log1p=True
)

for name in ["mt", "ribo", "hb"]:
    print(name, adata.var[name].sum(), "genes")
    print(adata.obs[f"pct_counts_{name}"].describe())

#Plot violin plots for QC metrics
sc.pl.violin(
    adata,
    ['n_genes_by_counts',
     'total_counts',
     'pct_counts_mt',
     'pct_counts_ribo',
     'pct_counts_hb'],
    jitter = 0.04,
    multi_panel = True,
    save = "_qc_metrics.png"
 )

#Scatter plots for QC metrics
sc.pl.scatter(adata, "total_counts", "n_genes_by_counts", color="pct_counts_mt", save = "_scatter_plot_qc_metrics.png")


#No additional cell-level filtering becausethe #
# Allen dataset was previously curated and all nuclei 
# had more than 2,000 detected genes.

# sc.pp.filter_cells(adata, min_genes=100) (uncomment if needed)

#Remove genes detected in fewer than three nuclei
sc.pp.filter_genes(adata, min_cells=3)

#Write results to file
adata.write_h5ad("results/adata_qc.h5ad")

#Save QC metrics to CSV
#Save QC metrics to CSV
qc_metrics = adata.obs[
    [
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt",
        "pct_counts_ribo",
        "pct_counts_hb",
    ]
]

qc_metrics.to_csv("results/qc_metrics.csv")