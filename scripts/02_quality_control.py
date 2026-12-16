import scanpy as sc

adata = sc.read_h5ad("data/WMB-10XMulti-raw.h5ad")

#Mitochondrial genes 
adata.var['mt'] = adata.var_names.str.startswith('mt-')

#Ribsomal genes
adata.var['ribo'] = adata.var_names.str.startswith(('RPS', 'RPL'))

#Hemoglobin genes
adata.var["hb"] = adata.var_names.str.contains("^HB[^(P)]")

#Calculate QC metrics
sc.pp.calculate_qc_metrics(
    adata, qc_vars=["mt", "ribo", "hb"], inplace=True, log1p=True
)

#Plot violin plots for QC metrics
sc.pl.violin(
    adata,
    ['n_genes_by_counts',
    'total_counts',
    'pct_counts_mt'],
    jitter = 0.04,
    multi_panel = True
 )

#Scatter plots for QC metrics
sc.pl.scatter(adata, "total_counts", "n_genes_by_counts", color="pct_counts_mt")

#Filtering cells based on QC metrics
sc.pp.filter_cells(adata, min_genes=100) #cells with at leats 100 genes expressed
sc.pp.filter_genes(adata, min_cells=3) # genes detected in at least 3 cells

#Write results to file
adata.write_h5ad("results/adata_qc.h5ad")
