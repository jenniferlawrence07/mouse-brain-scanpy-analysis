import scanpy as sc

adata = sc.read_h5ad("results/adata_clustered.h5ad")

sc.tl.rank_genes_groups(
    adata,
    groupby="leiden",
    method="wilcoxon",
    use_raw=False,
)
sc.pl.rank_genes_groups_dotplot(
    adata,
    n_genes=3,
    gene_symbols="gene_symbol",
    standard_scale="var",
)

cluster_0 = sc.get.rank_genes_groups_df(
    adata,
    group="0",
    gene_symbols="gene_symbol",
)

print(cluster_0.head(10))
# Reference marker genes 
# for mouse-brain cell populations
marker_genes = {
    "Excitatory neurons": ["Slc17a7", "Slc17a6"],
    "Inhibitory neurons": ["Gad1", "Gad2"],
    "Astrocytes": ["Aqp4", "Aldh1l1", "Gfap"],
    "Microglia": ["P2ry12", "Cx3cr1"],
    "Oligodendrocytes": ["Mbp", "Plp1"],
    "OPCs": ["Pdgfra", "Cspg4"],
}
    
sc.pl.dotplot(adata, marker_genes, groupby="leiden", gene_symbols= "gene_symbol")
