#Mitochondrial genes 
adata.var['mt'] = adata.var_names.str.startswith('MT-')

#Ribsomal genes
adata.var['ribo'] = adata.var_names.str.startswith(('RPS', 'RPL'))

#Hemoglobin genes
adata.var["hb"] = adata.var_names.str.contains("^HB[^(P)]")

sc.pp.calculate_qc_metrics(
    adata, qc_vars=["mt", "ribo", "hb"], inplace=True, log1p=True
)
 sc.pl.violin(
    adata,


 )

