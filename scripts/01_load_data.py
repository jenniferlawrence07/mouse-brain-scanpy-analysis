from __future__ import annotations
import anndata as ad
import pandas as pd
import scanpy as sc

adata = sc.read_h5ad("data/WMB-10XMulti-raw.h5ad")

print(adata)

print(adata.var.columns)
print(adata.obs.columns)
print(adata.obs.head())
print(adata.var.head())

# Check subdivisions of anatomical regions
print(adata.obs["anatomical_division_label"].value_counts())

print(adata.var_names[:10])
print(adata.var["gene_symbol"].head(10))