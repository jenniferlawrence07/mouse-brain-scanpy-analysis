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

