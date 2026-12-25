
import pandas as pd
import scanpy as sc

sc.settings.figdir = "figures"

#Load AnnData object with marker analysis results
adata = sc.read_h5ad("results/adata_markers.h5ad")

#Define neuronal annotations based on marker expression and anatomical composition
cluster_annotations = {
    "0": "Putative glutamatergic",
    "1": "Cholinergic",
    "2": "Glycinergic-associated",
    "3": "Putative inhibitory",
    "4": "Putative glutamatergic",
    "5": "Putative glutamatergic",
    "6": "Putative glutamatergic",
    "7": "Putative glutamatergic",
    "8": "Putative glutamatergic",
    "9": "Unresolved",
    "10": "Unresolved",
    "11": "Unresolved",
    "12": "Cholinergic",
    "13": "Unresolved",
    "14": "Putative inhibitory",
    "15": "Putative inhibitory",
    "16": "Putative inhibitory",
    "17": "Putative glutamatergic",
}

#Assign cell-type labels to Leiden clusters
adata.obs["cell_type"] = (
    adata.obs["leiden_0.5"]
    .astype(str)
    .map(cluster_annotations)
)

#Verify all clusters received an annotation
assert adata.obs["cell_type"].notna().all()

print(adata.obs["cell_type"].value_counts())

#Visualize broad neuronal annotations
sc.pl.umap(
    adata,
    color="cell_type",
    size=12,
    legend_loc="right margin",
    show=False,
    save="_cell_type_annotations.png",
)

#Compare original Leiden clusters and annotations
sc.pl.umap(
    adata,
    color=["leiden_0.5", "cell_type"],
    size=12,
    wspace=0.5,
    show=False,
    save="_final_annotation_comparison.png",
)

#Export cluster annotations
annotation_table = pd.DataFrame(
    cluster_annotations.items(),
    columns=["leiden_0.5", "cell_type"],
)

annotation_table.to_csv(
    "results/leiden_0.5_cell_annotations.csv",
    index=False,
)

#Save annotated AnnData object
adata.write_h5ad("results/adata_annotated.h5ad")

print("Final annotation complete.")
