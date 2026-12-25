
from pathlib import Path

import pandas as pd
import scanpy as sc

from abc_atlas_access.abc_atlas_cache.abc_project_cache import (
    AbcProjectCache,
)

#Load our clustered cells
adata = sc.read_h5ad("results/adata_markers.h5ad")

#Initialize Allen's data cache
cache_dir = Path("data/abc_atlas")
abc_cache = AbcProjectCache.from_cache_dir(cache_dir)

#Load Allen's cell metadata
cell_metadata = abc_cache.get_metadata_dataframe(
    directory="WMB-10X",
    file_name="cell_metadata",
    dtype={"cell_label": str},
)

#Select only our cells using their unique cell labels
cell_metadata = cell_metadata.set_index("cell_label")

assert cell_metadata.index.is_unique

matched_cells = cell_metadata.reindex(adata.obs_names)

print("Cells in our analysis:", adata.n_obs)
print(
    "Cells matched to Allen:",
    matched_cells["cluster_alias"].notna().sum(),
)

#Check that every cell matched correctly
assert matched_cells["cluster_alias"].notna().all()

#Load Allen's taxonomy
taxonomy = abc_cache.get_metadata_dataframe(
    directory="WMB-taxonomy",
    file_name="cluster_to_cluster_annotation_membership_pivoted",
    keep_default_na=False,
)

taxonomy = taxonomy.set_index("cluster_alias")

#Map reference classifications to our cells
allen_labels = matched_cells[
    ["cluster_alias"]
].join(
    taxonomy[
        ["neurotransmitter", "class", "subclass"]
    ],
    on="cluster_alias",
    validate="many_to_one",
)

assert allen_labels["class"].notna().all()

#Add reference annotations without changing our clusters
for column in ["neurotransmitter", "class", "subclass"]:
    adata.obs[f"allen_{column}"] = allen_labels[
        column
    ].to_numpy()

#Compare our Leiden clusters with Allen's classes
class_counts = pd.crosstab(
    adata.obs["leiden_0.5"],
    adata.obs["allen_class"],
)

#Calculate the fraction of each class within each cluster
class_proportions = pd.crosstab(
    adata.obs["leiden_0.5"],
    adata.obs["allen_class"],
    normalize="index",
)

#Calculate subclass composition
subclass_proportions = pd.crosstab(
    adata.obs["leiden_0.5"],
    adata.obs["allen_subclass"],
    normalize="index",
)


#Calculate anatomical region composition per Leiden cluster
region_proportions = pd.crosstab(
    adata.obs["leiden_0.5"],
    adata.obs["anatomical_division_label"],
    normalize="index",
)

region_proportions.to_csv(
    "results/allen_cluster_region_proportions.csv"
)

#Find the dominant Allen subclass for each Leiden cluster
dominant_subclass = (
    adata.obs.groupby("leiden_0.5", observed=True)[
        "allen_subclass"
    ]
    .agg(lambda x: x.value_counts().idxmax())
)

#Shorten Allen subclass names for the UMAP legend
short_names = {
    "233 NLL-SOC Spp1 Glut": "NLL-SOC Glut",
    "261 HB Calcb Chol": "HB Chol",
    "278 NLL Gata3 Gly-Gaba": "NLL Gly-Gaba",
    "254 VCO Mafa Meis2 Glut": "VCO Glut",
    "313 CBX Purkinje Gaba": "Purkinje",
    "279 PSV Pax2 Gly-Gaba": "PSV Gly-Gaba",
    "157 RN Spp1 Glut": "RN Glut",
}

cluster_labels = {}

for cluster, subclass in dominant_subclass.items():
    if str(cluster) == "3":
        label = "Mixed inhibitory"
    else:
        label = short_names.get(subclass, subclass)

    cluster_labels[str(cluster)] = f"{cluster} | {label}"

#Assign display annotations without altering Leiden clusters
adata.obs["cluster_annotation"] = (
    adata.obs["leiden_0.5"]
    .astype(str)
    .map(cluster_labels)
)

assert adata.obs["cluster_annotation"].notna().all()

#Export full reference subclass and display labels
annotation_table = pd.DataFrame({
    "leiden_0.5": dominant_subclass.index.astype(str),
    "allen_subclass": dominant_subclass.values,
    "display_label": [
        cluster_labels[str(cluster)]
        for cluster in dominant_subclass.index
    ],
})

annotation_table.to_csv(
    "results/allen_cluster_annotations.csv",
    index=False,
)

#Plot reference-informed cluster labels
sc.settings.figdir = "figures"

sc.pl.umap(
    adata,
    color="cluster_annotation",
    legend_loc="right margin",
    size=12,
    show=False,
    save="_allen_cluster_annotations.png",
)

#Save annotated AnnData object
adata.write_h5ad(
    "results/adata_allen_reference.h5ad"
)

print("\nAllen reference comparison complete.")
