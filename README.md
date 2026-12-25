
# Mouse Brain Single-Cell Transcriptomic Analysis Using Scanpy

An exploratory single-cell transcriptomic analysis of the Allen Brain Cell Atlas (ABC Atlas) mouse-brain dataset using Python, Scanpy, and the Allen Institute's published cell-type taxonomy.

## Project Overview

This project was developed to gain practical experience in single-cell RNA-seq analysis, including quality control, preprocessing, dimensionality reduction, unsupervised clustering, marker-gene identification, and cell-type annotation.

The analysis combines an independent Scanpy workflow with reference-based annotation using the Allen Brain Cell Atlas to investigate how computationally identified clusters correspond to established neuronal populations.

This is an educational reanalysis of an existing dataset rather than an independent biological discovery study.

## Dataset

- **Source:** Allen Brain Cell Atlas
- **Dataset:** WMB-10XMulti
- **Species:** *Mus musculus*
- **Cells analyzed:** 1,687
- **Genes in original expression matrix:** 32,285

The dataset contains transcriptomic profiles from multiple anatomical divisions of the mouse brain, including:

- Cerebellum (CB)
- Hippocampal formation (HPF)
- Isocortex
- Midbrain (MB)
- Medulla (MY)
- Olfactory areas (OLF)
- Pons (P)

Anatomical representation is uneven across the dataset and should not be interpreted as representative of whole-brain cellular composition.

[Official Allen dataset documentation](https://alleninstitute.github.io/abc_atlas_access/descriptions/WMB-10XMulti.html)

## Analysis Workflow

### 1. Data Loading and Exploration

- Imported the expression matrix as an AnnData object.
- Examined gene identifiers, cell metadata, sequencing library labels, and anatomical division labels.
- Preserved original Allen cell identifiers for subsequent reference integration.

### 2. Quality Control

- Calculated cell-level and gene-level quality-control metrics.
- Examined total counts, detected genes, and mitochondrial, ribosomal, and hemoglobin-associated expression.
- Visualized QC metrics using violin plots and scatter plots.
- Applied gene filtering; excluded cell, it was unesscary for this dataset following QC. 

Supporting QC visualizations are available in the [figures directory](figures/).

### 3. Preprocessing and Dimensionality Reduction

- Preserved count data in a separate AnnData layer.
- Normalized and log-transformed expression values.
- Identified highly variable genes.
- Performed principal component analysis (PCA).
- Examined explained variance and the distribution of sequencing libraries and anatomical divisions.

![PCA explained variance](figures/pca_variance_ratio_.png)

*Figure 1. Explained variance across principal components, examined to inform dimensionality selection for downstream clustering.*

### 4. Unsupervised Clustering

- Constructed a neighborhood graph using 20 principal components.
- Generated UMAP embeddings.
- Evaluated Leiden clustering at resolutions of 0.2, 0.5, and 1.0.
- Selected resolution 0.5 for subsequent exploratory interpretation, yielding 18 clusters.
- Examined clustering patterns alongside anatomical metadata, library identity, and QC metrics.

![Comparison of Leiden clustering resolutions](figures/umap_clustering_resolutions.png)

*Figure 2. Comparison of Leiden clustering at three resolutions, illustrating how clustering granularity changes with the selected resolution parameter.*

### 5. Marker-Gene Analysis

- Identified cluster-associated genes using the Wilcoxon rank-sum test.
- Visualized highly ranked genes for each Leiden cluster.
- Examined established neuronal markers associated with glutamatergic, GABAergic, glycinergic, cholinergic, dopaminergic, serotonergic, and Purkinje populations.
- Calculated anatomical-region proportions within each Leiden cluster.

![Ranked marker genes](figures/dotplot__ranked_markers.png)

*Figure 3. Top-ranked genes characterizing each Leiden cluster relative to the remaining cells. Dot size represents the proportion of cells expressing a gene, while color represents gene-wise scaled mean expression.*

![Neuronal reference markers](figures/dotplot__neuronal_markers.png)

*Figure 4. Expression of established neuronal reference markers across Leiden clusters, used to investigate potential neurotransmitter-associated identities.*

### 6. Provisional Cell-Type Annotation

Initial neuronal annotations were assigned using ranked marker genes, reference-marker expression, and anatomical metadata.

Several transcriptionally distinct Leiden clusters exhibited similar neurotransmitter-associated signatures. Multiple clusters were therefore assigned to broader provisional neuronal categories without merging the underlying Leiden clusters.

Populations with insufficient evidence for a confident annotation were retained as unresolved.

These initial annotations motivated further investigation using the Allen reference taxonomy.

### 7. Allen Reference Taxonomy Integration

To improve biological interpretation, independently generated Leiden clusters were compared with the Allen Institute's published cell-type taxonomy.

Using the official `abc_atlas_access` package:

- Retrieved Allen cell metadata and taxonomy membership tables.
- Matched all 1,687 analyzed cells using their unique `cell_label` identifiers.
- Linked cells to reference classifications using `cluster_alias`.
- Calculated Allen class and subclass composition within each Leiden cluster.
- Generated reference-informed cluster annotations while retaining the original Leiden identities.

## Results and Biological Interpretation

### Transcriptional Heterogeneity and Anatomical Variation

PCA and UMAP revealed transcriptional structure associated with both sequencing library identity and anatomical division.

| PCA by sequencing library | PCA by anatomical division |
| --- | --- |
| ![PCA by library](figures/pca_library_label.png) | ![PCA by anatomy](figures/pca_anatomical_division.png) |

*Figure 5. Principal component analysis colored by sequencing library and anatomical division to explore potential sources of transcriptional variation.*

![UMAP by anatomical division](figures/umap_anatomical_division.png)

*Figure 6. Anatomical distribution of cells across the UMAP embedding.*

Several Leiden clusters demonstrated regional enrichment, while others contained cells from multiple anatomical divisions. These observations suggest that anatomical origin and cellular identity may contribute to transcriptional heterogeneity.

However, the independent contributions of biological variation and library-associated technical variation were not established. Batch correction was therefore not performed.

Additional anatomical and library-related results are available in:

- [Anatomical composition by Leiden cluster](results/leiden_0.5_region_composition.csv)
- [UMAP colored by sequencing library](figures/umap_library_label.png)

### Marker-Gene Interpretation

Cluster-associated genes provided evidence of distinct transcriptional populations, while established reference markers supported broader neuronal identities.

For example:

- `Slc5a7` and `Chat` supported cholinergic identities.
- `Slc6a5` supported glycinergic-associated neuronal identity.
- `Car8`, `Rgs8`, and `Plcb4` suggested Purkinje-associated transcriptional signatures.

Marker expression alone was insufficient to resolve every neuronal population, motivating comparison with the Allen reference taxonomy.

The complete ranked marker-gene results are available in the [marker-gene results table](results/leiden_0.5_ranked_markers.csv).

### Allen Reference Comparison

All 1,687 analyzed cells were successfully matched to the Allen reference metadata.

The 18 Leiden clusters showed substantial correspondence with established Allen neuronal subclasses.

| Leiden clusters | Predominant Allen subclass |
| --- | --- |
| 0 | NLL-SOC Spp1 Glut |
| 1, 12, 13 | HB Calcb Chol |
| 2, 14, 15, 16 | NLL Gata3 Gly-Gaba |
| 3 | Mixed reference subclasses |
| 4, 5, 6, 7, 8 | VCO Mafa Meis2 Glut |
| 9, 10 | CBX Purkinje Gaba |
| 11 | PSV Pax2 Gly-Gaba |
| 17 | RN Spp1 Glut |

Thirteen of the 18 Leiden clusters consisted entirely of cells assigned to a single Allen subclass. Four additional clusters showed greater than 90% correspondence with their predominant subclass.

Cluster 3 contained multiple reference subclasses and was retained as a mixed population.

These results illustrate that computational clustering and biological annotation operate at different levels of granularity. Multiple independently identified Leiden clusters can correspond to the same reference-defined neuronal subclass.

For example, clusters 4–8 shared the VCO Mafa Meis2 Glut subclass despite exhibiting distinct ranked marker-gene profiles. Further investigation at the Allen supertype or cluster level may help explain this finer transcriptional heterogeneity.

Complete reference comparison results:

- [Allen class counts](results/allen_class_counts.csv)
- [Allen class proportions](results/allen_class_proportions.csv)
- [Allen subclass proportions](results/allen_subclass_proportions.csv)
- [Reference-informed cluster annotations](results/allen_cluster_annotations.csv)

### Final Reference-Informed Annotations

The final UMAP preserves the individual Leiden clusters while incorporating their predominant Allen subclass identities.

![Reference-informed neuronal annotations](figures/umap_allen_cluster_annotations.png)

*Figure 7. Final UMAP showing individual Leiden clusters labeled according to their predominant Allen reference subclass. Cluster numbers are retained to distinguish transcriptionally distinct populations sharing the same reference identity.*

Original anatomical division labels were retained separately from reference taxonomy labels because anatomical sampling metadata and transcriptomically defined cell identity are not necessarily equivalent.

## Repository Structure

```text
mouse-brain-scanpy-analysis/
├── scripts/
│   ├── 01_load_data.py
│   ├── 02_quality_control.py
│   ├── 03_preprocessing.py
│   ├── 04_clustering.py
│   ├── 05_cell_annotation.py
│   ├── 06_final_annotation.py
│   ├── 07_allen_reference_comparison.py
│   └── run_all.py
├── notebooks/
├── figures/
├── results/
├── environment.yml
├── .gitignore
└── README.md
```

The exploratory notebook documents intermediate analysis and visualization, while the numbered Python scripts organize the primary analytical workflow.

The `figures/` directory contains QC, dimensionality reduction, clustering, marker expression, and annotation visualizations.

The `results/` directory contains exported marker-gene, anatomical-composition, and reference-taxonomy comparison tables.

## Reproducing the Analysis

### Installation

Clone the repository:

```bash
git clone https://github.com/jenniferlawrence07/mouse-brain-scanpy-analysis.git
cd mouse-brain-scanpy-analysis
```

Create and activate the computational environment:

```bash
conda env create -f environment.yml
conda activate scanpy-brain
```

### Data Acquisition

Obtain the WMB-10XMulti raw expression data from the Allen Brain Cell Atlas and place it at:

```text
data/WMB-10XMulti-raw.h5ad
```

Create the output directories if necessary:

```bash
mkdir -p results figures
```

### Running the Analysis

Run the analysis scripts sequentially from the repository root:

```bash
python scripts/01_load_data.py
python scripts/02_quality_control.py
python scripts/03_preprocessing.py
python scripts/04_clustering.py
python scripts/05_cell_annotation.py
python scripts/06_final_annotation.py
python scripts/07_allen_reference_comparison.py
```

The reference comparison uses the Allen atlas-access package and downloads reference metadata into a local cache. The initial download requires approximately 1 GB of storage for the cell metadata, in addition to the expression data and intermediate files.

Large input datasets, intermediate AnnData objects, and downloaded reference metadata are excluded from version control.

The workflow has been executed during project development, although end-to-end reproduction in a newly created environment has not yet been independently verified.

## Limitations

- This project is an exploratory reanalysis of a previously curated mouse-brain dataset.
- Anatomical divisions are unevenly represented.
- Biological and library-associated sources of transcriptional variation have not been independently separated.
- Gene-symbol-based QC masks should be verified to ensure mitochondrial, ribosomal, and hemoglobin metrics are calculated using the appropriate gene identifiers.
- Cluster-associated marker rankings are descriptive and do not represent independent validation of the clustering.
- Reference-informed annotations reflect the predominant Allen subclass within each Leiden cluster and may not represent every individual cell.
- Agreement with the Allen taxonomy supports biological interpretation but does not constitute independent experimental validation.
- Finer differences between Leiden clusters sharing the same Allen subclass remain to be investigated.

## Computational Skills and Tools

- Python
- Scanpy and AnnData
- pandas and NumPy
- Single-cell transcriptomic preprocessing
- PCA, UMAP, and Leiden clustering
- Marker-gene analysis
- Reference taxonomy integration
- Conda environment management
- Git and GitHub

## References and Documentation

- [Scanpy preprocessing and clustering tutorial](https://scanpy.readthedocs.io/en/stable/tutorials/basics/clustering.html)
- [Allen Brain Cell Atlas](https://alleninstitute.github.io/abc_atlas_access/)
- [Allen WMB-10XMulti dataset documentation](https://alleninstitute.github.io/abc_atlas_access/descriptions/WMB-10XMulti.html)
- [Allen 10x RNA-seq tutorial](https://alleninstitute.github.io/abc_atlas_access/notebooks/10x_snRNASeq_tutorial_part_1.html)
- [Allen cluster annotation tutorial](https://alleninstitute.github.io/abc_atlas_access/notebooks/cluster_annotation_tutorial.html)
- [Allen Atlas Access GitHub repository](https://github.com/alleninstitute/abc_atlas_access)
