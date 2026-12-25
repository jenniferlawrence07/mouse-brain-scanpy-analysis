"""Run Scanpy analysis scripts individually."""

import runpy

# 1. Load and inspect data
runpy.run_path("scripts/01_load_data.py")

# 2. Quality control
runpy.run_path("scripts/02_quality_control.py")

# 3. Preprocessing and PCA
runpy.run_path("scripts/03_preprocessing.py")

# 4. Neighbors, UMAP, and clustering
runpy.run_path("scripts/04_clustering.py")

# 5. Cell-type annotation
runpy.run_path("scripts/05_cell_annotation.py")

# 6. Provisional cell-type annotation
runpy.run_path("scripts/06_final_annotation.py")

# 7. Allen reference taxonomy comparison
runpy.run_path("scripts/07_allen_reference_comparison.py")
