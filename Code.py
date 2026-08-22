# ##############################################
# JUN FOS KO CellOracle
# scRNA-seq data loading and preprocessing for CellOracle
# Example: T_CD8 subset (same pipeline applied to T_CD4, NK, Myeloid, B cells)
# Steps: Load h5 from R (dior) → inspect → save as h5ad for downstream analysis
# ##############################################
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import diopy

SCRIPT_DIR = Path(__file__).resolve().parent
CELLORACLE_DIR = SCRIPT_DIR / "data" / "dior" / "T_CD8"
H5AD_EXPORT_DIR = SCRIPT_DIR / "output" / "h5ad_export"
CICERO_OUTPUT_DIR = SCRIPT_DIR / "results" / "cicero_outputs" / "T_CD8"
# ======== Plot settings ========
# Regular Python script: notebook display magics are intentionally omitted.
plt.rcParams["savefig.dpi"] = 300
plt.rcParams["figure.figsize"] = [6, 4.5]
# ======== Load h5 file exported from R (dior) ========
CELLORACLE_DIR.mkdir(parents=True, exist_ok=True)
os.chdir(CELLORACLE_DIR)
adata = diopy.input.read_h5(file=str(H5AD_EXPORT_DIR / "T_CD8_scdata.h5"))
print(adata)
# ======== Inspect metadata ========
print(adata.obs.columns)          # Cell-level metadata
print(adata.var['vst.variable'])  # Variable feature flag from Seurat
print(adata.obs['label'])         # Cell type annotation
# ======== Visualize UMAP embeddings ========
# Cell type distribution
sc.pl.umap(adata, color='label')
# DDIT4 expression (stress response marker)
sc.pl.umap(adata, color='DDIT4')
# Neuroinflammation module score (calculated in R)
print(adata.obs['WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING1'])
# ======== Save as h5ad for CellOracle ========
os.makedirs('./write', exist_ok=True)
adata.write_h5ad("./write/T_CD8_adata.h5ad")
print("Saved: ./write/T_CD8_adata.h5ad")
##############################################
# scATAC-seq Cicero connections processing for CellOracle
# Example: T_CD8 subset (same pipeline applied to T_CD4, NK, Myeloid, B cells)
# Steps: Load Cicero outputs → TSS annotation → Peak-gene integration → Filter by co-accessibility
# Output: Processed peak-gene pairs for CellOracle base GRN construction
##############################################

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import os, sys, importlib, glob
from tqdm.notebook import tqdm
from celloracle import motif_analysis as ma
import celloracle as co

print(f"CellOracle version: {co.__version__}")

# ======== Plot settings ========
plt.rcParams['figure.figsize'] = [6, 4.5]
plt.rcParams["savefig.dpi"] = 300

# Working directory is already the T_CD8 analysis folder
os.makedirs('./write', exist_ok=True)

# ======== Load Cicero outputs (from R) ========
# Peak list
peaks = pd.read_csv(CICERO_OUTPUT_DIR / "all_peaks.csv", index_col=0)
peaks = peaks.x.values
print(f"Total peaks: {len(peaks)}")
print(peaks[:5])

# Cicero co-accessibility scores
cicero_connections = pd.read_csv(
    CICERO_OUTPUT_DIR / "cicero_connections.csv",
    index_col=0,
)
print(cicero_connections.head())

# ======== Format peak names ========
# Convert '-' to '_' to match CellOracle format (chr1-100-600 → chr1_100_600)
cicero_connections['Peak1'] = cicero_connections['Peak1'].str.replace('-', '_')
cicero_connections['Peak2'] = cicero_connections['Peak2'].str.replace('-', '_')
print(cicero_connections.head())

# ======== TSS annotation ========
# Check supported reference genomes
print("Supported reference genomes:", ma.SUPPORTED_REF_GENOME)

# Annotate peaks with TSS information (hg38)
tss_annotated = ma.get_tss_info(peak_str_list=peaks, ref_genome="hg38")
print(tss_annotated.tail())

# ======== Integrate TSS annotation with Cicero connections ========
# Link distal peaks to genes via co-accessibility with promoter peaks
integrated = ma.integrate_tss_peak_with_cicero(
  tss_peak=tss_annotated,
  cicero_connections=cicero_connections
)
print(f"Integrated peak-gene pairs shape: {integrated.shape}")
print(integrated.head())

# ======== Filter by co-accessibility threshold ========
# Keep high-confidence connections (coaccess >= 0.8)
peak = integrated[integrated.coaccess >= 0.8]
peak = peak[["peak_id", "gene_short_name"]].reset_index(drop=True)
print(f"Filtered peak-gene pairs: {peak.shape}")
print(peak.head())

# ======== Save processed peak-gene pairs ========
peak.to_csv("./write/processed_peak_file_T_CD8.csv")
print("Saved: ./write/processed_peak_file_T_CD8.csv")
##############################################
# TF motif scanning on scATAC-seq peaks for CellOracle base GRN construction
# Example: T_CD8 subset (same pipeline applied to T_CD4, NK, Myeloid, B cells)
# Steps: Load processed peaks → Verify genome → TF motif scan → Filter by score → Save base GRN
# Output: Peak-TF binding matrix as base GRN for CellOracle
##############################################

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import os, sys, importlib, glob
from tqdm.notebook import tqdm
import celloracle as co
from celloracle import motif_analysis as ma
from celloracle.utility import save_as_pickled_object

print(f"CellOracle version: {co.__version__}")

# ======== Plot settings ========
plt.rcParams['figure.figsize'] = (15, 7)
plt.rcParams["savefig.dpi"] = 600

# ======== Verify reference genome installation ========
ref_genome = "hg38"

genome_installation = ma.is_genome_installed(
  ref_genome=ref_genome,
  genomes_dir=None
)
print(f"{ref_genome} installation: {genome_installation}")

# Install genome if not already available
if not genome_installation:
  import genomepy
  genomepy.install_genome(name='hg38', provider="UCSC", genomes_dir=None)
else:
  print(f"{ref_genome} is already installed.")

# ======== Load processed peak-gene pairs ========
peaks = pd.read_csv("./write/processed_peak_file_T_CD8.csv", index_col=0)
print(peaks.head())

# Validate peak format against reference genome
peaks = ma.check_peak_format(peaks, ref_genome, genomes_dir=None)

# ======== TF motif scanning ========
# Initialize TFinfo object with peak data
tfi = ma.TFinfo(
  peak_data_frame=peaks,
  ref_genome=ref_genome,
  genomes_dir=None
)

# Scan TF motifs across all peaks
# Note: This step may take several hours for large peak sets
tfi.scan(
  fpr=0.02,    # False positive rate threshold for motif matching
  motifs=None, # None: use default JASPAR motifs
  verbose=True
)

# Save TFinfo object (intermediate checkpoint)
tfi.to_hdf5(file_path="./write/T_CD8.celloracle.tfinfo")
print("Saved: ./write/T_CD8.celloracle.tfinfo")

# Inspect raw motif scan results
print(tfi.scanned_df.head())

# ======== Filter motifs by match score ========
# Reset any previous filtering
tfi.reset_filtering()

# Keep only high-confidence TF binding sites (score >= 10)
tfi.filter_motifs_by_score(threshold=10)

# Build TF-peak-gene dataframe and dictionary
tfi.make_TFinfo_dataframe_and_dictionary(verbose=True)

# Preview results
df = tfi.to_dataframe()
print(df.head())

# ======== Save base GRN ========
df = tfi.to_dataframe()
df.to_parquet("./write/T_CD8_base_GRN_dataframe.parquet")
print("Saved: ./write/T_CD8_base_GRN_dataframe.parquet")

##############################################
# CellOracle Oracle object construction and KNN imputation
# Example: T_CD8 subset (same pipeline applied to T_CD4, NK, Myeloid, B cells)
# Key feature: Neuroinflammation pathway score embedded into normalized_count layer
# Steps: Load adata + base GRN → Build Oracle object → Embed pathway score
#        → PCA + KNN imputation → Save Oracle object
##############################################
import os
import sys
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import celloracle as co
from scipy.sparse import csr_matrix
import pyarrow.parquet as pq

print(f"CellOracle version: {co.__version__}")

# ======== Plot settings ========
plt.rcParams['figure.figsize'] = [6, 4.5]
plt.rcParams["savefig.dpi"] = 300

os.makedirs("figures", exist_ok=True)
os.makedirs("./write/umap", exist_ok=True)

# ======== Load data ========
# Load scRNA AnnData (exported from R via dior)
adata = sc.read_h5ad("./write/T_CD8_adata.h5ad")
print(f"Cell number: {adata.shape[0]}")
print(f"Gene number: {adata.shape[1]}")
print("Metadata columns:", list(adata.obs.columns))
print("Dimensional reductions:", list(adata.obsm.keys()))

# Load base GRN (peak-TF-gene matrix from motif scanning)
base_GRN = pq.ParquetFile('./write/T_CD8_base_GRN_dataframe.parquet')
base_GRN = pd.DataFrame(base_GRN.read().to_pandas())
print(base_GRN.head())

# ======== Build Oracle object ========
oracle = co.Oracle()

# Use raw counts as input
adata.X = adata.layers["counts"].copy()

oracle.import_anndata_as_raw_count(
  adata=adata,
  cluster_column_name="label",
  embedding_name="X_umap"
)

# ======== [REVISED] Build KNN graph and smooth pathway score safely ========
# We NO LONGER inject the pathway score into 'normalized_count' to avoid corrupting the GRN.
# Instead, we will perform standard GRN setup first, then smooth the score using the shared KNN graph.
# ======== Import TF data and build GRN framework ========
oracle.import_TF_data(TF_info_matrix=base_GRN)
# ======== PCA and automatic PC selection ========
oracle.perform_PCA()
# Select optimal number of PCs based on explained variance curvature
plt.plot(np.cumsum(oracle.pca.explained_variance_ratio_)[:100])
n_comps = np.where(
  np.diff(np.diff(np.cumsum(oracle.pca.explained_variance_ratio_)) > 0.002)
)[0][0]
plt.axvline(n_comps, c="k")
plt.title("Cumulative explained variance")
plt.xlabel("Number of PCs")
plt.show()
print(f"Auto-selected n_comps: {n_comps}")
n_comps = min(n_comps, 50)
# ======== KNN graph construction & Pathway Score Smoothing ========
# k = 2.5% of total cell number (CellOracle recommendation)
n_cell = oracle.adata.shape[0]
k = int(0.025 * n_cell)
print(f"Cell number: {n_cell}")
print(f"Auto-selected k: {k}")
# 1. Standard scanpy step to build neighbors on clean PCA coordinates
sc.pp.neighbors(oracle.adata, n_pcs=n_comps, n_neighbors=k)
# 2. Smooth pathway score using the neighbors connectivities matrix (equivalent to KNN-imputation)
W = oracle.adata.obsp['connectivities']
W_normalized = sp.diags(1.0 / np.array(W.sum(axis=1)).ravel()) @ W
raw_pathway_score = adata.obs['WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING1'].values.astype('float32')
# Save the smoothed (imputed) pathway score into metadata (obs)
oracle.adata.obs['WP_NEUROINFLAMMATION_IMPUTED'] = W_normalized @ raw_pathway_score
# ======== Standard KNN imputation for actual genes ========
# This imputes real genes only, leaving downstream GRN mechanics uncorrupted
oracle.knn_imputation(
  n_pca_dims=n_comps,
  k=k,
  balanced=True,
  b_sight=k * 8,
  b_maxl=k * 4,
  n_jobs=4
)
# ======== Verify imputed data and pathway score ========
gene_names = oracle.adata.var_names
# Check FOS expression in imputed layer as sanity check
fos_index = np.where(gene_names == 'FOS')[0]
print("FOS imputed expression (first 5 cells):",
      oracle.adata.layers['imputed_count'][:5, fos_index])
# Check smoothed pathway score standard deviation/range in obs
print("Smoothed pathway score (first 5 cells):",
      oracle.adata.obs['WP_NEUROINFLAMMATION_IMPUTED'].values[:5])
# ======== UMAP visualization ========
custom_palette = [
  "#AFD8E8", "#5FB2D2", "#5492AA", "#908FC5", "#969910",
  "#FEFE9F", "#EDC806", "#EDB206", "#EA8A23", "#FE5923",
  "#F8E0EB", "#D88591", "#9F3B4A", "#3D6643", "#53A251", "#B3CC9C"
]
# Plot the safe smoothed score located in obs using colormap
sc.pl.umap(
  oracle.adata,
  color=["WP_NEUROINFLAMMATION_IMPUTED"], # Coloured by safe metadata key
  cmap="viridis",                         # Recommended for continuous pathway scores
  vmax=0.09,                              # Keep your original color limit
  title='Neuroinflammation and glutamatergic signaling (Smoothed)',
  save='umap_Neuroinflammation_T_CD8.pdf'
)

# DDIT4 expression (stress/hypoxia marker)
sc.pl.umap(
  oracle.adata,
  color=["DDIT4"],
  layer='imputed_count'
)

# ======== Save Oracle object ========
oracle.to_hdf5("./write/umap/T_CD8_umap_add_inflame.celloracle.oracle")
print("Saved: ./write/umap/T_CD8_umap_add_inflame.celloracle.oracle")
##############################################
# CellOracle GRN network score analysis and visualization
# Example: T_CD8 subset (same pipeline applied to T_CD4, NK, Myeloid, B cells)
# Steps: Load GRN links → Rank TF scores → Per-gene network dynamics
#        → Centrality distribution visualization
# Note: links file generated by oracle.get_links() in prior step (not shown here)
##############################################

import os
import sys
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import celloracle as co

print(f"CellOracle version: {co.__version__}")

# ======== Plot settings ========
plt.rcParams['figure.figsize'] = [6, 4.5]
plt.rcParams["savefig.dpi"] = 300

os.makedirs("figures", exist_ok=True)
os.makedirs("figures/network_score_per_gene", exist_ok=True)
save_folder = "figures"

# ======== Load GRN links object ========
links = co.load_hdf5(file_path="./write/umap/links_T_CD8.celloracle.links")

# Inspect available clusters
print("Clusters in links object:", links.cluster)

# ======== Visualize top-ranked TF network scores ========
# Rank genes by network centrality scores within a specific cluster
links.plot_scores_as_rank(
  cluster="T_CD8",
  n_gene=30,
  save=f"{save_folder}/ranked_score"
)

# ======== Per-gene network score across clusters ========
# DDIT4: stress/hypoxia response TF
links.plot_score_per_cluster(
  goi="DDIT4",
  save=f"{save_folder}/network_score_per_gene/"
)

# FOS: AP-1 transcription factor
links.plot_score_per_cluster(
  goi="FOS",
  save=f"{save_folder}/network_score_per_gene/fos_score.png"
)

# ======== Centrality score distribution across clusters ========
plt.rcParams["figure.figsize"] = [6, 4.5]
plt.subplots_adjust(left=0.15, bottom=0.3)
plt.ylim([0, 0.040])

links.plot_score_discributions(
  values=["degree_centrality_all"],
  method="boxplot",
  save=f"{save_folder}"
)
##############################################
# CellOracle TF perturbation simulation (FOS knockout)
# Example: T_CD8 subset
# Steps: Load Oracle + Links → Fit GRN → FOS KO simulation
#        → Transition probability → Embedding shift → Flow visualization
##############################################

import os
import sys
import matplotlib.colors as colors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import celloracle as co

print(f"CellOracle version: {co.__version__}")

# ======== Plot settings ========
plt.rcParams["figure.figsize"] = [4, 4]
plt.rcParams["savefig.dpi"] = 600

os.makedirs("figures", exist_ok=True)
save_folder = "figures"

# ======== Load Oracle and Links objects ========
oracle = co.load_hdf5("./write/umap/T_CD8_umap_add_inflame.celloracle.oracle")
links = co.load_hdf5("./write/umap/links_T_CD8.celloracle.links")

# ======== Fit GRN for simulation ========
links.filter_links()
oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
oracle.fit_GRN_for_simulation(alpha=10,
                              use_cluster_specific_TFdict=True)

# Save Oracle with fitted GRN
oracle.to_hdf5("./write/umap/T_CD8_grn.celloracle.oracle")

# Reload fitted Oracle
oracle = co.load_hdf5("./write/umap/T_CD8_grn.celloracle.oracle")

# ======== Set cluster color palette ========
custom_palette = ["#5FB2D2"]
categories = ["T_CD8"]
oracle.adata.obs['label'] = pd.Categorical(
  oracle.adata.obs['label'],
  categories=categories,
  ordered=True
)

# ======== UMAP visualization of key TF expression ========
sc.pl.umap(oracle.adata, color='label', palette=custom_palette)

sc.pl.umap(oracle.adata, color=['DDIT4', 'FOS', 'JUN', oracle.cluster_column_name],
           layer="imputed_count", save='DDIT4_FOS_JUN_T_CD8.pdf',
           palette=custom_palette)

# Copy UMAP coordinates to draw_graph slot (required by CellOracle flow plots)
oracle.adata.obsm['X_draw_graph_fa'] = oracle.adata.obsm['X_umap']

# Visualize normalized vs imputed expression
sc.pl.umap(oracle.adata, color=["DDIT4", oracle.cluster_column_name],
           layer="normalized_count",
           palette=custom_palette)

# Per-gene UMAP (imputed)
goi = "DDIT4"
sc.pl.umap(oracle.adata, color=[goi, oracle.cluster_column_name],
           layer="imputed_count", save='DDIT4_B.pdf',
           palette=custom_palette)
goi = "FOS"
sc.pl.umap(oracle.adata, color=[goi, oracle.cluster_column_name],
           layer="imputed_count", save='FOS_B.pdf',
           palette=custom_palette)
goi = "JUN"
sc.pl.umap(oracle.adata, color=[goi, oracle.cluster_column_name],
           layer="imputed_count", save='JUN_B.pdf',
           palette=custom_palette)

goi = "CCL4"
sc.pl.umap(oracle.adata, color=[goi, oracle.cluster_column_name],
           layer="imputed_count",
           palette=custom_palette)

# ======== FOS knockout perturbation simulation ========
goi = "FOS"

# Check FOS expression distribution
sc.get.obs_df(oracle.adata, keys=[goi], layer="imputed_count").hist()
plt.show()

# Simulate FOS knockout (set expression to 0)
oracle.simulate_shift(perturb_condition={goi: 0.0},
                      n_propagation=3)

# Estimate cell transition probabilities
oracle.estimate_transition_prob(n_neighbors=200,
                                knn_random=True,
                                sampled_fraction=1)

# Calculate embedding shift vectors
oracle.calculate_embedding_shift(sigma_corr=0.05)

# Evaluate simulation value distribution
oracle.evaluate_and_plot_simulation_value_distribution(n_genes=4,
                                                       save=None)

# ======== Quiver plot (raw vectors) ========
oracle.update_cluster_colors(palette=["#5FB2D2"])
fig, ax = plt.subplots(1, 2, figsize=[13, 6])

scale = 25
oracle.plot_quiver(scale=scale, ax=ax[0])
ax[0].set_title(f"Simulated cell identity shift vector: {goi} KO")

oracle.plot_quiver_random(scale=scale, ax=ax[1])
ax[1].set_title(f"Randomized simulation vector")
plt.show()

# ======== Grid-based flow visualization ========
n_grid = 20
oracle.calculate_p_mass(smooth=0.8, n_grid=n_grid, n_neighbors=200)

# Suggest appropriate mass threshold
oracle.suggest_mass_thresholds(n_suggestion=12)

min_mass = 24
oracle.calculate_mass_filter(min_mass=min_mass, plot=True)

# Grid flow plot (simulated vs randomized)
fig, ax = plt.subplots(1, 2, figsize=[13, 6])
scale_simulation = 6

oracle.plot_simulation_flow_on_grid(scale=scale_simulation, ax=ax[0])
ax[0].set_title(f"Simulated cell identity shift vector: {goi} KO")

oracle.plot_simulation_flow_random_on_grid(scale=scale_simulation, ax=ax[1])
ax[1].set_title(f"Randomized simulation vector")
plt.show()

# ======== Final publication figures ========
scale_simulation = 5

# Simulated flow
fig, ax = plt.subplots(figsize=[6, 6])
oracle.plot_cluster_whole(ax=ax, s=12)
oracle.plot_simulation_flow_on_grid(scale=scale_simulation, ax=ax, show_background=False)
fig.savefig("./figures/T_CD8_FOS_KO.pdf", format="pdf", bbox_inches="tight")
fig.savefig("./figures/T_CD8_FOS_KO.png", format="png", bbox_inches="tight")

# Randomized flow (control)
fig, ax = plt.subplots(figsize=[6, 6])
oracle.plot_cluster_whole(ax=ax, s=12)
oracle.plot_simulation_flow_random_on_grid(scale=scale_simulation, ax=ax, show_background=False)
fig.savefig("random_all.pdf", format="pdf", bbox_inches="tight")

# ======== Save final Oracle object ========
oracle.to_hdf5("./write/umap/T_CD8_KO_FOS.celloracle.oracle")

# Reload to verify
oracle = co.load_hdf5("./write/umap/T_CD8_KO_FOS.celloracle.oracle")
goi = 'FOS'
##############################################
# CellOracle TF perturbation simulation (JUN knockout)
# Example: T_CD8 subset
# Steps: Load fitted GRN Oracle → JUN KO simulation
#        → Transition probability → Embedding shift → Flow visualization
##############################################

import os
import sys
import matplotlib.colors as colors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import celloracle as co
import cairosvg

print(f"CellOracle version: {co.__version__}")

# ======== Plot settings ========
plt.rcParams["figure.figsize"] = [4, 4]
plt.rcParams["savefig.dpi"] = 600

os.makedirs("figures", exist_ok=True)
save_folder = "figures"

# ======== Load fitted GRN Oracle object ========
# Reuse GRN fitted in FOS KO step; no need to refit
oracle = co.load_hdf5("./write/umap/T_CD8_grn.celloracle.oracle")

# ======== Set cluster color palette ========
custom_palette = ["#5FB2D2"]
categories = ["T_CD8"]
oracle.adata.obs['label'] = pd.Categorical(
  oracle.adata.obs['label'],
  categories=categories,
  ordered=True
)

# Copy UMAP coordinates to draw_graph slot
oracle.adata.obsm['X_draw_graph_fa'] = oracle.adata.obsm['X_umap']

# ======== JUN knockout perturbation simulation ========
goi = "JUN"

# Check JUN expression distribution
sc.get.obs_df(oracle.adata, keys=[goi], layer="imputed_count").hist()
plt.show()

# Simulate JUN knockout (set expression to 0)
oracle.simulate_shift(perturb_condition={goi: 0.0},
                      n_propagation=3)

# Estimate cell transition probabilities
oracle.estimate_transition_prob(n_neighbors=200,
                                knn_random=True,
                                sampled_fraction=1)

# Calculate embedding shift vectors
oracle.calculate_embedding_shift(sigma_corr=0.05)

# Evaluate simulation value distribution
oracle.evaluate_and_plot_simulation_value_distribution(n_genes=4,
                                                       save=None)

# ======== Quiver plot (raw vectors) ========
oracle.update_cluster_colors(palette=["#5FB2D2"])
fig, ax = plt.subplots(1, 2, figsize=[13, 6])

scale = 25
oracle.plot_quiver(scale=scale, ax=ax[0])
ax[0].set_title(f"Simulated cell identity shift vector: {goi} KO")

oracle.plot_quiver_random(scale=scale, ax=ax[1])
ax[1].set_title(f"Randomized simulation vector")
plt.show()

# ======== Grid-based flow visualization ========
n_grid = 20
oracle.calculate_p_mass(smooth=0.8, n_grid=n_grid, n_neighbors=200)

# Suggest appropriate mass threshold
oracle.suggest_mass_thresholds(n_suggestion=12)

min_mass = 24
oracle.calculate_mass_filter(min_mass=min_mass, plot=True)

# Grid flow plot (simulated vs randomized)
fig, ax = plt.subplots(1, 2, figsize=[13, 6])
scale_simulation = 5

oracle.plot_simulation_flow_on_grid(scale=scale_simulation, ax=ax[0])
ax[0].set_title(f"Simulated cell identity shift vector: {goi} KO")

oracle.plot_simulation_flow_random_on_grid(scale=scale_simulation, ax=ax[1])
ax[1].set_title(f"Randomized simulation vector")
plt.show()

# ======== Final publication figures ========
fig, ax = plt.subplots(figsize=[6, 6])
scale_simulation = 5

oracle.plot_cluster_whole(ax=ax, s=12)
oracle.plot_simulation_flow_on_grid(scale=scale_simulation, ax=ax, show_background=False)
fig.savefig("./figures/T_CD8_JUN_KO.pdf", format="pdf", bbox_inches="tight")
fig.savefig("./figures/T_CD8_JUN_KO.png", format="png", bbox_inches="tight")
fig.savefig("./figures/T_CD8_JUN_KO.svg", format="svg", bbox_inches="tight")

# ======== Save final Oracle object ========
oracle.to_hdf5("./write/umap/T_CD8_KO_JUN.celloracle.oracle")

# Reload to verify
oracle = co.load_hdf5("./write/umap/T_CD8_KO_JUN.celloracle.oracle")
goi = 'JUN'

##############################################
# Aggregate per-sample perturbation trend scores across cell types
# and visualize FOS/JUN KO inner product scores
# relative to neuroinflammation gene expression gradient
##############################################
import os
import sys
import pickle
import matplotlib.colors as colors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import celloracle as co
from celloracle.applications import Gradient_calculator
from celloracle.applications import Oracle_development_module

# ======== Plot settings ========
plt.rcParams["figure.figsize"] = [4, 4]
plt.rcParams["savefig.dpi"] = 600

# ======== Helper function: compute inner product score vs inflammation gradient ========
def analyze_inflame_perturbation(oracle, min_mass, n_grid, scale_simulation, pathway_key='WP_NEUROINFLAMMATION_IMPUTED'):
    """
    Evaluate TF perturbation effect relative to inflammation pathway gradient.
    Positive PS: perturbation promotes inflammation-direction change;
    negative PS: perturbation suppresses it.
    Uses the smoothed pathway score stored in obs as the reference.
    """
    
    # Check if the smoothed score is present in the adata object
    if pathway_key not in oracle.adata.obs.columns:
        raise ValueError(f"Pathway key '{pathway_key}' not found in oracle.adata.obs. Run smoothing first.")
    # Use the smoothed pathway score directly from obs as pseudotime reference to compute gradient.
    # CellOracle's Gradient_calculator reads seamlessly from oracle.adata.obs.
    gradient = Gradient_calculator(oracle_object=oracle, pseudotime_key=pathway_key)
    
    gradient.calculate_p_mass(smooth=0.8, n_grid=n_grid, n_neighbors=200)
    gradient.calculate_mass_filter(min_mass=min_mass, plot=False)
    gradient.transfer_data_into_grid(args={"method": "polynomial", "n_poly": 3}, plot=False)
    gradient.calculate_gradient()
    scale_dev = 30 # Kept consistent with original script config
    # Compute inner product between perturbation vector and inflammation gradient
    dev = Oracle_development_module()
    dev.load_differentiation_reference_data(gradient_object=gradient)
    dev.load_perturb_simulation_data(oracle_object=oracle)
    dev.calculate_inner_product()
    dev.calculate_digitized_ip(n_bins=10)
    return dev

# JUN KO oracle lists
with open('./write/oracle_list_JUN.pkl', 'rb') as f:
    oracle_list_JUN_B = pickle.load(f)
with open('../T_CD4_/write/oracle_list_JUN.pkl', 'rb') as f:
    oracle_list_JUN_T_CD4 = pickle.load(f)
with open('../Myeloid_/write/oracle_list_JUN.pkl', 'rb') as f:
    oracle_list_JUN_Myeloid = pickle.load(f)
with open('../NK_/write/oracle_list_JUN.pkl', 'rb') as f:
    oracle_list_JUN_NK = pickle.load(f)
with open('../T_CD8_/write/oracle_list_JUN.pkl', 'rb') as f:
    oracle_list_JUN_T_CD8 = pickle.load(f)
# FOS KO oracle lists
with open('./write/oracle_list.pkl', 'rb') as f:
    oracle_list_B = pickle.load(f)
with open('../T_CD4_/write/oracle_list.pkl', 'rb') as f:
    oracle_list_T_CD4 = pickle.load(f)
with open('../Myeloid_/write/oracle_list.pkl', 'rb') as f:
    oracle_list_Myeloid = pickle.load(f)
with open('../NK_/write/oracle_list.pkl', 'rb') as f:
    oracle_list_NK = pickle.load(f)
with open('../T_CD8_/write/oracle_list.pkl', 'rb') as f:
    oracle_list_T_CD8 = pickle.load(f)

# ======== Compute median inner product scores per sample per cell type ========
min_mass = 1.5
n_grid = 30
scale_simulation = 5

cell_types = {
    'T_CD4_FOS': oracle_list_T_CD4,
    'T_CD8_FOS': oracle_list_T_CD8,
    'NK_FOS': oracle_list_NK,
    'B_FOS': oracle_list_B,
    'Myeloid_FOS': oracle_list_Myeloid,
    'T_CD4_JUN': oracle_list_JUN_T_CD4,
    'T_CD8_JUN': oracle_list_JUN_T_CD8,
    'NK_JUN': oracle_list_JUN_NK,
    'B_JUN': oracle_list_JUN_B,
    'Myeloid_JUN': oracle_list_JUN_Myeloid,
}

max_length = max(len(lst) for lst in cell_types.values())
df_median_scores = pd.DataFrame()

for cell_type, oracle_list in cell_types.items():
    median_scores = [
        analyze_inflame_perturbation(item, min_mass, n_grid, scale_simulation).inner_product_df['score'].median()
        for item in oracle_list
    ]
    # Pad with NaN if sample count differs
    if len(median_scores) < max_length:
        median_scores.extend([np.nan] * (max_length - len(median_scores)))
    df_median_scores[f'{cell_type}_Score'] = median_scores

print(df_median_scores.head())

# ======== Save median scores ========
with open('./write/df_median_scores_imflame.pkl', 'wb') as f:
    pickle.dump(df_median_scores, f)

all_scores = df_median_scores

# ======== Plot 1: Background bar by sum ratio + per-sample scatter ========
cell_types_plot = ['NK', 'B', 'T_CD4', 'T_CD8', 'Myeloid']
markers = ['D', 'o', 's', '^', 'v']  # diamond, circle, square, triangle, inverted triangle

plt.figure(figsize=(5, 6))
gene_positions = {'JUN': 0, 'FOS': 0.7}
jitter_range = 0.23

# Compute positive/negative sum ratio per gene
gene_stats = {}
for gene in ['JUN', 'FOS']:
    positive_sum = 0
    negative_sum = 0
    for cell_type in cell_types_plot:
        scores = all_scores[f'{cell_type}_{gene}_Score']
        positive_sum += scores[scores > 0].sum()
        negative_sum += np.abs(scores[scores < 0].sum())
    total = positive_sum + negative_sum
    gene_stats[gene] = {
        'positive_ratio': positive_sum / total if total > 0 else 0,
        'negative_ratio': negative_sum / total if total > 0 else 0
    }

# Background bars (sum ratio)
bar_width = 0.5
for gene, stats in gene_stats.items():
    x_pos = gene_positions[gene]
    plt.bar(x_pos, -stats['negative_ratio'], width=bar_width,
            bottom=0, color='#ff7f50', alpha=0.3, label='Negative Ratio' if gene == 'JUN' else "")
    plt.bar(x_pos, stats['positive_ratio'], width=bar_width,
            bottom=0, color='lightblue', alpha=0.3, label='Positive Ratio' if gene == 'JUN' else "")

# Scatter per cell type
for i, cell_type in enumerate(cell_types_plot):
    jun_scores = all_scores[f'{cell_type}_JUN_Score']
    fos_scores = all_scores[f'{cell_type}_FOS_Score']

    x_jun = gene_positions['JUN'] + np.random.uniform(-jitter_range, jitter_range, len(jun_scores))
    x_fos = gene_positions['FOS'] + np.random.uniform(-jitter_range, jitter_range, len(fos_scores))

    for score, x_val in zip(jun_scores, x_jun):
        if score == 0:
            continue
        color = 'lightblue' if score > 0 else '#ff7f50'
        plt.scatter(x_val, score, color=color, marker=markers[i],
                    edgecolor='black', s=10, alpha=0.9)

    for score, x_val in zip(fos_scores, x_fos):
        if score == 0:
            continue
        color = 'lightblue' if score > 0 else '#ff7f50'
        plt.scatter(x_val, score, color=color, marker=markers[i],
                    edgecolor='black', s=10, alpha=0.9)

plt.xticks([0, 0.7], ['JUN', 'FOS'])
plt.xlabel('Gene')
plt.ylabel('Trend Score Value')
plt.title('Trend Score for JUN and FOS Perturbation Change with Neuroinflammation Change')
plt.axhline(0, color='black', linestyle='-', linewidth=0.8)

blue_patch = plt.Line2D([0], [0], marker='o', color='w', label='Same Trend',
                        markerfacecolor='lightblue', markersize=10)
red_patch = plt.Line2D([0], [0], marker='o', color='w', label='Opposite Trend',
                       markerfacecolor='#ff7f50', markersize=10)
shape_legends = [plt.Line2D([0], [0], marker=marker, color='w', label=cell_type,
                             markerfacecolor='gray', markersize=10)
                 for cell_type, marker in zip(cell_types_plot, markers)]

ymin, ymax = -1, 1
plt.ylim(ymin, ymax)
ax1 = plt.gca()
ax2 = ax1.twinx()
ax2.set_ylabel('Sum Score Ratio')
ax2.set_ylim(ax1.get_ylim())

first_legend = plt.legend(handles=[blue_patch, red_patch], loc='upper right')
plt.gca().add_artist(first_legend)
plt.legend(handles=shape_legends, loc='upper left')
plt.ylim(ymin, ymax)
plt.tight_layout()

os.makedirs("./figures", exist_ok=True)
plt.savefig("./figures/Dot_bar_plot_Trend_FOS_JUN_Neuroinflammation_all_cell_by_sample.pdf",
            dpi=300, bbox_inches='tight')
plt.show()

# ======== Plot 2: Background bar by median value + per-sample scatter ========
plt.figure(figsize=(5, 6))

# Compute positive/negative median per gene
gene_stats = {}
for gene in ['JUN', 'FOS']:
    positive_scores = []
    negative_scores = []
    for cell_type in cell_types_plot:
        scores = all_scores[f'{cell_type}_{gene}_Score']
        positive_scores.extend(scores[scores > 0])
        negative_scores.extend(np.abs(scores[scores < 0]))

    median_positive = np.median(positive_scores) if len(positive_scores) > 0 else 0
    median_negative = np.median(negative_scores) if len(negative_scores) > 0 else 0
    total = median_positive + median_negative
    gene_stats[gene] = {
        'positive_ratio': median_positive / total if total > 0 else 0,
        'negative_ratio': median_negative / total if total > 0 else 0,
        'median_positive': median_positive,
        'median_negative': median_negative
    }

# Background bars (median value)
bar_width = 0.5
for gene, stats in gene_stats.items():
    x_pos = gene_positions[gene]
    plt.bar(x_pos, -stats['median_negative'], width=bar_width,
            bottom=0, color='#ff7f50', alpha=0.3, label='Negative Median' if gene == 'JUN' else "")
    plt.bar(x_pos, stats['median_positive'], width=bar_width,
            bottom=0, color='lightblue', alpha=0.3, label='Positive Median' if gene == 'JUN' else "")

# Scatter per cell type
for i, cell_type in enumerate(cell_types_plot):
    jun_scores = all_scores[f'{cell_type}_JUN_Score']
    fos_scores = all_scores[f'{cell_type}_FOS_Score']

    x_jun = gene_positions['JUN'] + np.random.uniform(-jitter_range, jitter_range, len(jun_scores))
    x_fos = gene_positions['FOS'] + np.random.uniform(-jitter_range, jitter_range, len(fos_scores))

    for score, x_val in zip(jun_scores, x_jun):
        if score == 0:
            continue
        color = 'lightblue' if score > 0 else '#ff7f50'
        plt.scatter(x_val, score, color=color, marker=markers[i],
                    edgecolor='black', s=10, alpha=0.9)

    for score, x_val in zip(fos_scores, x_fos):
        if score == 0:
            continue
        color = 'lightblue' if score > 0 else '#ff7f50'
        plt.scatter(x_val, score, color=color, marker=markers[i],
                    edgecolor='black', s=10, alpha=0.9)

plt.xticks([0, 0.7], ['JUN', 'FOS'])
plt.xlabel('Gene')
plt.ylabel('Trend Score Value')
plt.title('Trend Score for JUN and FOS Perturbation Change\n with Neuroinflammation Change')
plt.axhline(0, color='black', linestyle='-', linewidth=0.8)

blue_patch = plt.Line2D([0], [0], marker='o', color='w', label='Same Trend',
                        markerfacecolor='lightblue', markersize=10)
red_patch = plt.Line2D([0], [0], marker='o', color='w', label='Opposite Trend',
                       markerfacecolor='#ff7f50', markersize=10)
shape_legends = [plt.Line2D([0], [0], marker=marker, color='w', label=cell_type,
                             markerfacecolor='gray', markersize=10)
                 for cell_type, marker in zip(cell_types_plot, markers)]

ymin, ymax = -0.6, 0.6
plt.ylim(ymin, ymax)
ax1 = plt.gca()
ax2 = ax1.twinx()
ax2.set_ylabel('Sum Score Ratio')
ax2.set_ylim(ax1.get_ylim())

first_legend = plt.legend(handles=[blue_patch, red_patch], loc='upper right')
plt.gca().add_artist(first_legend)
plt.legend(handles=shape_legends, loc='upper left')
plt.ylim(ymin, ymax)
plt.tight_layout()

plt.savefig("./figures/Dot_bar_plot_Trend_FOS_JUN_Neuroinflammation_all_cell_by_sample_median.pdf",
            dpi=300, bbox_inches='tight')
plt.show()

# JUN KO oracle lists
with open('./write/oracle_list_JUN.pkl', 'rb') as f:
    oracle_list_JUN_B = pickle.load(f)
with open('../T_CD4_/write/oracle_list_JUN.pkl', 'rb') as f:
    oracle_list_JUN_T_CD4 = pickle.load(f)
with open('../Myeloid_/write/oracle_list_JUN.pkl', 'rb') as f:
    oracle_list_JUN_Myeloid = pickle.load(f)
with open('../NK_/write/oracle_list_JUN.pkl', 'rb') as f:
    oracle_list_JUN_NK = pickle.load(f)
with open('../T_CD8_/write/oracle_list_JUN.pkl', 'rb') as f:
    oracle_list_JUN_T_CD8 = pickle.load(f)

# FOS KO oracle lists
with open('./write/oracle_list.pkl', 'rb') as f:
    oracle_list_B = pickle.load(f)
with open('../T_CD4_/write/oracle_list.pkl', 'rb') as f:
    oracle_list_T_CD4 = pickle.load(f)
with open('../Myeloid_/write/oracle_list.pkl', 'rb') as f:
    oracle_list_Myeloid = pickle.load(f)
with open('../NK_/write/oracle_list.pkl', 'rb') as f:
    oracle_list_NK = pickle.load(f)
with open('../T_CD8_/write/oracle_list.pkl', 'rb') as f:
    oracle_list_T_CD8 = pickle.load(f)




# ##############################################
# NMO/HC 287-sample processing
# Normalization -> Harmony -> gene-set scoring -> AllCells.zip -> CSV
# ##############################################
os.chdir(SCRIPT_DIR)

import anndata as ad
import scipy.sparse as sp
import zarr


# Input and output
raw_matrix_dir = SCRIPT_DIR / "data" / "AllSample.matrix"
metadata_file = SCRIPT_DIR / "data" / "CellMetadata.txt"
geneset_file = SCRIPT_DIR / "data" / "GeneSet.gmt"
all_cells_file = SCRIPT_DIR / "data" / "AllCells.zip"
output_file = SCRIPT_DIR / "out" / "NMO287_sample_level_plot_data.csv"
output_file.parent.mkdir(parents=True, exist_ok=True)

sample_key = "orig.ident"
group_key = "Group"
celltype_key = "Celltype"
pathway_score = (
    "WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING_Score"
)


# 1. Normalization
adata = sc.read_10x_mtx(
    raw_matrix_dir,
    var_names="gene_symbols",
    make_unique=False,
    gex_only=True,
)
adata.var_names_make_unique(join=".")
adata.layers["counts"] = adata.X.copy()

metadata = pd.read_csv(
    metadata_file,
    sep=None,
    engine="python",
    index_col=0,
)
metadata.index = metadata.index.astype(str)
common_cells = adata.obs_names[adata.obs_names.isin(metadata.index)]
adata = adata[common_cells].copy()
adata.obs = metadata.loc[adata.obs_names].copy()

required_columns = [sample_key, group_key, celltype_key]
missing_columns = [
    column for column in required_columns if column not in adata.obs.columns
]
if missing_columns:
    raise KeyError(f"Missing metadata columns: {missing_columns}")

adata.var["mitochondrial"] = (
    adata.var_names.str.upper().str.startswith("MT-")
)
adata.var["ribosomal"] = (
    adata.var_names.str.upper().str.match(r"^RP[SL]")
)
adata.var["red_blood_cell"] = adata.var_names.str.upper().isin(
    ["HBA1", "HBA2", "HBB", "HBD", "HBG1", "HBG2"]
)

sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mitochondrial", "red_blood_cell"],
    percent_top=None,
    log1p=False,
    inplace=True,
)
adata.obs = adata.obs.rename(
    columns={
        "n_genes_by_counts": "nFeature_RNA",
        "total_counts": "nCount_RNA",
        "pct_counts_mitochondrial": "percent.mito",
        "pct_counts_red_blood_cell": "percent.rbc",
    }
)
adata.obs["percent.mito"] /= 100
adata.obs["percent.rbc"] /= 100

sc.pp.filter_genes(adata, min_cells=1)
adata = adata[
    (adata.obs["nFeature_RNA"] > 200)
    & (adata.obs["nFeature_RNA"] < 10000)
    & (adata.obs["percent.mito"] < 0.25)
    & (adata.obs["percent.rbc"] < 0.20)
].copy()

remove_genes = (
    adata.var["mitochondrial"]
    | adata.var["ribosomal"]
    | adata.var["red_blood_cell"]
)
adata = adata[:, ~remove_genes].copy()

adata.layers["data"] = adata.layers["counts"].copy()
sc.pp.normalize_total(adata, layer="data", target_sum=1e4)
sc.pp.log1p(adata, layer="data")
sc.pp.highly_variable_genes(
    adata,
    layer="counts",
    n_top_genes=min(3000, adata.n_vars),
    flavor="seurat_v3",
    span=0.5,
)


# 2. Harmony integration
adata.layers["scale.data"] = adata.layers["data"].copy()
regressors = [
    column
    for column in ["nCount_RNA", "percent.mito"]
    if column in adata.obs.columns
]
if regressors:
    sc.pp.regress_out(
        adata,
        layer="scale.data",
        keys=regressors,
    )

sc.pp.scale(
    adata,
    layer="scale.data",
    zero_center=True,
)
n_pcs = min(
    50,
    adata.n_obs - 1,
    int(adata.var["highly_variable"].sum()) - 1,
)
sc.pp.pca(
    adata,
    layer="scale.data",
    n_comps=n_pcs,
    mask_var="highly_variable",
    svd_solver="arpack",
    random_state=2025,
)
sc.external.pp.harmony_integrate(
    adata,
    key=sample_key,
    theta=2,
    lamb=1,
    max_iter_harmony=10,
    max_iter_kmeans=20,
)
sc.pp.neighbors(
    adata,
    use_rep="X_pca_harmony",
    n_neighbors=15,
    n_pcs=min(20, n_pcs),
    random_state=2025,
)
sc.tl.umap(
    adata,
    min_dist=0.6,
    spread=1.0,
    random_state=2025,
)
del adata.layers["scale.data"]


# 3. Gene-set scoring
adata.X = adata.layers["data"].copy()
available_genes = set(adata.var_names)

with geneset_file.open() as handle:
    for line in handle:
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 3:
            continue

        set_name = fields[0].replace("-", "_").replace(" ", "_")
        score_name = (
            set_name
            if set_name.endswith("_Score")
            else f"{set_name}_Score"
        )
        genes = sorted(set(fields[2:]).intersection(available_genes))
        if genes:
            sc.tl.score_genes(
                adata,
                gene_list=genes,
                score_name=score_name,
                random_state=2025,
            )

if pathway_score not in adata.obs.columns:
    raise KeyError(f"Missing pathway score: {pathway_score}")

with zarr.storage.ZipStore(str(all_cells_file), mode="w") as store:
    adata.write_zarr(store)


# 4. DDIT4 and pathway score export
with zarr.storage.ZipStore(str(all_cells_file), mode="r") as store:
    adata = ad.io.read_zarr(store)

ddit4 = adata[:, "DDIT4"].X
if sp.issparse(ddit4):
    ddit4 = ddit4.toarray()
adata.obs["DDIT4"] = np.asarray(ddit4).reshape(-1)

sample_level_data = (
    adata.obs[
        [
            sample_key,
            group_key,
            celltype_key,
            "DDIT4",
            pathway_score,
        ]
    ]
    .groupby(
        [celltype_key, group_key, sample_key],
        observed=True,
    )[["DDIT4", pathway_score]]
    .mean()
    .reset_index()
    .rename(columns={group_key: "group"})
)

sample_level_data = sample_level_data[
    [
        sample_key,
        celltype_key,
        "group",
        "DDIT4",
        pathway_score,
    ]
].dropna()
sample_level_data.to_csv(output_file, index=False)


# ##############################################
# BCR mutation analysis with local alignment and mismatch calculation
# ##############################################
import pandas as pd
from Bio import pairwise2
from Bio.pairwise2 import format_alignment
from Bio.Seq import Seq
import re

def build_region_dict(fasta_file):
    region_dict = {}
    current_key = None
    current_seq = []
    with open(fasta_file) as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if current_key and current_seq:
                    region_dict[current_key] = ''.join(current_seq)
                    current_seq = []
                if 'REGION' in line:
                    parts = line[1:].split('|')
                    if len(parts) >= 3:
                        current_key = parts[2]
                    else:
                        current_key = None
                else:
                    current_key = None
            elif current_key:
                current_seq.append(line)
    if current_key and current_seq:
        region_dict[current_key] = ''.join(current_seq)
        
    return region_dict

def is_nonsynonymous_mutation(codon1, codon2):
    try:
        amino_acid1 = Seq(codon1).translate()
        amino_acid2 = Seq(codon2).translate()
    except:
        return False
    
    return amino_acid1 != amino_acid2

# Compute synonymous and nonsynonymous mismatches using local sequence alignment
def count_mismatches_with_local_alignment(seq1, seq2p):
    seq2 =str(seq2p).upper()

    if re.match("[ATGC]", seq2):
        if not seq1 or not seq2:
            return 0, 0
        alignments = pairwise2.align.localms(seq1, seq2, 
                                           2,
                                           1,
                                           -2,
                                           -0.5)
        if not alignments:
            return 0, 0
        best_alignment = alignments[0]
        aligned_seq1, aligned_seq2 = best_alignment[0], best_alignment[1]
        mismatches = sum(1 for a, b in zip(aligned_seq1, aligned_seq2) 
                        if a != b and a != '-' and b != '-')
        nonsynonymous_mismatches = 0
        for i in range(0, len(aligned_seq1), 3):
            codon1 = aligned_seq1[i:i+3]
            codon2 = aligned_seq2[i:i+3]
            
            if '-' in codon1 or '-' in codon2 or len(codon1) < 3 or len(codon2) < 3:
                continue 
            if codon1 != codon2:
                if is_nonsynonymous_mutation(codon1, codon2):
                    nonsynonymous_mismatches += 1
        return nonsynonymous_mismatches, mismatches
    else:
        return 0, 0


# Calculatton of each region in VDJ sequence 
def process_annotations(annotations_file, region_dict, sample):
    try:
        df = pd.read_csv(annotations_file)
    except:
        print ("The one above is empty")
    else:
        for idx, row in df.iterrows():

            if re.match("[ATGC]", str(row['fwr1_nt']).upper()) and re.match("[ATGC]", str(row['fwr2_nt']).upper()) and re.match("[ATGC]", str(row['fwr3_nt']).upper()) and re.match("[ATGC]", str(row['fwr4_nt']).upper()) and re.match("[ATGC]", str(row['cdr1_nt']).upper()) and re.match("[ATGC]", str(row['cdr2_nt']).upper()) and re.match("[ATGC]", str(row['cdr3_nt']).upper()):             
                # Sample names
                df.at[idx, 'sample'] = sample
                # Get V、D、J gene sequences
                v_seq = region_dict.get(row['v_gene'], '')
                d_seq = region_dict.get(row['d_gene'], '')
                j_seq = region_dict.get(row['j_gene'], '')

                vdj_seq = v_seq + d_seq + j_seq
                df.at[idx, 'VDJseq'] = vdj_seq
                
                # FR region
                [fwr1_Rmismatchesnum, fwr1_mismatchesnum] = count_mismatches_with_local_alignment(vdj_seq, row['fwr1_nt'])
                fwr1_Smismatchesnum = fwr1_mismatchesnum - fwr1_Rmismatchesnum
                fwr1_R2S = fwr1_Rmismatchesnum/max(fwr1_Smismatchesnum,1)
                df.at[idx, 'fwr1_Rmismatchesnum'] = fwr1_Rmismatchesnum
                df.at[idx, 'fwr1_Smismatchesnum'] = fwr1_Smismatchesnum
                df.at[idx, 'fwr1_mismatches'] = fwr1_mismatchesnum
                df.at[idx, 'fwr1_ntLen'] = len(row['fwr1_nt'])
                df.at[idx, 'fwr1_R2S'] = fwr1_R2S
                df.at[idx, 'fwr1_RmutFre'] = fwr1_Rmismatchesnum/len(row['fwr1_nt']) * 100
                df.at[idx, 'fwr1_SmutFre'] = fwr1_Smismatchesnum/len(row['fwr1_nt']) * 100        
                df.at[idx, 'fwr1_mutFre'] = fwr1_mismatchesnum/len(row['fwr1_nt']) * 100

                [fwr2_Rmismatchesnum, fwr2_mismatchesnum] = count_mismatches_with_local_alignment(vdj_seq, row['fwr2_nt'])
                fwr2_Smismatchesnum = fwr2_mismatchesnum - fwr2_Rmismatchesnum
                fwr2_R2S = fwr2_Rmismatchesnum/max(fwr2_Smismatchesnum,1)
                df.at[idx, 'fwr2_Rmismatchesnum'] = fwr2_Rmismatchesnum
                df.at[idx, 'fwr2_Smismatchesnum'] = fwr2_Smismatchesnum
                df.at[idx, 'fwr2_mismatches'] = fwr2_mismatchesnum
                df.at[idx, 'fwr2_ntLen'] = len(row['fwr2_nt'])
                df.at[idx, 'fwr2_R2S'] = fwr2_R2S
                df.at[idx, 'fwr2_RmutFre'] = fwr2_Rmismatchesnum/len(row['fwr2_nt']) * 100
                df.at[idx, 'fwr2_SmutFre'] = fwr2_Smismatchesnum/len(row['fwr2_nt']) * 100        
                df.at[idx, 'fwr2_mutFre'] = fwr2_mismatchesnum/len(row['fwr2_nt']) * 100

                [fwr3_Rmismatchesnum, fwr3_mismatchesnum] = count_mismatches_with_local_alignment(vdj_seq, row['fwr3_nt'])
                fwr3_Smismatchesnum = fwr3_mismatchesnum - fwr3_Rmismatchesnum
                fwr3_R2S = fwr3_Rmismatchesnum/max(fwr3_Smismatchesnum,1)
                df.at[idx, 'fwr3_Rmismatchesnum'] = fwr3_Rmismatchesnum
                df.at[idx, 'fwr3_Smismatchesnum'] = fwr3_Smismatchesnum
                df.at[idx, 'fwr3_mismatches'] = fwr3_mismatchesnum
                df.at[idx, 'fwr3_ntLen'] = len(row['fwr3_nt'])
                df.at[idx, 'fwr3_R2S'] = fwr3_R2S
                df.at[idx, 'fwr3_RmutFre'] = fwr3_Rmismatchesnum/len(row['fwr3_nt']) * 100
                df.at[idx, 'fwr3_SmutFre'] = fwr3_Smismatchesnum/len(row['fwr3_nt']) * 100        
                df.at[idx, 'fwr3_mutFre'] = fwr3_mismatchesnum/len(row['fwr3_nt']) * 100

                [fwr4_Rmismatchesnum, fwr4_mismatchesnum] = count_mismatches_with_local_alignment(vdj_seq, row['fwr4_nt'])
                fwr4_Smismatchesnum = fwr4_mismatchesnum - fwr4_Rmismatchesnum
                fwr4_R2S = fwr4_Rmismatchesnum/max(fwr4_Smismatchesnum,1)
                df.at[idx, 'fwr4_Rmismatchesnum'] = fwr4_Rmismatchesnum
                df.at[idx, 'fwr4_Smismatchesnum'] = fwr4_Smismatchesnum
                df.at[idx, 'fwr4_mismatches'] = fwr4_mismatchesnum
                df.at[idx, 'fwr4_ntLen'] = len(row['fwr4_nt'])
                df.at[idx, 'fwr4_R2S'] = fwr4_R2S
                df.at[idx, 'fwr4_RmutFre'] = fwr4_Rmismatchesnum/len(row['fwr4_nt']) * 100
                df.at[idx, 'fwr4_SmutFre'] = fwr4_Smismatchesnum/len(row['fwr4_nt']) * 100        
                df.at[idx, 'fwr4_mutFre'] = fwr4_mismatchesnum/len(row['fwr4_nt']) * 100

                # CDR region
                [cdr1_Rmismatchesnum, cdr1_mismatchesnum] = count_mismatches_with_local_alignment(vdj_seq, row['cdr1_nt'])
                cdr1_Smismatchesnum = cdr1_mismatchesnum - cdr1_Rmismatchesnum
                cdr1_R2S = cdr1_Rmismatchesnum/max(cdr1_Smismatchesnum,1)
                df.at[idx, 'cdr1_Rmismatchesnum'] = cdr1_Rmismatchesnum
                df.at[idx, 'cdr1_Smismatchesnum'] = cdr1_Smismatchesnum
                df.at[idx, 'cdr1_mismatches'] = cdr1_mismatchesnum
                df.at[idx, 'cdr1_ntLen'] = len(row['cdr1_nt'])
                df.at[idx, 'cdr1_R2S'] = cdr1_R2S
                df.at[idx, 'cdr1_RmutFre'] = cdr1_Rmismatchesnum/len(row['cdr1_nt']) * 100
                df.at[idx, 'cdr1_SmutFre'] = cdr1_Smismatchesnum/len(row['cdr1_nt']) * 100        
                df.at[idx, 'cdr1_mutFre'] = cdr1_mismatchesnum/len(row['cdr1_nt']) * 100

                [cdr2_Rmismatchesnum, cdr2_mismatchesnum] = count_mismatches_with_local_alignment(vdj_seq, row['cdr2_nt'])
                cdr2_Smismatchesnum = cdr2_mismatchesnum - cdr2_Rmismatchesnum
                cdr2_R2S = cdr2_Rmismatchesnum/max(cdr2_Smismatchesnum,1)
                df.at[idx, 'cdr2_Rmismatchesnum'] = cdr2_Rmismatchesnum
                df.at[idx, 'cdr2_Smismatchesnum'] = cdr2_Smismatchesnum
                df.at[idx, 'cdr2_mismatches'] = cdr2_mismatchesnum
                df.at[idx, 'cdr2_ntLen'] = len(row['cdr2_nt'])
                df.at[idx, 'cdr2_R2S'] = cdr2_R2S
                df.at[idx, 'cdr2_RmutFre'] = cdr2_Rmismatchesnum/len(row['cdr2_nt']) * 100
                df.at[idx, 'cdr2_SmutFre'] = cdr2_Smismatchesnum/len(row['cdr2_nt']) * 100        
                df.at[idx, 'cdr2_mutFre'] = cdr2_mismatchesnum/len(row['cdr2_nt']) * 100

                [cdr3_Rmismatchesnum, cdr3_mismatchesnum] = count_mismatches_with_local_alignment(vdj_seq, row['cdr3_nt'])
                cdr3_Smismatchesnum = cdr3_mismatchesnum - cdr3_Rmismatchesnum
                cdr3_R2S = cdr3_Rmismatchesnum/max(cdr3_Smismatchesnum,1)
                df.at[idx, 'cdr3_Rmismatchesnum'] = cdr3_Rmismatchesnum
                df.at[idx, 'cdr3_Smismatchesnum'] = cdr3_Smismatchesnum
                df.at[idx, 'cdr3_mismatches'] = cdr3_mismatchesnum
                df.at[idx, 'cdr3_ntLen'] = len(row['cdr3_nt'])
                df.at[idx, 'cdr3_R2S'] = cdr3_R2S
                df.at[idx, 'cdr3_RmutFre'] = cdr3_Rmismatchesnum/len(row['cdr3_nt']) * 100
                df.at[idx, 'cdr3_SmutFre'] = cdr3_Smismatchesnum/len(row['cdr3_nt']) * 100        
                df.at[idx, 'cdr3_mutFre'] = cdr3_mismatchesnum/len(row['cdr3_nt']) * 100

                # FRsum
                fwrsum_Rmismatchesnum = fwr1_Rmismatchesnum + fwr2_Rmismatchesnum + fwr3_Rmismatchesnum + fwr4_Rmismatchesnum
                fwrsum_Smismatchesnum = fwr1_Smismatchesnum + fwr2_Smismatchesnum + fwr3_Smismatchesnum + fwr4_Smismatchesnum
                fwrsum_R2S = fwrsum_Rmismatchesnum/max(fwrsum_Smismatchesnum,1)
                fwrsum_mismatchesnum = fwr1_mismatchesnum + fwr2_mismatchesnum + fwr3_mismatchesnum + fwr4_mismatchesnum
                fwrsum_ntlen = len(row['fwr1_nt']) + len(row['fwr2_nt']) + len(row['fwr3_nt']) + len(row['fwr4_nt'])
                df.at[idx, 'fwrsum_Rmismatchesnum'] = fwrsum_Rmismatchesnum
                df.at[idx, 'fwrsum_Smismatchesnum'] = fwrsum_Smismatchesnum
                df.at[idx, 'fwrsum_mismatchesnum'] = fwrsum_mismatchesnum
                df.at[idx, 'fwrsum_ntLen'] = fwrsum_ntlen
                df.at[idx, 'fwrsum_R2S'] = fwrsum_R2S
                df.at[idx, 'fwrsum_RmutFre'] = fwrsum_Rmismatchesnum/fwrsum_ntlen * 100
                df.at[idx, 'fwrsum_SmutFre'] = fwrsum_Smismatchesnum/fwrsum_ntlen * 100        
                df.at[idx, 'fwrsum_mutFre'] = fwrsum_mismatchesnum/fwrsum_ntlen * 100        

                # CDRsum
                cdrsum_Rmismatchesnum = cdr1_Rmismatchesnum + cdr2_Rmismatchesnum + cdr3_Rmismatchesnum
                cdrsum_Smismatchesnum = cdr1_Smismatchesnum + cdr2_Smismatchesnum + cdr3_Smismatchesnum
                cdrsum_R2S = cdrsum_Rmismatchesnum/max(cdrsum_Smismatchesnum,1)
                cdrsum_mismatchesnum = cdr1_mismatchesnum + cdr2_mismatchesnum + cdr3_mismatchesnum
                cdrsum_ntlen = len(row['cdr1_nt']) + len(row['cdr2_nt']) + len(row['cdr3_nt'])
                df.at[idx, 'cdrsum_Rmismatchesnum'] = cdrsum_Rmismatchesnum
                df.at[idx, 'cdrsum_Smismatchesnum'] = cdrsum_Smismatchesnum
                df.at[idx, 'cdrsum_mismatchesnum'] = cdrsum_mismatchesnum
                df.at[idx, 'cdrsum_ntLen'] = cdrsum_ntlen
                df.at[idx, 'cdrsum_R2S'] = cdrsum_R2S
                df.at[idx, 'cdrsum_RmutFre'] = cdrsum_Rmismatchesnum/cdrsum_ntlen * 100
                df.at[idx, 'cdrsum_SmutFre'] = cdrsum_Smismatchesnum/cdrsum_ntlen * 100        
                df.at[idx, 'cdrsum_mutFre'] = cdrsum_mismatchesnum/cdrsum_ntlen * 100 

                # VDJsum
                VDJ_Rmismatchesnum = fwrsum_Rmismatchesnum + cdrsum_Rmismatchesnum
                VDJ_Smismatchesnum = fwrsum_Smismatchesnum + cdrsum_Smismatchesnum
                VDJ_R2S = VDJ_Rmismatchesnum/max(VDJ_Smismatchesnum,1)
                VDJ_mismatchesnum = fwrsum_mismatchesnum + cdrsum_mismatchesnum
                VDJ_ntlen = fwrsum_ntlen + cdrsum_ntlen
                df.at[idx, 'VDJ_Rmismatchesnum'] = VDJ_Rmismatchesnum
                df.at[idx, 'VDJ_Smismatchesnum'] = VDJ_Smismatchesnum
                df.at[idx, 'VDJ_mismatchesnum'] = VDJ_mismatchesnum
                df.at[idx, 'VDJ_ntLen'] = VDJ_ntlen
                df.at[idx, 'VDJ_R2S'] = VDJ_R2S
                df.at[idx, 'VDJ_RmutFre'] = VDJ_Rmismatchesnum/VDJ_ntlen * 100
                df.at[idx, 'VDJ_SmutFre'] = VDJ_Smismatchesnum/VDJ_ntlen * 100        
                df.at[idx, 'VDJ_mutFre'] = VDJ_mismatchesnum/VDJ_ntlen * 100       
        return df

# Reference fasta file
fasta_file = "./data/VDJregions.fa"
region_dict = build_region_dict(fasta_file)

import os
import pandas as pd
BCRdirs = "./data/BCRfiles/"
num = 1
# Traverse directories to find folders with names containing "BCR"
for root, dirs, files in os.walk(BCRdirs):
    for dir_name in dirs:
        if 'BCR' in dir_name:
            sample = (dir_name.rsplit("_",1))[0]
            file_path = os.path.join(root, dir_name, 'filtered_contig_annotations.csv')
            # Process annotation files and compute synonymous and nonsynonymous mismatches
            print (num)
            print (dir_name)
            filesize = os.stat(file_path).st_size
            print (filesize)
            if  filesize > 5:
                result_df = process_annotations(file_path, region_dict, sample)
                out_file_path = os.path.join(root, dir_name, 'filtered_contig_annotations_mutFre.csv')
                result_df.to_csv(out_file_path, index=False)
            num = num +1
print ("Done!")





##############################################
# pySCENIC Transcription Factors analysis
# RSS analysis and visualization for all groups
##############################################
import os
import math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pyscenic.rss import regulon_specificity_scores
from pyscenic.plotting import plot_rss
from adjustText import adjust_text

# --- Parameters ---
WORKDIR    = "./data/Tpex_Ttran_Tex_pyscenic"
GROUP_COL  = "label2"     # grouping column in meta.csv
TOP_N      = 10           # top TFs to label per group
N_COLS     = 4            # number of panels per row
PANEL_W    = 7            # panel width (inch)
PANEL_H    = 10           # panel height (inch)
OUT_PREFIX = "RSS_AllGroups"

auc_file  = os.path.join(WORKDIR, "auc_mtx.csv")
meta_file = os.path.join(WORKDIR, "meta.csv")

# --- Load AUC matrix and metadata ---
auc = pd.read_csv(auc_file, index_col=0)
auc.index = auc.index.astype(str)
meta = pd.read_csv(meta_file)

# --- Detect cell ID column ---
candidate_id_cols = ["CellID", "cell_id", "cell", "barcode", "Barcodes", "X", "x", "Unnamed: 0"]
cell_id_col = next((c for c in candidate_id_cols if c in meta.columns), meta.columns[0])
meta[cell_id_col] = meta[cell_id_col].astype(str)
meta = meta.drop_duplicates(subset=[cell_id_col]).set_index(cell_id_col)

# --- Check grouping column ---
if GROUP_COL not in meta.columns:
    raise ValueError(f"GROUP_COL='{GROUP_COL}' not found in meta.csv.\nAvailable columns: {list(meta.columns)}")

# --- Align cells and prepare group labels ---
common_cells = auc.index.intersection(meta.index)
if len(common_cells) == 0:
    raise ValueError(
        "No overlapping cell IDs between auc_mtx.csv and meta.csv.\n"
        "Check whether both use the same barcode system."
    )

auc2 = auc.loc[common_cells]
cats = meta.loc[common_cells, GROUP_COL].astype(str)

# --- Remove invalid groups ---
cats = cats.replace(["nan", "None", "NA", ""], np.nan)
keep = cats.notna()
auc2 = auc2.loc[keep]
cats = cats.loc[keep]

groups = sorted(cats.unique().tolist())

print("AUC shape:", auc2.shape)
print("n_groups:", len(groups))
print("groups:", groups)

# --- Compute RSS ---
rss = regulon_specificity_scores(auc2, cats)  # regulons x groups
rss.to_csv(os.path.join(WORKDIR, f"{OUT_PREFIX}_rss_scores.csv"))
print("RSS shape:", rss.shape, "saved.")

# ---  Multi-panel RSS visualization ---
nrows = math.ceil(len(groups) / N_COLS)
fig_w = PANEL_W * N_COLS
fig_h = PANEL_H * nrows

fig = plt.figure(figsize=(fig_w, fig_h))

# --- Plot each group ---
for i, g in enumerate(groups, start=1):
    ax = fig.add_subplot(nrows, N_COLS, i)
    plot_rss(rss, g, top_n=TOP_N, max_n=None, ax=ax)
    ax.set_title(str(g), fontsize=14)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.grid(False)

    # --- Adjust label positions to reduce overlap ---
    if len(ax.texts) > 0:
        for t in ax.texts:
            t.set_fontsize(9)

        adjust_text(
            ax.texts,
            ax=ax,
            autoalign="xy",
            only_move={"text": "xy"},
            expand_text=(1.10, 1.20),
            expand_points=(1.20, 1.30),
            force_text=(0.3, 0.5),
            force_points=(0.2, 0.4),
            arrowprops=dict(arrowstyle="-", color="lightgrey", lw=0.6),
        )

# --- Global axis labels ---
fig.text(0.5, 0.01, "Regulon", ha="center", va="center", fontsize=16)
fig.text(0.01, 0.5, "Regulon specificity score (RSS)",
         ha="center", va="center", rotation="vertical", fontsize=16)
plt.tight_layout(rect=[0.03, 0.03, 1, 1])

# --- Save outputs ---
out_pdf = os.path.join("./figures/", f"{OUT_PREFIX}.pdf")
out_png = os.path.join("./figures/", f"{OUT_PREFIX}.png")
plt.savefig(out_pdf, bbox_inches="tight")
plt.savefig(out_png, dpi=300, bbox_inches="tight")
plt.show()
print("Saved:", out_pdf, out_png)
