### Figure1
##############################################
# scRNA-seq data processing, quality control, TCR/BCR integration and cell type annotation
##############################################
library(Seurat)
library(dplyr)
library(DoubletFinder)
library(harmony)

# Add TCR/BCR clonotype information
add_clonotype <- function(tcr_prefix, seurat_obj, type = "t") {
  fcap <- file.path(tcr_prefix, "filtered_contig_annotations.csv")
  empty_or_header_only <-
    !file.exists(fcap) ||
    file.info(fcap)$size == 0 ||
    length(readLines(fcap, warn = FALSE)) <= 1
  if (empty_or_header_only) {
    if (type == "t") {
      seurat_obj$t_clonotype_id <- NA
      seurat_obj$t_cdr3s_aa <- NA
    } else {
      seurat_obj$b_clonotype_id <- NA
      seurat_obj$b_cdr3s_aa <- NA
    }
    return(seurat_obj)
  }
  
  tcr <- read.csv(file.path(tcr_prefix, "filtered_contig_annotations.csv"))
  tcr <- tcr[!duplicated(tcr$barcode), ]
  tcr <- tcr[, c("barcode", "raw_clonotype_id")]
  colnames(tcr)[2] <- "clonotype_id"
  
  clono <- read.csv(file.path(tcr_prefix, "clonotypes.csv"))
  tcr <- merge(tcr, clono[, c("clonotype_id", "cdr3s_aa")])
  rownames(tcr) <- tcr$barcode
  tcr$barcode <- NULL
  colnames(tcr) <- paste(type, colnames(tcr), sep = "_")
  
  tcr <- tcr[rownames(tcr) %in% colnames(seurat_obj), , drop = FALSE]
  if (nrow(tcr) == 0) {
    if (type == "t") {
      seurat_obj$t_clonotype_id <- NA
      seurat_obj$t_cdr3s_aa <- NA
    } else {
      seurat_obj$b_clonotype_id <- NA
      seurat_obj$b_cdr3s_aa <- NA
    }
    return(seurat_obj)
  }
  AddMetaData(seurat_obj, metadata = tcr)
}

# Load data
matrix_directory <- "./raw_data/scRNA/matrix/"
TCR_directory    <- "./raw_data/scRNA/TCR/"
BCR_directory    <- "./raw_data/scRNA/BCR/"
matrix_sample <- list.dirs(matrix_directory, FALSE, FALSE)
TCR_sample    <- list.dirs(TCR_directory, FALSE, FALSE)
BCR_sample    <- list.dirs(BCR_directory, FALSE, FALSE)

# Create Seurat objects
scRNAlist <- list()
for (i in seq_along(matrix_sample)) {
  counts <- Read10X(file.path(matrix_directory, matrix_sample[i]))
  sc <- CreateSeuratObject(counts, project = matrix_sample[i])
  sc[["percent.mt"]] <- PercentageFeatureSet(sc, pattern = "^MT-")
  sc$log10GenesPerUMI <- log10(sc$nFeature_RNA) / log10(sc$nCount_RNA)
  scRNAlist[[i]] <- sc
}

# QC filtering and preprocessing
for (i in seq_along(scRNAlist)) {
  scRNAlist[[i]] <- subset(scRNAlist[[i]],
                           subset = percent.mt < 20 &
                             nFeature_RNA >= 200 &
                             nCount_RNA >= 200 &
                             log10GenesPerUMI > 0.7)
  
  scRNAlist[[i]] <- NormalizeData(scRNAlist[[i]])
  scRNAlist[[i]] <- FindVariableFeatures(scRNAlist[[i]])
  scRNAlist[[i]] <- ScaleData(scRNAlist[[i]])
  scRNAlist[[i]] <- RunPCA(scRNAlist[[i]], npcs = 30)
  
  scRNAlist[[i]] <- RunUMAP(scRNAlist[[i]], dims = 1:30)
  scRNAlist[[i]] <- FindNeighbors(scRNAlist[[i]], dims = 1:30)
  scRNAlist[[i]] <- FindClusters(scRNAlist[[i]], resolution = 0.5)
}

# Doublet removal
for (i in seq_along(scRNAlist)) {
  Doubletrate <- ncol(scRNAlist[[i]]) * 8 * 1e-6
  sweep.res.list <- paramSweep(scRNAlist[[i]], PCs = 1:30, sct = FALSE)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  mpK <- as.numeric(as.vector(bcmvn$pK[which.max(bcmvn$BCmetric)]))
  annotations <- scRNAlist[[i]]@meta.data$seurat_clusters
  homotypic.prop <- modelHomotypic(annotations)
  nExp_poi <- round(Doubletrate * nrow(scRNAlist[[i]]@meta.data))
  nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))
  scRNAlist[[i]] <- doubletFinder(scRNAlist[[i]], PCs = 1:30, pN = 0.25, pK = mpK, nExp = nExp_poi.adj, reuse.pANN = FALSE, sct = FALSE)
  scRNAlist[[i]]$doubFind_res <- scRNAlist[[i]]@meta.data %>% select(contains('DF.classifications'))
  scRNAlist[[i]]$doubFind_score <- scRNAlist[[i]]@meta.data %>% select(contains('pANN'))
  scRNAlist[[i]] <- subset(scRNAlist[[i]], doubFind_res == "Singlet")
  print(table(scRNAlist[[i]]$orig.ident))
}

# Add TCR/BCR and remove dual-positive cells
for (i in seq_along(scRNAlist)) {
  scRNAlist[[i]] <- add_clonotype(
    file.path(TCR_directory, TCR_sample[i]),
    scRNAlist[[i]], "t")
  scRNAlist[[i]] <- add_clonotype(
    file.path(BCR_directory, BCR_sample[i]),
    scRNAlist[[i]], "b")
  scRNAlist[[i]] <- subset(
    scRNAlist[[i]],
    subset = !(!is.na(t_clonotype_id) & !is.na(b_clonotype_id)))
}

# Merge and batch correction
seurat_obj <- merge(scRNAlist[[1]], y = scRNAlist[-1])
seurat_obj <- JoinLayers(seurat_obj)
seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj)
seurat_obj <- ScaleData(seurat_obj)
seurat_obj <- RunPCA(seurat_obj)
seurat_obj <- RunHarmony(seurat_obj, group.by.vars = "orig.ident")
seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:30)
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:30)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.8)

# Parse sample information from orig.ident
library(tidyr)
meta <- seurat_obj@meta.data
meta <- meta %>%
  separate(
    orig.ident,
    into = c("Tissue", "Patient", "Time"),
    sep = "_",
    remove = FALSE
  ) %>%
  mutate(
    Sample = orig.ident,
    Group = ifelse(grepl("-R", Patient), "R", "NR"),
    Patient2 = paste0(Patient, "-", Group)
  )
seurat_obj@meta.data <- meta

# Metadata TCR/BCR mark
seurat_obj$TCRBCR <- "NA"
seurat_obj$TCRBCR[!is.na(seurat_obj$t_clonotype_id) & is.na(seurat_obj$b_clonotype_id)] <- "TCR"
seurat_obj$TCRBCR[!is.na(seurat_obj$b_clonotype_id) & is.na(seurat_obj$t_clonotype_id)] <- "BCR"

# Cell type annotation based on canonical markers
markers <- c("CD3D", "CD3E",
             "CD4", "CCR7", "TCF7", "IL7R", # T_CD4
             "CD8A", "CD8B", "GZMA", "GZMB", # T_CD8
             "TRGV9", "TRDV2",# gdT
             "NCAM1", "KLRF1", "KLRC1", "CD160", # NK
             "MKI67",  "TOP2A", # Cycling
             "MS4A1", "CD79A", "CD79B", "IGHD", "IGHM", # B
             "CD38", "CD27", "XBP1", "PRDM1", "MZB1", "JCHAIN", "IGHA1", "IGHG1", "SDC1", # PB/PC
             "LILRA4", "CLEC4C", # pDC
             "CD1C", "FCER1A", # cDC
             "LYZ", "FCGR3A", # Mono_CD16
             "CD14", # Mono_CD14
             "MARCO", "C1QA", "C1QB", "C1QC", # Macrophages
             "PF4", "PPBP", # Megakaryocyte
             "CYTL1", "CD34", # HSC
             "HBA1", "HBA2", "HBB", # HBC
             "FCGR3B", "CXCR2", "MME" # Neutrophil
)
new_labels <- c(
  "T_CD4", "T_CD8", "gdT", "NK", "Cycling",
  "B", "PB/PC", "pDC", "cDC",
  "Mono_CD16", "Mono_CD14", "Macrophages",
  "Megakaryocyte", "HSC", "HBC", "Neutrophil"
)
# cluster IDs corresponding to new_labels (must match cluster count and order)
cluster_ids <- levels(seurat_obj$seurat_clusters) # TODO: adjust to actual annotation order
# Map cluster → cell type
seurat_obj$label <- plyr::mapvalues(
  x = seurat_obj$seurat_clusters,
  from = cluster_ids,
  to   = new_labels
)

# Clinical state annotation
seurat_obj$Symptom_Baseline_label <- case_when(
  # Baseline samples
  grepl("Baseline", seurat_obj$Sample) ~ "Baseline",
  
  # Relapse samples
  grepl("-R", seurat_obj$Patient2) &
    !grepl("Baseline", seurat_obj$Sample) &
    !grepl("6M", seurat_obj$Sample) &
    !grepl("12M", seurat_obj$Sample) ~ "Relapse",
  grepl("-R", seurat_obj$Patient2) &
    grepl("6M", seurat_obj$Sample) ~ "Remission",
  grepl("-R", seurat_obj$Patient2) &
    grepl("12M", seurat_obj$Sample) ~ "Remission",
  
  # Remission samples
  grepl("-NR", seurat_obj$Patient2) &
    !grepl("Baseline", seurat_obj$Sample) ~ "Remission",
  TRUE ~ NA_character_
)
seurat_obj$Symptom_Baseline_label <- factor(
  seurat_obj$Symptom_Baseline_label,
  levels = c("Baseline", "Remission", "Relapse")
)
# Save object
save(seurat_obj, file = "./data/seurat_obj.Rdata")

##############################################
# UMAP visualization of scRNA-seq cells under different groupings
##############################################
# Load required libraries
library(Seurat)
library(dplyr)
library(ggplot2)
# Load seurat_obj
load(file = './data/seurat_obj.Rdata')
seurat_obj$Patient2 <- factor(seurat_obj$Patient2,
                              levels = c('P1-NR', 'P2-NR', 'P3-NR', 'P4-NR', 'P5-NR',
                                         'P1-R', 'P2-R', 'P3-R', 'P4-R'))
# Define color palettes
colorlist_patient <- c('P1-NR' = '#000080', 'P2-NR' = '#2C4C86', 'P3-NR' = '#3D68B8',
                       'P4-NR' = '#6186CB', 'P5-NR' = '#84A0D7',
                       'P1-R' = '#C74038', 'P2-R' = '#D36C67',
                       'P3-R' = '#DF938E', 'P4-R' = '#EAB8B5')
colorlist_cell <- c('T_CD4' = '#AFD8E8', 'T_CD8' = '#5FB2D2', 'gdT' = '#5492AA',
                    'NK' = '#908FC5', 'Cycling' = '#969910', 'B' = '#FEFE9F',
                    'PB/PC' = '#EDC806', 'pDC' = '#EDB206', 'cDC' = '#EA8A23',
                    'Mono_CD16' = '#FE5923', 'Mono_CD14' = '#F8E0EB',
                    'Macrophages' = '#D88591', 'Megakaryocyte' = '#9F3B4A',
                    'HSC' = '#3D6643', 'HBC' = '#53A251', 'Neutrophil' = '#B3CC9C')
colorlist_symptom <- c('Ab-repositive' = '#DF938E', "Baseline" = '#D36C67',
                       "Remission" = '#2C4C86', "Relapse" = '#C74038')
# Standardize cell type annotations
seurat_obj$label <- factor(seurat_obj$label,
                           levels = c("T_CD4", "T_CD8", "gdT", "NK", "Cycling",
                                      "B", "PB/PC", "pDC", "cDC", "Mono_CD16",
                                      "Mono_CD14", "Macrophages", "Megakaryocyte",
                                      "HSC", "HBC", "Neutrophil"))
# Update symptom labels
seurat_obj$Symptom_Baseline_label2 <- seurat_obj$Symptom_Baseline_label
repos_samples <- c('P1-R_6M', 'P2-R_12M', 'P3-R_12M', 'P4-R_12M')
seurat_obj$Patient_Time <- paste0(seurat_obj$Patient2, '_', seurat_obj$Time)
seurat_obj$Symptom_Baseline_label2[seurat_obj$Patient_Time %in% repos_samples] <- 'Ab-repositive'
seurat_obj$Symptom_Baseline_label2 <- factor(seurat_obj$Symptom_Baseline_label2,
                                             levels = c('Baseline', 'Remission',
                                                        'Ab-repositive', 'Relapse'))
# Standardize time points
seurat_obj$Time2 <- as.character(seurat_obj$Time)
time_mapping <- c('12M' = '1Y', '18M' = '1.5Y', '24M' = '2Y',
                  '30M' = '2.5Y', '36M' = '3Y')
for (old_time in names(time_mapping)) {
  seurat_obj$Time2[seurat_obj$Time2 == old_time] <- time_mapping[old_time]
}
# Create combined metadata columns
seurat_obj$Symptom_Time2 <- paste0(seurat_obj$Symptom_Baseline_label2, '_', seurat_obj$Time2)
seurat_obj$Patient2_Time2 <- paste0(seurat_obj$Patient2, '_', seurat_obj$Time2)
seurat_obj$Patient2_Time2 <- factor(seurat_obj$Patient2_Time2,
                                    levels = c("P1-NR_Baseline", "P1-NR_6M", "P1-NR_1Y", "P1-NR_3Y",
                                               "P2-NR_Baseline", "P2-NR_6M", "P2-NR_1Y", "P2-NR_3Y",
                                               "P3-NR_Baseline", "P3-NR_6M", "P3-NR_2Y", "P3-NR_3Y",
                                               "P4-NR_Baseline", "P4-NR_6M", "P4-NR_1.5Y", "P4-NR_2.5Y",
                                               "P5-NR_Baseline", "P5-NR_6M",
                                               "P1-R_Baseline", "P1-R_6M", "P1-R_1Y", "P1-R_2.5Y",
                                               "P2-R_Baseline", "P2-R_6M", "P2-R_1Y", "P2-R_1.5Y", "P2-R_2.5Y",
                                               "P3-R_Baseline", "P3-R_6M", "P3-R_1Y", "P3-R_2.5Y",
                                               "P4-R_Baseline", "P4-R_6M", "P4-R_1Y", "P4-R_1.5Y", "P4-R_2.5Y"))
# UMAP visualization by patient
pdf('./figures/RNA_UMAP_patient.pdf', width = 5, height = 5)
DimPlot(seurat_obj, reduction = "umap", group.by = 'Patient2',
        raster = TRUE, pt.size = 1.5,
        cols = colorlist_patient, raster.dpi = c(1024, 1024)) +
  coord_fixed() + ggtitle('') +
  theme(axis.line = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(), axis.title = element_blank())
dev.off()
# UMAP visualization by cell type
pdf('./figures/RNA_UMAP_celltype.pdf', width = 5, height = 5)
DimPlot(seurat_obj, reduction = "umap", group.by = 'label',
        label = FALSE, repel = TRUE, raster = FALSE,
        cols = colorlist_cell) +
  coord_fixed() + ggtitle('') +
  theme(axis.line = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(), axis.title = element_blank())
dev.off()
# UMAP visualization by symptom status
pdf('./figures/RNA_UMAP_Symptom_Baseline_label2.pdf', width = 5, height = 5)
DimPlot(seurat_obj, reduction = "umap", group.by = 'Symptom_Baseline_label2',
        raster = TRUE, pt.size = 1.5,
        cols = colorlist_symptom, raster.dpi = c(1024, 1024)) +
  coord_fixed() + ggtitle('') +
  theme(axis.line = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(), axis.title = element_blank())
dev.off()
# Calculate cell type proportions
cell_prop_df <- seurat_obj@meta.data %>%
  group_by(Patient2_Time2, label, Symptom_Time2) %>%
  summarise(count = n(), .groups = 'drop') %>%
  group_by(Patient2_Time2) %>%
  mutate(percentage = count / sum(count)) %>%
  ungroup() %>%
  as.data.frame()
# Plot cell type proportion barplot
pdf('./figures/RNA_cell_proportion.pdf', width = 12, height = 8)
ggplot(cell_prop_df, aes(x = Patient2_Time2, y = percentage, fill = label)) +
  geom_bar(stat = "identity", position = "stack", width = 0.6) +
  labs(title = "", x = '', y = "Proportion", fill = "Cell Type") +
  theme_minimal() +
  scale_fill_manual(values = colorlist_cell, name = "Cell Type") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank())
dev.off()

##############################################
# scATAC-seq data processing, quality control, and cell type annotation
##############################################
# Load required libraries
library(AnnotationHub)
library(Matrix)
library(Seurat)
library(Signac)
library(dplyr)
library(GenomicRanges)
library(ggplot2)
library(patchwork)
library(biovizBase)
library(BSgenome.Hsapiens.UCSC.hg38)
blacklist_hg38_unified <- Signac::blacklist_hg38

# Define quality control function
quality_add <- function(atac_seurat) {
  # Compute nucleosome signal score per cell
  atac_seurat <- NucleosomeSignal(object = atac_seurat)
  
  # Compute TSS enrichment score per cell
  atac_seurat <- TSSEnrichment(object = atac_seurat)
  
  # Calculate fraction of reads in peaks
  atac_seurat$pct_reads_in_peaks <- atac_seurat$peak_region_fragments /
    atac_seurat$passed_filters * 100
  
  # Calculate blacklist ratio manually
  peaks <- atac_seurat@assays$peaks@ranges
  is_blacklisted <- peaks %over% blacklist_hg38_unified
  blacklist_counts <- colSums(atac_seurat@assays$peaks@counts[is_blacklisted, ])
  total_counts <- colSums(atac_seurat@assays$peaks@counts)
  blacklist_ratio <- blacklist_counts / total_counts
  atac_seurat$blacklist_ratio <- blacklist_ratio
  
  return(atac_seurat)
}
# Load gene annotations (GRCh38-2020-A reference genome)
load(file = './data/annotations.Rdata')
# Set ATAC data directory and get sample list
atac_directory <- './raw_data/ATAC'
dir_use <- list.dirs(atac_directory, full.names = FALSE, recursive = FALSE)
# Initialize lists for storing Seurat objects
seurat_list <- list()
n <- 0
# Process each sample
for (i in dir_use) {
  n <- n + 1
  
  # Read peak-cell matrix
  sample_dir <- file.path(atac_directory, i)
  counts <- Matrix::readMM(file.path(sample_dir, "filtered_peak_bc_matrix/matrix.mtx"))
  barcodes <- readLines(file.path(sample_dir, "filtered_peak_bc_matrix/barcodes.tsv"))
  peaks <- read.table(file.path(sample_dir, "filtered_peak_bc_matrix/peaks.bed"),
                      sep = "\t", col.names = c("chr", "start", "end"))
  
  # Create GenomicRanges object
  peak_ranges <- makeGRangesFromDataFrame(peaks)
  colnames(counts) <- barcodes
  rownames(counts) <- GRangesToString(peak_ranges)
  
  # Create ChromatinAssay
  chrom_assay <- CreateChromatinAssay(
    counts = counts,
    sep = c(":", "-"),
    fragments = file.path(sample_dir, "fragments.tsv.gz"),
    min.cells = 10,
    min.features = 200
  )
  
  # Read cell metadata
  metadata <- read.csv(
    file = file.path(sample_dir, "singlecell.csv"),
    header = TRUE,
    row.names = 1
  )
  
  # Create Seurat object
  seurat_obj <- CreateSeuratObject(
    counts = chrom_assay,
    assay = "peaks",
    meta.data = metadata
  )
  seurat_obj$sample_id <- i
  
  # Remove non-standard chromosomes
  peaks.keep <- seqnames(granges(seurat_obj)) %in%
    standardChromosomes(granges(seurat_obj))
  seurat_obj <- seurat_obj[as.vector(peaks.keep), ]
  
  # Add gene annotations
  Annotation(seurat_obj) <- annotations
  
  # Add quality control metrics
  seurat_obj <- quality_add(seurat_obj)
  
  seurat_list[[n]] <- seurat_obj
  print(paste0(n, ':', i, ' DONE'))
}
# Save raw seurat list
save(seurat_list, file = './results/combined_seurat_list_raw.Rdata')
# Merge all samples
seurat_atac_obj <- merge(seurat_list[[1]],
                         seurat_list[2:length(seurat_list)],
                         add.cell.ids = dir_use)
# Quality control visualization before filtering
pdf('./figures/process/DensityScatter_plot.pdf')
DensityScatter(seurat_atac_obj, x = 'nCount_peaks', y = 'TSS.enrichment',
               log_x = TRUE, quantiles = TRUE)
dev.off()
pdf('./figures/process/quality_nCount_peaks_TSS_enrichment_before.pdf',
    width = 10, height = 10)
(VlnPlot(object = seurat_atac_obj, features = c('nCount_peaks'),
         pt.size = 0, group.by = 'sample_id') +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    theme(legend.position = "none")) +
  (VlnPlot(object = seurat_atac_obj, features = c('TSS.enrichment'),
           pt.size = 0, group.by = 'sample_id') +
     theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
     theme(legend.position = "none"))
dev.off()
pdf('./figures/process/quality_blacklist_ratio_nucleosome_signal_pct_reads_in_peaks_before.pdf',
    width = 10, height = 15)
(VlnPlot(object = seurat_atac_obj, features = c('blacklist_ratio'),
         pt.size = 0, group.by = 'sample_id') +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    theme(legend.position = "none")) +
  (VlnPlot(object = seurat_atac_obj, features = c('nucleosome_signal'),
           pt.size = 0, group.by = 'sample_id') +
     theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
     theme(legend.position = "none")) +
  (VlnPlot(object = seurat_atac_obj, features = c('pct_reads_in_peaks'),
           pt.size = 0, group.by = 'sample_id') +
     theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
     theme(legend.position = "none"))
dev.off()
# Apply quality control filters
seurat_atac_obj <- subset(
  x = seurat_atac_obj,
  subset = nCount_peaks < 200000 &
    pct_reads_in_peaks > 20 &
    blacklist_ratio < 0.05 &
    nucleosome_signal < 5 &
    TSS.enrichment > 2
)
# Quality control visualization after filtering
pdf('./figures/process/quality_nCount_peaks_TSS_enrichment_after.pdf',
    width = 10, height = 10)
(VlnPlot(object = seurat_atac_obj, features = c('nCount_peaks'),
         pt.size = 0, group.by = 'sample_id') +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    theme(legend.position = "none")) +
  (VlnPlot(object = seurat_atac_obj, features = c('TSS.enrichment'),
           pt.size = 0, group.by = 'sample_id') +
     theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
     theme(legend.position = "none"))
dev.off()
pdf('./figures/process/quality_blacklist_ratio_nucleosome_signal_pct_reads_in_peaks_after.pdf',
    width = 10, height = 15)
(VlnPlot(object = seurat_atac_obj, features = c('blacklist_ratio'),
         pt.size = 0, group.by = 'sample_id') +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    theme(legend.position = "none")) +
  (VlnPlot(object = seurat_atac_obj, features = c('nucleosome_signal'),
           pt.size = 0, group.by = 'sample_id') +
     theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
     theme(legend.position = "none")) +
  (VlnPlot(object = seurat_atac_obj, features = c('pct_reads_in_peaks'),
           pt.size = 0, group.by = 'sample_id') +
     theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
     theme(legend.position = "none"))
dev.off()
# Normalization and dimensionality reduction using LSI
seurat_atac_obj <- RunTFIDF(seurat_atac_obj)
seurat_atac_obj <- FindTopFeatures(seurat_atac_obj, min.cutoff = 'q95')
seurat_atac_obj <- RunSVD(seurat_atac_obj)
# Evaluate correlation between LSI components and sequencing depth
DepthCor(seurat_atac_obj)
# Run UMAP excluding first LSI component (technical variation)
seurat_atac_obj <- RunUMAP(object = seurat_atac_obj, reduction = 'lsi', dims = 2:30)
seurat_atac_obj <- FindNeighbors(object = seurat_atac_obj, reduction = 'lsi', dims = 2:30)
seurat_atac_obj <- FindClusters(object = seurat_atac_obj, verbose = FALSE, algorithm = 3)
# Create gene activity matrix
gene.activities <- GeneActivity(seurat_atac_obj)
# Add gene activity as new assay and normalize
seurat_atac_obj[['RNA']] <- CreateAssayObject(counts = gene.activities)
DefaultAssay(seurat_atac_obj) <- 'RNA'
seurat_atac_obj <- NormalizeData(object = seurat_atac_obj, assay = 'RNA')
# Load scRNA-seq reference data for cell type annotation
load(file = './data/seurat_obj.Rdata')
atac_features <- rownames(seurat_atac_obj@assays$RNA)
use_feature <- atac_features[atac_features %in% VariableFeatures(seurat_obj)]
# Scale data with selected features
seurat_atac_obj <- ScaleData(seurat_atac_obj, features = use_feature)
# Save processed object
save(seurat_atac_obj, file = './results/seurat_atac_processed.Rdata')

# Cell type annotation using scRNA-seq reference
# Load processed ATAC-seq object
load(file = './results/seurat_atac_processed.Rdata')
# Load scRNA-seq reference
load(file = './data/seurat_obj.Rdata')

# Subsample reference to reduce computational burden
refdata <- subset(seurat_obj, cells = sample(colnames(seurat_obj), size = 50000))
# Set memory limit for parallel processing
options(future.globals.maxSize = 1024 * 1024 * 1024)
# Initialize list to store predictions
list_use_predict <- list()
n <- 0
# Perform cell type annotation for each sample separately
for (i in unique(seurat_atac_obj$sample_id)) {
  n <- n + 1
  
  # Subset ATAC-seq object by sample
  atac_subset <- seurat_atac_obj[, seurat_atac_obj$sample_id == i]
  
  # Normalize RNA assay
  atac_subset <- NormalizeData(object = atac_subset, assay = 'RNA')
  
  # Get features for transfer learning
  atac_features <- rownames(atac_subset@assays$RNA)
  use_feature <- atac_features[atac_features %in% VariableFeatures(seurat_obj)]
  
  # Scale data
  atac_subset <- ScaleData(atac_subset, features = use_feature)
  
  # Find transfer anchors between reference and query
  transfer.anchors <- FindTransferAnchors(
    reference = refdata,
    query = atac_subset,
    features = use_feature,
    reference.assay = "RNA",
    query.assay = "RNA",
    reduction = "cca"
  )
  
  # Transfer cell type labels
  celltype.predictions <- TransferData(
    anchorset = transfer.anchors,
    refdata = refdata$label,
    weight.reduction = atac_subset[["lsi"]],
    dims = 2:30
  )
  
  # Add predictions to metadata
  atac_subset <- AddMetaData(atac_subset, metadata = celltype.predictions)
  
  # Store predicted cell types
  list_use_predict[[n]] <- atac_subset$predicted.id
  
  # Clear memory
  gc()
  
  print(paste0("Sample ", i, " completed (", n, "/",
               length(unique(seurat_atac_obj$sample_id)), ")"))
}
# Save prediction results
save(list_use_predict, file = './results/list_use_predict.Rdata')
# Combine predictions from all samples
bind_predict <- unlist(list_use_predict)
# Add combined predictions to original object
seurat_atac_obj <- AddMetaData(
  object = seurat_atac_obj,
  metadata = bind_predict,
  col.name = "predicted.id"
)
# Save annotated object
save(seurat_atac_obj, file = './results/seurat_atac_classified.Rdata')

##############################################
# UMAP visualization of scATAC-seq cells under different groupings
##############################################
# Load required libraries
library(Seurat)
library(Signac)
library(dplyr)
library(ggplot2)
library(patchwork)
# Clean environment
rm(list = ls())
gc()
# Load scATAC-seq data
load(file = './results/seurat_atac_classified.Rdata')

# Check object status
Idents(seurat_atac_obj)
DefaultAssay(seurat_atac_obj)
# Patient ID mapping: R = Responder, NR = Non-responder
seurat_atac_obj$Patient2 <- factor(seurat_atac_obj$Patient2,
                                   levels = c('P1-NR', 'P2-NR', 'P3-NR', 'P4-NR', 'P5-NR',
                                              'P1-R', 'P2-R', 'P3-R', 'P4-R'))
# Define color palettes
colorlist_patient <- c('P1-NR' = '#000080', 'P2-NR' = '#2C4C86', 'P3-NR' = '#3D68B8',
                       'P4-NR' = '#6186CB', 'P5-NR' = '#84A0D7',
                       'P1-R' = '#C74038', 'P2-R' = '#D36C67',
                       'P3-R' = '#DF938E', 'P4-R' = '#EAB8B5')
colorlist_cell <- c('T_CD4' = '#AFD8E8', 'T_CD8' = '#5FB2D2', 'gdT' = '#5492AA',
                    'NK' = '#908FC5', 'Cycling' = '#969910', 'B' = '#FEFE9F',
                    'PB/PC' = '#EDC806', 'pDC' = '#EDB206', 'cDC' = '#EA8A23',
                    'Mono_CD16' = '#FE5923', 'Mono_CD14' = '#F8E0EB',
                    'Macrophages' = '#D88591', 'Megakaryocyte' = '#9F3B4A',
                    'HBC_HSC' = '#53A251', 'Neutrophil' = '#B3CC9C')
colorlist_symptom <- c('Ab-repositive' = '#DF938E', "Baseline" = '#D36C67',
                       "Remission" = '#2C4C86', "Relapse" = '#C74038')
# Standardize cell type annotations
seurat_atac_obj$predicted.id[seurat_atac_obj$predicted.id == 'PB_PC'] <- 'PB/PC'
seurat_atac_obj$predicted.id <- factor(seurat_atac_obj$predicted.id,
                                       levels = c("T_CD4", "T_CD8", "gdT", "NK", "Cycling",
                                                  "B", "PB/PC", "pDC", "cDC", "Mono_CD16",
                                                  "Mono_CD14", "Macrophages", "Megakaryocyte",
                                                  "HBC_HSC", "Neutrophil"))
# Update symptom labels
seurat_atac_obj$Symptom_Baseline_label2 <- seurat_atac_obj$Symptom_Baseline_label
repos_samples <- c('P1-R_6M', 'P2-R_12M', 'P3-R_12M', 'P4-R_12M')
seurat_atac_obj$Symptom_Baseline_label2[seurat_atac_obj$Patient_Time %in% repos_samples] <- 'Ab-repositive'
seurat_atac_obj$Symptom_Baseline_label2 <- factor(seurat_atac_obj$Symptom_Baseline_label2,
                                                  levels = c('Baseline', 'Remission',
                                                             'Ab-repositive', 'Relapse'))
# Standardize time points
seurat_atac_obj$Time2 <- as.character(seurat_atac_obj$Time)
time_mapping <- c('12M' = '1Y', '18M' = '1.5Y', '24M' = '2Y',
                  '30M' = '2.5Y', '36M' = '3Y')
for (old_time in names(time_mapping)) {
  seurat_atac_obj$Time2[seurat_atac_obj$Time2 == old_time] <- time_mapping[old_time]
}
# Create combined metadata columns
seurat_atac_obj$Symptom_Time2 <- paste0(seurat_atac_obj$Symptom_Baseline_label2, '_', seurat_atac_obj$Time2)
seurat_atac_obj$Patient2_Time2 <- paste0(seurat_atac_obj$Patient2, '_', seurat_atac_obj$Time2)
seurat_atac_obj$Patient2_Time2 <- factor(seurat_atac_obj$Patient2_Time2,
                                         levels = c("P1-NR_Baseline", "P1-NR_6M", "P1-NR_1Y", "P1-NR_3Y",
                                                    "P2-NR_Baseline", "P2-NR_6M", "P2-NR_1Y", "P2-NR_3Y",
                                                    "P3-NR_Baseline", "P3-NR_6M", "P3-NR_2Y", "P3-NR_3Y",
                                                    "P4-NR_Baseline", "P4-NR_6M", "P4-NR_1.5Y", "P4-NR_2.5Y",
                                                    "P5-NR_Baseline", "P5-NR_6M",
                                                    "P1-R_Baseline", "P1-R_6M", "P1-R_1Y", "P1-R_2.5Y",
                                                    "P2-R_Baseline", "P2-R_6M", "P2-R_1Y", "P2-R_1.5Y", "P2-R_2.5Y",
                                                    "P3-R_Baseline", "P3-R_6M", "P3-R_1Y", "P3-R_2.5Y",
                                                    "P4-R_Baseline", "P4-R_6M", "P4-R_1Y", "P4-R_1.5Y", "P4-R_2.5Y"))
# UMAP visualization by patient
pdf('./figures/ATAC_UMAP_patient.pdf', width = 5, height = 5)
DimPlot(seurat_atac_obj, group.by = 'Patient2', raster = TRUE, pt.size = 1.5,
        cols = colorlist_patient, raster.dpi = c(1024, 1024)) +
  coord_fixed() + ggtitle('') +
  theme(axis.line = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(), axis.title = element_blank())
dev.off()
# UMAP visualization by cell type
pdf('./figures/ATAC_UMAP_celltype.pdf', width = 5, height = 5)
DimPlot(seurat_atac_obj, group.by = 'predicted.id', raster = TRUE, pt.size = 1.5,
        label = TRUE, cols = colorlist_cell, raster.dpi = c(1024, 1024)) +
  coord_fixed() + ggtitle('') +
  theme(axis.line = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(), axis.title = element_blank())
dev.off()
# UMAP visualization by symptom status
pdf('./figures/ATAC_UMAP_Symptom_Baseline_label2.pdf', width = 5, height = 5)
DimPlot(seurat_atac_obj, group.by = 'Symptom_Baseline_label2', raster = TRUE, pt.size = 1.5,
        cols = colorlist_symptom, raster.dpi = c(1024, 1024)) +
  coord_fixed() + ggtitle('') +
  theme(axis.line = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(), axis.title = element_blank())
dev.off()
# Calculate cell type proportions
cell_prop_df <- seurat_atac_obj@meta.data %>%
  group_by(Patient2_Time2, predicted.id, Symptom_Time2) %>%
  summarise(count = n(), .groups = 'drop') %>%
  group_by(Patient2_Time2) %>%
  mutate(percentage = count / sum(count)) %>%
  ungroup() %>%
  as.data.frame()
# Plot cell type proportion barplot
pdf('./figures/ATAC_cell_proportion.pdf', width = 12, height = 8)
ggplot(cell_prop_df, aes(x = Patient2_Time2, y = percentage, fill = predicted.id)) +
  geom_bar(stat = "identity", position = "stack", width = 0.6) +
  labs(title = "", x = '', y = "Proportion", fill = "Cell Type") +
  theme_minimal() +
  scale_fill_manual(values = colorlist_cell, name = "Cell Type") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank())
dev.off()




### Figure2&FigureS2
##############################################
# module score and correlation with DDIT4
##############################################
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
# Load seurat object (already filtered in previous steps)
load(file = './data/seurat_obj.Rdata')
seurat_obj$Patient_Time <- paste0(seurat_obj$Patient2, '_', seurat_obj$Time)
# Filter: keep PBMC only, exclude specific samples
exclude_samples <- c("P2-R_reinfused_1M", "P2-R_reinfused_3M", "P2-R_36M")
seurat_obj <- seurat_obj[, seurat_obj$Sample_source == 'PBMC' &
                           !(seurat_obj$Patient_Time %in% exclude_samples)]
# Subset to major cell types for analysis
seurat_sub <- seurat_obj[, seurat_obj$celltype_for_compare %in% c('Myeloid', 'B', 'T_CD4', 'T_CD8', 'NK')]
# Build Relapse_Symptom_label metadata
seurat_sub$Symptom_label <- as.character(seurat_sub$Symptom)
seurat_sub$Symptom_label[seurat_sub$Symptom_label == 'yes'] <- 'Relapse'
seurat_sub$Symptom_label[seurat_sub$Symptom_label == 'no'] <- 'Remission'
seurat_sub$Relapse_label <- as.character(seurat_sub$Relapse)
seurat_sub$Relapse_label[seurat_sub$Relapse_label == 'yes'] <- 'Relapse_Group'
seurat_sub$Relapse_label[seurat_sub$Relapse_label == 'no'] <- 'Non_Relapse_Group'
seurat_sub$Symptom_Baseline_label <- as.character(seurat_sub$Symptom_label)
seurat_sub$Symptom_Baseline_label[seurat_sub$Time == 'Baseline'] <- 'Baseline'
seurat_sub$Relapse_Symptom_label <- paste0(seurat_sub$Relapse_label, '___',
                                           seurat_sub$Symptom_Baseline_label)
seurat_sub$Relapse_Symptom_label <- factor(
  seurat_sub$Relapse_Symptom_label,
  levels = c("Non_Relapse_Group___Baseline", "Non_Relapse_Group___Remission",
             "Relapse_Group___Baseline", "Relapse_Group___Remission",
             "Relapse_Group___Relapse")
)
# Load MSigDB pathway gene sets
load('./data/inflamma_msigdb_merged.Rdata')
colnames(msigdb_merged) <- gsub(" ", "_", colnames(msigdb_merged))
# Define pathways to analyze
pathway_names <- c("WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING",
                   "GOBP_POSITIVE_REGULATION_OF_T_HELPER_17_CELL_DIFFERENTIATION",
                   "RESPONSE_TO_REACTIVE_OXYGEN_SPECIES")
# Cell types to analyze
cell_types <- c('Myeloid', 'B', 'T_CD4', 'T_CD8', 'NK')
# -------------------------------------------------------
# Loop through each pathway
# -------------------------------------------------------
for (pathway_name in pathway_names) {
  
  # Extract pathway genes
  pathway_genes <- msigdb_merged[[pathway_name]]
  pathway_genes <- pathway_genes[!is.na(pathway_genes)]
  pathway_gene_list <- list(pathway_genes)
  names(pathway_gene_list) <- pathway_name
  
  # Calculate module score
  seurat_sub <- AddModuleScore(seurat_sub,
                               features = pathway_gene_list,
                               ctrl = 100,
                               name = pathway_name)
  
  score_col <- paste0(pathway_name, "1")
  
  # -------------------------------------------------------
  # Part 1: Correlation between pathway score and DDIT4
  # -------------------------------------------------------
  
  cor_data <- data.frame(
    pathway_score = seurat_sub@meta.data[[score_col]],
    DDIT4 = seurat_sub@assays$RNA@counts["DDIT4", ],
    orig.ident = seurat_sub$orig.ident,
    celltype = seurat_sub$celltype_for_compare
  )
  
  # Calculate per-sample per-celltype averages
  cor_avg <- cor_data %>%
    group_by(orig.ident, celltype) %>%
    summarise(Mean_DDIT4 = mean(DDIT4, na.rm = TRUE),
              Mean_score = mean(pathway_score, na.rm = TRUE),
              .groups = 'drop')
  
  # Scatter plots per cell type
  plot_list_cor <- list()
  
  for (ct in cell_types) {
    avg_ct <- subset(cor_avg, celltype == ct)
    
    cor_test <- cor.test(avg_ct$Mean_score, avg_ct$Mean_DDIT4, method = "pearson")
    
    p <- ggplot(avg_ct, aes(x = Mean_score, y = Mean_DDIT4)) +
      geom_point(size = 3, color = "lightcoral", alpha = 0.7) +
      geom_smooth(method = "lm", color = "black", linetype = "dashed") +
      annotate("text",
               x = min(avg_ct$Mean_score), y = max(avg_ct$Mean_DDIT4),
               label = paste("R =", round(cor_test$estimate, 2),
                             "\nP =", round(cor_test$p.value, 4)),
               hjust = 0, vjust = 1, size = 5) +
      labs(title = paste0(ct, " Correlation DDIT4 and score"),
           x = paste0(pathway_name, "\nScore"),
           y = paste0(ct, " DDIT4 Expression")) +
      theme_minimal()
    
    plot_list_cor[[ct]] <- p
  }
  
  plot_cor_all <- wrap_plots(plot_list_cor, ncol = 3)
  
  ggsave(filename = paste0('./figures/correlation_DDIT4_', pathway_name, '.pdf'),
         plot = plot_cor_all, width = 9, height = 9)
  
  # -------------------------------------------------------
  # Part 2: Heatmap of pathway score by group and cell type
  # -------------------------------------------------------
  
  metadata_bind <- data.frame()
  
  for (ct in cell_types) {
    meta_ct <- seurat_sub@meta.data %>%
      filter(celltype_for_compare == ct) %>%
      select(Relapse_Symptom_label, all_of(score_col))
    
    colnames(meta_ct)[2] <- "score"
    
    meta_summary <- meta_ct %>%
      group_by(Relapse_Symptom_label) %>%
      summarise(mean_score = mean(score, na.rm = TRUE),
                sd_score = sd(score, na.rm = TRUE),
                n_cells = n(),
                .groups = 'drop')
    
    meta_summary$mean_score_z <- as.numeric(scale(meta_summary$mean_score))
    meta_summary$mean_score_minmax <- (meta_summary$mean_score - min(meta_summary$mean_score)) /
      (max(meta_summary$mean_score) - min(meta_summary$mean_score))
    meta_summary$Cell_Type <- ct
    
    metadata_bind <- rbind(metadata_bind, meta_summary)
  }
  
  metadata_bind$Cell_Type <- factor(metadata_bind$Cell_Type,
                                    levels = c('B', 'Myeloid', 'NK', 'T_CD8', 'T_CD4'))
  
  # Split into non-relapse and relapse groups
  meta_non_relapse <- subset(metadata_bind,
                             Relapse_Symptom_label %in% c('Non_Relapse_Group___Baseline',
                                                          'Non_Relapse_Group___Remission'))
  meta_relapse <- subset(metadata_bind,
                         !(Relapse_Symptom_label %in% c('Non_Relapse_Group___Baseline',
                                                        'Non_Relapse_Group___Remission')))
  
  # Heatmap theme
  heatmap_theme <- theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black"),
      axis.text.y = element_text(color = "black"),
      axis.title = element_text(face = "bold"),
      panel.grid = element_blank(),
      panel.border = element_rect(color = "gray80", fill = NA)
    )
  
  p_non <- ggplot(meta_non_relapse, aes(x = Relapse_Symptom_label, y = Cell_Type, fill = mean_score_z)) +
    geom_tile(color = "black", linewidth = 0.3) +
    scale_fill_gradient(low = "#FFE6E6", high = "red", name = "Z-score",
                        limits = range(meta_non_relapse$mean_score_z)) +
    labs(title = paste0(pathway_name, "\nin Non-Relapse Group"),
         x = "Group", y = "Cell Type") +
    heatmap_theme
  
  p_rel <- ggplot(meta_relapse, aes(x = Relapse_Symptom_label, y = Cell_Type, fill = mean_score_z)) +
    geom_tile(color = "black", linewidth = 0.3) +
    scale_fill_gradient(low = "#FFE6E6", high = "red", name = "Z-score",
                        limits = range(meta_relapse$mean_score_z)) +
    labs(title = paste0(pathway_name, "\nin Relapse Group"),
         x = "Group", y = "Cell Type") +
    heatmap_theme
  
  plot_heatmap <- plot_spacer() + p_non + p_rel + plot_layout(widths = c(1, 2, 3))
  
  ggsave(filename = paste0('./figures/heatmap_', pathway_name, '_score.pdf'),
         plot = plot_heatmap, width = 7, height = 5)
  
}

##############################################
# pseudobulk differential expression and four-quadrant plots
##############################################
library(Seurat)
library(DESeq2)
library(dplyr)
library(ggplot2)
library(tibble)
library(ggrepel)

# Load annotated scRNA-seq object and define major cell type groups
scRNA_all <- readRDS("./data/sc_all_label_patient.rds")
table(scRNA_all$label)
scRNA_all$label <- factor(scRNA_all$label,
                          levels = c("T_CD4", "T_CD8", "gdT", "NK", "Cycling", "B", "PB/PC",
                                     "pDC", "cDC", "Mono_CD16", "Mono_CD14", "Macrophages",
                                     "Megakaryocyte", "HSC", "HBC", "Neutrophil"))

scRNA_all$celltype_group <- as.character(scRNA_all$label)
scRNA_all$celltype_group[scRNA_all$label %in% c("B", "PB/PC")] <- "B/PB/PC"
scRNA_all$celltype_group[scRNA_all$label %in% c('Mono_CD16', 'Mono_CD14', 'Macrophages', 'pDC', 'cDC')] <- "Myeloid"

# Subset to PBMC and the five major cell type groups
scRNA_all_pbmc <- subset(scRNA_all, SampleType == "PBMC" &
                           celltype_group %in% c("T_CD4", "T_CD8", "NK", "B/PB/PC", "Myeloid"))
table(scRNA_all_pbmc$State2, scRNA_all_pbmc$SampleType)
table(scRNA_all_pbmc$State2, scRNA_all_pbmc$celltype_group)
table(scRNA_all_pbmc$Patient)

### pseudobulk differential expression
# ==========================================
# 0. Preprocessing
# ==========================================
# Ensure orig.ident is character to avoid issues with numeric sample IDs
scRNA_all_pbmc$orig.ident <- as.character(scRNA_all_pbmc$orig.ident)
# Keep only BL and Remission
scRNA_sub <- subset(scRNA_all_pbmc, State2 %in% c("BL", "Remission"))
scRNA_sub$State2 <- factor(scRNA_sub$State2, levels = c("BL", "Remission"))
table(scRNA_sub$State2)
# Get all cell types
celltypes <- unique(scRNA_sub$celltype_group)
message("Cell types to process: ", paste(celltypes, collapse = ", "))
# Store results
res_list <- list()
# ==========================================
# 1. Loop over each cell type — run DESeq2 only, no thresholding
# ==========================================
for (ct in celltypes) {
  message("\n========================================")
  message("Processing cell type: ", ct)
  
  # ---- Subset to this cell type ----
  scRNA_ct <- subset(scRNA_sub, celltype_group == ct)
  
  state_sample_tbl <- table(scRNA_ct$orig.ident, scRNA_ct$State2)
  message("Samples per state:")
  print(state_sample_tbl)
  
  n_bl <- sum(state_sample_tbl[, "BL"] > 0)
  n_rem <- sum(state_sample_tbl[, "Remission"] > 0)
  message("BL samples: ", n_bl, " | Remission samples: ", n_rem)
  
  if (n_bl < 2 || n_rem < 2) {
    message("SKIP: ", ct, " — not enough samples (need >=2 per group)")
    next
  }
  
  # ---- AggregateExpression ----
  agg <- tryCatch({
    AggregateExpression(
      scRNA_ct,
      group.by = "orig.ident",
      assays = "RNA",
      slot = "counts",
      return.seurat = FALSE
    )
  }, error = function(e) {
    message("AggregateExpression (v5) failed, using manual aggregation.")
    NULL
  })
  
  if (!is.null(agg)) {
    pb_counts <- as.matrix(agg$RNA)
  } else {
    counts_mat <- GetAssayData(scRNA_ct, assay = "RNA", slot = "counts")
    meta_df <- scRNA_ct@meta.data
    pb_counts <- sapply(split(rownames(meta_df), meta_df$orig.ident), function(cells) {
      Matrix::rowSums(counts_mat[, cells, drop = FALSE])
    })
    pb_counts <- as.matrix(pb_counts)
  }
  
  # ---- Filter samples with low cell counts ----
  cell_counts <- table(scRNA_ct$orig.ident)
  keep_samples <- names(cell_counts)[cell_counts >= 10]
  
  if (length(keep_samples) < ncol(pb_counts)) {
    message("Removing samples with <10 cells: ",
            paste(setdiff(colnames(pb_counts), keep_samples), collapse = ", "))
    pb_counts <- pb_counts[, keep_samples, drop = FALSE]
  }
  
  # ---- Build sample information ----
  pb_meta <- data.frame(
    orig.ident = colnames(pb_counts),
    stringsAsFactors = FALSE
  )
  
  state_map <- scRNA_ct@meta.data %>%
    select(orig.ident, State2) %>%
    distinct()
  
  pb_meta <- pb_meta %>%
    left_join(state_map, by = "orig.ident") %>%
    mutate(State2 = factor(State2, levels = c("BL", "Remission")))
  
  if (length(unique(pb_meta$State2)) < 2) {
    message("SKIP: ", ct, " — only one state left after filtering")
    next
  }
  
  pb_counts <- pb_counts[, pb_meta$orig.ident]
  pb_counts <- round(pb_counts)
  
  message("Pseudo-bulk matrix: ", nrow(pb_counts), " genes x ", ncol(pb_counts), " samples")
  
  # ---- DESeq2 ----
  dds <- DESeqDataSetFromMatrix(
    countData = pb_counts,
    colData = pb_meta,
    design = ~ State2
  )
  
  keep <- rowSums(counts(dds)) >= 10
  dds <- dds[keep, ]
  
  dds <- DESeq(dds)
  
  # Extract results: Remission vs BL
  res <- results(dds, contrast = c("State2", "Remission", "BL"))
  
  # Keep basic results only, without significance calls
  res_df <- as.data.frame(res) %>%
    rownames_to_column("gene") %>%
    mutate(celltype = ct) %>%
    arrange(padj)
  
  res_list[[ct]] <- res_df
  
  message("Done: ", ct, " | Total genes tested: ", nrow(res_df))
}

# ==========================================
# 2. After loop: combine results + apply unified thresholds
# ==========================================
if (length(res_list) == 0) {
  stop("No results generated. Please check your data.")
}
all_res_RB <- bind_rows(res_list)
# ---- Set unified thresholds here ----
padj_cutoff <- 0.05
lfc_cutoff  <- 0.2
all_res_RB <- all_res_RB %>%
  mutate(
    significance = case_when(
      padj < padj_cutoff & log2FoldChange > lfc_cutoff  ~ "Up in Remission",
      padj < padj_cutoff & log2FoldChange < -lfc_cutoff ~ "Up in Baseline",
      TRUE ~ "NS"
    ),
    DEGs = case_when(
      padj < padj_cutoff & abs(log2FoldChange) > lfc_cutoff ~ "DEG",
      TRUE ~ "NS"
    )
  )


# ==========================================
# 0. Preprocessing
# ==========================================
scRNA_all_pbmc$orig.ident <- as.character(scRNA_all_pbmc$orig.ident)
# Keep only Remission and Relapse
scRNA_sub <- subset(scRNA_all_pbmc, State2 %in% c("Remission", "Relapse"))
scRNA_sub$State2 <- factor(scRNA_sub$State2, levels = c("Relapse", "Remission"))
celltypes <- unique(scRNA_sub$celltype_group)
message("Cell types to process: ", paste(celltypes, collapse = ", "))
res_list <- list()

# ==========================================
# 1. Loop over each cell type — run DESeq2 only, no thresholding
# ==========================================
for (ct in celltypes) {
  message("\n========================================")
  message("Processing cell type: ", ct)
  
  scRNA_ct <- subset(scRNA_sub, celltype_group == ct)
  
  state_sample_tbl <- table(scRNA_ct$orig.ident, scRNA_ct$State2)
  message("Samples per state:")
  print(state_sample_tbl)
  
  n_rel <- sum(state_sample_tbl[, "Relapse"] > 0)
  n_rem <- sum(state_sample_tbl[, "Remission"] > 0)
  message("Relapse samples: ", n_rel, " | Remission samples: ", n_rem)
  
  if (n_rel < 2 || n_rem < 2) {
    message("SKIP: ", ct, " — not enough samples (need >=2 per group)")
    next
  }
  
  # ---- AggregateExpression ----
  agg <- tryCatch({
    AggregateExpression(
      scRNA_ct,
      group.by = "orig.ident",
      assays = "RNA",
      slot = "counts",
      return.seurat = FALSE
    )
  }, error = function(e) {
    message("AggregateExpression (v5) failed, using manual aggregation.")
    NULL
  })
  
  if (!is.null(agg)) {
    pb_counts <- as.matrix(agg$RNA)
  } else {
    counts_mat <- GetAssayData(scRNA_ct, assay = "RNA", slot = "counts")
    meta_df <- scRNA_ct@meta.data
    pb_counts <- sapply(split(rownames(meta_df), meta_df$orig.ident), function(cells) {
      Matrix::rowSums(counts_mat[, cells, drop = FALSE])
    })
    pb_counts <- as.matrix(pb_counts)
  }
  
  # ---- Filter samples with low cell counts ----
  cell_counts <- table(scRNA_ct$orig.ident)
  keep_samples <- names(cell_counts)[cell_counts >= 10]
  
  if (length(keep_samples) < ncol(pb_counts)) {
    message("Removing samples with <10 cells: ",
            paste(setdiff(colnames(pb_counts), keep_samples), collapse = ", "))
    pb_counts <- pb_counts[, keep_samples, drop = FALSE]
  }
  
  # ---- Build sample information ----
  pb_meta <- data.frame(
    orig.ident = colnames(pb_counts),
    stringsAsFactors = FALSE
  )
  
  state_map <- scRNA_ct@meta.data %>%
    select(orig.ident, State2) %>%
    distinct()
  
  pb_meta <- pb_meta %>%
    left_join(state_map, by = "orig.ident") %>%
    mutate(State2 = factor(State2, levels = c("Relapse", "Remission")))
  
  if (length(unique(pb_meta$State2)) < 2) {
    message("SKIP: ", ct, " — only one state left after filtering")
    next
  }
  
  pb_counts <- pb_counts[, pb_meta$orig.ident]
  pb_counts <- round(pb_counts)
  
  message("Pseudo-bulk matrix: ", nrow(pb_counts), " genes x ", ncol(pb_counts), " samples")
  
  # ---- DESeq2 ----
  dds <- DESeqDataSetFromMatrix(
    countData = pb_counts,
    colData = pb_meta,
    design = ~ State2
  )
  
  keep <- rowSums(counts(dds)) >= 10
  dds <- dds[keep, ]
  
  dds <- DESeq(dds)
  
  # Extract results: Remission vs Relapse (Relapse as reference)
  res <- results(dds, contrast = c("State2", "Remission", "Relapse"))
  
  # Keep basic results only
  res_df <- as.data.frame(res) %>%
    rownames_to_column("gene") %>%
    mutate(celltype = ct) %>%
    arrange(padj)
  
  res_list[[ct]] <- res_df
  
  message("Done: ", ct, " | Total genes tested: ", nrow(res_df))
}
# ==========================================
# 2. After loop: combine results + apply unified thresholds
# ==========================================
if (length(res_list) == 0) {
  stop("No results generated. Please check your data.")
}
all_res_RR <- bind_rows(res_list)

# ---- Unified thresholds ----
padj_cutoff <- 0.05
lfc_cutoff  <- 0.2
all_res_RR <- all_res_RR %>%
  mutate(
    significance = case_when(
      padj < padj_cutoff & log2FoldChange > lfc_cutoff  ~ "Up in Remission",
      padj < padj_cutoff & log2FoldChange < -lfc_cutoff ~ "Up in Relapse",
      TRUE ~ "NS"
    ),
    DEGs = case_when(
      padj < padj_cutoff & abs(log2FoldChange) > lfc_cutoff ~ "DEG",
      TRUE ~ "NS"
    )
  )

# Intersect DEGs from the two comparisons
common_DEGs <- inner_join(
  all_res_RR %>% filter(DEGs == "DEG") %>% select(celltype, gene, lfc_RR = log2FoldChange, padj_RR = padj),
  all_res_RB %>% filter(DEGs == "DEG") %>% select(celltype, gene, lfc_RB = log2FoldChange, padj_RB = padj),
  by = c("celltype", "gene")
)
write.csv(common_DEGs, "./results/DEGs_RemissionVsBLandRemissionVsRelapse_logFC0.2_padj0.05.csv",
          row.names = FALSE)

plot_data <- common_DEGs %>%
  dplyr::count(celltype, name = "n_DEGs") %>%
  mutate(celltype = reorder(celltype, n_DEGs))

ggplot(plot_data, aes(x = 0, xend = n_DEGs, y = celltype, yend = celltype)) +
  geom_segment(color = "#5B9BD5", linewidth = 15, lineend = "round") +
  scale_x_continuous(
    expand = c(0, 0),
    limits = c(0, max(plot_data$n_DEGs) * 1.1),
    breaks = seq(0, 50, by = 10)
  ) +
  labs(
    x = "Number of DEGs",
    y = NULL,
    title = "Remission vs Baseline ∩ Remission vs Relapse"
  ) +
  theme_classic() +
  theme(
    axis.text.y = element_text(size = 12, color = "black"),
    axis.text.x = element_text(size = 10, color = "black"),
    axis.title.x = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.ticks = element_line(color = "black", linewidth = 0.8),
    plot.title = element_text(size = 11, hjust = 0.5, face = "plain"),
    panel.background = element_blank(),
    plot.background = element_blank()
  )

## Merge differential expression results from both comparisons
all_RR_RB <- inner_join(
  all_res_RR %>% select(celltype, gene, lfc_RR = log2FoldChange, padj_RR = padj, degRR = DEGs),
  all_res_RB %>% select(celltype, gene, lfc_RB = log2FoldChange, padj_RB = padj, degRB = DEGs),
  by = c("celltype", "gene")
) %>%
  mutate(
    lfc_RR = -lfc_RR,
    lfc_RB = -lfc_RB
  )
myeloid_DEGs <- all_RR_RB[all_RR_RB$celltype == "Myeloid", ]


# 1. Combine results and compute coordinates + point size
merged_DEG <- myeloid_DEGs %>%
  mutate(
    p_RB = pmax(padj_RB, 1e-300),
    p_RR = pmax(padj_RR, 1e-300),
    # Coordinates: signed -log10(P)
    x = pmin(pmax(-log10(p_RB) * sign(lfc_RB), -4), 4),
    y = pmin(pmax(-log10(p_RR) * sign(lfc_RR), -4), 4),
    # Point size: combined fold-change magnitude (sum of absolute FCs from both comparisons)
    fc_size = abs(lfc_RB) + abs(lfc_RR)
  )

# 2. Select genes to label
genes_to_label <- c('DDIT4', 'FOSB', 'JUNB')
# Mark genes to be labeled
merged_DEG$is_label <- merged_DEG$gene %in% genes_to_label
merged_DEG$is_degs <- merged_DEG$degRR == "DEG" & merged_DEG$degRB == "DEG" &
  merged_DEG$lfc_RB > 0 & merged_DEG$lfc_RR > 0
# 3. Plot
ggplot(merged_DEG, aes(x = x, y = y)) +
  # All non-DEG genes (grey, bottom layer)
  geom_point(
    data = merged_DEG %>% filter(!is_degs),
    size = 1,
    color = "grey", alpha = 1
  ) +
  geom_point(
    data = merged_DEG %>% filter(is_degs),
    size = 1,
    color = "red", alpha = 1
  ) +
  # Labeled genes (red, top layer, not covered by grey points)
  geom_point(
    data = merged_DEG %>% filter(is_degs & is_label),
    size = 1,
    color = "red", alpha = 1
  ) +
  geom_hline(yintercept = log10(0.05), linetype = "dashed", color = "grey50", linewidth = 0.6) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50", linewidth = 0.6) +
  geom_vline(xintercept = log10(0.05), linetype = "dashed", color = "grey50", linewidth = 0.6) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "grey50", linewidth = 0.6) +
  geom_text_repel(
    data = merged_DEG %>% filter(is_degs & is_label),
    aes(label = gene),
    size = 4, fontface = "italic", max.overlaps = 20,
    box.padding = 0.5,
    min.segment.length = 0,        # draw segment even at zero distance (default >0 hides it)
    segment.color = "black"        # segment color
  ) +
  coord_cartesian(xlim = c(-4, 4), ylim = c(-4, 4)) +
  labs(
    x = expression("log10(Padj) Remission<---->Baseline"),
    y = expression("log10(Padj) Remission<---->Relapse ")
  ) +
  theme_classic()


# 1. Combine results and compute coordinates + point size
merged_DEG <- myeloid_DEGs %>%
  mutate(
    # Coordinates: log2 fold changes from both comparisons
    x = pmin(pmax(lfc_RB, -4), 4),
    y = pmin(pmax(lfc_RR, -4), 4),
    # Point size: combined fold-change magnitude (sum of absolute FCs from both comparisons)
    fc_size = abs(lfc_RB) + abs(lfc_RR)
  )

# 2. Select genes to label
genes_to_label <- c('DDIT4', 'FOSB', 'JUNB')
# Mark genes to be labeled
merged_DEG$is_label <- merged_DEG$gene %in% genes_to_label
merged_DEG$is_degs <- merged_DEG$degRR == "DEG" & merged_DEG$degRB == "DEG" &
  merged_DEG$lfc_RB > 0 & merged_DEG$lfc_RR > 0
# 3. Plot
ggplot(merged_DEG, aes(x = x, y = y)) +
  # All non-DEG genes (grey, bottom layer)
  geom_point(
    data = merged_DEG %>% filter(!is_degs),
    size = 1,
    color = "grey", alpha = 1
  ) +
  geom_point(
    data = merged_DEG %>% filter(is_degs),
    size = 1,
    color = "red", alpha = 1
  ) +
  # Labeled genes (red, top layer, not covered by grey points)
  geom_point(
    data = merged_DEG %>% filter(is_degs & is_label),
    size = 1,
    color = "red", alpha = 1
  ) +
  geom_hline(yintercept = 0.2, linetype = "dashed", color = "grey50", linewidth = 0.6) +
  geom_hline(yintercept = -0.2, linetype = "dashed", color = "grey50", linewidth = 0.6) +
  geom_vline(xintercept = 0.2, linetype = "dashed", color = "grey50", linewidth = 0.6) +
  geom_vline(xintercept = -0.2, linetype = "dashed", color = "grey50", linewidth = 0.6) +
  geom_text_repel(
    data = merged_DEG %>% filter(is_degs & is_label),
    aes(label = gene),
    size = 4, fontface = "italic", max.overlaps = 20,
    box.padding = 0.5,
    min.segment.length = 0,        # draw segment even at zero distance (default >0 hides it)
    segment.color = "black"        # segment color
  ) +
  coord_cartesian(xlim = c(-4, 4), ylim = c(-4, 4)) +
  labs(
    x = expression("log2FC  Remission<---->Baseline"),
    y = expression("log2FC  Remission<---->Relapse")
  ) +
  theme_classic() +
  theme(legend.position = "none")



##############################################
# Differential accessibility analysis across conditions
##############################################
library(Seurat)
library(Signac)
library(dplyr)
library(GenomicRanges)
library(ggplot2)
library(patchwork)
# Load annotated ATAC-seq object
load(file = './results/seurat_atac_classified.Rdata')
# Subset by cell type
seurat_atac_B <- seurat_atac_obj[, seurat_atac_obj$findmarker_celltype == 'B']
seurat_atac_T_CD4 <- seurat_atac_obj[, seurat_atac_obj$findmarker_celltype == 'T_CD4']
seurat_atac_T_CD8 <- seurat_atac_obj[, seurat_atac_obj$findmarker_celltype == 'T_CD8']
seurat_atac_NK <- seurat_atac_obj[, seurat_atac_obj$findmarker_celltype == 'NK']
seurat_atac_Myeloid <- seurat_atac_obj[, seurat_atac_obj$findmarker_celltype == 'Myeloid']
# Save cell type subsets
save(seurat_atac_B, file = './results/seurat_atac_B.Rdata')
save(seurat_atac_T_CD4, file = './results/seurat_atac_T_CD4.Rdata')
save(seurat_atac_T_CD8, file = './results/seurat_atac_T_CD8.Rdata')
save(seurat_atac_NK, file = './results/seurat_atac_NK.Rdata')
save(seurat_atac_Myeloid, file = './results/seurat_atac_Myeloid.Rdata')
# --- All cells ---
DefaultAssay(seurat_atac_obj) <- 'peaks'
df_all_peaks_Relapse_vs_Remission <- FindMarkers(
  object = seurat_atac_obj,
  ident.1 = "Relapse",
  ident.2 = "Remission",
  test.use = 'wilcox',
  min.pct = 0.1,
  group.by = 'Symptom_Baseline_label',
  logfc.threshold = 0
)
df_all_peaks_Baseline_vs_Remission <- FindMarkers(
  object = seurat_atac_obj,
  ident.1 = "Baseline",
  ident.2 = "Remission",
  test.use = 'wilcox',
  min.pct = 0.1,
  group.by = 'Symptom_Baseline_label',
  logfc.threshold = 0
)
save(df_all_peaks_Relapse_vs_Remission, df_all_peaks_Baseline_vs_Remission,
     file = './results/da_peaks_all_cells.Rdata')
# --- B cells ---
DefaultAssay(seurat_atac_B) <- 'peaks'
df_B_peaks_Relapse_vs_Remission <- FindMarkers(
  object = seurat_atac_B,
  ident.1 = "Relapse",
  ident.2 = "Remission",
  test.use = 'wilcox',
  min.pct = 0.1,
  group.by = 'Symptom_Baseline_label',
  logfc.threshold = 0
)
df_B_peaks_Baseline_vs_Remission <- FindMarkers(
  object = seurat_atac_B,
  ident.1 = "Baseline",
  ident.2 = "Remission",
  test.use = 'wilcox',
  min.pct = 0.1,
  group.by = 'Symptom_Baseline_label',
  logfc.threshold = 0
)
save(df_B_peaks_Relapse_vs_Remission, df_B_peaks_Baseline_vs_Remission,
     file = './results/da_peaks_B.Rdata')
# --- CD4 T cells ---
DefaultAssay(seurat_atac_T_CD4) <- 'peaks'
df_T_CD4_peaks_Relapse_vs_Remission <- FindMarkers(
  object = seurat_atac_T_CD4,
  ident.1 = "Relapse",
  ident.2 = "Remission",
  test.use = 'wilcox',
  min.pct = 0.1,
  group.by = 'Symptom_Baseline_label',
  logfc.threshold = 0
)
df_T_CD4_peaks_Baseline_vs_Remission <- FindMarkers(
  object = seurat_atac_T_CD4,
  ident.1 = "Baseline",
  ident.2 = "Remission",
  test.use = 'wilcox',
  min.pct = 0.1,
  group.by = 'Symptom_Baseline_label',
  logfc.threshold = 0
)
save(df_T_CD4_peaks_Relapse_vs_Remission, df_T_CD4_peaks_Baseline_vs_Remission,
     file = './results/da_peaks_T_CD4.Rdata')
# --- CD8 T cells ---
DefaultAssay(seurat_atac_T_CD8) <- 'peaks'
df_T_CD8_peaks_Relapse_vs_Remission <- FindMarkers(
  object = seurat_atac_T_CD8,
  ident.1 = "Relapse",
  ident.2 = "Remission",
  test.use = 'wilcox',
  min.pct = 0.1,
  group.by = 'Symptom_Baseline_label',
  logfc.threshold = 0
)
df_T_CD8_peaks_Baseline_vs_Remission <- FindMarkers(
  object = seurat_atac_T_CD8,
  ident.1 = "Baseline",
  ident.2 = "Remission",
  test.use = 'wilcox',
  min.pct = 0.1,
  group.by = 'Symptom_Baseline_label',
  logfc.threshold = 0
)
save(df_T_CD8_peaks_Relapse_vs_Remission, df_T_CD8_peaks_Baseline_vs_Remission,
     file = './results/da_peaks_T_CD8.Rdata')
# --- NK cells ---
DefaultAssay(seurat_atac_NK) <- 'peaks'
df_NK_peaks_Relapse_vs_Remission <- FindMarkers(
  object = seurat_atac_NK,
  ident.1 = "Relapse",
  ident.2 = "Remission",
  test.use = 'wilcox',
  min.pct = 0.1,
  group.by = 'Symptom_Baseline_label',
  logfc.threshold = 0
)
df_NK_peaks_Baseline_vs_Remission <- FindMarkers(
  object = seurat_atac_NK,
  ident.1 = "Baseline",
  ident.2 = "Remission",
  test.use = 'wilcox',
  min.pct = 0.1,
  group.by = 'Symptom_Baseline_label',
  logfc.threshold = 0
)
save(df_NK_peaks_Relapse_vs_Remission, df_NK_peaks_Baseline_vs_Remission,
     file = './results/da_peaks_NK.Rdata')
# --- Myeloid cells ---
DefaultAssay(seurat_atac_Myeloid) <- 'peaks'
df_Myeloid_peaks_Relapse_vs_Remission <- FindMarkers(
  object = seurat_atac_Myeloid,
  ident.1 = "Relapse",
  ident.2 = "Remission",
  test.use = 'wilcox',
  min.pct = 0.1,
  group.by = 'Symptom_Baseline_label',
  logfc.threshold = 0
)
df_Myeloid_peaks_Baseline_vs_Remission <- FindMarkers(
  object = seurat_atac_Myeloid,
  ident.1 = "Baseline",
  ident.2 = "Remission",
  test.use = 'wilcox',
  min.pct = 0.1,
  group.by = 'Symptom_Baseline_label',
  logfc.threshold = 0
)
save(df_Myeloid_peaks_Relapse_vs_Remission, df_Myeloid_peaks_Baseline_vs_Remission,
     file = './results/da_peaks_Myeloid.Rdata')

##############################################
# Volcano plots for differentially accessible peaks
##############################################
library(ggplot2)
library(patchwork)
# Load DA peak results for each cell type
load(file = './results/da_peaks_B.Rdata')
load(file = './results/da_peaks_T_CD4.Rdata')
load(file = './results/da_peaks_T_CD8.Rdata')
load(file = './results/da_peaks_NK.Rdata')
load(file = './results/da_peaks_Myeloid.Rdata')
load(file = './results/da_peaks_all_cells.Rdata')
for (i in c('all','B','T_CD4','T_CD8','NK','Myeloid')) {
  
  base_use <- get(paste0('df_', i, '_peaks_Baseline_vs_Remission'))
  rela_use <- get(paste0('df_', i, '_peaks_Relapse_vs_Remission'))
  
  # --- Baseline vs Remission volcano plot ---
  markers <- base_use
  markers$peak <- rownames(markers)
  markers$log10_pval <- -log10(markers$p_val_adj)
  markers$significance <- ifelse(
    markers$p_val < 0.05 & abs(markers$avg_log2FC) > 0.25,
    ifelse(markers$avg_log2FC > 0, "Up", "Down"), "Not Sig"
  )
  
  all_num <- nrow(markers)
  up_num <- sum(markers$significance == "Up")
  down_num <- sum(markers$significance == "Down")
  
  p1 <- ggplot(markers, aes(x = avg_log2FC, y = log10_pval)) +
    geom_point(aes(color = significance), alpha = 0.6, size = 0.5) +
    scale_color_manual(values = c("Down" = "#619CFF", "Not Sig" = "grey", "Up" = "#F8766D")) +
    ggtitle(paste0('Baseline vs Remission\n', all_num)) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14),
      panel.background = element_blank(),
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA)
    ) +
    geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    labs(x = "log2(Fold change)", y = "-log10(P-value)", color = "Change") +
    scale_x_continuous(limits = c(-4, 4)) +
    scale_y_continuous(limits = c(0, 300)) +
    annotate("label", x = -3, y = 300 * 0.9,
             label = paste0(down_num, ' peaks'), size = 3,
             color = "black", fill = "#619CFF") +
    annotate("label", x = 3, y = 300 * 0.9,
             label = paste0(up_num, ' peaks'), size = 3,
             color = "black", fill = "#F8766D")
  
  # --- Relapse vs Remission volcano plot ---
  markers <- rela_use
  markers$peak <- rownames(markers)
  markers$log10_pval <- -log10(markers$p_val_adj)
  markers$significance <- ifelse(
    markers$p_val < 0.05 & abs(markers$avg_log2FC) > 0.25,
    ifelse(markers$avg_log2FC > 0, "Up", "Down"), "Not Sig"
  )
  
  all_num <- nrow(markers)
  up_num <- sum(markers$significance == "Up")
  down_num <- sum(markers$significance == "Down")
  
  p2 <- ggplot(markers, aes(x = avg_log2FC, y = log10_pval)) +
    geom_point(aes(color = significance), alpha = 0.6, size = 0.5) +
    scale_color_manual(values = c("Down" = "#619CFF", "Not Sig" = "grey", "Up" = "#F8766D")) +
    ggtitle(paste0('Relapse vs Remission\n', all_num)) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14),
      panel.background = element_blank(),
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA)
    ) +
    geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    labs(x = "log2(Fold change)", y = "-log10(P-value)", color = "Change") +
    scale_x_continuous(limits = c(-4, 4)) +
    scale_y_continuous(limits = c(0, 300)) +
    annotate("label", x = -3, y = 300 * 0.9,
             label = paste0(down_num, ' peaks'), size = 3,
             color = "black", fill = "#619CFF") +
    annotate("label", x = 3, y = 300 * 0.9,
             label = paste0(up_num, ' peaks'), size = 3,
             color = "black", fill = "#F8766D")
  
  # Combine and save
  plot_combined <- p1 + p2
  
  ggsave(filename = paste0('./figures/volcano_da_peaks_', i, '.pdf'),
         plot = plot_combined, width = 9, height = 3.5)
}

##############################################
# Coverage plot for DDIT4 locus
##############################################
library(Seurat)
library(Signac)
library(GenomicRanges)
library(ggplot2)
library(patchwork)
library(reshape2)
# Load scATAC object
load(file = './results/seurat_atac_classified.Rdata')
# Set factor levels for condition
seurat_atac_obj$Symptom_Baseline_label <- factor(
  seurat_atac_obj$Symptom_Baseline_label,
  levels = c('Baseline', 'Remission', 'Relapse')
)
# --- Part 1: Coverage + violin plot for upstream regulatory region ---
# Extract fragment counts for the region of interest
roi_name <- 'chr10-72272800-72273300'
fragments <- seurat_atac_obj@assays$peaks@fragments
region_of_interest <- GRanges(
  seqnames = "chr10",
  ranges = IRanges(start = 72272800, end = 72273300)
)
count_matrix <- FeatureMatrix(
  fragments = fragments,
  features = region_of_interest,
  process_n = 2000
)
count_matrix <- as.data.frame(t(as.data.frame(count_matrix)))
count_matrix$barcode <- rownames(count_matrix)
# Merge with metadata
meta_data <- seurat_atac_obj@meta.data[, c('Symptom_Baseline_label', 'sample_id')]
meta_data$barcode <- rownames(meta_data)
count_matrix <- merge(meta_data, count_matrix)
# TF-IDF normalization for the region
total_frags <- colSums(seurat_atac_obj@assays$peaks@counts)
total_frags <- total_frags[count_matrix$barcode]
TF <- count_matrix[[roi_name]] / total_frags
n_cells_with_ROI <- sum(count_matrix[[roi_name]] > 0)
n_cells <- nrow(count_matrix)
IDF <- log(1 + n_cells / n_cells_with_ROI) * 10000
count_matrix$normalized_roi <- log(1 + TF * IDF)
# Reshape for ggplot
data_long <- melt(
  count_matrix,
  id.vars = c("barcode", "Symptom_Baseline_label", "sample_id", roi_name),
  variable.name = "gene",
  value.name = "expression"
)
# Coverage plot for the regulatory region
cov_plot <- CoveragePlot(
  object = seurat_atac_obj,
  region = roi_name,
  annotation = FALSE, peaks = FALSE,
  group.by = 'Symptom_Baseline_label'
)
# Violin plot (horizontal)
vln_plot <- ggplot(data_long, aes(x = Symptom_Baseline_label, y = expression,
                                  fill = Symptom_Baseline_label)) +
  geom_violin(trim = FALSE, alpha = 0.7) +
  scale_y_continuous(limits = c(0, NA)) +
  coord_flip() +
  labs(title = "Region", x = NULL, y = NULL) +
  theme_minimal() +
  theme(
    axis.ticks.x = element_line(),
    axis.line.y = element_blank(),
    axis.text.y = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(colour = "black"),
    legend.position = 'none'
  ) +
  scale_fill_manual(values = c("#619CFF", "#00BA38", "#F8766D"))
plot_region <- cov_plot + vln_plot + plot_layout(widths = c(10, 1))
ggsave(filename = './figures/coverage_chr10_72272800_72273300_all.pdf',
       plot = plot_region, width = 7, height = 4)
# --- Part 2: Coverage + annotation + expression for DDIT4 locus ---
region_highlight <- GRanges(
  seqnames = "chr10",
  ranges = IRanges(start = 72272800, end = 72273300),
  color = c("#F8766D")
)
# Coverage plot with highlighted region
cov_plot2 <- CoveragePlot(
  object = seurat_atac_obj,
  region = 'chr10-72271924-72276036',
  annotation = FALSE, peaks = FALSE,
  group.by = 'Symptom_Baseline_label',
  region.highlight = region_highlight
)
gene_plot <- AnnotationPlot(
  object = seurat_atac_obj,
  region = 'chr10-72271924-72276036'
)
peak_plot <- PeakPlot(
  object = seurat_atac_obj,
  region = 'chr10-72271924-72276036'
)
expr_plot <- ExpressionPlot(
  object = seurat_atac_obj,
  features = "DDIT4",
  assay = "RNA",
  group.by = 'Symptom_Baseline_label'
)
plot_combined <- CombineTracks(
  plotlist = list(cov_plot2, peak_plot, gene_plot),
  expression.plot = expr_plot,
  heights = c(10, 1, 2),
  widths = c(10, 1)
)
ggsave(filename = './figures/coverage_DDIT4_all_cells.pdf',
       plot = plot_combined, width = 8, height = 5)


##72273924-72276036+upstream 2000BP
#Get and download from JASPAR2020
motif_bind_frame <- readxl::read_xlsx('./other_file/FOS_JUN_MOTIF.xlsx')

seurat_atac_obj$Symptom_Baseline_label <- factor(
  seurat_atac_obj$Symptom_Baseline_label,
  levels = c('Baseline', 'Remission', 'Relapse')
)

dir.create('./figures/motif_domain/', recursive = TRUE, showWarnings = FALSE)

for (k in c('JUN', 'FOS', 'FOS::JUN')) {
  motif_use <- subset(motif_bind_frame, motif_bind_frame$Name == k)
  range_bind <- IRanges(start = motif_use$Start_nt, end = motif_use$End_nt)
  
  region_of_interest <- GRanges(seqnames = "chr10",
                                ranges = range_bind,
                                color = "#F8766D")
  
  ##72273924-72276036+ upstream 2000BP
  cov_plot <- CoveragePlot(
    object = seurat_atac_obj,
    region = 'chr10-72271924-72276036',
    annotation = FALSE,
    peaks = FALSE, group.by = 'Symptom_Baseline_label',
    region.highlight = region_of_interest
  )
  p1 <- cov_plot + ggtitle(k)
  ggsave(filename = paste0('./figures/motif_domain/motif_domain_plot_', k, '.pdf'),
         plot = p1, width = 5, height = 3)
  ggsave(filename = paste0('./figures/motif_domain/motif_domain_plot_', k, '.png'),
         plot = p1, width = 5, height = 3)
}

##############################################
# Motif enrichment analysis on differentially accessible peaks
##############################################
library(Seurat)
library(Signac)
library(dplyr)
library(GenomicRanges)
library(ggplot2)
library(patchwork)
library(motifmatchr)
library(JASPAR2020)
library(TFBSTools)
library(BSgenome.Hsapiens.UCSC.hg38)
# Fix GetAssayData compatibility issue
GetAssayData2 <- function(object, slot = "data", assay = NULL, ...) {
  if (is.null(assay)) {
    assay <- DefaultAssay(object)
  }
  return(slot(object[[assay]], name = slot))
}
assignInNamespace("GetAssayData.Seurat", GetAssayData2, ns = "SeuratObject")
# Load cell type subsets
load(file = './results/seurat_atac_B.Rdata')
load(file = './results/seurat_atac_T_CD4.Rdata')
load(file = './results/seurat_atac_T_CD8.Rdata')
load(file = './results/seurat_atac_NK.Rdata')
load(file = './results/seurat_atac_Myeloid.Rdata')
# Get JASPAR2020 position weight matrices for human TFs
pwm <- getMatrixSet(
  x = JASPAR2020,
  opts = list(species = 9606, all_versions = FALSE)
)
# Add motif information to each cell type subset
seurat_atac_B <- AddMotifs(seurat_atac_B, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pwm)
seurat_atac_T_CD4 <- AddMotifs(seurat_atac_T_CD4, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pwm)
seurat_atac_T_CD8 <- AddMotifs(seurat_atac_T_CD8, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pwm)
seurat_atac_NK <- AddMotifs(seurat_atac_NK, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pwm)
seurat_atac_Myeloid <- AddMotifs(seurat_atac_Myeloid, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pwm)
# Save objects with motif information
save(seurat_atac_B, file = './results/seurat_atac_B.Rdata')
save(seurat_atac_T_CD4, file = './results/seurat_atac_T_CD4.Rdata')
save(seurat_atac_T_CD8, file = './results/seurat_atac_T_CD8.Rdata')
save(seurat_atac_NK, file = './results/seurat_atac_NK.Rdata')
save(seurat_atac_Myeloid, file = './results/seurat_atac_Myeloid.Rdata')
# Load DA peak results for each cell type
load(file = './results/da_peaks_B.Rdata')
load(file = './results/da_peaks_T_CD4.Rdata')
load(file = './results/da_peaks_T_CD8.Rdata')
load(file = './results/da_peaks_NK.Rdata')
load(file = './results/da_peaks_Myeloid.Rdata')

# Motif enrichment for cell type subsets
for (i in c('B', 'T_CD4', 'T_CD8', 'NK', 'Myeloid')) {
  
  # Get DA results and ATAC object for current cell type
  df_use1 <- get(paste0('df_', i, '_peaks_Baseline_vs_Remission'))
  df_use2 <- get(paste0('df_', i, '_peaks_Relapse_vs_Remission'))
  obj_use <- get(paste0('seurat_atac_', i))
  
  # Define up/down-regulated peaks (p < 0.05, |log2FC| > 0.25)
  peak_up1 <- rownames(subset(df_use1, p_val < 0.05 & avg_log2FC > 0.25))
  peak_down1 <- rownames(subset(df_use1, p_val < 0.05 & avg_log2FC < -0.25))
  peak_up2 <- rownames(subset(df_use2, p_val < 0.05 & avg_log2FC > 0.25))
  peak_down2 <- rownames(subset(df_use2, p_val < 0.05 & avg_log2FC < -0.25))
  
  # Find enriched motifs in each peak set
  enriched.motifs_Baseline_vs_Remission_up <- FindMotifs(
    object = obj_use,
    features = peak_up1,
    assay = 'peaks',
    background = rownames(df_use1)
  )
  
  enriched.motifs_Baseline_vs_Remission_down <- FindMotifs(
    object = obj_use,
    features = peak_down1,
    assay = 'peaks',
    background = rownames(df_use1)
  )
  
  enriched.motifs_Relapse_vs_Remission_up <- FindMotifs(
    object = obj_use,
    features = peak_up2,
    assay = 'peaks',
    background = rownames(df_use2)
  )
  
  enriched.motifs_Relapse_vs_Remission_down <- FindMotifs(
    object = obj_use,
    features = peak_down2,
    assay = 'peaks',
    background = rownames(df_use2)
  )
  
  save(enriched.motifs_Baseline_vs_Remission_down,
       enriched.motifs_Relapse_vs_Remission_down,
       enriched.motifs_Baseline_vs_Remission_up,
       enriched.motifs_Relapse_vs_Remission_up,
       file = paste0('./results/enriched_motifs_', i, '.Rdata'))
}
# Motif enrichment for all cells combined
# Load full ATAC object and add motifs
load(file = './results/seurat_atac_classified.Rdata')
seurat_atac_obj <- AddMotifs(seurat_atac_obj, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pwm)
save(seurat_atac_obj, file = './results/seurat_atac_classified_motif.Rdata')
# Load DA results for all cells
load(file = './results/da_peaks_all_cells.Rdata')
df_use1 <- df_all_peaks_Baseline_vs_Remission
df_use2 <- df_all_peaks_Relapse_vs_Remission
# Define up/down-regulated peaks
peak_up1 <- rownames(subset(df_use1, p_val < 0.05 & avg_log2FC > 0.25))
peak_down1 <- rownames(subset(df_use1, p_val < 0.05 & avg_log2FC < -0.25))
peak_up2 <- rownames(subset(df_use2, p_val < 0.05 & avg_log2FC > 0.25))
peak_down2 <- rownames(subset(df_use2, p_val < 0.05 & avg_log2FC < -0.25))
# Find enriched motifs
enriched.motifs_Baseline_vs_Remission_up <- FindMotifs(
  object = seurat_atac_obj,
  features = peak_up1,
  assay = 'peaks',
  background = rownames(df_use1)
)
enriched.motifs_Baseline_vs_Remission_down <- FindMotifs(
  object = seurat_atac_obj,
  features = peak_down1,
  assay = 'peaks',
  background = rownames(df_use1)
)
enriched.motifs_Relapse_vs_Remission_up <- FindMotifs(
  object = seurat_atac_obj,
  features = peak_up2,
  assay = 'peaks',
  background = rownames(df_use2)
)
enriched.motifs_Relapse_vs_Remission_down <- FindMotifs(
  object = seurat_atac_obj,
  features = peak_down2,
  assay = 'peaks',
  background = rownames(df_use2)
)
save(enriched.motifs_Baseline_vs_Remission_down,
     enriched.motifs_Relapse_vs_Remission_down,
     enriched.motifs_Baseline_vs_Remission_up,
     enriched.motifs_Relapse_vs_Remission_up,
     file = './results/enriched_motifs_all.Rdata')

##############################################
# Motif enrichment visualization (ranked plot with labeled TFs)
##############################################
library(Seurat)
library(Signac)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(stringr)

for (i in c('B', 'T_CD4', 'T_CD8', 'NK', 'Myeloid', 'all')) {
  
  # Load motif enrichment results
  load(file = paste0('./results/enriched_motifs_', i, '.Rdata'))
  
  # --- Baseline vs Remission ---
  df_use_up <- enriched.motifs_Baseline_vs_Remission_up
  df_use_down <- enriched.motifs_Baseline_vs_Remission_down
  
  # Transform p-values: positive for up-regulated, negative for down-regulated
  df_use_up$log10_p <- -log10(df_use_up$pvalue)
  df_use_down$log10_p <- log10(df_use_down$pvalue)
  
  df_use <- rbind(df_use_down, df_use_up)
  df_use <- arrange(df_use, desc(log10_p))
  df_use$rank <- 1:nrow(df_use)
  
  # Cap infinite values
  midpoint <- ceiling(nrow(df_use) / 2)
  df_use$log10_p[df_use$log10_p == Inf & df_use$rank <= midpoint] <- 310
  df_use$log10_p[df_use$log10_p == Inf & df_use$rank >= midpoint] <- -310
  
  # Highlight FOS/JUN and IRF family motifs
  motif_fos_jun <- df_use$motif.name[str_detect(df_use$motif.name, "^FOS|^JUN")]
  motif_IRF <- df_use$motif.name[str_detect(df_use$motif.name, "^IRF")]
  
  top5 <- subset(df_use, motif.name %in% motif_fos_jun) %>% slice_max(log10_p, n = 5)
  bottom5 <- subset(df_use, motif.name %in% motif_IRF) %>% slice_min(log10_p, n = 5)
  use_motif <- rbind(top5, bottom5)
  
  # Ranked motif enrichment plot
  p1 <- ggplot(df_use, aes(rank, log10_p, color = log10_p)) +
    geom_point(size = 1) +
    geom_text_repel(
      data = use_motif,
      aes(label = motif.name),
      color = "black",
      size = 3,
      max.overlaps = 100,
      min.segment.length = 0,
      box.padding = 0.5,
      segment.color = "grey50"
    ) +
    ylab("-log10(Pvalue) Motif Enrichment") +
    xlab("") +
    ggtitle('Baseline vs\nRemission') +
    scale_color_gradient2(
      low = "blue", mid = "lightgrey", high = "red", midpoint = 0
    ) +
    theme(
      panel.background = element_rect(fill = "white"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      panel.grid.major.y = element_line(color = "black"),
      panel.grid.minor.y = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.x = element_blank(),
      plot.title = element_text(hjust = 0.5)
    ) +
    scale_y_continuous(
      limits = c(-max(abs(df_use$log10_p)) - 1, max(abs(df_use$log10_p)) + 1)
    )
  
  ggsave(filename = paste0('./figures/motif_ranked_Baseline_vs_Remission_', i, '.pdf'),
         plot = p1, width = 5, height = 6)
  
  # --- Relapse vs Remission ---
  df_use_up <- enriched.motifs_Relapse_vs_Remission_up
  df_use_down <- enriched.motifs_Relapse_vs_Remission_down
  
  df_use_up$log10_p <- -log10(df_use_up$pvalue)
  df_use_down$log10_p <- log10(df_use_down$pvalue)
  
  df_use <- rbind(df_use_down, df_use_up)
  df_use <- arrange(df_use, desc(log10_p))
  df_use$rank <- 1:nrow(df_use)
  
  midpoint <- ceiling(nrow(df_use) / 2)
  df_use$log10_p[df_use$log10_p == Inf & df_use$rank <= midpoint] <- 310
  df_use$log10_p[df_use$log10_p == Inf & df_use$rank >= midpoint] <- -310
  
  motif_fos_jun <- df_use$motif.name[str_detect(df_use$motif.name, "^FOS|^JUN")]
  motif_IRF <- df_use$motif.name[str_detect(df_use$motif.name, "^IRF")]
  
  top5 <- subset(df_use, motif.name %in% motif_fos_jun) %>% slice_max(log10_p, n = 5)
  bottom5 <- subset(df_use, motif.name %in% motif_IRF) %>% slice_min(log10_p, n = 5)
  use_motif <- rbind(top5, bottom5)
  
  p2 <- ggplot(df_use, aes(rank, log10_p, color = log10_p)) +
    geom_point(size = 1) +
    geom_text_repel(
      data = use_motif,
      aes(label = motif.name),
      color = "black",
      size = 3,
      max.overlaps = 100,
      min.segment.length = 0,
      box.padding = 0.5,
      segment.color = "grey50"
    ) +
    ylab("-log10(Pvalue) Motif Enrichment") +
    xlab("") +
    ggtitle('Relapse vs\nRemission') +
    scale_color_gradient2(
      low = "blue", mid = "lightgrey", high = "red", midpoint = 0
    ) +
    theme(
      panel.background = element_rect(fill = "white"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      panel.grid.major.y = element_line(color = "black"),
      panel.grid.minor.y = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.x = element_blank(),
      plot.title = element_text(hjust = 0.5)
    ) +
    scale_y_continuous(
      limits = c(-max(abs(df_use$log10_p)) - 1, max(abs(df_use$log10_p)) + 1)
    )
  
  ggsave(filename = paste0('./figures/motif_ranked_Relapse_vs_Remission_', i, '.pdf'),
         plot = p2, width = 5, height = 6)
}

##############################################
# Export T, NK, and Myeloid cells to h5ad format for Python analysis
# Process individual lineages with reclustering and feature selection
# Export to h5ad and RDS formats for downstream GRN inference (CellOracle)
##############################################
library(Seurat)
library(harmony)
library(ggplot2)
library(dplyr)
library(dior)
# ======== Load integrated Seurat object ========
rm(list = ls())
load(file = './data/seurat_obj.Rdata')
# seurat_obj contains all cell types with harmony integration
# Create combined sample identifier
seurat_obj$Patient_Time <- paste0(seurat_obj$Patient2, '_', seurat_obj$Time)
# Filter: keep PBMC only, exclude specific samples
seurat_obj <- seurat_obj[, seurat_obj$Sample_source == 'PBMC' &
                           !(seurat_obj$Patient_Time %in% c("P2-R_reinfused_1M",
                                                            "P2-R_reinfused_3M",
                                                            "P2-R_36M"))]
# ======== Load inflammation gene set and calculate module score ========
load('./data/inflamma_msigdb_merged.Rdata')
colnames(msigdb_merged) <- gsub(" ", "_", colnames(msigdb_merged))
# Extract neuroinflammation pathway genes
neuroinflam_genes <- as.data.frame(
  msigdb_merged$WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING[
    !is.na(msigdb_merged$WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING)
  ]
)
colnames(neuroinflam_genes) <- 'WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING'
neuroinflam_genes <- as.list(neuroinflam_genes)
# Add neuroinflammation module score to all cells
seurat_obj <- AddModuleScore(
  seurat_obj,
  features = neuroinflam_genes,
  ctrl = 100,
  name = "WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING"
)
# ======== Aggregate myeloid cell subtypes ========
cat("Available cell types:\n")
print(unique(seurat_obj$celltype_for_compare))
# Merge monocytes, macrophages, and dendritic cells into 'Myeloid'
seurat_obj$celltype_for_compare[seurat_obj$label %in% 
                                  c('Mono_CD16', 'Mono_CD14', 'Macrophages', 'pDC', 'cDC')] <- 'Myeloid'
# Create output directory
dir.create('./output/h5ad_export/', recursive = TRUE, showWarnings = FALSE)
# ======== Process and export function ========
process_and_export <- function(seurat_obj, cell_type, max_cells = 30000) {
  
  cat(paste0("\n===== Processing ", cell_type, " =====\n"))
  
  # Subset by cell type
  seurat_subset <- subset(seurat_obj, celltype_for_compare == cell_type)
  cat(paste0("Total cells before downsampling: ", ncol(seurat_subset), "\n"))
  
  # -------- Reclustering with harmony --------
  pc.num <- 1:30
  seurat_subset <- RunUMAP(seurat_subset, reduction = "harmony", dims = pc.num)
  seurat_subset <- FindNeighbors(seurat_subset, reduction = "harmony", dims = pc.num)
  seurat_subset <- FindClusters(seurat_subset, reduction = "harmony", resolution = 2)
  
  # Visualize clustering and DDIT4 expression
  p1 <- DimPlot(seurat_subset, label = TRUE, reduction = "umap", group.by = 'label', raster = FALSE)
  p2 <- FeaturePlot(seurat_subset, features = 'DDIT4', raster = FALSE)
  
  print(p1)
  print(p2)
  
  # Save intermediate object
  save(seurat_subset, file = paste0('./data/seurat_obj_', cell_type, '_for_scanpy.Rdata'))
  cat(paste0("Saved intermediate object: ./data/seurat_obj_", cell_type, "_for_scanpy.Rdata\n"))
  
  # -------- Downsample to max_cells --------
  if (!is.null(max_cells) && ncol(seurat_subset) > max_cells) {
    seurat_subset <- subset(
      seurat_subset,
      cells = sample(colnames(seurat_subset), size = max_cells)
    )
    cat(paste0("Downsampled to ", max_cells, " cells\n"))
  } else {
    cat(paste0("No downsampling needed (", ncol(seurat_subset), " cells)\n"))
  }
  
  # Visualize downsampled data
  p3 <- DimPlot(seurat_subset, group.by = 'label', split.by = 'Patient', raster = FALSE)
  print(p3)
  
  # -------- Select top 2000 variable features --------
  seurat_subset <- FindVariableFeatures(seurat_subset, nfeatures = 2000)
  features_use <- VariableFeatures(seurat_subset)
  seurat_subset <- subset(seurat_subset, features = features_use)
  
  # Check if key stress response genes are included
  key_genes <- c('DDIT4', 'JUN', 'FOS')
  cat(paste0("Key genes (DDIT4/JUN/FOS) in variable features: "))
  print(key_genes[key_genes %in% features_use])
  
  # -------- Export to h5ad and RDS --------
  output_prefix <- paste0('./output/h5ad_export/', cell_type, '_scdata')
  
  dior::write_h5(
    seurat_subset,
    file = paste0(output_prefix, '.h5'),
    object.type = 'seurat'
  )
  cat(paste0("Exported h5ad: ", output_prefix, ".h5\n"))
  
  saveRDS(seurat_subset, file = paste0(output_prefix, '.rds'))
  cat(paste0("Exported RDS: ", output_prefix, ".rds\n"))
  
  cat(paste0("Final dimensions: ", nrow(seurat_subset), " genes × ", 
             ncol(seurat_subset), " cells\n"))
  
  return(seurat_subset)
}
# ======== Process all immune cell lineages ========
# 1. Myeloid cells (Monocytes, Macrophages, DCs)
seurat_Myeloid <- process_and_export(seurat_obj, cell_type = "Myeloid", max_cells = 30000)
# 2. NK cells
seurat_NK <- process_and_export(seurat_obj, cell_type = "NK", max_cells = NULL)
# 3. CD4 T cells
seurat_T_CD4 <- process_and_export(seurat_obj, cell_type = "T_CD4", max_cells = 30000)
# 4. CD8 T cells
seurat_T_CD8 <- process_and_export(seurat_obj, cell_type = "T_CD8", max_cells = 30000)
# 5. B cells
seurat_B <- process_and_export(seurat_obj, cell_type = "B", max_cells = 30000)

##############################################
# scATAC-seq cis-regulatory network inference with Cicero
# Example workflow for T_CD8 subset (same pipeline applied to T_CD4, NK, Myeloid, B cells)
# Steps: Peak filtering → Cicero CDS generation → UMAP embedding → Co-accessibility calculation
# Output: Peak-to-peak connections for CellOracle GRN construction
##############################################
library(Seurat)
library(Signac)
library(dplyr)
library(ggplot2)
library(GenomicRanges)
library(BSgenome.Hsapiens.UCSC.hg38)
library(cicero)
library(monocle3)
library(tidyr)
library(Matrix)

rm(list = ls())
gc()

# ======== Load scATAC-seq Seurat object ========
load(file = './results/seurat_atac_classified.Rdata')
# seurat_atac_obj contains all cell types with chromatin accessibility profiles

# Subset T_CD8 cells (example for one cell type)
seurat_atac_T_CD8 <- subset(seurat_atac_obj, celltype == "T_CD8")

# Create output directory
dir.create('./results/cicero_outputs/T_CD8/', recursive = TRUE, showWarnings = FALSE)

# ======== Fix GetAssayData compatibility issue ========
# Override Seurat function to ensure proper assay retrieval
GetAssayData2 <- function(object, slot = "data", assay = NULL, ...) {
  if (is.null(assay)) {
    assay <- DefaultAssay(object)
  }
  return(slot(object[[assay]], name = slot))
}
assignInNamespace("GetAssayData.Seurat", GetAssayData2, ns = "SeuratObject")

# ======== Filter low-coverage peaks ========
# Remove peaks detected in <3 cells (reduce noise)
seurat_atac_T_CD8_filtered <- subset(
  seurat_atac_T_CD8,
  features = rownames(seurat_atac_T_CD8)[
    Matrix::rowSums(GetAssayData(seurat_atac_T_CD8, slot = "counts") > 0) >= 3
  ]
)

cat(paste0("Peaks before filtering: ", nrow(seurat_atac_T_CD8), "\n"))
cat(paste0("Peaks after filtering: ", nrow(seurat_atac_T_CD8_filtered), "\n"))

# ======== Prepare data for Cicero ========
# Extract peak accessibility matrix (binarize: 0/1)
peak_matrix <- GetAssayData(seurat_atac_T_CD8_filtered, slot = "counts")
peak_matrix@x[peak_matrix@x > 0] <- 1  # Convert to binary (accessible=1)

# Format cell metadata
cell_metadata <- data.frame(
  cells = colnames(peak_matrix),
  row.names = colnames(peak_matrix)
)

# Format peak metadata (chr_start_end → chr, bp1, bp2)
peak_metadata <- data.frame(site_name = rownames(peak_matrix))
peak_metadata <- separate(peak_metadata, site_name, 
                          into = c("chr", "bp1", "bp2"), sep = "-")
peak_metadata$site_name <- paste(peak_metadata$chr, peak_metadata$bp1, 
                                 peak_metadata$bp2, sep = "_")
rownames(peak_metadata) <- peak_metadata$site_name

# Update matrix row/column names
rownames(peak_matrix) <- rownames(peak_metadata)
colnames(peak_matrix) <- rownames(cell_metadata)

# ======== Create Monocle3 CDS object ========
input_cds <- suppressWarnings(
  monocle3::new_cell_data_set(
    peak_matrix,
    cell_metadata = cell_metadata,
    gene_metadata = peak_metadata
  )
)

input_cds <- monocle3::detect_genes(input_cds)

# Remove peaks with zero total reads
input_cds <- input_cds[Matrix::rowSums(exprs(input_cds)) != 0, ]

# ======== Filter cells by peak count ========
# Visualize peak count distribution
pdf('./results/cicero_outputs/T_CD8/peak_count_per_cell.pdf', width = 6, height = 4)
hist(Matrix::colSums(exprs(input_cds)), 
     breaks = 50, 
     main = "Peak Count per Cell", 
     xlab = "Number of Peaks")
abline(v = c(2000, 20000), col = "red", lty = 2)
dev.off()

# Filter cells (adjust thresholds based on data quality)
min_count <- 2000
max_count <- 20000
input_cds <- input_cds[, Matrix::colSums(exprs(input_cds)) >= min_count]
input_cds <- input_cds[, Matrix::colSums(exprs(input_cds)) <= max_count]

cat(paste0("Cells after filtering: ", ncol(input_cds), "\n"))

# ======== Dimensionality reduction (LSI + UMAP) ========
set.seed(2017)

input_cds <- monocle3::detect_genes(input_cds)
input_cds <- monocle3::estimate_size_factors(input_cds)
input_cds <- monocle3::preprocess_cds(input_cds, method = "LSI")

# UMAP embedding for Cicero aggregation
input_cds <- monocle3::reduce_dimension(
  input_cds, 
  reduction_method = 'UMAP',
  preprocess_method = "LSI"
)

# Save intermediate CDS object
save(input_cds, file = './results/cicero_outputs/T_CD8/input_cds_T_CD8.Rdata')
cat("Saved: ./results/cicero_outputs/T_CD8/input_cds_T_CD8.Rdata\n")

# ======== Generate Cicero CDS ========
# Aggregate cells in UMAP space (reduces sparsity)
umap_coords <- reducedDims(input_cds)$UMAP
cicero_cds <- make_cicero_cds(input_cds, reduced_coordinates = umap_coords)

save(cicero_cds, file = './results/cicero_outputs/T_CD8/cicero_cds_T_CD8.Rdata')
cat("Saved: ./results/cicero_outputs/T_CD8/cicero_cds_T_CD8.Rdata\n")

# ======== Calculate peak co-accessibility ========
# Prepare chromosome length info from hg38 reference genome
hg38_seqinfo <- as.data.frame(BSgenome.Hsapiens.UCSC.hg38@seqinfo)
chromosome_length <- data.frame(
  chr = rownames(hg38_seqinfo),
  length = hg38_seqinfo$seqlengths
)

# Run Cicero to infer cis-regulatory connections
conns <- run_cicero(cicero_cds, chromosome_length)

save(conns, file = './results/cicero_outputs/T_CD8/cicero_connections_T_CD8.Rdata')
cat("Saved: ./results/cicero_outputs/T_CD8/cicero_connections_T_CD8.Rdata\n")

# ======== Export for CellOracle ========
# Extract all peak names
all_peaks <- rownames(exprs(input_cds))

# Save peak list and connections as CSV
output_folder <- './results/cicero_outputs/T_CD8/'

write.csv(
  all_peaks, 
  file = paste0(output_folder, "all_peaks.csv"),
  row.names = FALSE
)

write.csv(
  conns, 
  file = paste0(output_folder, "cicero_connections.csv"),
  row.names = FALSE
)

cat("\n===== Cicero analysis completed for T_CD8 =====\n")
cat("Output files:\n")
cat("  - all_peaks.csv\n")
cat("  - cicero_connections.csv\n")
cat("  - cicero_cds_T_CD8.Rdata\n")
cat("  - cicero_connections_T_CD8.Rdata\n")

##############################################
# Cell-type-specific differential expression volcano plots
# in MS, SLE, MPN, and AML highlighting DDIT4, FOS and JUN
##############################################
#MS
##############################################
# Step 1: MS scRNA-seq data processing and cell type annotation
##############################################
library(Seurat)
library(harmony)
library(ggplot2)
library(readxl)
# Load raw 10X count matrices
sample_dirs <- list.dirs('./data/GSE194078_RAW', recursive = FALSE)
sample_ids <- basename(sample_dirs)
seurat_list <- list()
for (i in seq_along(sample_dirs)) {
  counts <- Read10X(data.dir = sample_dirs[i])
  
  seurat_list[[i]] <- CreateSeuratObject(counts,
                                         project = sample_ids[i],
                                         min.cells = 3,
                                         min.features = 200)
  seurat_list[[i]] <- RenameCells(seurat_list[[i]], add.cell.id = sample_ids[i])
  seurat_list[[i]][["percent.mt"]] <- PercentageFeatureSet(seurat_list[[i]], pattern = "^MT-")
}
# Merge all samples
seurat_obj_MS <- merge(seurat_list[[1]], seurat_list[2:length(seurat_list)])
# Extract sample ID (first 10 characters of orig.ident)
seurat_obj_MS$sample_id <- substr(seurat_obj_MS$orig.ident, 1, 10)
# -------------------------------------------------------
# Load and assign metadata
# -------------------------------------------------------
metadata <- read_xlsx('./data/metadata.xlsx')
metadata <- na.omit(metadata)
metadata <- as.data.frame(metadata)
colnames(metadata)[2] <- 'ID_REF'
metadata_cols <- setdiff(colnames(metadata), "ID_REF")
for (col in metadata_cols) {
  meta_vec <- as.character(seurat_obj_MS$sample_id)
  
  for (i in seq_len(nrow(metadata))) {
    meta_vec[meta_vec == metadata$ID_REF[i]] <- metadata[[col]][i]
  }
  
  seurat_obj_MS <- AddMetaData(seurat_obj_MS,
                               metadata = factor(meta_vec),
                               col.name = col)
}
# Simplify disease labels
seurat_obj_MS$disease_simple <- as.character(seurat_obj_MS$disease)
seurat_obj_MS$disease_simple[seurat_obj_MS$disease_simple == 'Ab-mediated IDD'] <- 'IDD'
seurat_obj_MS$disease_simple[seurat_obj_MS$disease_simple == 'Normal'] <- 'HC'
# Combined disease label (MS + IDD merged)
seurat_obj_MS$disease_simple2 <- seurat_obj_MS$disease_simple
seurat_obj_MS$disease_simple2[seurat_obj_MS$disease_simple2 == 'MS'] <- 'IDD'
save(seurat_obj_MS, file = './data/seurat_obj_MS_raw.Rdata')
# -------------------------------------------------------
# Quality control and filtering
# -------------------------------------------------------
seurat_obj_MS[["percent.mt"]] <- PercentageFeatureSet(seurat_obj_MS, pattern = "^MT-")
VlnPlot(seurat_obj_MS,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        pt.size = 0, ncol = 3)
seurat_obj_MS <- subset(seurat_obj_MS,
                        subset = nFeature_RNA > 500 & percent.mt < 20)
# -------------------------------------------------------
# Normalization, PCA, initial clustering (without Harmony)
# -------------------------------------------------------
seurat_obj_MS <- NormalizeData(seurat_obj_MS)
seurat_obj_MS <- FindVariableFeatures(seurat_obj_MS, nfeatures = 2000)
seurat_obj_MS <- ScaleData(seurat_obj_MS)
seurat_obj_MS <- RunPCA(seurat_obj_MS)
ElbowPlot(seurat_obj_MS, ndims = 50)
seurat_obj_MS <- FindNeighbors(seurat_obj_MS, dims = 1:20)
seurat_obj_MS <- FindClusters(seurat_obj_MS, resolution = 0.2)
seurat_obj_MS <- RunUMAP(seurat_obj_MS, dims = 1:20)
# Load immune cell markers
load('./data/immune_marker_lxz.Rdata')
DotPlot(seurat_obj_MS, features = immune_marker, group.by = "RNA_snn_res.0.2") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
# -------------------------------------------------------
# Harmony batch correction and re-clustering
# -------------------------------------------------------
seurat_obj_MS <- RunHarmony(seurat_obj_MS, group.by.vars = 'orig.ident')
ElbowPlot(seurat_obj_MS, ndims = 50, reduction = 'harmony')
seurat_obj_MS <- FindNeighbors(seurat_obj_MS, dims = 1:20, reduction = 'harmony')
seurat_obj_MS <- FindClusters(seurat_obj_MS, resolution = c(0.2, 0.5))
seurat_obj_MS <- RunUMAP(seurat_obj_MS, dims = 1:20, reduction = 'harmony')
DimPlot(seurat_obj_MS, reduction = "umap", group.by = "RNA_snn_res.0.5",
        label = TRUE, raster = FALSE) +
  DotPlot(seurat_obj_MS, features = immune_marker, group.by = "RNA_snn_res.0.5") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
save(seurat_obj_MS, file = './data/seurat_obj_MS_PRI.Rdata')
# -------------------------------------------------------
# Iterative filtering of low-quality clusters
# -------------------------------------------------------
# Round 1: remove low-quality clusters
seurat_obj_MS <- seurat_obj_MS[, !(seurat_obj_MS$RNA_snn_res.0.5 %in% c(14, 18, 20, 22))]
seurat_obj_MS <- NormalizeData(seurat_obj_MS)
seurat_obj_MS <- FindVariableFeatures(seurat_obj_MS, nfeatures = 2000)
seurat_obj_MS <- ScaleData(seurat_obj_MS)
seurat_obj_MS <- RunPCA(seurat_obj_MS)
seurat_obj_MS <- RunHarmony(seurat_obj_MS, group.by.vars = 'orig.ident')
seurat_obj_MS <- FindNeighbors(seurat_obj_MS, dims = 1:20, reduction = 'harmony')
seurat_obj_MS <- FindClusters(seurat_obj_MS, resolution = c(0.1, 0.2, 0.5))
seurat_obj_MS <- RunUMAP(seurat_obj_MS, dims = 1:20, reduction = 'harmony')
# Round 2: remove cluster 20
seurat_obj_MS <- seurat_obj_MS[, seurat_obj_MS$RNA_snn_res.0.5 != '20']
seurat_obj_MS <- NormalizeData(seurat_obj_MS)
seurat_obj_MS <- FindVariableFeatures(seurat_obj_MS, nfeatures = 2000)
seurat_obj_MS <- ScaleData(seurat_obj_MS)
seurat_obj_MS <- RunPCA(seurat_obj_MS)
seurat_obj_MS <- RunHarmony(seurat_obj_MS, group.by.vars = 'orig.ident')
seurat_obj_MS <- FindNeighbors(seurat_obj_MS, dims = 1:20, reduction = 'harmony')
seurat_obj_MS <- FindClusters(seurat_obj_MS, resolution = c(0.1, 0.2, 0.5))
seurat_obj_MS <- RunUMAP(seurat_obj_MS, dims = 1:20, reduction = 'harmony')
# Round 3: remove clusters 16, 19
seurat_obj_MS <- seurat_obj_MS[, !(seurat_obj_MS$RNA_snn_res.0.5 %in% c(16, 19))]
seurat_obj_MS <- NormalizeData(seurat_obj_MS)
seurat_obj_MS <- FindVariableFeatures(seurat_obj_MS, nfeatures = 2000)
seurat_obj_MS <- ScaleData(seurat_obj_MS)
seurat_obj_MS <- RunPCA(seurat_obj_MS)
seurat_obj_MS <- RunHarmony(seurat_obj_MS, group.by.vars = 'orig.ident')
seurat_obj_MS <- FindNeighbors(seurat_obj_MS, dims = 1:20, reduction = 'harmony')
seurat_obj_MS <- FindClusters(seurat_obj_MS, resolution = c(0.1, 0.2, 0.5))
seurat_obj_MS <- RunUMAP(seurat_obj_MS, dims = 1:20, reduction = 'harmony')
DimPlot(seurat_obj_MS, reduction = "umap", group.by = "RNA_snn_res.0.5",
        label = TRUE, raster = FALSE) +
  DotPlot(seurat_obj_MS, features = immune_marker, group.by = "RNA_snn_res.0.5") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
# -------------------------------------------------------
# Cell type annotation
# -------------------------------------------------------
celltype_map <- c(
  "6" = "Mono_CD14", "10" = "Mono_CD14",
  "14" = "Macrophages",
  "11" = "Mono_CD16",
  "0" = "T_CD4", "1" = "T_CD4", "13" = "T_CD4", "15" = "T_CD4",
  "2" = "T_CD8", "4" = "T_CD8", "5" = "T_CD8",
  "3" = "NK", "12" = "NK",
  "7" = "B",
  "18" = "PB/PC",
  "8" = "cDC",
  "16" = "pDC",
  "9" = "Neutrophil",
  "17" = "Cycling"
)
seurat_obj_MS$cellType_primary <- as.character(seurat_obj_MS$RNA_snn_res.0.5)
for (cluster in names(celltype_map)) {
  seurat_obj_MS$cellType_primary[seurat_obj_MS$cellType_primary == cluster] <- celltype_map[[cluster]]
}
DimPlot(seurat_obj_MS, reduction = "umap", group.by = "cellType_primary",
        label = TRUE, raster = FALSE)
DotPlot(seurat_obj_MS, features = immune_marker, group.by = "cellType_primary") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
# Simplified cell type annotation
seurat_obj_MS$cellType_simple <- seurat_obj_MS$cellType_primary
seurat_obj_MS$cellType_simple[seurat_obj_MS$cellType_simple %in%
                                c('Mono_CD14', 'Mono_CD16', 'cDC', 'pDC', 'Macrophages')] <- 'Myeloid'
seurat_obj_MS$cellType_simple[seurat_obj_MS$cellType_simple %in% c('B', 'PB/PC')] <- 'B'
# Disease-celltype combined labels
sorted_time_cell <- c(
  "MS_B", "MS_PB/PC", "MS_Mono_CD14", "MS_Mono_CD16", "MS_Macrophages",
  "MS_cDC", "MS_pDC", "MS_NK", "MS_T_CD4", "MS_T_CD8", "MS_gdT",
  "MS_Cycling", "MS_Neutrophil",
  "IDD_B", "IDD_PB/PC", "IDD_Mono_CD14", "IDD_Mono_CD16", "IDD_Macrophages",
  "IDD_cDC", "IDD_pDC", "IDD_NK", "IDD_T_CD4", "IDD_T_CD8", "IDD_gdT",
  "IDD_Cycling", "IDD_Neutrophil",
  "HC_B", "HC_PB/PC", "HC_Mono_CD14", "HC_Mono_CD16", "HC_Macrophages",
  "HC_cDC", "HC_pDC", "HC_NK", "HC_T_CD4", "HC_T_CD8", "HC_gdT",
  "HC_Cycling", "HC_Neutrophil"
)
seurat_obj_MS$cellType_primary_sample <- paste0(seurat_obj_MS$disease_simple, '_',
                                                seurat_obj_MS$cellType_primary)
seurat_obj_MS$cellType_primary_sample <- factor(seurat_obj_MS$cellType_primary_sample,
                                                levels = sorted_time_cell)
# Split by tissue source
seurat_obj_MS_PBMC <- seurat_obj_MS[, seurat_obj_MS$Tissue == 'PBMC']
seurat_obj_MS_CSF  <- seurat_obj_MS[, seurat_obj_MS$Tissue == 'CSF']
save(seurat_obj_MS, file = './data/seurat_obj_MS_annotated.Rdata')
save(seurat_obj_MS_PBMC, seurat_obj_MS_CSF, file = './data/seurat_obj_MS_PBMC_CSF.Rdata')
# -------------------------------------------------------
# Differential expression: MS vs HC and IDD vs HC per tissue and cell type
# -------------------------------------------------------
cell_types <- c('Myeloid', 'T_CD4', 'T_CD8', 'NK', 'B')
# Define comparison tasks: tissue x disease contrast
comparisons <- list(
  list(tissue_obj = "seurat_obj_MS_CSF",  disease = "MS",  label = "CSF_MS"),
  list(tissue_obj = "seurat_obj_MS_CSF",  disease = "IDD", label = "CSF_IDD"),
  list(tissue_obj = "seurat_obj_MS_PBMC", disease = "MS",  label = "PBMC_MS"),
  list(tissue_obj = "seurat_obj_MS_PBMC", disease = "IDD", label = "PBMC_IDD")
)
for (comp in comparisons) {
  seurat_tissue <- get(comp$tissue_obj)
  de_results <- list()
  
  for (ct in cell_types) {
    seurat_ct <- seurat_tissue[, seurat_tissue$cellType_simple == ct]
    Idents(seurat_ct) <- seurat_ct$disease_simple
    
    markers <- FindMarkers(seurat_ct,
                           ident.1 = comp$disease,
                           ident.2 = 'HC',
                           assay = 'RNA',
                           slot = 'counts',
                           pseudocount.use = 0.1,
                           logfc.threshold = 0)
    
    de_results[[ct]] <- markers
  }
  
  save(de_results, file = paste0('./results/de_MS_', comp$label, '_vs_HC_by_celltype.Rdata'))
}
##############################################
# Step 2: Visualization of DE genes (MS vs HC) - Scatter volcano plot
##############################################
library(dplyr)
library(ggplot2)
# Define all comparisons to visualize
comparisons <- list(
  list(file = './results/de_MS_PBMC_MS_vs_HC_by_celltype.Rdata',
       title = "MS vs HC in PBMC",
       out = './figures/scatter_volcano_MS_PBMC_MS_vs_HC.pdf'),
  list(file = './results/de_MS_PBMC_IDD_vs_HC_by_celltype.Rdata',
       title = "IDD vs HC in PBMC",
       out = './figures/scatter_volcano_MS_PBMC_IDD_vs_HC.pdf'),
  list(file = './results/de_MS_CSF_MS_vs_HC_by_celltype.Rdata',
       title = "MS vs HC in CSF",
       out = './figures/scatter_volcano_MS_CSF_MS_vs_HC.pdf'),
  list(file = './results/de_MS_CSF_IDD_vs_HC_by_celltype.Rdata',
       title = "IDD vs HC in CSF",
       out = './figures/scatter_volcano_MS_CSF_IDD_vs_HC.pdf')
)

target_genes <- c('DDIT4', 'FOS', 'JUN')

for (comp in comparisons) {
  
  # Load DE results
  load(comp$file)
  
  # Combine all DE results
  de_combined <- data.frame()
  
  for (ct in names(de_results)) {
    df_ct <- de_results[[ct]]
    df_ct$cell <- ct
    df_ct$gene <- rownames(df_ct)
    de_combined <- rbind(de_combined, df_ct)
  }
  
  de_combined$cluster <- de_combined$cell
  
  # Add significance label
  de_combined$label <- ifelse(de_combined$p_val_adj < 0.05,
                              "adjust P-val<0.05",
                              "adjust P-val>=0.05")
  
  # Highlight target genes
  top_genes <- subset(de_combined, gene %in% target_genes)
  top_genes$label <- top_genes$gene
  
  de_combined$size <- ifelse(de_combined$gene %in% target_genes, 2, 1)
  dt_background <- filter(de_combined, size == 1)
  
  # Scatter volcano plot
  p <- ggplot(top_genes, aes(x = cluster, y = avg_log2FC, color = label)) +
    geom_jitter(data = dt_background,
                aes(x = cluster, y = avg_log2FC, color = label),
                size = 0.85, width = 0.4) +
    geom_jitter(size = 2, width = 0.4) +
    scale_color_manual(name = NULL,
                       values = c("DDIT4" = "red",
                                  "FOS" = "blue",
                                  "JUN" = "green",
                                  "adjust P-val<0.05" = '#51c4c2',
                                  "adjust P-val>=0.05" = "grey50")) +
    labs(x = "Cell Type", y = "Average log2FC",
         title = comp$title) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 1) +
    scale_y_continuous(breaks = sort(c(seq(-4, 4, by = 2), -0.5, 0.5))) +
    theme_minimal() +
    theme(
      axis.title = element_text(size = 13, color = "black", face = "bold"),
      axis.line.y = element_line(color = "black", linewidth = 1.2),
      axis.text.x = element_text(size = 11, color = "black", face = "bold"),
      panel.grid = element_blank(),
      legend.position = "top",
      legend.direction = "vertical",
      legend.justification = c(1, 0),
      legend.text = element_text(size = 15),
      plot.title = element_text(size = 22, face = "bold", hjust = 0.5)
    ) +
    guides(color = guide_legend(override.aes = list(size = 2)))
  
  ggsave(plot = p, filename = comp$out, width = 7, height = 6)
}
#SLE
##############################################
# Step 1: SLE scRNA-seq data processing and cell type annotation
##############################################
library(Seurat)
library(harmony)
library(ggplot2)
library(readxl)
# Load raw 10X count matrices
sample_dirs <- list.dirs('./data/GSE224198_RAW', recursive = FALSE)
sample_ids <- basename(sample_dirs)
seurat_list <- list()
for (i in seq_along(sample_dirs)) {
  counts <- Read10X(data.dir = sample_dirs[i])
  
  seurat_list[[i]] <- CreateSeuratObject(counts,
                                         project = sample_ids[i],
                                         min.cells = 3,
                                         min.features = 200)
  seurat_list[[i]] <- RenameCells(seurat_list[[i]], add.cell.id = sample_ids[i])
  seurat_list[[i]][["percent.mt"]] <- PercentageFeatureSet(seurat_list[[i]], pattern = "^MT-")
}
# Merge all samples
seurat_obj_SLE <- merge(seurat_list[[1]], seurat_list[2:length(seurat_list)])
# -------------------------------------------------------
# Load and assign metadata
# -------------------------------------------------------
metadata <- read_xlsx('./data/metadata.xlsx')
metadata <- na.omit(metadata)
metadata <- as.data.frame(metadata)
colnames(metadata)[1] <- 'ID_REF'
seurat_obj_SLE$sample_id <- seurat_obj_SLE$orig.ident
metadata_cols <- setdiff(colnames(metadata), "ID_REF")
for (col in metadata_cols) {
  meta_vec <- as.character(seurat_obj_SLE$sample_id)
  
  for (i in seq_len(nrow(metadata))) {
    meta_vec[meta_vec == metadata$ID_REF[i]] <- metadata[[col]][i]
  }
  
  seurat_obj_SLE <- AddMetaData(seurat_obj_SLE,
                                metadata = factor(meta_vec),
                                col.name = col)
}
save(seurat_obj_SLE, file = './data/seurat_obj_SLE_raw.Rdata')
# -------------------------------------------------------
# Quality control and filtering
# -------------------------------------------------------
seurat_obj_SLE[["percent.mt"]] <- PercentageFeatureSet(seurat_obj_SLE, pattern = "^MT-")
VlnPlot(seurat_obj_SLE,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        pt.size = 0, ncol = 3)
seurat_obj_SLE <- subset(seurat_obj_SLE,
                         subset = nFeature_RNA > 500 & percent.mt < 10)
# -------------------------------------------------------
# Normalization, PCA, initial clustering (without Harmony)
# -------------------------------------------------------
seurat_obj_SLE <- NormalizeData(seurat_obj_SLE)
seurat_obj_SLE <- FindVariableFeatures(seurat_obj_SLE, nfeatures = 2000)
seurat_obj_SLE <- ScaleData(seurat_obj_SLE)
seurat_obj_SLE <- RunPCA(seurat_obj_SLE)
ElbowPlot(seurat_obj_SLE, ndims = 50)
seurat_obj_SLE <- FindNeighbors(seurat_obj_SLE, dims = 1:20)
seurat_obj_SLE <- FindClusters(seurat_obj_SLE, resolution = 0.2)
seurat_obj_SLE <- RunUMAP(seurat_obj_SLE, dims = 1:20)
# Load immune cell markers
load('./data/immune_marker_lxz.Rdata')
DotPlot(seurat_obj_SLE, features = immune_marker, group.by = "RNA_snn_res.0.2") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
# -------------------------------------------------------
# Harmony batch correction and re-clustering
# -------------------------------------------------------
seurat_obj_SLE <- RunHarmony(seurat_obj_SLE, group.by.vars = 'orig.ident')
ElbowPlot(seurat_obj_SLE, ndims = 50, reduction = 'harmony')
seurat_obj_SLE <- FindNeighbors(seurat_obj_SLE, dims = 1:20, reduction = 'harmony')
seurat_obj_SLE <- FindClusters(seurat_obj_SLE, resolution = c(0.1, 0.2, 0.5))
seurat_obj_SLE <- RunUMAP(seurat_obj_SLE, dims = 1:20, reduction = 'harmony')
DimPlot(seurat_obj_SLE, reduction = "umap", group.by = "RNA_snn_res.0.5",
        label = TRUE, raster = FALSE) +
  DotPlot(seurat_obj_SLE, features = immune_marker, group.by = "RNA_snn_res.0.5") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
save(seurat_obj_SLE, file = './data/seurat_obj_SLE_PRI.Rdata')
# -------------------------------------------------------
# Iterative filtering of low-quality clusters
# -------------------------------------------------------
VlnPlot(seurat_obj_SLE, features = c("nFeature_RNA", "nCount_RNA"),
        pt.size = 0, ncol = 2, group.by = "RNA_snn_res.0.5")
# Remove low-quality clusters
seurat_obj_SLE <- seurat_obj_SLE[, !(seurat_obj_SLE$RNA_snn_res.0.5 %in%
                                       c(0, 8, 11, 12, 13, 15, 16, 17, 19, 20, 21))]
# Re-process after filtering
seurat_obj_SLE <- NormalizeData(seurat_obj_SLE)
seurat_obj_SLE <- FindVariableFeatures(seurat_obj_SLE, nfeatures = 2000)
seurat_obj_SLE <- ScaleData(seurat_obj_SLE)
seurat_obj_SLE <- RunPCA(seurat_obj_SLE)
seurat_obj_SLE <- RunHarmony(seurat_obj_SLE, group.by.vars = 'orig.ident')
seurat_obj_SLE <- FindNeighbors(seurat_obj_SLE, dims = 1:20, reduction = 'harmony')
seurat_obj_SLE <- FindClusters(seurat_obj_SLE, resolution = c(0.1, 0.2, 0.5))
seurat_obj_SLE <- RunUMAP(seurat_obj_SLE, dims = 1:20, reduction = 'harmony')
DimPlot(seurat_obj_SLE, reduction = "umap", group.by = "RNA_snn_res.0.5",
        label = TRUE, raster = FALSE) +
  DotPlot(seurat_obj_SLE, features = immune_marker, group.by = "RNA_snn_res.0.5") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
# -------------------------------------------------------
# Cell type annotation
# -------------------------------------------------------
celltype_map <- c(
  "0" = "Mono_CD14", "15" = "Mono_CD14",
  "8" = "Mono_CD16", "12" = "Mono_CD16",
  "1" = "T_CD4", "2" = "T_CD4", "14" = "T_CD4",
  "3" = "T_CD8", "4" = "T_CD8", "6" = "T_CD8", "9" = "T_CD8",
  "5" = "NK", "11" = "NK",
  "7" = "B",
  "10" = "cDC",
  "13" = "pDC"
)
seurat_obj_SLE$cellType_primary <- as.character(seurat_obj_SLE$RNA_snn_res.0.5)
for (cluster in names(celltype_map)) {
  seurat_obj_SLE$cellType_primary[seurat_obj_SLE$cellType_primary == cluster] <- celltype_map[[cluster]]
}
DimPlot(seurat_obj_SLE, reduction = "umap", group.by = "cellType_primary",
        label = TRUE, raster = FALSE)
DotPlot(seurat_obj_SLE, features = immune_marker, group.by = "cellType_primary") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
# Simplified cell type annotation
seurat_obj_SLE$cellType_simple <- seurat_obj_SLE$cellType_primary
seurat_obj_SLE$cellType_simple[seurat_obj_SLE$cellType_simple %in%
                                 c('Mono_CD14', 'Mono_CD16', 'cDC', 'pDC')] <- 'Myeloid'
seurat_obj_SLE$cellType_simple[seurat_obj_SLE$cellType_simple %in% c('B', 'PB/PC')] <- 'B'
# Cell type colors
color_use <- c(
  "T_CD4" = "#AFD8E8", "T_CD8" = "#5FB2D2", "gdT" = "#5492AA",
  "NK" = "#908FC5", "Cycling" = "#969910", "B" = "#FEFE9F",
  "PB/PC" = "#EDC806", "pDC" = "#EDB206", "cDC" = "#EA8A23",
  "Mono_CD16" = "#FE5923", "Mono_CD14" = "#F8E0EB", "Macrophages" = "#D88591",
  "Megakaryocyte" = "#9F3B4A", "HSC" = "#3D6643", "HBC" = "#53A251",
  "Neutrophil" = "#B3CC9C"
)
DimPlot(seurat_obj_SLE, group.by = 'cellType_primary', split.by = 'donor_group',
        label = TRUE, ncol = 2, cols = color_use, raster = FALSE)
# Disease-celltype combined labels
sorted_time_cell <- c(
  "SLE_B", "SLE_PB/PC", "SLE_Cycling", "SLE_Mono_CD14", "SLE_Mono_CD16",
  "SLE_cDC", "SLE_pDC", "SLE_NK", "SLE_T_CD4", "SLE_T_CD8",
  "HC_B", "HC_PB/PC", "HC_Cycling", "HC_Mono_CD14", "HC_Mono_CD16",
  "HC_cDC", "HC_pDC", "HC_NK", "HC_T_CD4", "HC_T_CD8"
)
seurat_obj_SLE$Time_cell2 <- paste0(seurat_obj_SLE$donor_group, '_',
                                    seurat_obj_SLE$cellType_primary)
seurat_obj_SLE$Time_cell2 <- factor(seurat_obj_SLE$Time_cell2, levels = sorted_time_cell)
DotPlot(seurat_obj_SLE, features = c('DDIT4', 'FOS', 'JUN'),
        group.by = "Time_cell2", scale.min = 0)
save(seurat_obj_SLE, file = './data/seurat_obj_SLE_annotated.Rdata')
# -------------------------------------------------------
# Differential expression: SLE vs HC per cell type
# -------------------------------------------------------
cell_types <- c('Myeloid', 'T_CD4', 'T_CD8', 'NK', 'B')
de_results <- list()
for (ct in cell_types) {
  seurat_ct <- seurat_obj_SLE[, seurat_obj_SLE$cellType_simple == ct]
  Idents(seurat_ct) <- seurat_ct$donor_group
  
  markers <- FindMarkers(seurat_ct,
                         ident.1 = 'SLE',
                         ident.2 = 'HC',
                         assay = 'RNA',
                         slot = 'counts',
                         pseudocount.use = 0.1,
                         logfc.threshold = 0)
  
  de_results[[ct]] <- markers
}
save(de_results, file = './results/de_SLE_vs_HC_by_celltype.Rdata')
##############################################
# Step 2: Visualization of DE genes (SLE vs HC) - Scatter volcano plot
##############################################
library(dplyr)
library(ggplot2)
# Load DE results
load('./results/de_SLE_vs_HC_by_celltype.Rdata')
# Combine all DE results
de_combined <- data.frame()
for (ct in names(de_results)) {
  df_ct <- de_results[[ct]]
  df_ct$cell <- ct
  df_ct$gene <- rownames(df_ct)
  de_combined <- rbind(de_combined, df_ct)
}
de_combined$cluster <- de_combined$cell
# Add significance label
de_combined$label <- ifelse(de_combined$p_val_adj < 0.05,
                            "adjust P-val<0.05",
                            "adjust P-val>=0.05")
# Highlight target genes
target_genes <- c('DDIT4', 'FOS', 'JUN')
top_genes <- subset(de_combined, gene %in% target_genes)
top_genes$label <- top_genes$gene
de_combined$size <- ifelse(de_combined$gene %in% target_genes, 2, 1)
dt_background <- filter(de_combined, size == 1)
# -------------------------------------------------------
# Scatter volcano plot
# -------------------------------------------------------
p <- ggplot(top_genes, aes(x = cluster, y = avg_log2FC, color = label)) +
  geom_jitter(data = dt_background,
              aes(x = cluster, y = avg_log2FC, color = label),
              size = 0.85, width = 0.4) +
  geom_jitter(size = 2, width = 0.4) +
  scale_color_manual(name = NULL,
                     values = c("DDIT4" = "red",
                                "FOS" = "blue",
                                "JUN" = "green",
                                "adjust P-val<0.05" = '#51c4c2',
                                "adjust P-val>=0.05" = "grey50")) +
  labs(x = "Cell Type", y = "Average log2FC",
       title = "SLE vs HC in PBMC") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 1) +
  scale_y_continuous(breaks = sort(c(seq(-4, 4, by = 2), -0.5, 0.5))) +
  theme_minimal() +
  theme(
    axis.title = element_text(size = 13, color = "black", face = "bold"),
    axis.line.y = element_line(color = "black", linewidth = 1.2),
    axis.text.x = element_text(size = 11, color = "black", face = "bold"),
    panel.grid = element_blank(),
    legend.position = "top",
    legend.direction = "vertical",
    legend.justification = c(1, 0),
    legend.text = element_text(size = 15),
    plot.title = element_text(size = 22, face = "bold", hjust = 0.5)
  ) +
  guides(color = guide_legend(override.aes = list(size = 2)))
ggsave(plot = p,
       filename = './figures/scatter_volcano_SLE_vs_HC.pdf',
       width = 7, height = 6)
#MPN
##############################################
# Step 1: MPN scRNA-seq data processing and cell type annotation
##############################################
library(Seurat)
library(harmony)
library(ggplot2)
# Load raw 10X count matrices
sample_dirs <- list.dirs('./data/GSE244589_RAW', recursive = FALSE)
sample_ids <- basename(sample_dirs)
seurat_list <- list()
for (i in seq_along(sample_dirs)) {
  counts <- Read10X(data.dir = sample_dirs[i])
  
  seurat_list[[i]] <- CreateSeuratObject(counts,
                                         project = sample_ids[i],
                                         min.cells = 3,
                                         min.features = 200)
  seurat_list[[i]] <- RenameCells(seurat_list[[i]], add.cell.id = sample_ids[i])
  seurat_list[[i]][["percent.mt"]] <- PercentageFeatureSet(seurat_list[[i]], pattern = "^MT-")
}
# Merge all samples
seurat_obj_MPN <- merge(seurat_list[[1]], seurat_list[2:length(seurat_list)])
# Assign disease labels based on sample ID
seurat_obj_MPN$disease <- seurat_obj_MPN$orig.ident
seurat_obj_MPN$disease[seurat_obj_MPN$disease %in% c('GSM7821298', 'GSM7821299', 'GSM7821300')] <- 'HC'
seurat_obj_MPN$disease[seurat_obj_MPN$disease %in% c('GSM7821301', 'GSM7821302', 'GSM7821303', 
                                                     'GSM7821304', 'GSM7821305')] <- 'MPN'
save(seurat_obj_MPN, file = './data/seurat_obj_MPN_raw.Rdata')
# -------------------------------------------------------
# Quality control and filtering
# -------------------------------------------------------
VlnPlot(seurat_obj_MPN, 
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        pt.size = 0, ncol = 3)
seurat_obj_MPN <- subset(seurat_obj_MPN, 
                         subset = nFeature_RNA > 500 & percent.mt < 25)
# -------------------------------------------------------
# Normalization, PCA, and initial clustering (without Harmony)
# -------------------------------------------------------
seurat_obj_MPN <- NormalizeData(seurat_obj_MPN)
seurat_obj_MPN <- FindVariableFeatures(seurat_obj_MPN, nfeatures = 2000)
seurat_obj_MPN <- ScaleData(seurat_obj_MPN)
seurat_obj_MPN <- RunPCA(seurat_obj_MPN)
ElbowPlot(seurat_obj_MPN, ndims = 50)
seurat_obj_MPN <- FindNeighbors(seurat_obj_MPN, dims = 1:20)
seurat_obj_MPN <- FindClusters(seurat_obj_MPN, resolution = 0.2)
seurat_obj_MPN <- RunUMAP(seurat_obj_MPN, dims = 1:20)
# Load immune cell markers for annotation
load('./data/immune_marker_lxz.Rdata')
DotPlot(seurat_obj_MPN, features = immune_marker, group.by = "RNA_snn_res.0.2") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
# -------------------------------------------------------
# Harmony batch correction and re-clustering
# -------------------------------------------------------
seurat_obj_MPN <- RunHarmony(seurat_obj_MPN, group.by.vars = 'orig.ident')
ElbowPlot(seurat_obj_MPN, ndims = 50, reduction = 'harmony')
seurat_obj_MPN <- FindNeighbors(seurat_obj_MPN, dims = 1:20, reduction = 'harmony')
seurat_obj_MPN <- FindClusters(seurat_obj_MPN, resolution = c(0.1, 0.2, 0.5))
seurat_obj_MPN <- RunUMAP(seurat_obj_MPN, dims = 1:20, reduction = 'harmony')
DimPlot(seurat_obj_MPN, reduction = "umap", group.by = "RNA_snn_res.0.5",
        label = TRUE, raster = FALSE) +
  DotPlot(seurat_obj_MPN, features = immune_marker, group.by = "RNA_snn_res.0.5") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
save(seurat_obj_MPN, file = './data/seurat_obj_MPN_PRI.Rdata')
# -------------------------------------------------------
# Iterative filtering of low-quality clusters
# -------------------------------------------------------
VlnPlot(seurat_obj_MPN, features = c("nFeature_RNA", "nCount_RNA"),
        pt.size = 0, ncol = 2, group.by = "RNA_snn_res.0.5")
# Remove low-quality clusters
seurat_obj_MPN <- seurat_obj_MPN[, !(seurat_obj_MPN$RNA_snn_res.0.5 %in% c(9, 11, 17, 18, 19, 22))]
# Re-process after filtering
seurat_obj_MPN <- NormalizeData(seurat_obj_MPN)
seurat_obj_MPN <- FindVariableFeatures(seurat_obj_MPN, nfeatures = 2000)
seurat_obj_MPN <- ScaleData(seurat_obj_MPN)
seurat_obj_MPN <- RunPCA(seurat_obj_MPN)
seurat_obj_MPN <- RunHarmony(seurat_obj_MPN, group.by.vars = 'orig.ident')
seurat_obj_MPN <- FindNeighbors(seurat_obj_MPN, dims = 1:20, reduction = 'harmony')
seurat_obj_MPN <- FindClusters(seurat_obj_MPN, resolution = c(0.1, 0.2, 0.5))
seurat_obj_MPN <- RunUMAP(seurat_obj_MPN, dims = 1:20, reduction = 'harmony')
DimPlot(seurat_obj_MPN, reduction = "umap", group.by = "RNA_snn_res.0.5",
        label = TRUE, raster = FALSE) +
  DotPlot(seurat_obj_MPN, features = immune_marker, group.by = "RNA_snn_res.0.5") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
# -------------------------------------------------------
# Cell type annotation
# -------------------------------------------------------
celltype_map <- c(
  "1" = "Mono_CD14", "12" = "Mono_CD14",
  "6" = "Mono_CD16",
  "0" = "T_CD4", "2" = "T_CD4", "9" = "T_CD4", "14" = "T_CD4",
  "4" = "T_CD8", "8" = "T_CD8",
  "3" = "NK", "11" = "NK", "13" = "NK", "16" = "NK",
  "5" = "B", "7" = "B", "18" = "B",
  "10" = "cDC",
  "15" = "pDC",
  "17" = "Macrophages",
  "19" = "Cycling"
)
seurat_obj_MPN$cellType_primary <- as.character(seurat_obj_MPN$RNA_snn_res.0.5)
for (cluster in names(celltype_map)) {
  seurat_obj_MPN$cellType_primary[seurat_obj_MPN$cellType_primary == cluster] <- celltype_map[[cluster]]
}
DimPlot(seurat_obj_MPN, reduction = "umap", group.by = "cellType_primary",
        label = TRUE, raster = FALSE)
DotPlot(seurat_obj_MPN, features = immune_marker, group.by = "cellType_primary") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
# Simplified cell type annotation
seurat_obj_MPN$cellType_simple <- seurat_obj_MPN$cellType_primary
seurat_obj_MPN$cellType_simple[seurat_obj_MPN$cellType_simple %in% 
                                 c('Mono_CD14', 'Mono_CD16', 'cDC', 'pDC')] <- 'Myeloid'
seurat_obj_MPN$cellType_simple[seurat_obj_MPN$cellType_simple %in% c('B', 'PB/PC')] <- 'B'
# Cell type colors
color_use <- c(
  "T_CD4" = "#AFD8E8", "T_CD8" = "#5FB2D2", "gdT" = "#5492AA",
  "NK" = "#908FC5", "Cycling" = "#969910", "B" = "#FEFE9F",
  "PB/PC" = "#EDC806", "pDC" = "#EDB206", "cDC" = "#EA8A23",
  "Mono_CD16" = "#FE5923", "Mono_CD14" = "#F8E0EB", "Macrophages" = "#D88591",
  "Megakaryocyte" = "#9F3B4A", "HSC" = "#3D6643", "HBC" = "#53A251",
  "Neutrophil" = "#B3CC9C"
)
DimPlot(seurat_obj_MPN, group.by = 'cellType_primary', split.by = 'disease',
        label = TRUE, ncol = 2, cols = color_use, raster = FALSE)
# Disease-celltype combined label for DotPlot
sorted_time_cell <- c(
  "MPN_B", "MPN_PB/PC", "MPN_Cycling", "MPN_Mono_CD14", "MPN_Mono_CD16",
  "MPN_Macrophages", "MPN_cDC", "MPN_pDC", "MPN_NK", "MPN_T_CD4", "MPN_T_CD8",
  "HC_B", "HC_PB/PC", "HC_Cycling", "HC_Mono_CD14", "HC_Mono_CD16",
  "HC_Macrophages", "HC_cDC", "HC_pDC", "HC_NK", "HC_T_CD4", "HC_T_CD8"
)
seurat_obj_MPN$Time_cell2 <- paste0(seurat_obj_MPN$disease, '_', seurat_obj_MPN$cellType_primary)
seurat_obj_MPN$Time_cell2 <- factor(seurat_obj_MPN$Time_cell2, levels = sorted_time_cell)
DotPlot(seurat_obj_MPN, features = c('DDIT4', 'FOS', 'JUN'),
        group.by = "Time_cell2", scale.min = 0)
save(seurat_obj_MPN, file = './data/seurat_obj_MPN_annotated.Rdata')
# -------------------------------------------------------
# Differential expression: MPN vs HC per cell type
# -------------------------------------------------------
cell_types <- c('Myeloid', 'T_CD4', 'T_CD8', 'NK', 'B')
de_results <- list()
for (ct in cell_types) {
  seurat_ct <- seurat_obj_MPN[, seurat_obj_MPN$cellType_simple == ct]
  Idents(seurat_ct) <- seurat_ct$disease
  
  markers <- FindMarkers(seurat_ct,
                         ident.1 = 'MPN',
                         ident.2 = 'HC',
                         assay = 'RNA',
                         slot = 'counts',
                         pseudocount.use = 0.1,
                         logfc.threshold = 0)
  
  de_results[[ct]] <- markers
}
save(de_results, file = './results/de_MPN_vs_HC_by_celltype.Rdata')
##############################################
# Step 2: Visualization of DE genes (MPN vs HC) - Scatter volcano plot
##############################################
library(Seurat)
library(dplyr)
library(ggplot2)
# Load DE results
load('./results/de_MPN_vs_HC_by_celltype.Rdata')
# Combine all DE results into one dataframe
de_combined <- data.frame()
for (ct in names(de_results)) {
  df_ct <- de_results[[ct]]
  df_ct$cell <- ct
  df_ct$gene <- rownames(df_ct)
  de_combined <- rbind(de_combined, df_ct)
}
de_combined$cluster <- de_combined$cell
# Add significance label
de_combined$label <- ifelse(de_combined$p_val_adj < 0.05,
                            "adjust P-val<0.05",
                            "adjust P-val>=0.05")
# Highlight target genes
target_genes <- c('DDIT4', 'FOS', 'JUN')
top_genes <- subset(de_combined, gene %in% target_genes)
top_genes$label <- top_genes$gene
de_combined$size <- ifelse(de_combined$gene %in% target_genes, 2, 1)
# Background points (non-target genes)
dt_background <- filter(de_combined, size == 1)
# -------------------------------------------------------
# Scatter volcano plot
# -------------------------------------------------------
p <- ggplot(top_genes, aes(x = cluster, y = avg_log2FC, color = label)) +
  geom_jitter(data = dt_background,
              aes(x = cluster, y = avg_log2FC, color = label),
              size = 0.85, width = 0.4) +
  geom_jitter(size = 2, width = 0.4) +
  scale_color_manual(name = NULL,
                     values = c("DDIT4" = "red",
                                "FOS" = "blue",
                                "JUN" = "green",
                                "adjust P-val<0.05" = '#51c4c2',
                                "adjust P-val>=0.05" = "grey50")) +
  labs(x = "Cell Type", y = "Average log2FC",
       title = "MPN vs HC in PBMC") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 1) +
  scale_y_continuous(breaks = sort(c(seq(-4, 4, by = 2), -0.5, 0.5))) +
  theme_minimal() +
  theme(
    axis.title = element_text(size = 13, color = "black", face = "bold"),
    axis.line.y = element_line(color = "black", linewidth = 1.2),
    axis.text.x = element_text(size = 11, color = "black", face = "bold"),
    panel.grid = element_blank(),
    legend.position = "top",
    legend.direction = "vertical",
    legend.justification = c(1, 0),
    legend.text = element_text(size = 15),
    plot.title = element_text(size = 22, face = "bold", hjust = 0.5)
  ) +
  guides(color = guide_legend(override.aes = list(size = 2)))
ggsave(plot = p,
       filename = './figures/scatter_volcano_MPN_vs_HC.pdf',
       width = 7, height = 6)
#AML
##############################################
# Step 1: AML scRNA-seq data processing and cell type annotation
##############################################
library(Seurat)
library(harmony)
library(ggplot2)
library(readxl)
# Load raw count matrices
sample_files <- list.files('./data/GSE235857_RAW', full.names = TRUE)
sample_ids <- sapply(strsplit(basename(sample_files), "_"), function(x) x[1])
seurat_list <- list()
for (i in seq_along(sample_files)) {
  counts <- read.csv(sample_files[i], row.names = 1)
  
  seurat_list[[i]] <- CreateSeuratObject(counts, 
                                         project = sample_ids[i],
                                         min.cells = 3, 
                                         min.features = 200)
  seurat_list[[i]] <- RenameCells(seurat_list[[i]], add.cell.id = sample_ids[i])
  seurat_list[[i]][["percent.mt"]] <- PercentageFeatureSet(seurat_list[[i]], pattern = "^MT-")
}
# Merge all samples
seurat_obj_AML <- merge(seurat_list[[1]], seurat_list[2:length(seurat_list)])
# Load metadata and add to Seurat object
metadata <- read_xlsx('./data/metadata.xlsx')
metadata <- na.omit(metadata)
metadata$ID_REF <- sapply(strsplit(metadata$Sample_title, ","), function(x) x[1])
seurat_obj_AML$sample_id <- seurat_obj_AML$orig.ident
metadata_cols <- setdiff(colnames(metadata), "ID_REF")
for (col in metadata_cols) {
  meta_vec <- as.character(seurat_obj_AML$sample_id)
  
  for (i in seq_len(nrow(metadata))) {
    meta_vec[meta_vec == metadata$ID_REF[i]] <- metadata[[col]][i]
  }
  
  seurat_obj_AML <- AddMetaData(seurat_obj_AML, 
                                metadata = factor(meta_vec), 
                                col.name = col)
}
save(seurat_obj_AML, file = './data/seurat_obj_AML_raw.Rdata')
# -------------------------------------------------------
# Quality control and filtering
# -------------------------------------------------------
VlnPlot(seurat_obj_AML, 
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        pt.size = 0, ncol = 3)
seurat_obj_AML <- subset(seurat_obj_AML, 
                         subset = nFeature_RNA > 1000 & percent.mt < 15)
# -------------------------------------------------------
# Normalization, PCA, and clustering (1st round)
# -------------------------------------------------------
seurat_obj_AML <- NormalizeData(seurat_obj_AML)
seurat_obj_AML <- FindVariableFeatures(seurat_obj_AML, nfeatures = 2000)
seurat_obj_AML <- ScaleData(seurat_obj_AML)
seurat_obj_AML <- RunPCA(seurat_obj_AML)
ElbowPlot(seurat_obj_AML, ndims = 50)
# Harmony batch correction
seurat_obj_AML <- RunHarmony(seurat_obj_AML, group.by.vars = 'orig.ident')
seurat_obj_AML <- FindNeighbors(seurat_obj_AML, dims = 1:30, reduction = 'harmony')
seurat_obj_AML <- FindClusters(seurat_obj_AML, resolution = c(0.1, 0.2, 0.5))
seurat_obj_AML <- RunUMAP(seurat_obj_AML, dims = 1:30, reduction = 'harmony')
# Load immune cell markers for annotation
load('./data/immune_marker_lxz.Rdata')
DimPlot(seurat_obj_AML, reduction = "umap", group.by = "RNA_snn_res.0.5", 
        label = TRUE, raster = FALSE) +
  DotPlot(seurat_obj_AML, features = immune_marker, group.by = "RNA_snn_res.0.5") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
save(seurat_obj_AML, file = './data/seurat_obj_AML_PRI.Rdata')
# -------------------------------------------------------
# Iterative filtering of low-quality clusters
# -------------------------------------------------------
# Remove clusters with high MT% or low nFeature
seurat_obj_AML <- seurat_obj_AML[, !(seurat_obj_AML$RNA_snn_res.0.5 %in% c(12, 13, 17, 20, 22, 23, 25))]
# Re-process after filtering
seurat_obj_AML <- NormalizeData(seurat_obj_AML)
seurat_obj_AML <- FindVariableFeatures(seurat_obj_AML, nfeatures = 2000)
seurat_obj_AML <- ScaleData(seurat_obj_AML)
seurat_obj_AML <- RunPCA(seurat_obj_AML)
seurat_obj_AML <- RunHarmony(seurat_obj_AML, group.by.vars = 'orig.ident')
seurat_obj_AML <- FindNeighbors(seurat_obj_AML, dims = 1:20, reduction = 'harmony')
seurat_obj_AML <- FindClusters(seurat_obj_AML, resolution = c(0.1, 0.2, 0.5))
seurat_obj_AML <- RunUMAP(seurat_obj_AML, dims = 1:20, reduction = 'harmony')
# Second round: remove cluster 16, 20
seurat_obj_AML <- seurat_obj_AML[, !(seurat_obj_AML$RNA_snn_res.0.5 %in% c(16, 20))]
seurat_obj_AML <- NormalizeData(seurat_obj_AML)
seurat_obj_AML <- FindVariableFeatures(seurat_obj_AML, nfeatures = 2000)
seurat_obj_AML <- ScaleData(seurat_obj_AML)
seurat_obj_AML <- RunPCA(seurat_obj_AML)
seurat_obj_AML <- RunHarmony(seurat_obj_AML, group.by.vars = 'orig.ident')
seurat_obj_AML <- FindNeighbors(seurat_obj_AML, dims = 1:20, reduction = 'harmony')
seurat_obj_AML <- FindClusters(seurat_obj_AML, resolution = c(0.1, 0.2, 0.5))
seurat_obj_AML <- RunUMAP(seurat_obj_AML, dims = 1:20, reduction = 'harmony')
# Third round: remove cluster 17
seurat_obj_AML <- seurat_obj_AML[, !(seurat_obj_AML$RNA_snn_res.0.5 %in% c(17))]
seurat_obj_AML <- NormalizeData(seurat_obj_AML)
seurat_obj_AML <- FindVariableFeatures(seurat_obj_AML, nfeatures = 2000)
seurat_obj_AML <- ScaleData(seurat_obj_AML)
seurat_obj_AML <- RunPCA(seurat_obj_AML)
seurat_obj_AML <- RunHarmony(seurat_obj_AML, group.by.vars = 'orig.ident')
seurat_obj_AML <- FindNeighbors(seurat_obj_AML, dims = 1:20, reduction = 'harmony')
seurat_obj_AML <- FindClusters(seurat_obj_AML, resolution = c(0.1, 0.2, 0.5))
seurat_obj_AML <- RunUMAP(seurat_obj_AML, dims = 1:20, reduction = 'harmony')
# -------------------------------------------------------
# Cell type annotation
# -------------------------------------------------------
celltype_map <- c(
  "11" = "Mono_CD16",
  "4" = "Mono_CD14",
  "5" = "Neutrophil", "16" = "Neutrophil",
  "0" = "T_CD4", "2" = "T_CD4", "12" = "T_CD4",
  "1" = "T_CD8", "6" = "T_CD8", "7" = "T_CD8", "9" = "T_CD8",
  "3" = "NK",
  "8" = "B", "10" = "B",
  "14" = "cDC",
  "17" = "pDC",
  "15" = "PB/PC",
  "13" = "Cycling"
)
seurat_obj_AML$cellType_primary <- as.character(seurat_obj_AML$RNA_snn_res.0.5)
for (cluster in names(celltype_map)) {
  seurat_obj_AML$cellType_primary[seurat_obj_AML$cellType_primary == cluster] <- celltype_map[[cluster]]
}
DimPlot(seurat_obj_AML, reduction = "umap", group.by = "cellType_primary", 
        label = TRUE, raster = FALSE)
DotPlot(seurat_obj_AML, features = immune_marker, group.by = "cellType_primary") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
# Simplified cell type annotation
seurat_obj_AML$cellType_simple <- seurat_obj_AML$cellType_primary
seurat_obj_AML$cellType_simple[seurat_obj_AML$cellType_simple %in% 
                                 c('Mono_CD14', 'Mono_CD16', 'cDC', 'pDC', 'Macrophages')] <- 'Myeloid'
seurat_obj_AML$cellType_simple[seurat_obj_AML$cellType_simple %in% c('B', 'PB/PC')] <- 'B'
# Disease label
seurat_obj_AML$disease <- seurat_obj_AML$disease_onset
seurat_obj_AML$disease[!is.na(seurat_obj_AML$disease)] <- 'AML'
seurat_obj_AML$disease[is.na(seurat_obj_AML$disease)] <- 'HC'
save(seurat_obj_AML, file = './data/seurat_obj_AML_annotated.Rdata')
# -------------------------------------------------------
# Differential expression: AML vs HC per cell type
# -------------------------------------------------------
cell_types <- c('Myeloid', 'T_CD4', 'T_CD8', 'NK', 'B')
de_results <- list()
for (ct in cell_types) {
  seurat_ct <- seurat_obj_AML[, seurat_obj_AML$cellType_simple == ct]
  Idents(seurat_ct) <- seurat_ct$disease
  
  markers <- FindMarkers(seurat_ct,
                         ident.1 = 'AML',
                         ident.2 = 'HC',
                         assay = 'RNA',
                         slot = 'counts',
                         pseudocount.use = 0.1,
                         logfc.threshold = 0)
  
  de_results[[ct]] <- markers
}
save(de_results, file = './results/de_AML_vs_HC_by_celltype.Rdata')
##############################################
# Step 2: Visualization of DE genes (AML vs HC) - Scatter volcano plot
##############################################
library(Seurat)
library(dplyr)
library(ggplot2)
# Load DE results
load('./results/de_AML_vs_HC_by_celltype.Rdata')
# Combine all DE results into one dataframe
de_combined <- data.frame()
for (ct in names(de_results)) {
  df_ct <- de_results[[ct]]
  df_ct$cell <- ct
  df_ct$gene <- rownames(df_ct)
  de_combined <- rbind(de_combined, df_ct)
}
de_combined$cluster <- de_combined$cell
# Add significance label
de_combined$label <- ifelse(de_combined$p_val_adj < 0.05,
                            "adjust P-val<0.05",
                            "adjust P-val>=0.05")
# Highlight target genes
target_genes <- c('DDIT4', 'FOS', 'JUN')
top_genes <- subset(de_combined, gene %in% target_genes)
top_genes$label <- top_genes$gene
de_combined$size <- ifelse(de_combined$gene %in% target_genes, 2, 1)
# Background points (non-target genes)
dt_background <- filter(de_combined, size == 1)
# -------------------------------------------------------
# Scatter volcano plot
# -------------------------------------------------------
p <- ggplot(top_genes, aes(x = cluster, y = avg_log2FC, color = label)) +
  geom_jitter(data = dt_background,
              aes(x = cluster, y = avg_log2FC, color = label),
              size = 0.85, width = 0.4) +
  geom_jitter(size = 2, width = 0.4) +
  scale_color_manual(name = NULL,
                     values = c("DDIT4" = "red",
                                "FOS" = "blue",
                                "JUN" = "green",
                                "adjust P-val<0.05" = '#51c4c2',
                                "adjust P-val>=0.05" = "grey50")) +
  labs(x = "Cell Type", y = "Average log2FC",
       title = "AML vs HC in PBMC") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 1) +
  scale_y_continuous(breaks = sort(c(seq(-4, 4, by = 2), -0.5, 0.5))) +
  theme_minimal() +
  theme(
    axis.title = element_text(size = 13, color = "black", face = "bold"),
    axis.line.y = element_line(color = "black", linewidth = 1.2),
    axis.text.x = element_text(size = 11, color = "black", face = "bold"),
    panel.grid = element_blank(),
    legend.position = "top",
    legend.direction = "vertical",
    legend.justification = c(1, 0),
    legend.text = element_text(size = 15),
    plot.title = element_text(size = 22, face = "bold", hjust = 0.5)
  ) +
  guides(color = guide_legend(override.aes = list(size = 2)))
ggsave(plot = p,
       filename = './figures/scatter_volcano_AML_vs_HC.pdf',
       width = 7, height = 6)

##############################################
# NMO287 sample-level analysis
# The input CSV is already prepared for statistical testing and plotting.
# Each row represents one patient sample in one cell type.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggpubr)
})

input_file <- file.path("out", "NMO287_sample_level_plot_data.csv")
output_dir <- "NMO287_results"
boxplot_dir <- file.path(output_dir, "boxplots")
correlation_dir <- file.path(output_dir, "correlations")

dir.create(boxplot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(correlation_dir, recursive = TRUE, showWarnings = FALSE)

metrics <- c(
  "DDIT4",
  "WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING_Score"
)

celltypes <- c(
  "Bplasma",
  "CD4T",
  "CD8T",
  "MonoMacroDC",
  "NK"
)

group_levels <- c(
  "NMO Diagnosis",
  "NMO Relapse",
  "NMO Remission",
  "HC"
)

comparisons <- list(
  c("HC", "NMO Diagnosis"),
  c("HC", "NMO Relapse"),
  c("HC", "NMO Remission"),
  c("NMO Diagnosis", "NMO Relapse"),
  c("NMO Diagnosis", "NMO Remission"),
  c("NMO Relapse", "NMO Remission")
)

# The CSV must contain:
# orig.ident, Celltype, group, DDIT4,
# WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING_Score
plot_data <- read.csv(
  input_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_columns <- c("orig.ident", "Celltype", "group", metrics)
missing_columns <- setdiff(required_columns, colnames(plot_data))

if (length(missing_columns) > 0) {
  stop(
    "Missing columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

plot_data <- plot_data %>%
  filter(
    Celltype %in% celltypes,
    group %in% group_levels
  ) %>%
  mutate(
    Celltype = factor(Celltype, levels = celltypes),
    group = factor(group, levels = group_levels)
  )

format_probability <- function(x) {
  ifelse(
    is.na(x),
    "NA",
    ifelse(
      x < 0.001,
      formatC(x, format = "e", digits = 2),
      formatC(x, format = "f", digits = 3)
    )
  )
}

run_welch_tests <- function(data) {
  map_dfr(seq_along(comparisons), function(i) {
    group1 <- comparisons[[i]][1]
    group2 <- comparisons[[i]][2]
    x <- data$value[data$group == group1 & is.finite(data$value)]
    y <- data$value[data$group == group2 & is.finite(data$value)]
    
    if (length(x) < 2 || length(y) < 2) {
      return(tibble(
        comparison_order = i,
        group1 = group1,
        group2 = group2,
        n1 = length(x),
        n2 = length(y),
        mean_difference = NA_real_,
        pvalue = NA_real_
      ))
    }
    
    test <- t.test(x, y, paired = FALSE, var.equal = FALSE)
    
    tibble(
      comparison_order = i,
      group1 = group1,
      group2 = group2,
      n1 = length(x),
      n2 = length(y),
      mean_difference = mean(x) - mean(y),
      pvalue = test$p.value
    )
  })
}

# Pairwise tests followed by one BH-FDR correction across all boxplot tests.
long_data <- plot_data %>%
  pivot_longer(
    cols = all_of(metrics),
    names_to = "metric",
    values_to = "value"
  ) %>%
  filter(is.finite(value))

test_results <- long_data %>%
  group_by(Celltype, metric) %>%
  group_modify(~ run_welch_tests(.x)) %>%
  ungroup() %>%
  mutate(FDR = p.adjust(pvalue, method = "BH"))

write.csv(
  test_results,
  file.path(output_dir, "pairwise_tests_with_BH_FDR.csv"),
  row.names = FALSE
)

panel_ranges <- long_data %>%
  group_by(Celltype, metric) %>%
  summarise(
    y_max = max(value, na.rm = TRUE),
    y_span = diff(range(value, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(
    y_span = ifelse(y_span > 0, y_span, 1)
  )

plot_stats <- test_results %>%
  left_join(panel_ranges, by = c("Celltype", "metric")) %>%
  group_by(Celltype, metric) %>%
  arrange(comparison_order, .by_group = TRUE) %>%
  mutate(
    y.position = y_max + y_span * (0.08 + 0.11 * (row_number() - 1)),
    FDR_label = paste0("FDR = ", format_probability(FDR))
  ) %>%
  ungroup()

# Boxplots use only the four coarse groups. FDR is displayed numerically;
# no significance stars or subgroup colors are used.
for (celltype in celltypes) {
  for (metric in metrics) {
    current_data <- long_data %>%
      filter(
        Celltype == celltype,
        .data$metric == .env$metric
      )
    
    if (nrow(current_data) == 0) {
      next
    }
    
    current_stats <- plot_stats %>%
      filter(
        Celltype == celltype,
        .data$metric == .env$metric,
        !is.na(FDR)
      )
    
    p <- ggplot(current_data, aes(x = group, y = value)) +
      geom_boxplot(
        fill = "white",
        color = "black",
        outlier.shape = NA,
        width = 0.65
      ) +
      geom_jitter(
        width = 0.18,
        height = 0,
        color = "black",
        size = 1.8,
        alpha = 0.7
      ) +
      theme_classic(base_size = 12) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none",
        plot.title = element_text(hjust = 0.5)
      ) +
      labs(
        title = paste(celltype, metric, sep = "\n"),
        x = NULL,
        y = metric
      ) +
      coord_cartesian(clip = "off")
    
    if (nrow(current_stats) > 0) {
      p <- p +
        stat_pvalue_manual(
          current_stats,
          label = "FDR_label",
          xmin = "group1",
          xmax = "group2",
          y.position = "y.position",
          tip.length = 0.01,
          size = 3,
          hide.ns = FALSE,
          inherit.aes = FALSE
        )
    }
    
    safe_metric <- gsub("[^A-Za-z0-9]+", "_", metric)
    ggsave(
      file.path(
        boxplot_dir,
        paste0(celltype, "_", safe_metric, "_BH_FDR.pdf")
      ),
      plot = p,
      width = 8,
      height = 8
    )
  }
}

# Pearson correlations are calculated separately for each cell type.
# Correlation P values are intentionally reported without multiple-testing
# correction; BH correction above applies only to the boxplot comparisons.
# The combined all-celltypes test is omitted because each patient contributes
# repeated observations across cell types.
run_correlation <- function(data) {
  data <- data %>%
    filter(
      is.finite(DDIT4),
      is.finite(WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING_Score)
    )
  
  if (
    nrow(data) < 4 ||
    sd(data$DDIT4) == 0 ||
    sd(data$WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING_Score) == 0
  ) {
    return(tibble(
      n = nrow(data),
      pearson_r = NA_real_,
      pvalue = NA_real_
    ))
  }
  
  test <- cor.test(
    data$DDIT4,
    data$WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING_Score,
    method = "pearson"
  )
  
  tibble(
    n = nrow(data),
    pearson_r = unname(test$estimate),
    pvalue = test$p.value
  )
}

correlation_results <- plot_data %>%
  group_by(Celltype) %>%
  group_modify(~ run_correlation(.x)) %>%
  ungroup()

write.csv(
  correlation_results,
  file.path(correlation_dir, "pearson_correlations.csv"),
  row.names = FALSE
)

for (celltype in celltypes) {
  current_data <- plot_data %>%
    filter(Celltype == celltype)
  
  current_result <- correlation_results %>%
    filter(Celltype == celltype)
  
  if (
    nrow(current_data) < 4 ||
    nrow(current_result) == 0 ||
    is.na(current_result$pvalue)
  ) {
    next
  }
  
  label <- paste0(
    "Pearson r = ",
    formatC(current_result$pearson_r, format = "f", digits = 2),
    "\nP = ",
    format_probability(current_result$pvalue)
  )
  
  p <- ggplot(
    current_data,
    aes(
      x = DDIT4,
      y = WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING_Score
    )
  ) +
    geom_point(color = "black", size = 1.8, alpha = 0.7) +
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      color = "black",
      fill = "grey80"
    ) +
    annotate(
      "text",
      x = -Inf,
      y = Inf,
      label = label,
      hjust = -0.05,
      vjust = 1.1,
      size = 4
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5)
    ) +
    labs(
      title = celltype,
      x = "DDIT4",
      y = "Neuroinflammation score"
    )
  
  ggsave(
    file.path(
      correlation_dir,
      paste0(celltype, "_DDIT4_correlation.pdf")
    ),
    plot = p,
    width = 7,
    height = 6
  )
}




### Figure3&FigureS3
##############################################
# BCR integration with B cell Seurat object
##############################################
library(dplyr)
library(Seurat)
# Load B cell Seurat object
load(file = './data/seurat_obj_B.Rdata')
# Read BCR contig annotation files
bcr_dir <- './data/VDJ'
file_name_BCR <- dir(bcr_dir, pattern = '*BCR*')
# Remove sample with no BCR detection
file_name_BCR <- file_name_BCR[file_name_BCR != '1218_BCR_filtered_contig_annotations.csv']
# Load all BCR files into a list
cont_list_BCR <- list()
for (i in seq_along(file_name_BCR)) {
  cont_list_BCR[[i]] <- read.csv(file.path(bcr_dir, file_name_BCR[i]))
}
# Extract sample names from file names
file_name_sample_BCR <- sapply(file_name_BCR, function(x) {
  parts <- strsplit(x, "_")[[1]]
  paste(parts[1:(length(parts) - 4)], collapse = '_')
})
names(cont_list_BCR) <- file_name_sample_BCR
# Process each BCR file: add barcode prefix, filter IGH chain, deduplicate
for (i in seq_along(file_name_sample_BCR)) {
  cont_list_BCR[[i]]$barcode <- paste0(file_name_sample_BCR[i], '_', cont_list_BCR[[i]]$barcode)
  cont_list_BCR[[i]] <- subset(cont_list_BCR[[i]], chain == 'IGH')
  cont_list_BCR[[i]] <- cont_list_BCR[[i]][!duplicated(cont_list_BCR[[i]]$barcode), ]
  rownames(cont_list_BCR[[i]]) <- cont_list_BCR[[i]]$barcode
}
# Merge all BCR data and add to Seurat metadata
cont_list_BCR_bind <- bind_rows(cont_list_BCR)
seurat_obj_B <- AddMetaData(seurat_obj_B, metadata = cont_list_BCR_bind)
# Save integrated object
save(seurat_obj_B, file = './data/seurat_obj_B_with_BCR.Rdata')

##############################################
# BCR clonotype relatedness analysis
# Related clones: identical VJ genes, identical CDR3 length, >=75% CDR3 nt match
##############################################
library(dplyr)
# Load B cell object with BCR metadata
load(file = './data/seurat_obj_B_with_BCR.Rdata')
# Extract BCR information
df <- data.frame(
  barcode = colnames(seurat_obj_B),
  j_gene = seurat_obj_B$j_gene,
  v_gene = seurat_obj_B$v_gene,
  cdr3_nt = seurat_obj_B$cdr3_nt,
  stringsAsFactors = FALSE
)
# Remove cells without CDR3 sequence
df <- df %>% filter(!is.na(cdr3_nt) & cdr3_nt != "")
df$cdr3_nt <- as.character(df$cdr3_nt)
df$cdr3_nt_length <- nchar(df$cdr3_nt)
# Group by V gene, J gene, and CDR3 length
df_grouped <- df %>% 
  group_by(j_gene, cdr3_nt_length, v_gene) %>% 
  group_split()
# Character-level similarity between two sequences of equal length
calculate_character_similarity <- function(seq1, seq2) {
  chars1 <- unlist(strsplit(seq1, ""))
  chars2 <- unlist(strsplit(seq2, ""))
  overlap <- sum(chars1 == chars2)
  similarity <- overlap / nchar(seq1)
  return(similarity)
}
# Find related pairs within each group (similarity > 75%)
process_group <- function(group) {
  group <- as.data.frame(group)
  if (nrow(group) < 2) return(NULL)
  
  similar_pairs <- data.frame(
    barcode1 = character(),
    barcode2 = character()
  )
  
  for (i in 1:(nrow(group) - 1)) {
    for (j in (i + 1):nrow(group)) {
      similarity <- calculate_character_similarity(group$cdr3_nt[i], group$cdr3_nt[j])
      if (similarity > 0.75) {
        similar_pairs <- rbind(similar_pairs, data.frame(
          barcode1 = group$barcode[i],
          barcode2 = group$barcode[j]
        ))
      }
    }
  }
  return(similar_pairs)
}
# Apply to all groups
results <- lapply(df_grouped, process_group)
# Combine results and make symmetric (both directions)
final_results <- do.call(rbind, results)
related_clones_df <- final_results %>% filter(barcode1 != barcode2)
related_clones_df_rev <- data.frame(
  barcode1 = related_clones_df$barcode2,
  barcode2 = related_clones_df$barcode1
)
related_clones_df <- rbind(related_clones_df, related_clones_df_rev)
# Save related clone pairs
save(related_clones_df, file = './data/related_clones_df_75pct.Rdata')

##############################################
# BCR clonal overlap heatmap data preparation
# Annotate related clone pairs with metadata
##############################################
library(Seurat)
library(dplyr)
# Load related clone pairs and B cell object with BCR
load(file = './data/related_clones_df_75pct.Rdata')
load(file = './data/seurat_obj_B_with_BCR.Rdata')
# Filter: keep PBMC only, exclude specific samples
seurat_obj_B$Patient_Time <- paste0(seurat_obj_B$Patient2, '_', seurat_obj_B$Time)
seurat_obj_B <- seurat_obj_B[, seurat_obj_B$Sample_source == 'PBMC' &
                               !(seurat_obj_B$Patient_Time %in% c("P2-R_reinfused_1M",
                                                                  "P2-R_reinfused_3M",
                                                                  "P2-R_36M"))]
# Clean time labels
seurat_obj_B$Time_baseline <- gsub("reinfused_", "reinfused", 
                                   as.character(seurat_obj_B$Time))
seurat_obj_B$Patient_Time_baseline <- paste0(seurat_obj_B$Patient, '_', 
                                             seurat_obj_B$Time_baseline)
# Add baseline-aware cell type label
seurat_obj_B$cellType_baseline <- seurat_obj_B$cellType_B_for_compare
seurat_obj_B$cellType_baseline[seurat_obj_B$Time == 'Baseline'] <- 'Baseline'
# Include self-pairs (same BCR barcode = overlap with itself)
all_BCR_barcode <- seurat_obj_B$sample_barcode[!is.na(seurat_obj_B$cdr3_nt)]
overlap_self <- data.frame(barcode1 = all_BCR_barcode, barcode2 = all_BCR_barcode)
related_clones_df_all <- rbind(overlap_self, related_clones_df)
# Extract metadata for annotation
meta_cols <- c('orig.ident', 'Patient', 'barcode', 'cellType_baseline', 
               'Time_baseline', 'Patient_Time_baseline', 'cellType_B_for_compare',
               'Relapse_Symptom_label', 'Symptom_label', 'Relapse_label')
meta_data <- seurat_obj_B@meta.data[, meta_cols]
# Annotate both barcodes in each clone pair
related_clones_df_plot <- merge(related_clones_df_all, meta_data, 
                                by.x = "barcode1", by.y = "barcode", all.x = TRUE)
related_clones_df_plot <- merge(related_clones_df_plot, meta_data, 
                                by.x = "barcode2", by.y = "barcode", all.x = TRUE, 
                                suffixes = c("_barcode1", "_barcode2"))
related_clones_df_plot <- na.omit(related_clones_df_plot)
# Save annotated clone pairs for downstream heatmap
save(related_clones_df_plot, file = './data/related_clones_annotated.Rdata')

##############################################
# Extract Bm/PB_PC cells overlapping with Baseline clones
# Identify post-treatment B cells sharing clones with Baseline
##############################################
# Load BCR clone relationships
load(file = './data/related_clones_df_75pct.Rdata')
load(file = './data/seurat_obj_B_with_BCR.Rdata')
# --- Unify time labels ---
seurat_obj_B$Time_baseline <- as.character(seurat_obj_B$Time)
seurat_obj_B$Time_baseline <- gsub('reinfused_1M', 'reinfused1M', seurat_obj_B$Time_baseline)
seurat_obj_B$Time_baseline <- gsub('reinfused_3M', 'reinfused3M', seurat_obj_B$Time_baseline)
seurat_obj_B$Patient_Time_baseline <- paste0(seurat_obj_B$Patient, '_',
                                             seurat_obj_B$Time_baseline)
# Mark Baseline cells separately in cell type annotation
seurat_obj_B$cellType_B_for_compare_baseline_n <- seurat_obj_B$cellType_B_for_compare
seurat_obj_B$cellType_B_for_compare_baseline_n[seurat_obj_B$Time == 'Baseline'] <- 'Baseline'
# --- Extract metadata for Bm/PB_PC/Baseline cells ---
meta_B <- seurat_obj_B@meta.data[, c('Patient', 'barcode',
                                     'cellType_B_for_compare_baseline_n',
                                     'Time_baseline', 'Patient_Time_baseline')]
# Filter for Bm, PB_PC, and Baseline cells
meta_B_use <- subset(meta_B, cellType_B_for_compare_baseline_n %in%
                       c('Bm', 'PB_PC', 'Baseline'))
meta_B_use <- na.omit(meta_B_use)
meta_B_use <- arrange(meta_B_use, Patient)
# --- Merge clone pairs with metadata (twice) ---
related_clones_plot <- merge(related_clones_df, meta_B_use,
                             by.x = "barcode1", by.y = "barcode", all.x = TRUE)
related_clones_plot <- merge(related_clones_plot, meta_B_use,
                             by.x = "barcode2", by.y = "barcode", all.x = TRUE,
                             suffixes = c("_barcode1", "_barcode2"))
related_clones_plot <- na.omit(related_clones_plot)
# Create comparison label
related_clones_plot$split_bind <- paste0(related_clones_plot$Patient_Time_baseline_barcode1,
                                         '/', related_clones_plot$Patient_Time_baseline_barcode2)
# --- Filter for intra-patient, post-treatment vs Baseline pairs ---
# Keep only same-patient pairs
related_clones_plot <- subset(related_clones_plot,
                              Patient_barcode1 == Patient_barcode2)
# barcode1: non-Baseline timepoint (Bm/PB_PC)
# barcode2: Baseline timepoint
related_clones_plot <- subset(related_clones_plot,
                              Time_baseline_barcode1 != 'Baseline' &
                                Time_baseline_barcode2 == 'Baseline')
# --- Save filtered clone pairs ---
save(related_clones_plot,
     file = './data/barcode_overlap_with_baseline.Rdata')

##############################################
# Trajectory inference for B cells using Monocle3
# Analyze developmental trajectory of PB B cells (exclude selected P2-R timepoints)
# Visualize pseudotime distribution across B cell subsets
##############################################
library(monocle3)
library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)
library(ggridges)
# ======== Load B cell subset and filter samples ========

load('./data/seurat_obj_B_with_BCR.Rdata')
# seurat_obj_B contains B cell subsets with BCR annotation
# Create combined sample identifier
seurat_obj_B$Patient_Time <- paste0(seurat_obj_B$Patient2, '_', seurat_obj_B$Time)
# Filter: keep PBMC only, exclude specific samples
seurat_obj_B_filtered <- seurat_obj_B[, seurat_obj_B$Sample_source == 'PBMC' &
                                        !(seurat_obj_B$Patient_Time %in% c("P2-R_reinfused_1M",
                                                                           "P2-R_reinfused_3M",
                                                                           "P2-R_36M"))]
# ======== Convert Seurat object to Monocle3 CDS format ========
# Extract count matrix and metadata
counts_matrix <- GetAssayData(seurat_obj_B_filtered, assay = 'RNA', slot = 'counts')
cell_metadata <- seurat_obj_B_filtered@meta.data
# Create gene annotation dataframe
gene_annotation <- data.frame(
  gene_short_name = rownames(counts_matrix),
  row.names = rownames(counts_matrix)
)
# Create CDS object
cds_B <- new_cell_data_set(
  counts_matrix,
  cell_metadata = cell_metadata,
  gene_metadata = gene_annotation
)
# ======== Preprocessing: normalization and dimensionality reduction ========
cds_B <- preprocess_cds(cds_B, num_dim = 50)
# Import UMAP coordinates from Seurat (maintain consistency)
umap_coords <- Embeddings(seurat_obj_B_filtered, reduction = "umap")
cds_B@int_colData$reducedDims$UMAP <- umap_coords
# Verify UMAP embedding
plot_cells(cds_B, color_cells_by = "label", cell_size = 0.8)
# ======== Cluster cells (partition for trajectory inference) ========
cds_B <- cluster_cells(cds_B)
plot_cells(cds_B, color_cells_by = 'partition')
# ======== Learn trajectory graph ========
set.seed(123)
cds_B <- learn_graph(
  cds_B, 
  use_partition = FALSE,
  learn_graph_control = list(
    euclidean_distance_ratio = 5,
    geodesic_distance_ratio = 0.8
  )
)
# Visualize learned trajectory
plot_cells(
  cds_B, 
  color_cells_by = "label",
  label_groups_by_cluster = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE
)
# ======== Order cells by pseudotime ========
# Manually select root cells (starting point) via interactive UI
cds_B <- order_cells(cds_B)
# ======== Visualize pseudotime and cell types ========
# Define B cell subset colors
b_cell_colors <- c(
  'Naive B' = '#f6e4a1',
  'Switched memory B' = '#ffbea5',
  'Non-switched memory B' = '#f88b5e',
  'Plasma cells' = '#b05c3a',
  'Plasmablasts' = '#e17070'
)
# Plot pseudotime
p_pseudotime <- plot_cells(
  cds_B,
  color_cells_by = "pseudotime",
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  show_trajectory_graph = FALSE,
  cell_size = 0.1
) +
  theme(
    axis.line = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank()
  )
# Plot cell type labels
p_cell_type <- plot_cells(
  cds_B,
  color_cells_by = "label",
  label_groups_by_cluster = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  label_roots = FALSE,
  group_label_size = 0,
  cell_size = 0.1
) +
  scale_color_manual(values = b_cell_colors) +
  theme(
    axis.line = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank()
  )
# Combine plots
p_combined <- p_pseudotime + p_cell_type
ggsave('./figures/B_cell_monocle3_trajectory.pdf',
       plot = p_combined, width = 8, height = 3.5)
# ======== Extract pseudotime data for density ridge plot ========
# Extract cell metadata with pseudotime
plotdf <- colData(cds_B) %>%
  as.data.frame() %>%
  mutate(Pseudotime = pseudotime(cds_B)) %>%
  arrange(Pseudotime)
# Reorder B cell subsets by differentiation hierarchy
plotdf$label <- factor(
  plotdf$label,
  levels = c(
    'Naive B',
    'Non-switched memory B',
    'Switched memory B',
    'Plasmablasts',
    'Plasma cells'
  )
)
# ======== Density ridge plot: pseudotime distribution across B subsets ========
p_ridge <- ggplot(plotdf, aes(x = Pseudotime, y = label, fill = label)) +
  geom_density_ridges(scale = 3.8, alpha = 0.7) +
  scale_y_discrete("") +
  scale_fill_manual(values = b_cell_colors) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    legend.position = "none"
  ) +
  guides(fill = guide_legend(reverse = TRUE))
ggsave('./figures/B_cell_pseudotime_density_ridges.pdf',
       plot = p_ridge, width = 6, height = 3)
# ======== Side-by-side comparison: pseudotime vs cell type ========
p_pseudotime_umap <- plot_cells(
  cds_B,
  color_cells_by = "pseudotime",
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  show_trajectory_graph = FALSE,
  cell_size = 0.1
) +
  theme(
    axis.line = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank()
  )
p_celltype_umap <- DimPlot(
  seurat_obj_B_filtered,
  group.by = "label",
  cols = b_cell_colors,
  pt.size = 0.1
) +
  theme(
    axis.line = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank()
  )
p_comparison <- p_pseudotime_umap + p_celltype_umap
ggsave('./figures/B_cell_pseudotime_vs_celltype_UMAP.pdf',
       plot = p_comparison, width = 10, height = 4)
# --- Save Monocle3 CDS object and pseudotime data ---
# save(cds_B, plotdf, file = './data/monocle3_B_cell_results.Rdata')

##############################################
# BCR clonotype expansion analysis across B cell subsets
# Compare clonotype size distribution (singleton/doublet/expanded) in:
# - Naive B (Bn), Memory B (Bm), Plasmablasts+Plasma cells (PB_PC), and combined Bm_PB_PC
# Stratified by patient, timepoint, and relapse/symptom status
##############################################

library(ggplot2)
library(dplyr)
library(patchwork)
library(Seurat)

# ======== Load B cell data with BCR annotation ========
load('./data/seurat_obj_B_with_BCR.Rdata')
# seurat_obj_B contains B cells with BCR clonotype and clinical annotation

# Extract metadata for clonotype expansion analysis
clone_metadata <- seurat_obj_B@meta.data[,
                                         c('raw_clonotype_id', 'Patient_Time', 'Patient', 'Time',
                                           'Relapse_Symptom_label', 'Relapse_label', 'Symptom_Baseline_label',
                                           'cellType_B_for_compare')
]

# Define color palette for clonotype size categories
clonotype_colors <- c(
  "0" = 'lightgrey',  # Placeholder for missing data
  "1" = "#2f83c3",    # Singleton (unexpanded)
  "2" = "#e35717",    # Doublet
  ">=3" = "#f3a811"   # Expanded clonotype
)

# Create output directory
dir.create('./figures/BCR_clonotype_expansion/', recursive = TRUE, showWarnings = FALSE)

# ======== Analysis loop for individual B cell subsets ========
for (cell_type in c('Bn', 'Bm', 'PB_PC')) {
  
  n <- 0
  clonotype_summary <- data.frame()
  
  # -------- Calculate clonotype size distribution per sample --------
  for (sample_id in unique(clone_metadata$Patient_Time)) {
    
    sample_data <- clone_metadata %>%
      filter(
        Patient_Time == sample_id,
        cellType_B_for_compare == cell_type
      )
    
    if (nrow(sample_data) == 0) next
    
    # Count clonotype frequencies
    clonotype_counts <- sample_data %>%
      group_by(raw_clonotype_id) %>%
      summarise(count = n(), .groups = 'drop') %>%
      mutate(
        category = case_when(
          count == 1 ~ "1",
          count == 2 ~ "2",
          count >= 3 ~ ">=3"
        )
      ) %>%
      group_by(category) %>%
      summarise(total_counts = sum(count), .groups = 'drop')
    
    colnames(clonotype_counts) <- c('Clonetypes', 'Counts')
    clonotype_counts$percent <- clonotype_counts$Counts / sum(clonotype_counts$Counts)
    
    # Add sample metadata
    clonotype_counts$Patient_Time <- sample_id
    clonotype_counts$Patient <- unique(sample_data$Patient)
    clonotype_counts$Time <- unique(sample_data$Time)
    clonotype_counts$Relapse_Symptom_label <- unique(sample_data$Relapse_Symptom_label)
    clonotype_counts$Relapse_label <- unique(sample_data$Relapse_label)
    clonotype_counts$Symptom_Baseline_label <- unique(sample_data$Symptom_Baseline_label)
    
    n <- n + 1
    if (n == 1) {
      clonotype_summary <- clonotype_counts
    } else {
      clonotype_summary <- rbind(clonotype_summary, clonotype_counts)
    }
  }
  
  clonotype_summary <- na.omit(clonotype_summary)
  clonotype_summary$Counts <- as.numeric(clonotype_summary$Counts)
  clonotype_summary$percent <- as.numeric(clonotype_summary$percent)
  
  # -------- Filter and reorder samples --------
  clonotype_summary <- clonotype_summary %>%
    filter(!(Time %in% c('reinfused_1M', 'reinfused_3M')))
  
  clonotype_summary$Time <- factor(
    clonotype_summary$Time,
    levels = c('Baseline', '6M', '12M', '18M', '24M', '30M', '36M')
  )
  clonotype_summary$Symptom_Baseline_label <- factor(
    clonotype_summary$Symptom_Baseline_label,
    levels = c('Baseline', 'Remission', 'Relapse')
  )
  
  # Order Patient_Time by patient and timepoint
  patient_time_levels <- clonotype_summary %>%
    arrange(Patient, Time) %>%
    pull(Patient_Time) %>%
    unique()
  clonotype_summary$Patient_Time <- factor(clonotype_summary$Patient_Time, levels = patient_time_levels)
  
  # ======== Plot 1: Stratified by patient and symptom status ========
  clonotype_summary$Patient_Relapse_Symptom_label <- paste0(
    clonotype_summary$Patient, '_', clonotype_summary$Relapse_Symptom_label
  )
  
  # Aggregate across timepoints within same symptom phase
  aggregated_patient <- clonotype_summary %>%
    group_by(Patient_Relapse_Symptom_label, Clonetypes) %>%
    summarise(
      Counts = sum(Counts, na.rm = TRUE),
      percent = mean(percent, na.rm = TRUE),
      across(c(Patient, Relapse_Symptom_label, Relapse_label, Symptom_Baseline_label), first),
      .groups = 'drop'
    ) %>%
    group_by(Patient_Relapse_Symptom_label) %>%
    mutate(
      Total_Counts = sum(Counts),
      percent = Counts / Total_Counts * 100
    ) %>%
    ungroup()
  
  # Generate per-patient plots
  plot_list <- list()
  for (i in seq_along(levels(aggregated_patient$Patient))) {
    patient_id <- levels(aggregated_patient$Patient)[i]
    patient_data <- aggregated_patient %>% filter(Patient == patient_id)
    patient_data$Clonetypes <- factor(patient_data$Clonetypes, levels = c('0', '1', '2', '>=3'))
    patient_data$percent[is.na(patient_data$percent)] <- 100
    
    # Show y-axis only for first patient in each group (Relapse/Non-relapse)
    if (i %in% c(1, 5)) {
      p <- ggplot(patient_data, aes(x = Symptom_Baseline_label, y = percent, fill = Clonetypes)) +
        geom_bar(stat = "identity", position = "stack") +
        labs(x = NULL, y = "% Clonetypes", fill = "Clonetypes", title = patient_id) +
        scale_fill_manual(values = clonotype_colors) +
        theme_minimal() +
        theme(
          axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
          panel.grid = element_blank(),
          axis.line = element_line(color = "black"),
          axis.ticks = element_line(color = "black"),
          plot.title = element_text(hjust = 0.5, size = 14),
          legend.position = "none"
        )
    } else {
      p <- ggplot(patient_data, aes(x = Symptom_Baseline_label, y = percent, fill = Clonetypes)) +
        geom_bar(stat = "identity", position = "stack") +
        labs(x = NULL, y = NULL, title = patient_id) +
        scale_fill_manual(values = clonotype_colors) +
        theme_minimal() +
        theme(
          axis.text.y = element_blank(),
          axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
          panel.grid = element_blank(),
          axis.line.x = element_line(color = "black"),
          axis.ticks.x = element_line(color = "black"),
          plot.title = element_text(hjust = 0.5, size = 14),
          legend.position = "none"
        )
    }
    plot_list[[i]] <- p
  }
  
  # Save combined plots
  ggsave(
    paste0('./figures/BCR_clonotype_expansion/clonotype_expansion_Relapse_by_patient_', cell_type, '.pdf'),
    plot = wrap_plots(plot_list[1:4], ncol = 4), width = 6, height = 3
  )
  ggsave(
    paste0('./figures/BCR_clonotype_expansion/clonotype_expansion_Non_Relapse_by_patient_', cell_type, '.pdf'),
    plot = wrap_plots(plot_list[5:9], ncol = 5), width = 6, height = 3
  )
  
  # ======== Plot 2: Aggregated by relapse status ========
  aggregated_group <- clonotype_summary %>%
    group_by(Relapse_Symptom_label, Clonetypes) %>%
    summarise(
      Counts = sum(Counts, na.rm = TRUE),
      percent = mean(percent, na.rm = TRUE),
      across(c(Relapse_label, Symptom_Baseline_label), first),
      .groups = 'drop'
    ) %>%
    group_by(Relapse_Symptom_label) %>%
    mutate(
      Total_Counts = sum(Counts),
      percent = Counts / Total_Counts * 100
    ) %>%
    ungroup()
  
  # Plot for Relapse group
  relapse_data <- aggregated_group %>% filter(Relapse_label == 'Relapse_Group')
  relapse_data$Clonetypes <- factor(relapse_data$Clonetypes, levels = c('0', '1', '2', '>=3'))
  relapse_data$percent[is.na(relapse_data$percent)] <- 100
  
  p_relapse <- ggplot(relapse_data, aes(x = Symptom_Baseline_label, y = percent, fill = Clonetypes)) +
    geom_bar(stat = "identity", position = "stack") +
    labs(x = NULL, y = "% Clonetypes", title = 'Relapse') +
    scale_fill_manual(values = clonotype_colors) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
      panel.grid = element_blank(),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      plot.title = element_text(hjust = 0.5, size = 10),
      legend.position = "none"
    )
  
  ggsave(
    paste0('./figures/BCR_clonotype_expansion/clonotype_expansion_Relapse_by_symptom_', cell_type, '.pdf'),
    plot = p_relapse, width = 1.8, height = 3
  )
  
  # Plot for Non-relapse group
  non_relapse_data <- aggregated_group %>% filter(Relapse_label == 'Non_Relapse_Group')
  non_relapse_data$Clonetypes <- factor(non_relapse_data$Clonetypes, levels = c('0', '1', '2', '>=3'))
  non_relapse_data$percent[is.na(non_relapse_data$percent)] <- 100
  
  p_non_relapse <- ggplot(non_relapse_data, aes(x = Symptom_Baseline_label, y = percent, fill = Clonetypes)) +
    geom_bar(stat = "identity", position = "stack") +
    labs(x = NULL, y = "% Clonetypes", title = 'Non_Relapse') +
    scale_fill_manual(values = clonotype_colors) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
      panel.grid = element_blank(),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      plot.title = element_text(hjust = 0.5, size = 10),
      legend.position = "none"
    )
  
  ggsave(
    paste0('./figures/BCR_clonotype_expansion/clonotype_expansion_Non_Relapse_by_symptom_', cell_type, '.pdf'),
    plot = p_non_relapse, width = 1.4, height = 3
  )
}

# ======== Analysis for combined Bm + PB_PC subset ========
cell_type <- 'Bm_PB_PC'

n <- 0
clonotype_summary <- data.frame()

for (sample_id in unique(clone_metadata$Patient_Time)) {
  
  sample_data <- clone_metadata %>%
    filter(
      Patient_Time == sample_id,
      cellType_B_for_compare %in% c('Bm', 'PB_PC')
    )
  
  if (nrow(sample_data) == 0) next
  
  clonotype_counts <- sample_data %>%
    group_by(raw_clonotype_id) %>%
    summarise(count = n(), .groups = 'drop') %>%
    mutate(
      category = case_when(
        count == 1 ~ "1",
        count == 2 ~ "2",
        count >= 3 ~ ">=3"
      )
    ) %>%
    group_by(category) %>%
    summarise(total_counts = sum(count), .groups = 'drop')
  
  colnames(clonotype_counts) <- c('Clonetypes', 'Counts')
  clonotype_counts$percent <- clonotype_counts$Counts / sum(clonotype_counts$Counts)
  
  clonotype_counts$Patient_Time <- sample_id
  clonotype_counts$Patient <- unique(sample_data$Patient)
  clonotype_counts$Time <- unique(sample_data$Time)
  clonotype_counts$Relapse_Symptom_label <- unique(sample_data$Relapse_Symptom_label)
  clonotype_counts$Relapse_label <- unique(sample_data$Relapse_label)
  clonotype_counts$Symptom_Baseline_label <- unique(sample_data$Symptom_Baseline_label)
  
  n <- n + 1
  if (n == 1) {
    clonotype_summary <- clonotype_counts
  } else {
    clonotype_summary <- rbind(clonotype_summary, clonotype_counts)
  }
}

# Apply same processing and plotting as above
if (nrow(clonotype_summary) == 81) {
  clonotype_summary[81, ] <- c(
    "0", 0, 1, 'P5-NR_6M', 'P5-NR', '6M',
    'Non_Relapse_Group___Remission', 'Non_Relapse_Group', 'Remission'
  )
}

clonotype_summary <- na.omit(clonotype_summary)
clonotype_summary$Counts <- as.numeric(clonotype_summary$Counts)
clonotype_summary$percent <- as.numeric(clonotype_summary$percent)

clonotype_summary <- clonotype_summary %>%
  filter(!(Time %in% c('reinfused_1M', 'reinfused_3M')))

clonotype_summary$Time <- factor(
  clonotype_summary$Time,
  levels = c('Baseline', '6M', '12M', '18M', '24M', '30M', '36M')
)
clonotype_summary$Symptom_Baseline_label <- factor(
  clonotype_summary$Symptom_Baseline_label,
  levels = c('Baseline', 'Remission', 'Relapse')
)

patient_time_levels <- clonotype_summary %>%
  arrange(Patient, Time) %>%
  pull(Patient_Time) %>%
  unique()
clonotype_summary$Patient_Time <- factor(clonotype_summary$Patient_Time, levels = patient_time_levels)

clonotype_summary$Patient_Relapse_Symptom_label <- paste0(
  clonotype_summary$Patient, '_', clonotype_summary$Relapse_Symptom_label
)

# Aggregate and plot (same logic as above)
aggregated_patient <- clonotype_summary %>%
  group_by(Patient_Relapse_Symptom_label, Clonetypes) %>%
  summarise(
    Counts = sum(Counts, na.rm = TRUE),
    percent = mean(percent, na.rm = TRUE),
    across(c(Patient, Relapse_Symptom_label, Relapse_label, Symptom_Baseline_label), first),
    .groups = 'drop'
  ) %>%
  group_by(Patient_Relapse_Symptom_label) %>%
  mutate(
    Total_Counts = sum(Counts),
    percent = Counts / Total_Counts * 100
  ) %>%
  ungroup()

plot_list <- list()
for (i in seq_along(levels(aggregated_patient$Patient))) {
  patient_id <- levels(aggregated_patient$Patient)[i]
  patient_data <- aggregated_patient %>% filter(Patient == patient_id)
  patient_data$Clonetypes <- factor(patient_data$Clonetypes, levels = c('0', '1', '2', '>=3'))
  patient_data$percent[is.na(patient_data$percent)] <- 100
  
  if (i %in% c(1, 5)) {
    p <- ggplot(patient_data, aes(x = Symptom_Baseline_label, y = percent, fill = Clonetypes)) +
      geom_bar(stat = "identity", position = "stack") +
      labs(x = NULL, y = "% Clonetypes", title = patient_id) +
      scale_fill_manual(values = clonotype_colors) +
      theme_minimal() +
      theme(
        axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
        panel.grid = element_blank(),
        axis.line = element_line(color = "black"),
        axis.ticks = element_line(color = "black"),
        plot.title = element_text(hjust = 0.5, size = 14),
        legend.position = "none"
      )
  } else {
    p <- ggplot(patient_data, aes(x = Symptom_Baseline_label, y = percent, fill = Clonetypes)) +
      geom_bar(stat = "identity", position = "stack") +
      labs(x = NULL, y = NULL, title = patient_id) +
      scale_fill_manual(values = clonotype_colors) +
      theme_minimal() +
      theme(
        axis.text.y = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
        panel.grid = element_blank(),
        axis.line.x = element_line(color = "black"),
        axis.ticks.x = element_line(color = "black"),
        plot.title = element_text(hjust = 0.5, size = 14),
        legend.position = "none"
      )
  }
  plot_list[[i]] <- p
}

ggsave(
  paste0('./figures/BCR_clonotype_expansion/clonotype_expansion_Relapse_by_patient_', cell_type, '.pdf'),
  plot = wrap_plots(plot_list[1:4], ncol = 4), width = 6, height = 3
)
ggsave(
  paste0('./figures/BCR_clonotype_expansion/clonotype_expansion_Non_Relapse_by_patient_', cell_type, '.pdf'),
  plot = wrap_plots(plot_list[5:9], ncol = 5), width = 6, height = 3
)

aggregated_group <- clonotype_summary %>%
  group_by(Relapse_Symptom_label, Clonetypes) %>%
  summarise(
    Counts = sum(Counts, na.rm = TRUE),
    percent = mean(percent, na.rm = TRUE),
    across(c(Relapse_label, Symptom_Baseline_label), first),
    .groups = 'drop'
  ) %>%
  group_by(Relapse_Symptom_label) %>%
  mutate(
    Total_Counts = sum(Counts),
    percent = Counts / Total_Counts * 100
  ) %>%
  ungroup()

relapse_data <- aggregated_group %>% filter(Relapse_label == 'Relapse_Group')
relapse_data$Clonetypes <- factor(relapse_data$Clonetypes, levels = c('0', '1', '2', '>=3'))
relapse_data$percent[is.na(relapse_data$percent)] <- 100

p_relapse <- ggplot(relapse_data, aes(x = Symptom_Baseline_label, y = percent, fill = Clonetypes)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(x = NULL, y = "% Clonetypes", title = 'Relapse') +
  scale_fill_manual(values = clonotype_colors) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    plot.title = element_text(hjust = 0.5, size = 10),
    legend.position = "none"
  )

ggsave(
  paste0('./figures/BCR_clonotype_expansion/clonotype_expansion_Relapse_by_symptom_', cell_type, '.pdf'),
  plot = p_relapse, width = 1.8, height = 3
)

non_relapse_data <- aggregated_group %>% filter(Relapse_label == 'Non_Relapse_Group')
non_relapse_data$Clonetypes <- factor(non_relapse_data$Clonetypes, levels = c('0', '1', '2', '>=3'))
non_relapse_data$percent[is.na(non_relapse_data$percent)] <- 100

p_non_relapse <- ggplot(non_relapse_data, aes(x = Symptom_Baseline_label, y = percent, fill = Clonetypes)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(x = NULL, y = "% Clonetypes", title = 'Non_Relapse') +
  scale_fill_manual(values = clonotype_colors) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    plot.title = element_text(hjust = 0.5, size = 10),
    legend.position = "none"
  )

ggsave(
  paste0('./figures/BCR_clonotype_expansion/clonotype_expansion_Non_Relapse_by_symptom_', cell_type, '.pdf'),
  plot = p_non_relapse, width = 1.4, height = 3
)

##############################################
# BCR clonotype composition visualization using circular plots
# Inner ring: clonotype diversity, Outer ring: IGH isotype distribution
# Generate plots for each patient at different timepoints
##############################################
library(ggplot2)
library(ggforce)
library(dplyr)
library(forcats)
library(Seurat)
# ======== Load B cell data with BCR annotation ========
load('./data/seurat_obj_B_with_BCR.Rdata')
# seurat_obj_B contains B cells with BCR clonotype information
# Create combined sample identifier
seurat_obj_B$Patient_Time <- paste0(seurat_obj_B$Patient2, '_', seurat_obj_B$Time)
# Filter: keep PBMC only, exclude specific samples
seurat_obj_B <- seurat_obj_B[, seurat_obj_B$Sample_source == 'PBMC' &
                               !(seurat_obj_B$Patient_Time %in% c("P2-R_reinfused_1M",
                                                                  "P2-R_reinfused_3M",
                                                                  "P2-R_36M"))]
# Remove cells without BCR annotation
seurat_obj_B <- seurat_obj_B[, !is.na(seurat_obj_B$raw_clonotype_id)]
# Reorder patient factor levels
seurat_obj_B$Patient2 <- factor(
  seurat_obj_B$Patient2,
  levels = c('P1-NR', 'P2-NR', 'P3-NR', 'P4-NR', 'P5-NR',
             'P1-R', 'P2-R', 'P3-R', 'P4-R')
)
# Simplify timepoint labels (months to years)
seurat_obj_B$Time2 <- as.character(seurat_obj_B$Time)
time_rename <- c('12M' = '1Y', '18M' = '1.5Y', '24M' = '2Y', '30M' = '2.5Y', '36M' = '3Y')
seurat_obj_B$Time2[seurat_obj_B$Time2 %in% names(time_rename)] <- 
  time_rename[seurat_obj_B$Time2[seurat_obj_B$Time2 %in% names(time_rename)]]
# Create combined identifier
seurat_obj_B$Patient2_Time2 <- paste0(
  seurat_obj_B$Patient2, '_', seurat_obj_B$Time2
)
# ======== Classify IGH isotype (merge subtypes) ========
# Remove cells with empty or light chain only annotation
seurat_obj_B <- seurat_obj_B[,
                             !(seurat_obj_B$c_gene %in% c("", 'IGLC1'))
]
# Merge IGG and IGA subtypes
seurat_obj_B$IGH_type <- seurat_obj_B$c_gene
seurat_obj_B$IGH_type[seurat_obj_B$IGH_type %in% 
                        c("IGHG3", "IGHG1", "IGHG2", "IGHG4")] <- "IGHG"
seurat_obj_B$IGH_type[seurat_obj_B$IGH_type %in% 
                        c("IGHA1", "IGHA2")] <- "IGHA"
# Extract metadata for plotting
clone_metadata <- seurat_obj_B@meta.data[,
                                         c('Patient2', 'Patient2_Time2', 'IGH_type', 'raw_clonotype_id')
]
clone_metadata <- clone_metadata %>% filter(raw_clonotype_id != '')
# ======== Generate circular plots for all samples ========
# Define color palettes
clonotype_colors <- c("#92aab7", "#e6daa2", "#96ba7e", "#546b7e", 
                      "#da9ca7", "#9686ae", "#9d9d8e", "#ab6866")
igh_colors <- c("IGHG" = "#d58677", "IGHA" = "#fdf7d7", 
                "IGHM" = "#d9e9e6", "IGHD" = "#c8b5c0")
# Create output directory if not exists
dir.create('./figures/BCR_clonotype_circle/', recursive = TRUE, showWarnings = FALSE)
# Loop through each patient and timepoint
for (patient_id in unique(clone_metadata$Patient2)) {
  
  patient_data <- clone_metadata %>% filter(Patient2 == patient_id)
  
  for (sample_id in unique(patient_data$Patient2_Time2)) {
    
    sample_data <- patient_data %>% filter(Patient2_Time2 == sample_id)
    sample_data$IGH_type <- factor(sample_data$IGH_type, 
                                   levels = c('IGHG', 'IGHA', 'IGHM', 'IGHD'))
    
    # -------- Aggregate clonotype counts --------
    # Merge singleton clonotypes into "Monoclonal"
    data_agg <- sample_data %>%
      group_by(IGH_type, raw_clonotype_id) %>%
      summarise(count = n(), .groups = "drop") %>%
      mutate(raw_clonotype_id = ifelse(count == 1, "Monoclonal", raw_clonotype_id)) %>%
      group_by(IGH_type, raw_clonotype_id) %>%
      summarise(count = sum(count), .groups = "drop")
    
    # Reorder clonotypes (Monoclonal last)
    data_agg$raw_clonotype_id <- fct_relevel(
      data_agg$raw_clonotype_id, "Monoclonal", after = Inf
    )
    
    # Sort by count for consistent ordering
    data_plot <- data_agg %>% arrange(count, IGH_type)
    
    # -------- Calculate arc positions for inner ring (clonotype) --------
    inner_ring <- data_plot %>%
      group_by(raw_clonotype_id) %>%
      summarize(count = sum(count)) %>%
      mutate(
        ymax = cumsum(count),
        ymin = lag(ymax, default = 0)
      )
    
    # -------- Calculate arc positions for outer ring (IGH isotype) --------
    outer_ring <- data_plot %>%
      group_by(raw_clonotype_id, IGH_type) %>%
      summarize(count = sum(count), .groups = "drop") %>%
      mutate(
        ymax = cumsum(count),
        ymin = lag(ymax, default = 0)
      )
    
    # -------- Assign colors --------
    # Clonotype colors (grey for Monoclonal)
    n_clonotypes <- length(unique(inner_ring$raw_clonotype_id))
    clonotype_palette <- rep(clonotype_colors, length.out = n_clonotypes)
    mono_idx <- which(inner_ring$raw_clonotype_id == 'Monoclonal')
    if (length(mono_idx) > 0) clonotype_palette[mono_idx] <- 'grey90'
    
    # IGH colors (subset based on available isotypes)
    igh_palette <- igh_colors[names(igh_colors) %in% unique(outer_ring$IGH_type)]
    
    # -------- Create circular plot --------
    p_circle <- ggplot() +
      # Inner ring: clonotype diversity
      geom_arc_bar(
        aes(x0 = 0, y0 = 0, r0 = 0.9, r = 1.6, 
            start = 2*pi*(ymin/sum(inner_ring$count)), 
            end = 2*pi*(ymax/sum(inner_ring$count)),
            fill = raw_clonotype_id),
        data = inner_ring, color = NA
      ) +
      # Outer ring: IGH isotype
      geom_arc_bar(
        aes(x0 = 0, y0 = 0, r0 = 1.6, r = 2,
            start = 2*pi*(ymin/sum(outer_ring$count)),
            end = 2*pi*(ymax/sum(outer_ring$count)),
            fill = IGH_type),
        data = outer_ring, color = NA
      ) +
      # Center: total cell count
      geom_text(aes(x = 0, y = 0, label = sum(data_agg$count)), size = 8) +
      coord_equal() +
      scale_fill_manual(values = c(clonotype_palette, igh_palette)) +
      labs(title = sample_id) +
      theme_void() +
      theme(
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, size = 22)
      )
    
    # Save individual plot
    ggsave(
      paste0('./figures/BCR_clonotype_circle/', sample_id, '.pdf'),
      plot = p_circle, width = 3, height = 3.2
    )
  }
}

##############################################
# BCR somatic hypermutation (SHM) analysis
# VDJ & CDR3 mutation frequency and R/S ratio heatmaps
##############################################
library(ggplot2)
library(dplyr)
library(Seurat)
library(patchwork)
library(tidyr)
# --- Load data and integrate BCR mutation frequency ---
load(file = './data/seurat_obj_B_with_BCR.Rdata')
# Read BCR mutation frequency files
bcr_dirs <- dir('./data/VDJ', pattern = '*BCR')
bcr_dirs <- bcr_dirs[bcr_dirs != '1218_BCR']
cont_list_BCR <- list()
for (i in seq_along(bcr_dirs)) {
  cont_list_BCR[[i]] <- read.csv(file.path('./data/VDJ', bcr_dirs[i], 
                                           'filtered_contig_annotations_mutFre.csv'))
}
# Extract sample names
file_name_sample_BCR <- sapply(bcr_dirs, function(x) {
  parts <- strsplit(x, "_")[[1]]
  paste(parts[1:(length(parts) - 1)], collapse = '_')
})
names(cont_list_BCR) <- file_name_sample_BCR
# Process: add barcode prefix, filter IGH, deduplicate
for (i in seq_along(file_name_sample_BCR)) {
  cont_list_BCR[[i]]$barcode <- paste0(file_name_sample_BCR[i], '_', cont_list_BCR[[i]]$barcode)
  cont_list_BCR[[i]] <- subset(cont_list_BCR[[i]], chain == 'IGH')
  cont_list_BCR[[i]] <- cont_list_BCR[[i]][!duplicated(cont_list_BCR[[i]]$barcode), ]
  rownames(cont_list_BCR[[i]]) <- cont_list_BCR[[i]]$barcode
}
cont_list_BCR_bind <- bind_rows(cont_list_BCR)
# Add mutation metadata to Seurat object
seurat_obj_B <- AddMetaData(seurat_obj_B, metadata = cont_list_BCR_bind)
# Create clinical group labels
seurat_obj_B$Symptom_baseline <- as.character(seurat_obj_B$Symptom)
seurat_obj_B$Symptom_baseline[seurat_obj_B$Time == 'Baseline'] <- 'Baseline'
seurat_obj_B$Symptom_Relapse_baseline <- seurat_obj_B$Symptom_baseline
seurat_obj_B$Symptom_Relapse_baseline[seurat_obj_B$Relapse == 'yes' & 
                                        seurat_obj_B$Symptom_baseline == 'yes'] <- 'Relapse_Symptom'
seurat_obj_B$Symptom_Relapse_baseline[seurat_obj_B$Relapse == 'yes' & 
                                        seurat_obj_B$Symptom_baseline == 'no'] <- 'Relapse_Remission'
seurat_obj_B$Symptom_Relapse_baseline[seurat_obj_B$Relapse == 'no' & 
                                        seurat_obj_B$Symptom_baseline == 'no'] <- 'no_Relapse'
seurat_obj_B$Symptom_Relapse_baseline <- factor(seurat_obj_B$Symptom_Relapse_baseline, 
                                                levels = c('no_Relapse', 'Relapse_Remission', 
                                                           'Relapse_Symptom', 'Baseline'))
save(seurat_obj_B, file = './data/seurat_obj_B_with_BCR_mutation.Rdata')



##############################################
# BCR somatic hypermutation (SHM) frequency boxplots
# Compare VDJ/CDR3 mutation frequency across groups
##############################################
library(ggplot2)
library(dplyr)
library(Seurat)
library(patchwork)
library(tidyr)
library(ggpubr)
# Load B cell object with BCR mutation data
load(file = './data/seurat_obj_B_with_BCR_mutation.Rdata')
seurat_obj_B$Patient_Time <- paste0(seurat_obj_B$Patient2, '_', seurat_obj_B$Time)
# Filter: keep PBMC only, exclude specific samples
seurat_obj_B <- seurat_obj_B[, seurat_obj_B$Sample_source == 'PBMC' &
                               !(seurat_obj_B$Patient_Time %in% c("P2-R_reinfused_1M",
                                                                  "P2-R_reinfused_3M",
                                                                  "P2-R_36M"))]
# Extract mutation metadata
mutation_use <- seurat_obj_B@meta.data[, c('barcode', 'Patient', 'cellType_B_for_compare',
                                           'VDJ_mutFre', 'cdr3_mutFre', 'Symptom_baseline',
                                           'Time', 'VDJ_R2S', 'cdr3_R2S', 'Relapse_Symptom_label')]
mutation_use <- na.omit(mutation_use)
# Set factor levels
mutation_use$Symptom_baseline <- factor(mutation_use$Symptom_baseline, 
                                        levels = c("Baseline", "yes", "no"))
mutation_use$Time <- factor(mutation_use$Time, 
                            levels = c('Baseline', '6M', '12M', '18M', '24M', '30M', '36M',
                                       'reinfused_1M', 'reinfused_3M'))
# Statistical comparisons
comparisons <- list(
  c("Relapse_Group___Remission", "Relapse_Group___Relapse"),
  c("Relapse_Group___Remission", "Non_Relapse_Group___Remission"),
  c("Relapse_Group___Relapse", "Non_Relapse_Group___Remission")
)
# Color scheme
fill_colors <- c(
  "Non_Relapse_Group___Baseline" = "darkblue",
  "Non_Relapse_Group___Remission" = "lightblue",
  "Relapse_Group___Baseline" = "darkred",
  "Relapse_Group___Remission" = "lightcoral",
  "Relapse_Group___Relapse" = "darkred"
)
# B cell subtypes
cell_types <- c("Bn", "Bm", "PB_PC")
# -------------------------------------------------------
# Helper: boxplot for mutation frequency (absolute)
# -------------------------------------------------------
plot_mutation_boxplot <- function(mutation_data, cell_types, mut_col, region_label, 
                                  fill_colors, subtitle_groups = NULL) {
  plot_list <- list()
  plot_list[[1]] <- ggplot() + theme_void()  # spacer for label overflow
  
  for (i in seq_along(cell_types)) {
    ct <- cell_types[i]
    mut_sub <- subset(mutation_data, cellType_B_for_compare == ct)
    
    agg <- mut_sub %>%
      group_by(Patient, Relapse_Symptom_label) %>%
      summarize(mut_value = mean(.data[[mut_col]], na.rm = TRUE), .groups = 'drop') %>%
      as.data.frame()
    
    agg <- agg %>%
      mutate(Subtitle = ifelse(Relapse_Symptom_label %in% c("Non_Relapse_Group___Remission", 
                                                            "Non_Relapse_Group___Baseline"),
                               "Non_Relapse_Group", "Relapse_Group"))
    
    plot_list[[i + 1]] <- ggplot(agg, aes(x = Relapse_Symptom_label, y = mut_value)) +
      geom_boxplot(aes(fill = Relapse_Symptom_label), width = 0.6, 
                   outlier.shape = NA, alpha = 0.5) +
      geom_jitter(width = 0.2, height = 0, aes(color = Relapse_Symptom_label), alpha = 0.5) +
      scale_fill_manual(values = fill_colors) +
      scale_color_manual(values = fill_colors) +
      facet_wrap(~ Subtitle, scales = "free_x") +
      theme_minimal() +
      labs(title = paste0(ct, " mutation in ", region_label),
           x = "Relapse Symptom", y = "Mutation Frequency (%)") +
      theme(plot.title = element_text(hjust = 0.5),
            axis.text.x = element_text(angle = 45, hjust = 1))
  }
  return(plot_list)
}
# -------------------------------------------------------
# Helper: boxplot for mutation change ratio vs Baseline
# -------------------------------------------------------
plot_mutation_vs_baseline <- function(mutation_data, cell_types, mut_col, region_label,
                                      fill_colors, comparisons) {
  plot_list <- list()
  plot_list[[1]] <- ggplot() + theme_void()
  
  for (i in seq_along(cell_types)) {
    ct <- cell_types[i]
    mut_sub <- subset(mutation_data, cellType_B_for_compare == ct)
    
    # Aggregate by patient, group, and time
    agg <- mut_sub %>%
      group_by(Patient, Relapse_Symptom_label, Time) %>%
      summarize(mut_value = mean(.data[[mut_col]], na.rm = TRUE), .groups = 'drop') %>%
      as.data.frame()
    
    # Get baseline value per patient
    agg <- agg %>%
      group_by(Patient) %>%
      mutate(Baseline_val = mut_value[Time == "Baseline"]) %>%
      as.data.frame()
    
    # Remove baseline rows, then average across timepoints
    agg <- agg %>%
      filter(Time != 'Baseline') %>%
      group_by(Patient, Relapse_Symptom_label) %>%
      summarise(mut_value = mean(mut_value, na.rm = TRUE),
                Baseline_val = mean(Baseline_val, na.rm = TRUE),
                .groups = 'drop') %>%
      mutate(change_ratio = mut_value / Baseline_val - 1) %>%
      as.data.frame()
    
    plot_list[[i + 1]] <- ggplot(agg, aes(x = Relapse_Symptom_label, y = change_ratio)) +
      geom_boxplot(aes(fill = Relapse_Symptom_label), width = 0.6, 
                   outlier.shape = NA, alpha = 0.5) +
      geom_jitter(width = 0.2, height = 0, aes(color = Relapse_Symptom_label), alpha = 0.5) +
      stat_compare_means(comparisons = comparisons, method = "wilcox.test",
                         label = "p.format", bracket.size = 0.6, step.increase = 0.1) +
      scale_fill_manual(values = fill_colors) +
      scale_color_manual(values = fill_colors) +
      theme_minimal() +
      labs(title = paste0(ct, " mutation in ", region_label, " vs Baseline"),
           x = "Relapse Symptom", y = "Change Ratio (%)") +
      theme(plot.title = element_text(hjust = 0.5),
            axis.text.x = element_text(angle = 45, hjust = 1))
  }
  return(plot_list)
}
# -------------------------------------------------------
# 1. VDJ mutation frequency boxplot
# -------------------------------------------------------
p_list <- plot_mutation_boxplot(mutation_use, cell_types, 'VDJ_mutFre', 'VDJ', fill_colors)
ggsave(plot = wrap_plots(p_list, ncol = 4),
       filename = './figures/VDJ_mutation_frequency_boxplot.pdf', width = 22, height = 6)
# -------------------------------------------------------
# 2. CDR3 mutation frequency boxplot
# -------------------------------------------------------
p_list <- plot_mutation_boxplot(mutation_use, cell_types, 'cdr3_mutFre', 'CDR3', fill_colors)
ggsave(plot = wrap_plots(p_list, ncol = 4),
       filename = './figures/CDR3_mutation_frequency_boxplot.pdf', width = 22, height = 6)
# -------------------------------------------------------
# 3. VDJ mutation change ratio vs Baseline
# -------------------------------------------------------
p_list <- plot_mutation_vs_baseline(mutation_use, cell_types, 'VDJ_mutFre', 'VDJ',
                                    fill_colors, comparisons)
ggsave(plot = wrap_plots(p_list, ncol = 4),
       filename = './figures/VDJ_mutation_vs_baseline_boxplot.pdf', width = 17, height = 6)
# -------------------------------------------------------
# 4. CDR3 mutation change ratio vs Baseline
# -------------------------------------------------------
p_list <- plot_mutation_vs_baseline(mutation_use, cell_types, 'cdr3_mutFre', 'CDR3',
                                    fill_colors, comparisons)
ggsave(plot = wrap_plots(p_list, ncol = 4),
       filename = './figures/CDR3_mutation_vs_baseline_boxplot.pdf', width = 17, height = 6)

##############################################
# BCR clonal overlap visualization on UMAP
# Highlight baseline-related clones across disease phases
##############################################
library(Seurat)
library(dplyr)
library(patchwork)
# Load B cell object with BCR and labels, and baseline overlap data
load(file = './data/seurat_obj_B_with_BCR.Rdata')
load(file = './data/barcode_overlap_with_baseline.Rdata')
load(file = './data/related_clones_annotated.Rdata')
load(file = './data/related_clones_df_75pct.Rdata')
# Define patient groups
relapse_patients <- c('P1-R', 'P2-R', 'P3-R', 'P4-R')
non_relapse_patients <- c('P1-NR', 'P2-NR', 'P3-NR', 'P4-NR', 'P5-NR')
seurat_obj_B$Patient_Time <- paste0(seurat_obj_B$Patient2, '_', seurat_obj_B$Time)
# Filter: keep PBMC only, exclude specific samples
seurat_obj_B <- seurat_obj_B[, seurat_obj_B$Sample_source == 'PBMC' &
                               !(seurat_obj_B$Patient_Time %in% c("P2-R_reinfused_1M",
                                                                  "P2-R_reinfused_3M",
                                                                  "P2-R_36M"))]
# Add Symptom_Baseline metadata
seurat_obj_B$Symptom <- factor(seurat_obj_B$Symptom, levels = c('no', 'yes'))
seurat_obj_B$Symptom_Baseline <- as.character(seurat_obj_B$Symptom)
seurat_obj_B$Symptom_Baseline[seurat_obj_B$Time == 'Baseline'] <- 'Baseline'
seurat_obj_B$Symptom_Baseline <- factor(seurat_obj_B$Symptom_Baseline, 
                                        levels = c('Baseline', 'no', 'yes'))
# Merge symptom metadata with related clones
meta_data <- seurat_obj_B@meta.data[, c('Symptom_Baseline', 'sample_barcode')]
colnames(meta_data)[2] <- 'barcode1'
related_clones_df_plot <- merge(meta_data, related_clones_df_plot, by = 'barcode1')
# Define color palette for B cell subtypes
colorlist <- list(
  'Naive B' = 'blue',
  'Switched memory B' = 'red',
  'Non-switched memory B' = 'yellow',
  'Plasma cells' = 'green',
  'Plasmablasts' = 'purple',
  'other' = '#DCDCDC'
)
# Cell type display order
cell_order <- c('Naive B', 'Switched memory B', 'Non-switched memory B', 
                'Plasma cells', 'Plasmablasts', 'other')
# Helper function: highlight related clones on UMAP
highlight_clones <- function(seurat_obj, clone_barcodes, subset_patients, 
                             subset_symptom, split_var, plot_title) {
  obj <- seurat_obj
  obj$label <- as.character(obj$label)
  obj$label[!(seurat_obj$sample_barcode %in% clone_barcodes)] <- 'other'
  
  obj_sub <- obj[, obj$Patient %in% subset_patients & 
                   obj$Symptom_Baseline %in% subset_symptom]
  
  p <- DimPlot(obj_sub, split.by = split_var, group.by = 'label',
               order = cell_order, cols = colorlist, pt.size = 1) +
    labs(title = plot_title)
  return(p)
}
# -------------------------------------------------------
# 1. Relapse group - Remission phase clones
# -------------------------------------------------------
clone_use <- subset(related_clones_df_plot, 
                    Patient_barcode1 %in% relapse_patients & Symptom_Baseline == 'no')
clone_barcodes <- c(clone_use$barcode1, clone_use$barcode2)
p1 <- highlight_clones(seurat_obj_B, clone_barcodes, relapse_patients,
                       c('no', 'Baseline'), 'Relapse_Symptom_label',
                       'Relapse_Group___Remission')
ggsave(filename = './figures/BCR_overlap_relapse_remission.pdf',
       plot = p1, width = 12, height = 6)
# -------------------------------------------------------
# 2. Relapse group - Relapse phase clones
# -------------------------------------------------------
clone_use <- subset(related_clones_df_plot, 
                    Patient_barcode1 %in% relapse_patients & Symptom_Baseline == 'yes')
clone_barcodes <- c(clone_use$barcode1, clone_use$barcode2)
p2 <- highlight_clones(seurat_obj_B, clone_barcodes, relapse_patients,
                       c('yes', 'Baseline'), 'Relapse_Symptom_label',
                       'Relapse_Group___Relapse')
ggsave(filename = './figures/BCR_overlap_relapse_symptom.pdf',
       plot = p2, width = 12, height = 6)
# -------------------------------------------------------
# 3. Non-relapse group - Remission phase clones
# -------------------------------------------------------
clone_use <- subset(related_clones_df_plot, 
                    Patient_barcode1 %in% non_relapse_patients)
clone_barcodes <- c(clone_use$barcode1, clone_use$barcode2)
p3 <- highlight_clones(seurat_obj_B, clone_barcodes, non_relapse_patients,
                       c('no', 'Baseline'), 'Relapse_Symptom_label',
                       'Non_Relapse_Group___Remission')
ggsave(filename = './figures/BCR_overlap_non_relapse.pdf',
       plot = p3, width = 12, height = 6)
# -------------------------------------------------------
# 4. Per-patient UMAP for non-relapse group (remission)
# -------------------------------------------------------
plot_list <- list()
for (patient in non_relapse_patients) {
  # Get remission-phase clones for this patient
  clone_use <- subset(related_clones_df_plot, 
                      Patient_barcode1 == patient & Symptom_Baseline == 'no')
  clone_use_barcode <- clone_use$barcode2
  
  # Find all related barcodes
  related_barcodes <- subset(related_clones_df, barcode2 %in% clone_use_barcode)
  all_barcodes <- c(related_barcodes$barcode1, clone_use_barcode)
  
  # Highlight on UMAP
  obj <- seurat_obj_B
  obj$label <- as.character(obj$label)
  obj$label[!(seurat_obj_B$sample_barcode %in% all_barcodes)] <- 'other'
  
  p <- DimPlot(obj[, obj$Patient == patient],
               split.by = 'Symptom_Baseline', group.by = 'label',
               order = cell_order, cols = colorlist) +
    labs(title = paste0(patient, '_Symptom_no'))
  
  plot_list[[patient]] <- p
}
plot_bind <- wrap_plots(plot_list, ncol = 1)
ggsave(filename = './figures/BCR_overlap_per_patient_non_relapse.pdf',
       plot = plot_bind, width = 10, height = 26)

##############################################
# BCR clonal overlap quantification for Bm/PB_PC
# Heatmaps and boxplots comparing overlap with baseline
##############################################
library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(patchwork)
# Load data
load(file = './data/related_clones_df_75pct.Rdata')
load(file = './data/seurat_obj_B_with_BCR.Rdata')
# Load all-cell Seurat object and rename
load(file = './data/seurat_obj.Rdata')
seurat_obj_all <- seurat_obj
rm(seurat_obj)
# Filter samples for both objects
filter_samples <- function(obj) {
  obj$Patient_Time <- paste0(obj$Patient2, '_', obj$Time)
  obj[,obj$Sample_source == 'PBMC' &
        !(obj$Patient_Time %in% c("P2-R_reinfused_1M", "P2-R_reinfused_3M", "P2-R_36M"))]
}
seurat_obj_all <- filter_samples(seurat_obj_all)
seurat_obj_B <- filter_samples(seurat_obj_B)
# Add Symptom_baseline metadata
add_symptom_baseline <- function(obj) {
  obj$Symptom_baseline <- as.character(obj$Symptom)
  obj$Symptom_baseline[obj$Time == 'Baseline'] <- 'Baseline'
  obj$Patient_Symptom_baseline <- paste0(obj$Patient, '_', obj$Symptom_baseline)
  return(obj)
}
seurat_obj_all <- add_symptom_baseline(seurat_obj_all)
seurat_obj_B <- add_symptom_baseline(seurat_obj_B)
# Add baseline-aware cell type label for B cells
seurat_obj_B$cellType_baseline <- seurat_obj_B$cellType_B_for_compare
seurat_obj_B$cellType_baseline[seurat_obj_B$Symptom_baseline == 'Baseline'] <- 'Baseline'
# Extract metadata for Bm/PB_PC/Baseline cells
meta_B <- seurat_obj_B@meta.data[, c('Patient', 'barcode', 'cellType_baseline',
                                     'Symptom_baseline', 'Patient_Symptom_baseline')]
meta_B <- subset(meta_B, cellType_baseline %in% c('Bm', 'PB_PC', 'Baseline'))
meta_B <- na.omit(meta_B)
# Annotate related clone pairs with metadata
related_clones_plot <- merge(related_clones_df, meta_B,
                             by.x = "barcode1", by.y = "barcode", all.x = TRUE)
related_clones_plot <- merge(related_clones_plot, meta_B,
                             by.x = "barcode2", by.y = "barcode", all.x = TRUE,
                             suffixes = c("_barcode1", "_barcode2"))
related_clones_plot <- na.omit(related_clones_plot)
# Create combined label and count unique overlapping barcodes
related_clones_plot$split_bind <- paste0(related_clones_plot$Patient_Symptom_baseline_barcode1,
                                         '/', related_clones_plot$Patient_Symptom_baseline_barcode2)
result <- related_clones_plot %>%
  group_by(split_bind) %>%
  summarise(overlap_count = n_distinct(barcode1)) %>%
  as.data.frame()
# Parse Patient and Symptom from combined labels
result <- result %>%
  separate(split_bind, into = c("Patient1_Symptom1", "Patient2_Symptom2"),
           sep = "/", remove = FALSE) %>%
  separate(Patient1_Symptom1, into = c("Patient1", "Symptom1"), sep = "_") %>%
  separate(Patient2_Symptom2, into = c("Patient2", "Symptom2"), sep = "_")
# Filter: same patient, non-baseline vs baseline only
overlap_matrix <- result %>%
  filter(Patient1 == Patient2, Symptom1 != 'Baseline', Symptom2 == 'Baseline')
# -------------------------------------------------------
# Calculate normalization denominators
# -------------------------------------------------------
# Total cell counts (all cell types)
cell_num_all <- as.data.frame(table(seurat_obj_all$Patient_Symptom_baseline))
colnames(cell_num_all) <- c('Patient_Symptom1', 'cell_counts_all')
cell_num_all <- cell_num_all %>%
  separate(Patient_Symptom1, into = c("Patient1", "Symptom1"), sep = "_", remove = FALSE)
# Bm/PB_PC cell counts
cell_num_sub <- as.data.frame(table(
  seurat_obj_B$Patient_Symptom_baseline[seurat_obj_B$cellType_B_for_compare %in% c('Bm', 'PB_PC')]
))
colnames(cell_num_sub) <- c('Patient_Symptom1', 'cell_counts_sub')
# All B cell counts
cell_num_B <- as.data.frame(table(seurat_obj_B$Patient_Symptom_baseline))
colnames(cell_num_B) <- c('Patient_Symptom1', 'cell_counts_B_all')
# Merge denominators with overlap matrix
overlap_matrix$Patient_Symptom1 <- paste0(overlap_matrix$Patient1, '_', overlap_matrix$Symptom1)
# Merge all cell counts (ensure zero-overlap entries are included)
overlap_matrix <- merge(overlap_matrix, cell_num_all[, c('Patient_Symptom1', 'cell_counts_all')],
                        by = 'Patient_Symptom1', all.y = TRUE)
overlap_matrix$overlap_count[is.na(overlap_matrix$overlap_count)] <- 0
overlap_matrix <- overlap_matrix %>%
  filter(!is.na(Symptom1)) %>%
  filter(Symptom1 != 'Baseline')
# Merge subtype and B cell counts
overlap_matrix <- merge(overlap_matrix, cell_num_sub, by = 'Patient_Symptom1', all.x = TRUE)
overlap_matrix$cell_counts_sub[is.na(overlap_matrix$cell_counts_sub)] <- 1
overlap_matrix <- merge(overlap_matrix, cell_num_B, by = 'Patient_Symptom1', all.x = TRUE)
overlap_matrix$cell_counts_B_all[is.na(overlap_matrix$cell_counts_B_all)] <- 1
# Calculate normalized ratios (%)
overlap_matrix <- overlap_matrix %>%
  mutate(
    ratio_all = overlap_count / cell_counts_all * 100,
    ratio_B_all = overlap_count / cell_counts_B_all * 100,
    ratio_sub = overlap_count / cell_counts_sub * 100
  )
# Set factor levels
overlap_matrix$Symptom1 <- factor(overlap_matrix$Symptom1, levels = c('no', 'yes'))
# -------------------------------------------------------
# Heatmaps
# -------------------------------------------------------
overlap_complete <- overlap_matrix %>%
  filter(!is.na(Patient1)) %>%
  complete(Patient1, Symptom1) %>%
  na.omit()
plot_heatmap <- function(data, fill_col, fill_label, title) {
  ggplot(data, aes(x = Symptom1, y = Patient1, fill = .data[[fill_col]])) +
    geom_tile() +
    geom_text(aes(label = round(.data[[fill_col]], 2)), color = "black", size = 3) +
    scale_fill_gradient(low = "white", high = "red") +
    labs(x = "Symptom", y = "Patient", fill = fill_label, title = title) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}
h1 <- plot_heatmap(overlap_complete, "overlap_count", "Counts",
                   "Bm_PB_PC Overlap Cell Counts")
h2 <- plot_heatmap(overlap_complete, "ratio_sub", "Ratio in Bm_PB_PC (%)",
                   "Bm_PB_PC Overlap in Bm_PB_PC")
h3 <- plot_heatmap(overlap_complete, "ratio_B_all", "Ratio in B cells (%)",
                   "Bm_PB_PC Overlap in All B Cells")
h4 <- plot_heatmap(overlap_complete, "ratio_all", "Ratio in all cells (%)",
                   "Bm_PB_PC Overlap in All Cells")
# -------------------------------------------------------
# Boxplots with statistical comparison
# -------------------------------------------------------
# Assign relapse/symptom group
overlap_matrix <- overlap_matrix %>%
  mutate(Relapse_Symptom = case_when(
    Patient1 %in% relapse_patients & Symptom1 == 'no' ~ 'Relapse_Group___Remission',
    Patient1 %in% relapse_patients & Symptom1 == 'yes' ~ 'Relapse_Group___Relapse',
    TRUE ~ 'Non_Relapse_Group___Remission'
  ))
overlap_matrix$Relapse_Symptom <- factor(overlap_matrix$Relapse_Symptom,
                                         levels = c('Non_Relapse_Group___Remission',
                                                    'Relapse_Group___Remission',
                                                    'Relapse_Group___Relapse'))
comparisons <- list(
  c("Relapse_Group___Remission", "Relapse_Group___Relapse"),
  c("Relapse_Group___Remission", "Non_Relapse_Group___Remission"),
  c("Relapse_Group___Relapse", "Non_Relapse_Group___Remission")
)
fill_colors <- c(
  "Non_Relapse_Group___Remission" = "lightblue",
  "Relapse_Group___Remission" = "lightcoral",
  "Relapse_Group___Relapse" = "darkred"
)
plot_boxplot <- function(data, y_col, y_label, title) {
  ggplot(data, aes(x = Relapse_Symptom, y = .data[[y_col]])) +
    geom_boxplot(aes(fill = Relapse_Symptom), width = 0.6, outlier.shape = NA, alpha = 0.5) +
    geom_jitter(width = 0.2, height = 0, aes(color = Relapse_Symptom), alpha = 0.5) +
    stat_compare_means(comparisons = comparisons, method = "wilcox.test",
                       label = "p.format", bracket.size = 0.6, step.increase = 0.1) +
    scale_fill_manual(values = fill_colors) +
    scale_color_manual(values = fill_colors) +
    theme_minimal() +
    labs(title = title, x = "Relapse Symptom", y = y_label) +
    theme(plot.title = element_text(hjust = 0.5),
          axis.text.x = element_text(angle = 45, hjust = 1))
}
b1 <- plot_boxplot(overlap_matrix, "overlap_count", "Counts",
                   "Overlap Bm_PB_PC Counts")
b2 <- plot_boxplot(overlap_matrix, "ratio_sub", "Percent (%)",
                   "Overlap Bm_PB_PC in Bm_PB_PC")
b3 <- plot_boxplot(overlap_matrix, "ratio_B_all", "Percent (%)",
                   "Overlap Bm_PB_PC in All B Cells")
b4 <- plot_boxplot(overlap_matrix, "ratio_all", "Percent (%)",
                   "Overlap Bm_PB_PC in All Cells")
plot_bind <- b1 + b2 + b3 + b4
ggsave(filename = './figures/BCR_overlap_Bm_PB_PC_boxplot.pdf',
       plot = plot_bind, width = 15, height = 12)

##############################################
# BCR clonal overlap quantification for ALL B cells
# Same analysis as above but without cell type filtering
##############################################
# Extract metadata for all B cells (including Baseline)
meta_B_all <- seurat_obj_B@meta.data[, c('Patient', 'barcode', 'cellType_baseline',
                                         'Symptom_baseline', 'Patient_Symptom_baseline')]
meta_B_all <- na.omit(meta_B_all)
# Annotate related clone pairs with all B cell metadata
related_clones_plot_allB <- merge(related_clones_df, meta_B_all,
                                  by.x = "barcode1", by.y = "barcode", all.x = TRUE)
related_clones_plot_allB <- merge(related_clones_plot_allB, meta_B_all,
                                  by.x = "barcode2", by.y = "barcode", all.x = TRUE,
                                  suffixes = c("_barcode1", "_barcode2"))
related_clones_plot_allB <- na.omit(related_clones_plot_allB)
# Count unique overlapping barcodes per group
related_clones_plot_allB$split_bind <- paste0(
  related_clones_plot_allB$Patient_Symptom_baseline_barcode1, '/',
  related_clones_plot_allB$Patient_Symptom_baseline_barcode2)
result_allB <- related_clones_plot_allB %>%
  group_by(split_bind) %>%
  summarise(overlap_count = n_distinct(barcode1)) %>%
  as.data.frame()
# Parse Patient and Symptom
result_allB <- result_allB %>%
  separate(split_bind, into = c("Patient1_Symptom1", "Patient2_Symptom2"),
           sep = "/", remove = FALSE) %>%
  separate(Patient1_Symptom1, into = c("Patient1", "Symptom1"), sep = "_") %>%
  separate(Patient2_Symptom2, into = c("Patient2", "Symptom2"), sep = "_")
# Filter: same patient, non-baseline vs baseline
overlap_matrix_allB <- result_allB %>%
  filter(Patient1 == Patient2, Symptom1 != 'Baseline', Symptom2 == 'Baseline')
# -------------------------------------------------------
# Normalization denominators (reuse cell_num_all, cell_num_B)
# -------------------------------------------------------
overlap_matrix_allB$Patient_Symptom1 <- paste0(overlap_matrix_allB$Patient1, '_',
                                               overlap_matrix_allB$Symptom1)
# Merge total cell counts
overlap_matrix_allB <- merge(overlap_matrix_allB,
                             cell_num_all[, c('Patient_Symptom1', 'cell_counts_all')],
                             by = 'Patient_Symptom1', all.y = TRUE)
overlap_matrix_allB$overlap_count[is.na(overlap_matrix_allB$overlap_count)] <- 0
overlap_matrix_allB <- overlap_matrix_allB %>%
  filter(!is.na(Symptom1), Symptom1 != 'Baseline')
# Merge all B cell counts
overlap_matrix_allB <- merge(overlap_matrix_allB, cell_num_B,
                             by = 'Patient_Symptom1', all.x = TRUE)
overlap_matrix_allB$cell_counts_B_all[is.na(overlap_matrix_allB$cell_counts_B_all)] <- 1
# Calculate normalized ratios (%)
overlap_matrix_allB <- overlap_matrix_allB %>%
  mutate(
    ratio_all = overlap_count / cell_counts_all * 100,
    ratio_B_all = overlap_count / cell_counts_B_all * 100
  )
# Set factor levels
overlap_matrix_allB$Symptom1 <- factor(overlap_matrix_allB$Symptom1, levels = c('no', 'yes'))
# -------------------------------------------------------
# Heatmaps for all B cells
# -------------------------------------------------------
overlap_complete_allB <- overlap_matrix_allB %>%
  filter(!is.na(Patient1)) %>%
  complete(Patient1, Symptom1) %>%
  na.omit()
h1_allB <- plot_heatmap(overlap_complete_allB, "overlap_count", "Counts",
                        "All B Overlap Cell Counts")
h2_allB <- plot_heatmap(overlap_complete_allB, "ratio_B_all", "Ratio in B cells (%)",
                        "All B Overlap in All B Cells")
h3_allB <- plot_heatmap(overlap_complete_allB, "ratio_all", "Ratio in all cells (%)",
                        "All B Overlap in All Cells")
# -------------------------------------------------------
# Boxplots for all B cells
# -------------------------------------------------------
overlap_matrix_allB <- overlap_matrix_allB %>%
  mutate(Relapse_Symptom = case_when(
    Patient1 %in% relapse_patients & Symptom1 == 'no' ~ 'Relapse_Group___Remission',
    Patient1 %in% relapse_patients & Symptom1 == 'yes' ~ 'Relapse_Group___Relapse',
    TRUE ~ 'Non_Relapse_Group___Remission'
  ))
overlap_matrix_allB$Relapse_Symptom <- factor(overlap_matrix_allB$Relapse_Symptom,
                                              levels = c('Non_Relapse_Group___Remission',
                                                         'Relapse_Group___Remission',
                                                         'Relapse_Group___Relapse'))
b1_allB <- plot_boxplot(overlap_matrix_allB, "overlap_count", "Counts",
                        "Overlap All B Counts")
b2_allB <- plot_boxplot(overlap_matrix_allB, "ratio_B_all", "Percent (%)",
                        "Overlap All B in All B Cells")
b3_allB <- plot_boxplot(overlap_matrix_allB, "ratio_all", "Percent (%)",
                        "Overlap All B in All Cells")
plot_bind_allB <- b1_allB + b2_allB + b3_allB
ggsave(filename = './figures/BCR_overlap_allB_boxplot.pdf',
       plot = plot_bind_allB, width = 15, height = 10)

##############################################
# Per-patient BCR clone overlap heatmap
# Bm/PB_PC cells vs Baseline, ordered by overlap pattern
##############################################
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
# --- Helper function: prepare clone overlap heatmap for one patient ---
prepare_clone_heatmap <- function(clone_data, seurat_B, patient_id, is_relapse) {
  
  # Set group prefixes based on relapse status
  if (is_relapse) {
    prefix <- "Relapse"
    baseline_label <- "Relapse\nBaseline"
    remission_label <- "Relapse\nRemission"
    relapse_label <- "Relapse\nRelapse"
    baseline_orig <- "Relapse_Group___Baseline"
    remission_orig <- "Relapse_Group___Remission"
    relapse_orig <- "Relapse_Group___Relapse"
  } else {
    prefix <- "Non_Relapse"
    baseline_label <- "Non_Relapse\nBaseline"
    remission_label <- "Non_Relapse\nRemission"
    relapse_label <- NULL
    baseline_orig <- "Non_Relapse_Group___Baseline"
    remission_orig <- "Non_Relapse_Group___Remission"
    relapse_orig <- NULL
  }
  
  # Filter clone pairs for this patient (Bm/PB_PC or Baseline)
  clone_sub <- subset(clone_data,
                      Patient_barcode1 == patient_id &
                        (cellType_B_for_compare_barcode1 %in% c('Bm', 'PB_PC') |
                           Time_baseline_barcode1 == 'Baseline'))
  
  test <- clone_sub[, c('barcode1', 'barcode2', 'Relapse_Symptom_label_barcode1', 'Patient_barcode1')]
  test$Relapse_Symptom_label_barcode1 <- gsub("_Group___", "\n", 
                                              as.character(test$Relapse_Symptom_label_barcode1))
  
  # For baseline cells, set barcode2 = barcode1 (self-reference)
  test$barcode2[test$Relapse_Symptom_label_barcode1 == baseline_label] <- 
    test$barcode1[test$Relapse_Symptom_label_barcode1 == baseline_label]
  test$barcode2 <- paste0(test$Patient_barcode1, test$barcode2)
  
  # Count clone occurrences per group
  heatmap_data <- test %>%
    group_by(Relapse_Symptom_label_barcode1, barcode2) %>%
    summarise(counts = n(), .groups = "drop") %>%
    as.data.frame()
  
  # Define factor levels
  group_levels <- c('Non_Relapse\nBaseline', 'Non_Relapse\nRemission',
                    'Relapse\nBaseline', 'Relapse\nRelapse', 'Relapse\nRemission')
  heatmap_data$Relapse_Symptom_label_barcode1 <- factor(
    heatmap_data$Relapse_Symptom_label_barcode1, levels = group_levels)
  heatmap_data <- arrange(heatmap_data, Relapse_Symptom_label_barcode1, desc(counts))
  heatmap_data$barcode2 <- factor(heatmap_data$barcode2, 
                                  levels = rev(unique(heatmap_data$barcode2)))
  
  # Complete missing combinations with 0
  heatmap_data_complete <- heatmap_data %>%
    complete(Relapse_Symptom_label_barcode1, barcode2, fill = list(counts = 0)) %>%
    group_by(Relapse_Symptom_label_barcode1) %>%
    mutate(sum_counts = sum(counts, na.rm = TRUE)) %>%
    ungroup() %>%
    filter(sum_counts != 0) %>%
    as.data.frame()
  
  # Cap counts at 5
  heatmap_data_complete$counts[heatmap_data_complete$counts >= 5] <- 5
  
  # --- Identify cross-phase overlapping clones ---
  nonzero <- subset(heatmap_data_complete, counts != 0)
  baseline_bc <- nonzero$barcode2[nonzero$Relapse_Symptom_label_barcode1 == baseline_label]
  remission_bc <- nonzero$barcode2[nonzero$Relapse_Symptom_label_barcode1 == remission_label]
  
  # Baseline-Remission overlap
  overlap_bl_rem <- nonzero$barcode2[nonzero$barcode2 %in% baseline_bc & 
                                       nonzero$barcode2 %in% remission_bc]
  len_rem <- length(unique(subset(test, barcode2 %in% overlap_bl_rem & 
                                    Relapse_Symptom_label_barcode1 == remission_label)$barcode1))
  
  # Assign overlap order for sorting
  heatmap_data_complete$order <- 0
  heatmap_data_complete$order[heatmap_data_complete$barcode2 %in% overlap_bl_rem] <- 2
  
  if (is_relapse) {
    relapse_bc <- nonzero$barcode2[nonzero$Relapse_Symptom_label_barcode1 == relapse_label]
    overlap_bl_rel <- nonzero$barcode2[nonzero$barcode2 %in% baseline_bc & 
                                         nonzero$barcode2 %in% relapse_bc]
    overlap_all3 <- nonzero$barcode2[nonzero$barcode2 %in% baseline_bc & 
                                       nonzero$barcode2 %in% relapse_bc & 
                                       nonzero$barcode2 %in% remission_bc]
    len_rel <- length(unique(subset(test, barcode2 %in% overlap_bl_rel & 
                                      Relapse_Symptom_label_barcode1 == relapse_label)$barcode1))
    
    heatmap_data_complete$order[heatmap_data_complete$barcode2 %in% overlap_bl_rel] <- 3
    heatmap_data_complete$order[heatmap_data_complete$barcode2 %in% overlap_all3] <- 4
  }
  
  # Re-order barcode2 by overlap pattern
  heatmap_data_complete$barcode2 <- factor(
    heatmap_data_complete$barcode2,
    levels = unique(heatmap_data_complete$barcode2[
      order(heatmap_data_complete$order, heatmap_data_complete$Relapse_Symptom_label_barcode1)]))
  
  # --- Compute overlap statistics using total B cell counts ---
  meta_B <- seurat_B@meta.data
  patient_meta <- meta_B[meta_B$Patient == patient_id, ]
  
  heatmap_data_complete$sum_counts <- 0
  heatmap_data_complete$overlap_counts <- 0
  
  n_baseline <- sum(patient_meta$Relapse_Symptom_label == baseline_orig)
  n_remission <- sum(patient_meta$Relapse_Symptom_label == remission_orig)
  
  heatmap_data_complete$sum_counts[
    heatmap_data_complete$Relapse_Symptom_label_barcode1 == baseline_label] <- n_baseline
  heatmap_data_complete$sum_counts[
    heatmap_data_complete$Relapse_Symptom_label_barcode1 == remission_label] <- n_remission
  
  heatmap_data_complete$overlap_counts[
    heatmap_data_complete$Relapse_Symptom_label_barcode1 == baseline_label] <- n_baseline
  heatmap_data_complete$overlap_counts[
    heatmap_data_complete$Relapse_Symptom_label_barcode1 == remission_label] <- len_rem
  
  if (is_relapse) {
    n_relapse <- sum(patient_meta$Relapse_Symptom_label == relapse_orig)
    heatmap_data_complete$sum_counts[
      heatmap_data_complete$Relapse_Symptom_label_barcode1 == relapse_label] <- n_relapse
    heatmap_data_complete$overlap_counts[
      heatmap_data_complete$Relapse_Symptom_label_barcode1 == relapse_label] <- len_rel
  }
  
  heatmap_data_complete$percent_overlap <- round(
    heatmap_data_complete$overlap_counts / heatmap_data_complete$sum_counts * 100, 2)
  heatmap_data_complete$cellType_sum_counts <- paste0(
    heatmap_data_complete$Relapse_Symptom_label_barcode1,
    '\nn = ', heatmap_data_complete$sum_counts,
    '\n', heatmap_data_complete$percent_overlap, '%')
  
  return(heatmap_data_complete)
}
# --- Helper function: plot clone overlap heatmap ---
plot_clone_heatmap <- function(heatmap_data_complete, patient_id) {
  ggplot(heatmap_data_complete, aes(x = cellType_sum_counts, y = barcode2, fill = counts)) +
    geom_tile() +
    labs(x = "Group", y = "Clone", fill = "Counts",
         title = paste0('Overlap Clone in\n', patient_id)) +
    scale_fill_gradientn(
      colors = c("#F0F0F0", "#fff7e8", "red"),
      values = rescale(c(0, 1, 5)),
      limits = c(0, 5),
      na.value = "white",
      breaks = c(0, 2, 5),
      labels = c("0", "2", ">=5")
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(color = "black"),
      axis.text.y = element_blank(),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.x = element_blank(),
      axis.ticks.x = element_blank()
    )
}
# --- Generate heatmaps for relapse patients ---
load(file ='./data/seurat_obj_B_with_BCR.Rdata')
load( file = './data/related_clones_df_75pct.Rdata')
for (pid in relapse_patients) {
  hm_data <- prepare_clone_heatmap(related_clones_plot, seurat_obj_B, pid, is_relapse = TRUE)
  p <- plot_clone_heatmap(hm_data, pid)
  ggsave(paste0('./figures/BCR_overlap_heatmap_Bm_PB_PC_', pid, '.pdf'),
         plot = p, width = 4, height = 6)
  ggsave(paste0('./figures/BCR_overlap_heatmap_Bm_PB_PC_', pid, '.png'),
         plot = p, width = 4, height = 6)
}
# --- Generate heatmaps for non-relapse patients ---
for (pid in non_relapse_patients) {
  hm_data <- prepare_clone_heatmap(related_clones_plot, seurat_obj_B, pid, is_relapse = FALSE)
  p <- plot_clone_heatmap(hm_data, pid)
  ggsave(paste0('./figures/BCR_overlap_heatmap_Bm_PB_PC_', pid, '.pdf'),
         plot = p, width = 3, height = 6)
  ggsave(paste0('./figures/BCR_overlap_heatmap_Bm_PB_PC_', pid, '.png'),
         plot = p, width = 3, height = 6)
}

##############################################
# Per-patient BCR clone overlap heatmap (overlap-only version)
# Only retain clones shared with Baseline
##############################################
# --- Helper function: prepare overlap-only heatmap data ---
prepare_clone_heatmap_overlap_only <- function(clone_data, seurat_B, patient_id, is_relapse) {
  
  # Set group labels
  if (is_relapse) {
    prefix <- "Relapse"
    baseline_label <- "Relapse\nBaseline"
    remission_label <- "Relapse\nRemission"
    relapse_label <- "Relapse\nRelapse"
    baseline_orig <- "Relapse_Group___Baseline"
    remission_orig <- "Relapse_Group___Remission"
    relapse_orig <- "Relapse_Group___Relapse"
  } else {
    prefix <- "Non_Relapse"
    baseline_label <- "Non_Relapse\nBaseline"
    remission_label <- "Non_Relapse\nRemission"
    relapse_label <- NULL
    baseline_orig <- "Non_Relapse_Group___Baseline"
    remission_orig <- "Non_Relapse_Group___Remission"
    relapse_orig <- NULL
  }
  
  # Filter clone pairs for this patient (Bm/PB_PC or Baseline)
  clone_sub <- subset(clone_data,
                      Patient_barcode1 == patient_id &
                        (cellType_B_for_compare_barcode1 %in% c('Bm', 'PB_PC') |
                           Time_baseline_barcode1 == 'Baseline'))
  
  test <- clone_sub[, c('barcode1', 'barcode2', 'Relapse_Symptom_label_barcode1', 'Patient_barcode1')]
  test$Relapse_Symptom_label_barcode1 <- gsub("_Group___", "\n",
                                              as.character(test$Relapse_Symptom_label_barcode1))
  
  # For baseline cells, set barcode2 = barcode1
  test$barcode2[test$Relapse_Symptom_label_barcode1 == baseline_label] <-
    test$barcode1[test$Relapse_Symptom_label_barcode1 == baseline_label]
  test$barcode2 <- paste0(test$Patient_barcode1, test$barcode2)
  
  # Count clone occurrences per group
  heatmap_data <- test %>%
    group_by(Relapse_Symptom_label_barcode1, barcode2) %>%
    summarise(counts = n(), .groups = "drop") %>%
    as.data.frame()
  
  group_levels <- c('Non_Relapse\nBaseline', 'Non_Relapse\nRemission',
                    'Relapse\nBaseline', 'Relapse\nRelapse', 'Relapse\nRemission')
  heatmap_data$Relapse_Symptom_label_barcode1 <- factor(
    heatmap_data$Relapse_Symptom_label_barcode1, levels = group_levels)
  heatmap_data <- arrange(heatmap_data, Relapse_Symptom_label_barcode1, desc(counts))
  heatmap_data$barcode2 <- factor(heatmap_data$barcode2,
                                  levels = rev(unique(heatmap_data$barcode2)))
  
  # Complete missing combinations
  heatmap_data_complete <- heatmap_data %>%
    complete(Relapse_Symptom_label_barcode1, barcode2, fill = list(counts = 0)) %>%
    group_by(Relapse_Symptom_label_barcode1) %>%
    mutate(sum_counts = sum(counts, na.rm = TRUE)) %>%
    ungroup() %>%
    filter(sum_counts != 0) %>%
    as.data.frame()
  
  # Cap counts at 5
  heatmap_data_complete$counts[heatmap_data_complete$counts >= 5] <- 5
  
  # --- Identify cross-phase overlapping clones ---
  nonzero <- subset(heatmap_data_complete, counts != 0)
  baseline_bc <- nonzero$barcode2[nonzero$Relapse_Symptom_label_barcode1 == baseline_label]
  remission_bc <- nonzero$barcode2[nonzero$Relapse_Symptom_label_barcode1 == remission_label]
  
  # Baseline-Remission overlap
  overlap_bl_rem <- nonzero$barcode2[nonzero$barcode2 %in% baseline_bc &
                                       nonzero$barcode2 %in% remission_bc]
  len_rem <- length(unique(subset(test, barcode2 %in% overlap_bl_rem &
                                    Relapse_Symptom_label_barcode1 == remission_label)$barcode1))
  
  # Assign overlap order
  heatmap_data_complete$order <- 0
  heatmap_data_complete$order[heatmap_data_complete$barcode2 %in% overlap_bl_rem] <- 2
  
  # Collect all overlap barcodes
  all_overlap_bc <- overlap_bl_rem
  
  if (is_relapse) {
    relapse_bc <- nonzero$barcode2[nonzero$Relapse_Symptom_label_barcode1 == relapse_label]
    overlap_bl_rel <- nonzero$barcode2[nonzero$barcode2 %in% baseline_bc &
                                         nonzero$barcode2 %in% relapse_bc]
    overlap_all3 <- nonzero$barcode2[nonzero$barcode2 %in% baseline_bc &
                                       nonzero$barcode2 %in% relapse_bc &
                                       nonzero$barcode2 %in% remission_bc]
    len_rel <- length(unique(subset(test, barcode2 %in% overlap_bl_rel &
                                      Relapse_Symptom_label_barcode1 == relapse_label)$barcode1))
    
    heatmap_data_complete$order[heatmap_data_complete$barcode2 %in% overlap_bl_rel] <- 3
    heatmap_data_complete$order[heatmap_data_complete$barcode2 %in% overlap_all3] <- 4
    all_overlap_bc <- unique(c(overlap_bl_rem, overlap_bl_rel, overlap_all3))
  }
  
  # Re-order barcode2 by overlap pattern
  heatmap_data_complete$barcode2 <- factor(
    heatmap_data_complete$barcode2,
    levels = unique(heatmap_data_complete$barcode2[
      order(heatmap_data_complete$order, heatmap_data_complete$Relapse_Symptom_label_barcode1)]))
  
  # --- Compute overlap statistics ---
  meta_B <- seurat_B@meta.data
  patient_meta <- meta_B[meta_B$Patient == patient_id, ]
  
  n_baseline <- sum(patient_meta$Relapse_Symptom_label == baseline_orig)
  n_remission <- sum(patient_meta$Relapse_Symptom_label == remission_orig)
  
  heatmap_data_complete$sum_counts <- 0
  heatmap_data_complete$overlap_counts <- 0
  
  heatmap_data_complete$sum_counts[
    heatmap_data_complete$Relapse_Symptom_label_barcode1 == baseline_label] <- n_baseline
  heatmap_data_complete$sum_counts[
    heatmap_data_complete$Relapse_Symptom_label_barcode1 == remission_label] <- n_remission
  
  heatmap_data_complete$overlap_counts[
    heatmap_data_complete$Relapse_Symptom_label_barcode1 == baseline_label] <- n_baseline
  heatmap_data_complete$overlap_counts[
    heatmap_data_complete$Relapse_Symptom_label_barcode1 == remission_label] <- len_rem
  
  if (is_relapse) {
    n_relapse <- sum(patient_meta$Relapse_Symptom_label == relapse_orig)
    heatmap_data_complete$sum_counts[
      heatmap_data_complete$Relapse_Symptom_label_barcode1 == relapse_label] <- n_relapse
    heatmap_data_complete$overlap_counts[
      heatmap_data_complete$Relapse_Symptom_label_barcode1 == relapse_label] <- len_rel
  }
  
  heatmap_data_complete$percent_overlap <- round(
    heatmap_data_complete$overlap_counts / heatmap_data_complete$sum_counts * 100, 2)
  heatmap_data_complete$cellType_sum_counts <- paste0(
    heatmap_data_complete$Relapse_Symptom_label_barcode1,
    '\nn = ', heatmap_data_complete$sum_counts,
    '\n', heatmap_data_complete$percent_overlap, '%')
  
  # *** Key difference: keep only clones overlapping with Baseline ***
  heatmap_data_complete <- subset(heatmap_data_complete,
                                  barcode2 %in% all_overlap_bc)
  
  return(heatmap_data_complete)
}
# --- Generate overlap-only heatmaps for relapse patients ---
for (pid in c('P1-R', 'P2-R', 'P3-R', 'P4-R')) {
  hm_data <- prepare_clone_heatmap_overlap_only(related_clones_plot, seurat_obj_B,
                                                pid, is_relapse = TRUE)
  p <- plot_clone_heatmap(hm_data, pid)
  ggsave(paste0('./figures/BCR_overlap_heatmap_Bm_PB_PC_', pid, '_only_overlap.pdf'),
         plot = p, width = 4, height = 6)
  ggsave(paste0('./figures/BCR_overlap_heatmap_Bm_PB_PC_', pid, '_only_overlap.png'),
         plot = p, width = 4, height = 6)
}
# --- Generate overlap-only heatmaps for non-relapse patients ---
for (pid in c('P1-NR', 'P2-NR', 'P3-NR', 'P4-NR', 'P5-NR')) {
  hm_data <- prepare_clone_heatmap_overlap_only(related_clones_plot, seurat_obj_B,
                                                pid, is_relapse = FALSE)
  p <- plot_clone_heatmap(hm_data, pid)
  ggsave(paste0('./figures/BCR_overlap_heatmap_Bm_PB_PC_', pid, '_only_overlap.pdf'),
         plot = p, width = 3, height = 6)
  ggsave(paste0('./figures/BCR_overlap_heatmap_Bm_PB_PC_', pid, '_only_overlap.png'),
         plot = p, width = 3, height = 6)
}

##############################################
# Prepare input data for BCR Startrac transition analysis
# Filter samples, unify time labels, add self-pairs
##############################################
rm(list = ls())
gc()
# Load BCR clone relationships and B cell Seurat object
load('./data/related_clones_df_75pct.Rdata')
load('./data/seurat_obj_B_with_BCR.Rdata')
# Create Patient_Time label
seurat_obj_B$Patient_Time <- paste0(seurat_obj_B$Patient, '_', seurat_obj_B$Time)
# --- Filter samples ---
#keep PBMC only, exclude specific samples
seurat_obj_B <- seurat_obj_B[, seurat_obj_B$Sample_source == 'PBMC' &
                               !(seurat_obj_B$Patient_Time %in% c("P2-R_reinfused_1M",
                                                                  "P2-R_reinfused_3M",
                                                                  "P2-R_36M"))]
# Unify time labels (keep original Time as Time_baseline)
seurat_obj_B$Time_baseline <- as.character(seurat_obj_B$Time)
seurat_obj_B$Patient_Time_baseline <- paste0(seurat_obj_B$Patient, '_',
                                             seurat_obj_B$Time_baseline)
# Mark Baseline cells separately in cell type annotation
seurat_obj_B$cellType_B_for_compare_baseline_n <- seurat_obj_B$cellType_B_for_compare
seurat_obj_B$cellType_B_for_compare_baseline_n[seurat_obj_B$Time == 'Baseline'] <- 'Baseline'
# Extract metadata for merging
meta_B <- seurat_obj_B@meta.data[, c('orig.ident', 'Patient', 'Time', 'barcode',
                                     'cellType_B_for_compare_baseline_n',
                                     'Time_baseline', 'Patient_Time_baseline',
                                     'cellType_B_for_compare', 'Relapse_Symptom_label',
                                     'Symptom_label', 'Relapse_label',
                                     'Symptom_Baseline_label', 'label')]
# --- Add self-pairs (barcode1 = barcode2) for all BCR+ cells ---
bcr_barcodes <- seurat_obj_B$sample_barcode[!is.na(seurat_obj_B$cdr3_nt)]
self_pairs <- data.frame(barcode1 = bcr_barcodes, barcode2 = bcr_barcodes)
# Combine original clone pairs with self-pairs
related_clones_all <- rbind(related_clones_df, self_pairs)
# --- Merge clone pairs with metadata (twice) ---
related_clones_plot <- merge(related_clones_all, meta_B,
                             by.x = "barcode1", by.y = "barcode", all.x = TRUE)
related_clones_plot <- merge(related_clones_plot, meta_B,
                             by.x = "barcode2", by.y = "barcode", all.x = TRUE,
                             suffixes = c("_barcode1", "_barcode2"))
# Remove rows with missing metadata
related_clones_plot <- na.omit(related_clones_plot)
# --- Save for Startrac analysis ---
save(related_clones_plot, file = './data/related_clones_plot_for_STARTRAC.Rdata')

##############################################
# Startrac Transition Index: Compare Baseline-overlapping vs non-overlapping clones
# Calculate transition scores for Bm/PB_PC cells with/without Baseline clone overlap
##############################################
library(Startrac)
library(ggplot2)
library(dplyr)
# --- Load data ---
load('./data/barcode_overlap_with_baseline.Rdata')
overlap_barcode <- related_clones_plot  # Cells overlapping with Baseline
load('./data/related_clones_plot_for_STARTRAC.Rdata')
# ======== Part 1: Non-overlapping clones ========
# Filter: Bm/PB_PC/Baseline cells, excluding Baseline-overlapping cells
related_clones_nonoverlap <- subset(
  related_clones_plot,
  cellType_B_for_compare_baseline_n_barcode1 %in% c('PB_PC', 'Bm', 'Baseline') &
    !(barcode1 %in% overlap_barcode$barcode1)
)
# Prepare input for Startrac
startrac_input_nonoverlap <- related_clones_nonoverlap[, c(
  'barcode1', 'barcode2', 'Patient_barcode1',
  'cellType_B_for_compare_baseline_n_barcode1'
)]
# Merge Bm and PB_PC into one category
startrac_input_nonoverlap$cellType_B_for_compare_baseline_n_barcode1[
  startrac_input_nonoverlap$cellType_B_for_compare_baseline_n_barcode1 %in% c('PB_PC', 'Bm')
] <- 'Bm_PB_PC'
# Rename columns to Startrac format
colnames(startrac_input_nonoverlap) <- c("Cell_Name", "clone.id", "patient", "sampleType")
# Add required columns
startrac_input_nonoverlap$clone.id <- paste0('NMOSD.', startrac_input_nonoverlap$clone.id)
startrac_input_nonoverlap$stype <- 'B'
startrac_input_nonoverlap$majorCluster <- startrac_input_nonoverlap$sampleType
startrac_input_nonoverlap$loc <- 'PBMC'
startrac_input_nonoverlap$patient <- as.character(startrac_input_nonoverlap$patient)
# Run Startrac analysis
result_nonoverlap <- Startrac.run(startrac_input_nonoverlap,
                                  proj = "NMOSD", cores = NULL, verbose = FALSE)
# Extract transition index for Baseline
transition_nonoverlap <- result_nonoverlap@pIndex.sig.tran
transition_nonoverlap <- subset(transition_nonoverlap,
                                aid != 'NMOSD' &
                                  index == 'Baseline' &
                                  majorCluster != 'Baseline')
transition_nonoverlap$overlap <- 'Non_Overlap'
# ======== Part 2: Baseline-overlapping clones ========
# Filter: Baseline cells OR Baseline-overlapping Bm/PB_PC cells
related_clones_overlap <- subset(
  related_clones_plot,
  cellType_B_for_compare_baseline_n_barcode1 == 'Baseline' |
    barcode1 %in% overlap_barcode$barcode1
)
# Prepare input for Startrac
startrac_input_overlap <- related_clones_overlap[, c(
  'barcode1', 'barcode2', 'Patient_barcode1',
  'cellType_B_for_compare_baseline_n_barcode1'
)]
startrac_input_overlap$cellType_B_for_compare_baseline_n_barcode1[
  startrac_input_overlap$cellType_B_for_compare_baseline_n_barcode1 %in% c('PB_PC', 'Bm')
] <- 'Bm_PB_PC'
colnames(startrac_input_overlap) <- c("Cell_Name", "clone.id", "patient", "sampleType")
startrac_input_overlap$clone.id <- paste0('NMOSD.', startrac_input_overlap$clone.id)
startrac_input_overlap$stype <- 'B'
startrac_input_overlap$majorCluster <- startrac_input_overlap$sampleType
startrac_input_overlap$loc <- 'PBMC'
startrac_input_overlap$patient <- as.character(startrac_input_overlap$patient)
# Run Startrac analysis
result_overlap <- Startrac.run(startrac_input_overlap,
                               proj = "NMOSD", cores = NULL, verbose = FALSE)
# Extract transition index for Baseline
transition_overlap <- result_overlap@pIndex.sig.tran
transition_overlap <- subset(transition_overlap,
                             aid != 'NMOSD' &
                               index == 'Baseline' &
                               majorCluster != 'Baseline')
transition_overlap$overlap <- 'Overlap'
# ======== Combine and visualize ========
transition_combined <- rbind(transition_overlap, transition_nonoverlap)
# Define colors
fill_colors <- c("Non_Overlap" = "lightblue", "Overlap" = "darkred")
# Plot boxplot with jitter
p <- ggplot(transition_combined, aes(x = overlap, y = value)) +
  geom_boxplot(aes(fill = overlap), width = 0.6, outlier.shape = NA, alpha = 0.5) +
  geom_jitter(width = 0.2, height = 0, aes(color = overlap), alpha = 0.5) +
  scale_fill_manual(values = fill_colors) +
  scale_color_manual(values = fill_colors) +
  theme_minimal() +
  labs(title = "Baseline-overlapping cells\nTransition Index in Baseline",
       x = "Cell Type", y = "Transition Index") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 45, hjust = 1))
# Save plot
ggsave('./figures/Startrac_transition_baseline_overlap_vs_nonoverlap.pdf',
       plot = p, width = 3, height = 3)

##############################################
# Startrac Transition Index Heatmap: Compare Relapse vs Non-Relapse groups
# Calculate mean transition scores between B cell subtypes
##############################################
library(Startrac)
library(dplyr)
library(ggplot2)
rm(list = ls())
gc()
# Load Startrac input data
load('./data/related_clones_plot_for_STARTRAC.Rdata')
# ======== Part 1: Relapse Group ========
# Filter for Relapse patients
related_clones_relapse <- subset(related_clones_plot,
                                 Relapse_label_barcode1 == 'Relapse_Group')
# Prepare Startrac input format
startrac_input_relapse <- related_clones_relapse[, c(
  'barcode1', 'barcode2', 'Patient_barcode1', 'cellType_B_for_compare_barcode1'
)]
colnames(startrac_input_relapse) <- c("Cell_Name", "clone.id", "patient", "sampleType")
# Add required columns
startrac_input_relapse$clone.id <- paste0('NMOSD.', startrac_input_relapse$clone.id)
startrac_input_relapse$stype <- 'B'
startrac_input_relapse$majorCluster <- startrac_input_relapse$sampleType
startrac_input_relapse$loc <- 'PBMC'
startrac_input_relapse$patient <- as.character(startrac_input_relapse$patient)
# Run Startrac analysis
result_relapse <- Startrac.run(startrac_input_relapse,
                               proj = "NMOSD", cores = NULL, verbose = FALSE)
# Extract transition index and calculate mean per cluster pair
transition_relapse <- result_relapse@pIndex.sig.tran
transition_relapse <- subset(transition_relapse, aid != 'NMOSD')
transition_relapse_mean <- transition_relapse %>%
  group_by(majorCluster, index) %>%
  summarise(mean_value = mean(value, na.rm = TRUE), .groups = 'drop') %>%
  as.data.frame()
# Replace NA with 0
transition_relapse_mean$mean_value[is.na(transition_relapse_mean$mean_value)] <- 0
# Set factor levels for consistent ordering
transition_relapse_mean$majorCluster <- factor(transition_relapse_mean$majorCluster,
                                               levels = c('Bn', 'Bm', 'PB_PC'))
transition_relapse_mean$index <- factor(transition_relapse_mean$index,
                                        levels = c('Bn', 'Bm', 'PB_PC'))
# Plot heatmap for Relapse group
p_relapse <- ggplot(transition_relapse_mean, aes(x = index, y = majorCluster, fill = mean_value)) +
  geom_tile(color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.3f", mean_value)), color = "black", size = 2) +
  scale_fill_gradient2(low = "white", mid = "#CD5C5C", high = "firebrick",
                       midpoint = 0.05, limits = c(0, 0.1)) +
  labs(x = NULL, y = NULL, fill = "Transition Index", title = 'Relapse') +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
ggsave('./figures/Startrac_transition_heatmap_Relapse.pdf',
       plot = p_relapse, width = 3, height = 2.7)
# ======== Part 2: Non-Relapse Group ========
# Filter for Non-Relapse patients
related_clones_nonrelapse <- subset(related_clones_plot,
                                    Relapse_label_barcode1 == 'Non_Relapse_Group')
# Prepare Startrac input format
startrac_input_nonrelapse <- related_clones_nonrelapse[, c(
  'barcode1', 'barcode2', 'Patient_barcode1', 'cellType_B_for_compare_barcode1'
)]
colnames(startrac_input_nonrelapse) <- c("Cell_Name", "clone.id", "patient", "sampleType")
startrac_input_nonrelapse$clone.id <- paste0('NMOSD.', startrac_input_nonrelapse$clone.id)
startrac_input_nonrelapse$stype <- 'B'
startrac_input_nonrelapse$majorCluster <- startrac_input_nonrelapse$sampleType
startrac_input_nonrelapse$loc <- 'PBMC'
startrac_input_nonrelapse$patient <- as.character(startrac_input_nonrelapse$patient)
# Run Startrac analysis
result_nonrelapse <- Startrac.run(startrac_input_nonrelapse,
                                  proj = "NMOSD", cores = NULL, verbose = FALSE)
# Extract transition index and calculate mean per cluster pair
transition_nonrelapse <- result_nonrelapse@pIndex.sig.tran
transition_nonrelapse <- subset(transition_nonrelapse, aid != 'NMOSD')
transition_nonrelapse_mean <- transition_nonrelapse %>%
  group_by(majorCluster, index) %>%
  summarise(mean_value = mean(value, na.rm = TRUE), .groups = 'drop') %>%
  as.data.frame()
transition_nonrelapse_mean$mean_value[is.na(transition_nonrelapse_mean$mean_value)] <- 0
transition_nonrelapse_mean$majorCluster <- factor(transition_nonrelapse_mean$majorCluster,
                                                  levels = c('Bn', 'Bm', 'PB_PC'))
transition_nonrelapse_mean$index <- factor(transition_nonrelapse_mean$index,
                                           levels = c('Bn', 'Bm', 'PB_PC'))
# Plot heatmap for Non-Relapse group
p_nonrelapse <- ggplot(transition_nonrelapse_mean, aes(x = index, y = majorCluster, fill = mean_value)) +
  geom_tile(color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.3f", mean_value)), color = "black", size = 2) +
  scale_fill_gradient2(low = "white", mid = "#CD5C5C", high = "firebrick",
                       midpoint = 0.05, limits = c(0, 0.1)) +
  labs(x = NULL, y = NULL, fill = "Transition Index", title = 'Non_Relapse') +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
ggsave('./figures/Startrac_transition_heatmap_Non_Relapse.pdf',
       plot = p_nonrelapse, width = 3, height = 2.7)

##############################################
# Startrac Transition Index Analysis: B cell subtypes
# Calculate and visualize transition scores for Bn/Bm/PB_PC cells
# Part 1: All patients; Part 2: Relapse vs Non-Relapse groups
##############################################
library(Startrac)
library(dplyr)
library(ggplot2)
# Load Startrac input data
load('./data/related_clones_plot_for_STARTRAC.Rdata')
# ======== Part 1: All patients combined ========
# Prepare Startrac input format
startrac_input_all <- related_clones_plot[, c(
  'barcode1', 'barcode2', 'Patient_barcode1', 'cellType_B_for_compare_barcode1'
)]
colnames(startrac_input_all) <- c("Cell_Name", "clone.id", "patient", "sampleType")
# Add required columns
startrac_input_all$clone.id <- paste0('NMOSD.', startrac_input_all$clone.id)
startrac_input_all$stype <- 'B'
startrac_input_all$majorCluster <- startrac_input_all$sampleType
startrac_input_all$loc <- 'PBMC'
startrac_input_all$patient <- as.character(startrac_input_all$patient)
# Run Startrac analysis
result_all <- Startrac.run(startrac_input_all, proj = "NMOSD",
                           cores = NULL, verbose = FALSE)
# Extract per-patient transition index
transition_all <- result_all@cluster.data[, c('aid', 'majorCluster', 'tran')]
transition_all <- subset(transition_all, aid != 'NMOSD')  # Remove overall average
# Define colors for B cell subtypes
fill_colors <- c("Bn" = "lightblue", "Bm" = "lightcoral", "PB_PC" = "darkred")
# Plot boxplot for all patients
p_all <- ggplot(transition_all, aes(x = majorCluster, y = tran)) +
  geom_boxplot(aes(fill = majorCluster), width = 0.6, outlier.shape = NA, alpha = 0.5) +
  geom_jitter(width = 0.2, height = 0, aes(color = majorCluster), alpha = 0.5) +
  scale_fill_manual(values = fill_colors) +
  scale_color_manual(values = fill_colors) +
  theme_minimal() +
  labs(title = "Transition Index\nin B cell subtypes",
       x = "Cell Type", y = "Transition Index") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 45, hjust = 1))
ggsave('./figures/Startrac_transition_B_subtypes_all_patients.pdf',
       plot = p_all, width = 3, height = 3)
# ======== Part 2: Stratified by Relapse status ========
# Loop through Relapse/Non-Relapse groups
for (relapse_group in unique(related_clones_plot$Relapse_label_barcode1)) {
  
  # Filter for current group
  related_clones_group <- subset(related_clones_plot,
                                 Relapse_label_barcode1 == relapse_group)
  
  # Prepare Startrac input
  startrac_input_group <- related_clones_group[, c(
    'barcode1', 'barcode2', 'Patient_barcode1', 'cellType_B_for_compare_barcode1'
  )]
  colnames(startrac_input_group) <- c("Cell_Name", "clone.id", "patient", "sampleType")
  
  startrac_input_group$clone.id <- paste0('NMOSD.', startrac_input_group$clone.id)
  startrac_input_group$stype <- 'B'
  startrac_input_group$majorCluster <- startrac_input_group$sampleType
  startrac_input_group$loc <- 'PBMC'
  startrac_input_group$patient <- as.character(startrac_input_group$patient)
  
  # Run Startrac
  result_group <- Startrac.run(startrac_input_group, proj = "NMOSD",
                               cores = NULL, verbose = FALSE)
  
  # Extract per-patient transition index
  transition_group <- result_group@cluster.data[, c('aid', 'majorCluster', 'tran')]
  transition_group <- subset(transition_group, aid != 'NMOSD')
  
  # Plot boxplot with fixed y-axis range for comparison
  p_group <- ggplot(transition_group, aes(x = majorCluster, y = tran)) +
    geom_boxplot(aes(fill = majorCluster), width = 0.6, outlier.shape = NA, alpha = 0.5) +
    geom_jitter(width = 0.2, height = 0, aes(color = majorCluster), alpha = 0.5) +
    scale_fill_manual(values = fill_colors) +
    scale_color_manual(values = fill_colors) +
    coord_cartesian(ylim = c(0, 0.45)) +  # Fixed y-axis for comparison
    theme_minimal() +
    labs(title = paste0(relapse_group, "\nTransition Index\nin B cell subtypes"),
         x = "Cell Type", y = "Transition Index") +
    theme(plot.title = element_text(hjust = 0.5),
          axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Save plot
  ggsave(paste0('./figures/Startrac_transition_B_subtypes_', relapse_group, '.pdf'),
         plot = p_group, width = 3, height = 3)
}

##############################################
# Baseline-overlapping PB_PC cell analysis
# Compare PB_PC cells with/without Baseline clone overlap
##############################################

library(Seurat)
library(dplyr)
library(ggplot2)

rm(list = ls())
gc()

# --- Load data ---
load('./data/barcode_overlap_with_baseline.Rdata')
load('./data/seurat_obj_B_with_BCR.Rdata')

seurat_obj_B$Patient_Time <- paste0(seurat_obj_B$Patient2, '_', seurat_obj_B$Time)
# Filter: keep PBMC only, exclude specific samples
seurat_obj_B <- seurat_obj_B[, seurat_obj_B$Sample_source == 'PBMC' &
                               !(seurat_obj_B$Patient_Time %in% c("P2-R_reinfused_1M",
                                                                  "P2-R_reinfused_3M",
                                                                  "P2-R_36M"))]
# Label Baseline-overlapping cells
seurat_obj_B$overlap_baseline <- ifelse(
  seurat_obj_B$barcode %in% related_clones_plot$barcode1,
  'Overlap', 'Non_Overlap'
)

# Visualize overlap on full B cell object
DimPlot(seurat_obj_B, group.by = 'overlap_baseline', 
        cols = c('grey', 'red'), pt.size = 2, order = c('Overlap', 'Non_Overlap'))

# ======== Focus on PB_PC cells (non-Baseline timepoints) ========
seurat_obj_PB_PC <- seurat_obj_B[, 
                                 seurat_obj_B$cellType_B_for_compare == 'PB_PC' & 
                                   seurat_obj_B$Time != 'Baseline'
]

# Visualize overlap in PB_PC subset
DimPlot(seurat_obj_PB_PC, group.by = 'overlap_baseline',
        cols = c('grey', 'red'), pt.size = 2, order = c('Overlap', 'Non_Overlap'))

# Extract Baseline-overlapping PB_PC cells
seurat_obj_PB_PC_overlap <- seurat_obj_PB_PC[, seurat_obj_PB_PC$overlap_baseline == 'Overlap']

# ======== Clonal expansion analysis ========
# Calculate clonotype expansion for overlapping PB_PC cells
clone_metadata <- seurat_obj_PB_PC_overlap@meta.data[, c(
  'raw_clonotype_id', 'Patient_Time', 'Patient', 'Time'
)]
clone_metadata <- na.omit(clone_metadata)

clonotype_summary_list <- list()

for (sample in unique(clone_metadata$Patient_Time)) {
  sample_data <- subset(clone_metadata, Patient_Time == sample)
  
  # Count clonotype frequency
  clonotype_counts <- sample_data %>%
    group_by(raw_clonotype_id) %>%
    summarise(count = n(), .groups = 'drop') %>%
    mutate(category = case_when(
      count == 1 ~ "1",
      count == 2 ~ "2",
      count >= 3 ~ ">=3"
    )) %>%
    group_by(category) %>%
    summarise(total_counts = sum(count), .groups = 'drop') %>%
    mutate(
      percent = total_counts / sum(total_counts) * 100,
      Patient_Time = sample,
      Patient = unique(sample_data$Patient),
      Time = unique(sample_data$Time)
    )
  
  clonotype_summary_list[[sample]] <- clonotype_counts
}

clonotype_summary_PB_PC_overlap <- bind_rows(clonotype_summary_list)

# ======== Differential expression analysis (commented for preservation) ========
Idents(seurat_obj_PB_PC) <- seurat_obj_PB_PC$overlap_baseline
deg_PB_PC_overlap_vs_nonoverlap <- FindMarkers(
  seurat_obj_PB_PC, ident.1 = 'Overlap', ident.2 = 'Non_Overlap',
  pseudocount.use = 0.1, logfc.threshold = 0
)

# ======== IGHV gene visualization ========
# Visualize IGHV3-30 expression overlaid with overlap status
FeaturePlot(seurat_obj_PB_PC, features = 'IGHV3-30', pt.size = 2) +
  DimPlot(seurat_obj_PB_PC, group.by = 'overlap_baseline',
          cols = c('grey', 'red'), pt.size = 2, order = c('Overlap', 'Non_Overlap'))

# IGHV3-30 and IGHV3-33 in overlapping cells
FeaturePlot(seurat_obj_PB_PC_overlap, features = 'IGHV3-30', pt.size = 2) +
  FeaturePlot(seurat_obj_PB_PC_overlap, features = 'IGHV3-33', pt.size = 2)

# Dotplot for IGHV genes across timepoints
DotPlot(seurat_obj_B, features = c('IGHV3-30', 'IGHV3-33', 'IGHV4-39'), 
        group.by = 'Time')

# --- Save results ---
# Uncomment to save DEG results and objects
# save(deg_PB_PC_overlap_vs_nonoverlap, seurat_obj_PB_PC, seurat_obj_PB_PC_overlap,
#      file = './data/PB_PC_overlap_analysis_results.Rdata')

##############################################
# Baseline-overlapping Bm cell analysis
# Compare Bm cells with/without Baseline clone overlap
# Includes clonotype expansion comparison
##############################################

library(Seurat)
library(dplyr)
library(ggplot2)

rm(list = ls())
gc()

# --- Load data ---
load('./data/barcode_overlap_with_baseline.Rdata')
load('./data/seurat_obj_B_with_BCR.Rdata')

seurat_obj_B$Patient_Time <- paste0(seurat_obj_B$Patient2, '_', seurat_obj_B$Time)
# Filter: keep PBMC only, exclude specific samples
seurat_obj_B <- seurat_obj_B[, seurat_obj_B$Sample_source == 'PBMC' &
                               !(seurat_obj_B$Patient_Time %in% c("P2-R_reinfused_1M",
                                                                  "P2-R_reinfused_3M",
                                                                  "P2-R_36M"))]
# Label Baseline-overlapping cells
seurat_obj_B$overlap_baseline <- ifelse(
  seurat_obj_B$barcode %in% related_clones_plot$barcode1,
  'Overlap', 'Non_Overlap'
)

# ======== Focus on Bm cells (non-Baseline timepoints) ========
seurat_obj_Bm <- seurat_obj_B[, 
                              seurat_obj_B$cellType_B_for_compare == 'Bm' & 
                                seurat_obj_B$Time != 'Baseline'
]

# Visualize overlap in Bm subset
DimPlot(seurat_obj_Bm, group.by = 'overlap_baseline',
        cols = c('grey', 'red'), pt.size = 2, order = c('Overlap', 'Non_Overlap'))

# Extract Baseline-overlapping Bm cells
seurat_obj_Bm_overlap <- seurat_obj_Bm[, seurat_obj_Bm$overlap_baseline == 'Overlap']

# ======== Clonal expansion: Non-overlapping Bm cells ========
clone_metadata_nonoverlap <- seurat_obj_Bm[, seurat_obj_Bm$overlap_baseline == 'Non_Overlap']@meta.data[,
                                                                                                        c('raw_clonotype_id', 'Patient_Time', 'Patient', 'Time')
]
clone_metadata_nonoverlap <- na.omit(clone_metadata_nonoverlap)

clonotype_summary_list_nonoverlap <- list()

for (sample in unique(clone_metadata_nonoverlap$Patient_Time)) {
  sample_data <- subset(clone_metadata_nonoverlap, Patient_Time == sample)
  
  clonotype_counts <- sample_data %>%
    group_by(raw_clonotype_id) %>%
    summarise(count = n(), .groups = 'drop') %>%
    mutate(category = case_when(
      count == 1 ~ "1",
      count == 2 ~ "2",
      count >= 3 ~ ">=3"
    )) %>%
    group_by(category) %>%
    summarise(total_counts = sum(count), .groups = 'drop')
  
  if (nrow(clonotype_counts) == 0) next
  
  clonotype_counts <- clonotype_counts %>%
    mutate(
      percent = total_counts / sum(total_counts) * 100,
      Patient_Time = sample,
      Patient = unique(sample_data$Patient),
      Time = unique(sample_data$Time)
    )
  
  clonotype_summary_list_nonoverlap[[sample]] <- clonotype_counts
}

clonotype_summary_nonoverlap <- bind_rows(clonotype_summary_list_nonoverlap) %>%
  group_by(category) %>%
  summarise(counts = sum(total_counts), .groups = 'drop') %>%
  mutate(percent = counts / sum(counts) * 100, overlap = 'Non_Overlap')
colnames(clonotype_summary_nonoverlap)[1] <- 'Clonetypes'

# ======== Clonal expansion: Overlapping Bm cells ========
clone_metadata_overlap <- seurat_obj_Bm_overlap@meta.data[,
                                                          c('raw_clonotype_id', 'Patient_Time', 'Patient', 'Time')
]
clone_metadata_overlap <- na.omit(clone_metadata_overlap)

clonotype_summary_list_overlap <- list()

for (sample in unique(clone_metadata_overlap$Patient_Time)) {
  sample_data <- subset(clone_metadata_overlap, Patient_Time == sample)
  
  clonotype_counts <- sample_data %>%
    group_by(raw_clonotype_id) %>%
    summarise(count = n(), .groups = 'drop') %>%
    mutate(category = case_when(
      count == 1 ~ "1",
      count == 2 ~ "2",
      count >= 3 ~ ">=3"
    )) %>%
    group_by(category) %>%
    summarise(total_counts = sum(count), .groups = 'drop')
  
  if (nrow(clonotype_counts) == 0) next
  
  clonotype_counts <- clonotype_counts %>%
    mutate(
      percent = total_counts / sum(total_counts) * 100,
      Patient_Time = sample,
      Patient = unique(sample_data$Patient),
      Time = unique(sample_data$Time)
    )
  
  clonotype_summary_list_overlap[[sample]] <- clonotype_counts
}

clonotype_summary_overlap <- bind_rows(clonotype_summary_list_overlap) %>%
  group_by(category) %>%
  summarise(counts = sum(total_counts), .groups = 'drop') %>%
  mutate(percent = counts / sum(counts) * 100, overlap = 'Overlap')
colnames(clonotype_summary_overlap)[1] <- 'Clonetypes'

# ======== Combine and visualize clonotype expansion ========
clonotype_comparison <- rbind(clonotype_summary_nonoverlap, clonotype_summary_overlap)
clonotype_comparison$Clonetypes <- factor(clonotype_comparison$Clonetypes, 
                                          levels = c('1', '2', '>=3'))

color_mapping <- c("1" = "#2f83c3", "2" = "#e35717", ">=3" = "#f3a811")

p_clonotype <- ggplot(clonotype_comparison, aes(x = overlap, y = percent, fill = Clonetypes)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = color_mapping) +
  labs(x = NULL, y = "% Clonetypes", fill = "Clonetypes") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black")
  )

ggsave('./figures/clonotype_expansion_Bm_overlap_comparison.pdf',
       plot = p_clonotype, width = 2.4, height = 3)

# ======== Differential expression analysis (commented for preservation) ========
# Idents(seurat_obj_Bm) <- seurat_obj_Bm$overlap_baseline
# deg_Bm_overlap_vs_nonoverlap <- FindMarkers(
#   seurat_obj_Bm, ident.1 = 'Overlap', ident.2 = 'Non_Overlap',
#   pseudocount.use = 0.1, logfc.threshold = 0
# )

# ======== IGHV gene visualization ========
FeaturePlot(seurat_obj_Bm, features = 'IGHV3-30', pt.size = 2) +
  DimPlot(seurat_obj_Bm, group.by = 'overlap_baseline',
          cols = c('grey', 'red'), pt.size = 2, order = c('Overlap', 'Non_Overlap'))

FeaturePlot(seurat_obj_Bm_overlap, features = 'IGHV3-30', pt.size = 2) +
  FeaturePlot(seurat_obj_Bm_overlap, features = 'IGHV3-33', pt.size = 2)

DotPlot(seurat_obj_B, features = c('IGHV3-30', 'IGHV3-33', 'IGHV4-39'), 
        group.by = 'Time')

# --- Save results ---
# Uncomment to save analysis results
# save(deg_Bm_overlap_vs_nonoverlap, seurat_obj_Bm, seurat_obj_Bm_overlap,
#      clonotype_comparison, file = './data/Bm_overlap_analysis_results.Rdata')

##############################################
# Differential expression volcano plots for Baseline-overlapping cells
# Part 1: Bm cells; Part 2: PB_PC cells
# Exclude BCR genes to focus on non-BCR markers
##############################################
library(Seurat)
library(dplyr)
library(ggplot2)
# ======== Extract BCR gene names ========
# Get all genes from RNA assay
gene_names <- rownames(seurat_obj_B@assays$RNA)
# Extract immunoglobulin genes by pattern matching
ig_genes <- grep("^IG", gene_names, value = TRUE, ignore.case = FALSE)
igh_genes <- grep("^IGH", gene_names, value = TRUE, ignore.case = FALSE)
igl_genes <- grep("^IGL", gene_names, value = TRUE, ignore.case = FALSE)
igk_genes <- grep("^IGK", gene_names, value = TRUE, ignore.case = FALSE)
# Check for non-BCR genes with "IG" prefix
non_bcr_ig_genes <- ig_genes[!(ig_genes %in% c(igk_genes, igh_genes, igl_genes))]
# Expected: IGLON5, IGHMBP2 (not true BCR genes)
# Compile BCR gene list and exclude false positives
BCR_gene <- c(igk_genes, igh_genes, igl_genes)
BCR_gene <- BCR_gene[!(BCR_gene %in% c('IGLON5', 'IGHMBP2'))]
# Save BCR gene list for future use
save(BCR_gene, file = './data/BCR_genes_for_filtering.Rdata')
# ======== Part 1: Volcano plot for Bm overlap vs non-overlap ========
# Load DEG results from previous analysis
load('./data/Bm_overlap_analysis_results.Rdata')
# Contains: deg_Bm_overlap_vs_nonoverlap, seurat_obj_Bm, seurat_obj_Bm_overlap, clonotype_comparison
# Remove BCR genes from DEG results
deg_Bm_no_BCR <- deg_Bm_overlap_vs_nonoverlap[
  !(rownames(deg_Bm_overlap_vs_nonoverlap) %in% BCR_gene), 
]
# Prepare data for volcano plot
deg_Bm_no_BCR$gene <- rownames(deg_Bm_no_BCR)
deg_Bm_no_BCR$log10_pval <- -log10(deg_Bm_no_BCR$p_val)
deg_Bm_no_BCR$significance <- ifelse(
  deg_Bm_no_BCR$p_val < 0.05 & abs(deg_Bm_no_BCR$avg_log2FC) > 0.5,
  ifelse(deg_Bm_no_BCR$avg_log2FC > 0, "Up", "Down"),
  "Not Sig"
)
# Select top 5 up/down-regulated genes for labeling
top_up_Bm <- deg_Bm_no_BCR %>%
  filter(p_val < 0.05, avg_log2FC > 0.5) %>%
  top_n(5, wt = avg_log2FC)
top_down_Bm <- deg_Bm_no_BCR %>%
  filter(p_val < 0.05, avg_log2FC < -0.5) %>%
  top_n(-5, wt = avg_log2FC)
label_genes_Bm <- rbind(top_up_Bm, top_down_Bm)
# Plot volcano for Bm
p_volcano_Bm <- ggplot(deg_Bm_no_BCR, aes(x = avg_log2FC, y = log10_pval)) +
  geom_point(aes(color = significance), alpha = 0.6, size = 0.5) +
  scale_color_manual(values = c("Down" = "blue", "Not Sig" = "grey", "Up" = "red")) +
  geom_text(data = label_genes_Bm, aes(label = gene), size = 1.5, nudge_y = 0.25) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  scale_x_continuous(limits = c(-1.5, 1.8)) +
  labs(x = "log2(Fold Change)", y = "-log10(P-value)", color = "Change") +
  theme_minimal()
ggsave('./figures/volcano_Bm_overlap_vs_nonoverlap_no_BCR.pdf',
       plot = p_volcano_Bm, width = 4, height = 3)
# ======== Part 2: Volcano plot for PB_PC overlap vs non-overlap ========
# Load DEG results from previous analysis
load('./data/PB_PC_overlap_analysis_results.Rdata')
# Contains: deg_PB_PC_overlap_vs_nonoverlap, seurat_obj_PB_PC, seurat_obj_PB_PC_overlap
# Remove BCR genes from DEG results
deg_PB_PC_no_BCR <- deg_PB_PC_overlap_vs_nonoverlap[
  !(rownames(deg_PB_PC_overlap_vs_nonoverlap) %in% BCR_gene), 
]
# Prepare data for volcano plot
deg_PB_PC_no_BCR$gene <- rownames(deg_PB_PC_no_BCR)
deg_PB_PC_no_BCR$log10_pval <- -log10(deg_PB_PC_no_BCR$p_val)
deg_PB_PC_no_BCR$significance <- ifelse(
  deg_PB_PC_no_BCR$p_val < 0.05 & abs(deg_PB_PC_no_BCR$avg_log2FC) > 0.5,
  ifelse(deg_PB_PC_no_BCR$avg_log2FC > 0, "Up", "Down"),
  "Not Sig"
)
# Select top 5 up/down-regulated genes for labeling
top_up_PB_PC <- deg_PB_PC_no_BCR %>%
  filter(p_val < 0.05, avg_log2FC > 0.5) %>%
  top_n(5, wt = avg_log2FC)
top_down_PB_PC <- deg_PB_PC_no_BCR %>%
  filter(p_val < 0.05, avg_log2FC < -0.5) %>%
  top_n(-5, wt = avg_log2FC)
label_genes_PB_PC <- rbind(top_up_PB_PC, top_down_PB_PC)
# Plot volcano for PB_PC
p_volcano_PB_PC <- ggplot(deg_PB_PC_no_BCR, aes(x = avg_log2FC, y = log10_pval)) +
  geom_point(aes(color = significance), alpha = 0.6, size = 0.5) +
  scale_color_manual(values = c("Down" = "blue", "Not Sig" = "grey", "Up" = "red")) +
  geom_text(data = label_genes_PB_PC, aes(label = gene), size = 1.5, nudge_y = 0.25) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  scale_x_continuous(limits = c(-2.5, 3.5)) +
  labs(x = "log2(Fold Change)", y = "-log10(P-value)", color = "Change") +
  theme_minimal()
ggsave('./figures/volcano_PB_PC_overlap_vs_nonoverlap_no_BCR.pdf',
       plot = p_volcano_PB_PC, width = 4, height = 3)
# --- Save filtered DEG tables ---
# save(deg_Bm_no_BCR, deg_PB_PC_no_BCR, BCR_gene,
#      file = './data/deg_overlap_no_BCR_results.Rdata')

##############################################
# GSEA enrichment analysis for Baseline-overlapping Bm cells
# Gene sets: GO:BP (C5) and Immunologic signatures (C7)
# Exclude BCR genes from input gene list
##############################################
library(clusterProfiler)
library(msigdbr)
library(fgsea)
library(ggplot2)
library(dplyr)
library(tibble)
library(stringr)
rm(list = ls())
gc()
# ======== Load gene sets from MSigDB ========
# GO Biological Process (C5:BP)
mdf_C5 <- msigdbr(species = 'Homo sapiens', category = 'C5')
mdf_GOBP <- subset(mdf_C5, mdf_C5$gs_subcat == 'GO:BP')
mdf_GOBP <- split(x = mdf_GOBP$gene_symbol, f = mdf_GOBP$gs_name)
# Immunologic signatures (C7)
mdf_C7 <- msigdbr(species = 'Homo sapiens', category = 'C7')
mdf_C7 <- split(x = mdf_C7$gene_symbol, f = mdf_C7$gs_name)
# ======== Prepare ranked gene list for Bm overlap vs non-overlap ========
# Load BCR genes and DEG results
load('./data/BCR_genes_for_filtering.Rdata')
load('./data/Bm_overlap_analysis_results.Rdata')
# Contains: deg_Bm_overlap_vs_nonoverlap
# Remove BCR genes
deg_Bm_no_BCR <- deg_Bm_overlap_vs_nonoverlap[
  !(rownames(deg_Bm_overlap_vs_nonoverlap) %in% BCR_gene), 
]
# Rank genes by log2FC (descending order)
deg_Bm_ranked <- deg_Bm_no_BCR %>%
  arrange(desc(avg_log2FC)) %>%
  mutate(gene = rownames(.)) %>%
  dplyr::select(gene, avg_log2FC)
gene_rank_Bm <- deframe(deg_Bm_ranked)
# ======== Run GSEA on GO:BP gene sets ========
fgsea_res_GOBP <- fgsea(pathways = mdf_GOBP, stats = gene_rank_Bm, nperm = 10000)
fgsea_res_GOBP <- arrange(fgsea_res_GOBP, desc(NES))
# Filter significant pathways (p < 0.05)
fgsea_res_GOBP_sig <- fgsea_res_GOBP %>%
  filter(pval < 0.05) %>%
  mutate(
    pathway = gsub("^GOBP_", "", pathway),  # Remove prefix for cleaner display
    leadingEdge = as.character(leadingEdge)
  )
write.csv(fgsea_res_GOBP_sig, 
          file = './results/GSEA_GOBP_Bm_overlap_vs_nonoverlap.csv',
          row.names = FALSE)
# ======== Run GSEA on C7 gene sets ========
fgsea_res_C7 <- fgsea(pathways = mdf_C7, stats = gene_rank_Bm, nperm = 10000)
fgsea_res_C7 <- arrange(fgsea_res_C7, desc(NES))
fgsea_res_C7_sig <- fgsea_res_C7 %>%
  filter(pval < 0.05) %>%
  mutate(leadingEdge = as.character(leadingEdge))
write.csv(fgsea_res_C7_sig, 
          file = './results/GSEA_C7_Bm_overlap_vs_nonoverlap.csv',
          row.names = FALSE)
# ======== Visualize top 30 GO:BP pathways ========
top_GOBP <- head(fgsea_res_GOBP_sig, n = 30)
p_GOBP <- ggplot(top_GOBP, 
                 aes(x = reorder(pathway, -pval), y = -log10(pval), color = NES)) +
  geom_point(size = 4) +
  coord_flip() +
  scale_color_gradient(low = "#FF7777", high = "red") +
  labs(
    x = NULL,
    y = "-log10(P-value)",
    color = "NES",
    title = "GO:BP Enrichment in Baseline-overlapping Bm"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 10),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right"
  )
ggsave('./figures/GSEA_GOBP_Bm_overlap_dotplot.pdf',
       plot = p_GOBP, width = 10, height = 3.5)
# ======== Visualize top 20 C7 pathways ========
top_C7 <- head(fgsea_res_C7_sig, n = 20)
p_C7 <- ggplot(top_C7, 
               aes(x = reorder(pathway, -pval), y = -log10(pval), color = NES)) +
  geom_point(size = 4) +
  coord_flip() +
  scale_color_gradient(low = "#FF7777", high = "red") +
  labs(
    x = NULL,
    y = "-log10(P-value)",
    color = "NES",
    title = "C7 Immunologic Signature Enrichment in Baseline-overlapping Bm"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 10),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right"
  )
ggsave('./figures/GSEA_C7_Bm_overlap_dotplot.pdf',
       plot = p_C7, width = 7, height = 3.5)
# ======== Generate enrichment plots for top GO:BP pathways ========
dir.create('./figures/GSEA_enrichment_plots/', recursive = TRUE, showWarnings = FALSE)
for (pathway_name in top_GOBP$pathway) {
  pathway_data <- top_GOBP %>% filter(pathway == pathway_name)
  pathway_fullname <- paste0('GOBP_', pathway_name)
  
  # Extract NES and p-value for annotation
  NES_value <- signif(pathway_data$NES, 3)
  pval_value <- signif(pathway_data$pval, 3)
  
  # Plot enrichment curve
  p_enrichment <- plotEnrichment(mdf_GOBP[[pathway_fullname]], gene_rank_Bm) +
    geom_line(linewidth = 1.5, color = '#EE6666') +
    labs(title = pathway_name) +
    annotate(
      "label",
      x = 0, y = Inf,
      label = paste0('P = ', pval_value, '  NES = ', NES_value),
      hjust = -0.1, vjust = 1.5,
      size = 3
    ) +
    theme(plot.title = element_text(size = 10, face = "bold"))
  
  # Save individual enrichment plot
  ggsave(
    paste0('./figures/GSEA_enrichment_plots/Bm_', 
           gsub("[^A-Za-z0-9_]", "_", pathway_name), '.pdf'),
    plot = p_enrichment,
    width = 4, height = 2
  )
}
# --- Save GSEA results ---
# save(fgsea_res_GOBP_sig, fgsea_res_C7_sig, gene_rank_Bm,
#      file = './data/GSEA_Bm_overlap_results.Rdata')

##############################################
# GSEA enrichment analysis for Baseline-overlapping PB_PC cells
# Gene sets: GO:BP (C5) and Immunologic signatures (C7)
# Exclude BCR genes, use only DEGs with |log2FC| > 0.5
##############################################
library(clusterProfiler)
library(msigdbr)
library(fgsea)
library(ggplot2)
library(dplyr)
library(tibble)
library(stringr)
rm(list = ls())
gc()
# ======== Load gene sets from MSigDB ========
# GO Biological Process (C5:BP)
mdf_C5 <- msigdbr(species = 'Homo sapiens', category = 'C5')
mdf_GOBP <- subset(mdf_C5, mdf_C5$gs_subcat == 'GO:BP')
mdf_GOBP <- split(x = mdf_GOBP$gene_symbol, f = mdf_GOBP$gs_name)
# Immunologic signatures (C7)
mdf_C7 <- msigdbr(species = 'Homo sapiens', category = 'C7')
mdf_C7 <- split(x = mdf_C7$gene_symbol, f = mdf_C7$gs_name)
# ======== Prepare ranked gene list for PB_PC overlap vs non-overlap ========
# Load BCR genes and DEG results
load('./data/BCR_genes_for_filtering.Rdata')
load('./data/PB_PC_overlap_analysis_results.Rdata')
# Contains: deg_PB_PC_overlap_vs_nonoverlap
# Remove BCR genes
deg_PB_PC_no_BCR <- deg_PB_PC_overlap_vs_nonoverlap[
  !(rownames(deg_PB_PC_overlap_vs_nonoverlap) %in% BCR_gene), 
]
# Rank genes by log2FC (descending order)
# Filter for significant DEGs: |log2FC| > 0.5
deg_PB_PC_ranked <- deg_PB_PC_no_BCR %>%
  filter(abs(avg_log2FC) > 0.5) %>%
  arrange(desc(avg_log2FC)) %>%
  mutate(gene = rownames(.)) %>%
  dplyr::select(gene, avg_log2FC)
gene_rank_PB_PC <- deframe(deg_PB_PC_ranked)
# ======== Run GSEA on GO:BP gene sets ========
fgsea_res_GOBP <- fgsea(pathways = mdf_GOBP, stats = gene_rank_PB_PC, nperm = 10000)
fgsea_res_GOBP <- arrange(fgsea_res_GOBP, desc(NES))
# Filter significant pathways (p < 0.05)
fgsea_res_GOBP_sig <- fgsea_res_GOBP %>%
  filter(pval < 0.05) %>%
  mutate(
    pathway = gsub("^GOBP_", "", pathway),  # Remove prefix for cleaner display
    leadingEdge = as.character(leadingEdge)
  )
write.csv(fgsea_res_GOBP_sig, 
          file = './results/GSEA_GOBP_PB_PC_overlap_vs_nonoverlap_DEG.csv',
          row.names = FALSE)
# ======== Run GSEA on C7 gene sets ========
fgsea_res_C7 <- fgsea(pathways = mdf_C7, stats = gene_rank_PB_PC, nperm = 10000)
fgsea_res_C7 <- arrange(fgsea_res_C7, desc(NES))
fgsea_res_C7_sig <- fgsea_res_C7 %>%
  filter(pval < 0.05) %>%
  mutate(leadingEdge = as.character(leadingEdge))
write.csv(fgsea_res_C7_sig, 
          file = './results/GSEA_C7_PB_PC_overlap_vs_nonoverlap_DEG.csv',
          row.names = FALSE)
# ======== Visualize top 30 GO:BP pathways ========
top_GOBP <- head(fgsea_res_GOBP_sig, n = 30)
p_GOBP <- ggplot(top_GOBP, 
                 aes(x = reorder(pathway, -pval), y = -log10(pval), color = NES)) +
  geom_point(size = 4) +
  coord_flip() +
  scale_color_gradient(low = "#FF7777", high = "red") +
  labs(
    x = NULL,
    y = "-log10(P-value)",
    color = "NES",
    title = "GO:BP Enrichment in Baseline-overlapping PB_PC"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 10),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right"
  )
ggsave('./figures/GSEA_GOBP_PB_PC_overlap_dotplot.pdf',
       plot = p_GOBP, width = 10, height = 3.5)
# ======== Generate enrichment plots for top GO:BP pathways ========
dir.create('./figures/GSEA_enrichment_plots/', recursive = TRUE, showWarnings = FALSE)
for (pathway_name in top_GOBP$pathway) {
  pathway_data <- top_GOBP %>% filter(pathway == pathway_name)
  pathway_fullname <- paste0('GOBP_', pathway_name)
  
  # Extract NES and p-value for annotation
  NES_value <- signif(pathway_data$NES, 3)
  pval_value <- signif(pathway_data$pval, 3)
  
  # Plot enrichment curve
  p_enrichment <- plotEnrichment(mdf_GOBP[[pathway_fullname]], gene_rank_PB_PC) +
    geom_line(linewidth = 1.5, color = '#EE6666') +
    labs(title = pathway_name) +
    annotate(
      "label",
      x = 0, y = Inf,
      label = paste0('P = ', pval_value, '  NES = ', NES_value),
      hjust = -0.1, vjust = 1.5,
      size = 3
    ) +
    theme(plot.title = element_text(size = 10, face = "bold"))
  
  # Save individual enrichment plot
  ggsave(
    paste0('./figures/GSEA_enrichment_plots/PB_PC_', 
           gsub("[^A-Za-z0-9_]", "_", pathway_name), '.pdf'),
    plot = p_enrichment,
    width = 4, height = 2
  )
}
#--- Save GSEA results ---
save(fgsea_res_GOBP_sig, fgsea_res_C7_sig, gene_rank_PB_PC,
     file = './data/GSEA_PB_PC_overlap_results.Rdata')



### Figure4&FigureS4
##############################################
# PhIP-seq positive peptides counts and EFsum comparison
# Compare non-relapse vs relapse across time points in blood and CSF
##############################################
library(dplyr)
library(ggplot2)
library(tidyr)

dir.create('./figures', showWarnings = FALSE, recursive = TRUE)
dir.create('./results',  showWarnings = FALSE, recursive = TRUE)

dat_all <- read.csv("./data/Phipseq-positivePeptide.csv", check.names = FALSE)

#--- Loop through tissue types ---
for (tissue in c('blood','CSF')) {
  
  # --- Subset data ---
  dat <- dat_all %>% filter(.data$tissue == .env$tissue)
  
  # --- Reshape to long format ---
  dat_long <- dat %>%
    pivot_longer(
      cols = c("BL", "6M", "1Y", "1.5Y", "2.5Y"),
      names_to  = "Time",
      values_to = "Value"
    ) %>%
    filter(!is.na(Value)) %>%
    mutate(
      Time = factor(Time, levels = c("BL", "6M", "1Y", "1.5Y", "2.5Y"))
    )
  
  # --- Add group count ---
  dat_long2 <- dat_long %>%
    group_by(Time) %>%
    mutate(n_group = n_distinct(Group)) %>%
    ungroup()
  
  #--- Blood: two-group comparison across all timepoints ---
  if (tissue == 'blood') {
    
    df_1 <- dat_long2
    
    p <- ggplot() +
      stat_boxplot(
        data = df_1,
        geom  = "errorbar",
        aes(x = Time, y = Value, color = Group),
        width = 0.3,
        size  = 0.6,
        coef  = 100,
        position = position_dodge(width = 0.9)
      ) +
      geom_boxplot(
        data = df_1,
        aes(x = Time, y = Value, color = Group),
        position = position_dodge(width = 0.9),
        width = 0.8,
        size = 0.8,
        fatten = 1,
        outlier.shape = NA
      ) +
      geom_jitter(
        data = dat_long2,
        aes(x = Time, y = Value, fill = Group),
        position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.9),
        size = 2.5,
        shape = 21,
        color = NA
      ) +
      scale_fill_manual(values = c("R"="#DB423F","NR"="#41539B")) +
      scale_color_manual(values = c("R"="#DB423F","NR"="#41539B")) +
      theme_classic(base_size = 14) +
      labs(x = "Timepoint", y = "Positive peptide number / EFsum") +
      theme(legend.position = "top")
  }
  
  #--- CSF: mixed group availability across timepoints ---
  if (tissue == 'CSF') {
    
    df_1 <- dat_long2 %>% filter(Time %in% c('BL','6M','1Y'))
    df_2 <- dat_long2 %>% filter(Time == '1.5Y')   # single group
    df_3 <- dat_long2 %>% filter(Time == '2.5Y')
    
    p <- ggplot() +
      # --- Two-group timepoints ---
      stat_boxplot(
        data = df_1,
        geom = "errorbar",
        aes(x = Time, y = Value, color = Group),
        width = 0.3,
        size = 0.6,
        coef = 100,
        position = position_dodge(width = 0.9)
      ) +
      geom_boxplot(
        data = df_1,
        aes(x = Time, y = Value, color = Group),
        position = position_dodge(width = 0.9),
        width = 0.8,
        size = 0.6,
        fatten = 1.5,
        outlier.shape = NA
      ) +
      # --- Single-group timepoint ---
      stat_boxplot(
        data = df_2,
        geom = "errorbar",
        aes(x = Time, y = Value, color = Group),
        width = 0.15,
        size = 0.6,
        coef = 100
      ) +
      geom_boxplot(
        data = df_2,
        aes(x = Time, y = Value, color = Group),
        width = 0.4,
        size = 0.6,
        fatten = 1.5,
        outlier.shape = NA
      ) +
      # --- Two-group again ---
      stat_boxplot(
        data = df_3,
        geom = "errorbar",
        aes(x = Time, y = Value, color = Group),
        width = 0.3,
        size = 0.6,
        coef = 100,
        position = position_dodge(width = 0.9)
      ) +
      geom_boxplot(
        data = df_3,
        aes(x = Time, y = Value, color = Group),
        position = position_dodge(width = 0.9),
        width = 0.8,
        size = 0.6,
        fatten = 1.5,
        outlier.shape = NA
      ) +
      geom_jitter(
        data = dat_long2,
        aes(x = Time, y = Value, fill = Group),
        position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.9),
        size = 2,
        shape = 21,
        color = NA
      ) +
      scale_fill_manual(values = c("R"="#DB423F","NR"="#41539B")) +
      scale_color_manual(values = c("R"="#DB423F","NR"="#41539B")) +
      theme_classic(base_size = 14) +
      labs(x = "Timepoint", y = "Positive peptide number / EFsum") +
      theme(legend.position = "top")
  }
  ggsave(
    filename = paste0('./figures/Boxplot_', tissue, '_positivePeptide.pdf'),
    plot = p,
    width = 7,
    height = 5
  )
}

##############################################
# Calculation of NMO ARscores and comparison across time points
##############################################
library(tidyverse)
library(fitdistrplus)
library(limma)

`%nin%` <- Negate(`%in%`)
# Gamma distribution Z-score conversion function
zscoreGamma <- function(x, shape, rate) {
  # Compute Gamma CDF and map to standard normal quantile
  p <- pgamma(x, shape = shape, rate = rate)
  # Truncate extremes to avoid Inf
  p <- pmax(p, 1e-300)
  p <- pmin(p, 1 - 1e-300)
  qnorm(p)
}

# ARscore Definition
calc_scores <- function(norm_log, all_peptide_fcs, positives, exclusion_method = "genus") {
  print("running ARscore algorithm")
  representations <- c(
    30, 60, 120, 240,
    480, 960, 1960,
    3920, 7840
  )
  all_peptide_fcs <- all_peptide_fcs %>% mutate(fc = (value))
  if(exclusion_method == "species" | exclusion_method == "group"){
    all_peptide_fcs <- all_peptide_fcs %>% 
      filter(taxon_species %nin% positives$taxon_species)
  } else {
    all_peptide_fcs <- all_peptide_fcs %>% 
      filter(taxon_genus %nin% positives$taxon_genus)
  }
  distributions <- data.frame(matrix(nrow = length(representations), ncol = 1000))
  row.names(distributions) <- representations
  # Calculate random distributions
  set.seed(120)
  for(i in c(1:length(representations))){
    n = row.names(distributions)[i]
    for(j in c(1:1000)){
      distributions[i, j] = mean(sample(all_peptide_fcs$fc, as.numeric(n), replace = TRUE))
      if(distributions[i, j] == 0) {distributions[i,j] = .001} 
    }
    distributions[i, 1000] = mean(all_peptide_fcs$fc)
  }
  # Model random distributions as a gamma distribution
  dist_info <- distributions[,c(1, 2, 3)]
  names(dist_info) <- c("total_peps", "shape", "rate")
  for(i in c(1:length(representations))){
    dist_info[i, 1] <- row.names(dist_info)[i] %>% as.numeric()
    gammafit  <-  fitdist(distributions[i,] %>% t() %>% as.numeric(), "gamma")
    dist_info[i, 2] <- gammafit[["estimate"]][["shape"]]
    dist_info[i, 3] <- gammafit[["estimate"]][["rate"]]
  }
  dist_info <- dist_info %>% mutate(mean = shape / rate) %>%
    mutate(variance = shape / rate^2)
  # Gamma distribution parameters vary with n
  #shape_lm <- lm(log10(shape) ~ I(log10(total_peps)), data = dist_info)
  shape_spline <- smooth.spline(x = log10(dist_info$total_peps), y = log10(dist_info$shape), spar = .5)
  #rate_lm <- lm(log10(rate) ~ I(log10(total_peps)), data = dist_info)
  rate_spline <- smooth.spline(x = log10(dist_info$total_peps), y = log10(dist_info$rate), spar = .5)
  #mean_lm <- lm(log10(mean) ~ I(log10(total_peps)), data = dist_info)
  mean_spline <- smooth.spline(x = log10(dist_info$total_peps), y = log10(dist_info$mean), spar = .5)
  # Add distribution info to norm_log
  norm_log <- norm_log %>%
    mutate(shape = 10^(predict(shape_spline, log10(total_peps))$y),
           rate = 10^(predict(rate_spline, log10(total_peps))$y)) %>%
    mutate(mean = shape / rate) %>%
    mutate(variance = shape / rate^2)
  # Calculate scores and p values
  norm_log <- norm_log %>%
    mutate(ARscore = zscoreGamma(score_norm, shape = shape / sqrt(total_peps), rate = rate / sqrt(total_peps)),
           virus_fc = score_norm / mean) %>%
    mutate(ARscore = ifelse(ARscore < -10, -10, ARscore)) %>%
    mutate(p_val = -log10((1-pnorm(abs(zscoreGamma(score_norm, shape = shape, rate = rate)))))) %>%
    mutate(p_val = ifelse(p_val>15, 15, p_val))
  return(norm_log)
}
iterative_scores <- function(norm_log_1, all_peptide_fcs_1, max_iterations = 10,
                             p_cutoff = -log10(.0001), score_cutoff = 2,
                             exclusion_method_1 = "genus") {
  iterations = 0
  positives_1 = norm_log_1 %>% filter(FALSE)
  positives_output = list()
  while(iterations < max_iterations) {
    print(paste0("iteration ", iterations + 1))
    scores <- calc_scores(norm_log = norm_log_1, all_peptide_fcs = all_peptide_fcs_1, positives = positives_1,
                          exclusion_method = exclusion_method_1)
    # Update variables
    positives_2 <- scores %>% filter(p_val == 15) %>% filter(ARscore > 0) #12/02/23 added second internal criteria
    positives_1 <- scores %>% filter(p_val > p_cutoff) %>% filter(ARscore > score_cutoff) %>% full_join(positives_2, 
                                                                                                        join_by(taxon_species, taxon_genus, sample_id, total_peps, score, score_norm, shape, 
                                                                                                                rate, mean, variance, ARscore, virus_fc, p_val))
    positives_output[[iterations+1]] <- positives_1
    # Add break if no new positives
    if(iterations > 0) {
      if((positives_1$taxon_species %>% length()) <= (positives_output[[iterations]]$taxon_species %>% length())) {
        iterations <- iterations + 10
      }
    }
    iterations <- iterations + 1
  }
  outputs <- list()
  outputs[[1]] <- scores
  outputs[[2]] <- positives_output
  return(outputs) 
}
# Calculate Aggregate Reactivity Scores
ARscore_algorithm <- function(hfc = NULL, fc, set_max_iterations = 10,
                              set_p_cutoff = -log10(.0001), set_score_cutoff = 2,
                              required_number_of_peptides = 50,
                              exclusion_method = "genus") {
  ## Peptides that have hits in beads
  if(!is.null(hfc)){
    bad_beads <- hfc %>% dplyr::select(pep_aa,contains('BEADS'),contains('Beads'),contains('beads')) %>% pivot_longer(-pep_aa) %>%
      filter(value > 1) %>% dplyr::select(pep_aa) %>% pull()
    ### Fold change ###
    d1 <- fc
    ## Make longform dataframe out of fc, no longer floored fc at 1
    d2 <- d1 %>% filter(pep_aa %nin% bad_beads) %>% 
      dplyr::select(-contains('BEADS'), -contains('Beads'), -contains('beads')) %>%
      #common pulldowns. Has to be edited in some screens
      pivot_longer(cols = c(contains('X_')),names_to = 'sample_id')
  } else {
    d1 <- fc
    d2 <- d1 %>% 
      dplyr::select(-contains('BEADS'), -contains('Beads'), -contains('beads')) %>%
      # Common pulldowns. Has to be edited in some screens
      pivot_longer(cols = c(contains('X_')),names_to = 'sample_id')
  }
  ids <- d2 %>% dplyr::select(sample_id) %>% unique()
  d4 <- d2 %>% group_by(taxon_species, taxon_genus, sample_id) %>% summarise(score = sum((value))) %>% left_join(ids)
  d4_2 <- d2 %>% group_by(taxon_species, taxon_genus, sample_id) %>% summarise(total_peps = n()) %>%
    left_join(ids) %>% left_join(d4) %>% mutate(score = ifelse(is.na(score), 0, score))
  d4_2 <- d4_2 %>% mutate(score_norm = score / total_peps) %>% filter(total_peps >= required_number_of_peptides)
  algorithm_output <- list()
  for(R in c(1:length(ids$sample_id))) {
    print(R)
    algorithm_output[[R]] <- iterative_scores(norm_log_1 = d4_2 %>% filter(sample_id == ids$sample_id[R]), 
                                              all_peptide_fcs_1 = d2 %>% filter(sample_id == ids$sample_id[R]),
                                              max_iterations = set_max_iterations,
                                              p_cutoff = set_p_cutoff, 
                                              score_cutoff = set_score_cutoff,
                                              exclusion_method_1 = exclusion_method)
  }
  # Algorithm output has the final output as well as a structure that tracks positive 
  scores <- algorithm_output[[1]][[1]]
  if(length(algorithm_output)>1){
    for(i in c(2:length(algorithm_output))){
      scores <- rbind(scores, algorithm_output[[i]][[1]])
    }
  }
  scores <- scores %>% dplyr::select(taxon_species, taxon_genus, sample_id,
                                     total_peps, score_norm, 
                                     ARscore, p_val)
  return(scores)
}
# --- Calculate NMO ARscore (blood and CSF) ---

# --- Blood ---
BloodARscores_input <- read.csv("./data/ARscore_blood-Input.csv")
ARscoreNMO_b <- ARscore_algorithm(
  fc = BloodARscores_input,
  required_number_of_peptides = 1
)
write.csv(ARscoreNMO_b, "./results/ARscoreNMO_b.csv", row.names = FALSE)

# --- CSF ---
CSFARscores_input <- read.csv("./data/ARscore_CSF-Input.csv")
ARscoreNMO_c <- ARscore_algorithm(
  fc = CSFARscores_input,
  required_number_of_peptides = 1
)
write.csv(ARscoreNMO_c, "./results/ARscoreNMO_c.csv", row.names = FALSE)

# --- Load ARscore results ---
BdataARscore <- read.csv("./results/ARscoreNMO_b.csv")
CdataARscore <- read.csv("./results/ARscoreNMO_c.csv")

library(ggsignif)
library(patchwork)

# ---  Blood: non-relapse ---
Bdata_NR <- BdataARscore %>%
  filter(RNR == 'NR') %>%
  mutate(Timepoint = factor(Timepoint, levels = c('BL','R1','R5','R6')))
compaired <- list(
  c("R1","BL"),
  c("R1","R5"),
  c("R1","R6")
)
p1 <- ggplot(Bdata_NR, aes(x = Timepoint, y = ARscore)) +
  stat_boxplot(geom = "errorbar", width = 0.45, size = 1.2) +
  geom_boxplot(aes(fill = Timepoint), width = 0.45, linewidth = 1.2) +
  geom_jitter(aes(fill = Timepoint), width = 0.1, shape = 21, size = 2.5) +
  geom_signif(
    comparisons = compaired,
    step_increase = 0.1,
    test = wilcox.test
  ) +
  ylim(-0.1, 1) +
  coord_fixed(ratio = 5) +
  ggtitle("Blood_ARscore_NR") +
  theme_classic() +
  theme(legend.position = "none")

# --- Blood: relapse ---
Bdata_R <- BdataARscore %>%
  filter(RNR == 'R') %>%
  mutate(Timepoint = factor(Timepoint, levels = c('BL','R1','R2','R3','R4')))
compaired <- list(
  c("R1","BL"),
  c("R1","R2"),
  c("R1","R3"),
  c("R1","R4")
)
p2 <- ggplot(Bdata_R, aes(x = Timepoint, y = ARscore)) +
  stat_boxplot(geom = "errorbar", width = 0.45, size = 1.2) +
  geom_boxplot(aes(fill = Timepoint), width = 0.45, linewidth = 1.2) +
  geom_jitter(aes(fill = Timepoint), width = 0.1, shape = 21, size = 2.5) +
  geom_signif(
    comparisons = compaired,
    step_increase = 0.25,
    test = wilcox.test
  ) +
  ylim(-0.1, 1) +
  coord_fixed(ratio = 5) +
  ggtitle("Blood_ARscore_R") +
  theme_classic() +
  theme(legend.position = "none")

# --- CSF: non-relapse ---
Cdata_NR <- CdataARscore %>%
  filter(RNR == 'NR') %>%
  mutate(Timepoint = factor(Timepoint, levels = c('BL','R1','R5','R6')))
compaired <- list(
  c("BL","R1"),
  c("R1","R5")
)
p3 <- ggplot(Cdata_NR, aes(x = Timepoint, y = ARscore)) +
  stat_boxplot(geom = "errorbar", width = 0.45, size = 1.2) +
  geom_boxplot(aes(fill = Timepoint), width = 0.45, linewidth = 1.2) +
  geom_jitter(aes(fill = Timepoint), width = 0.1, shape = 21, size = 2.5) +
  geom_signif(
    comparisons = compaired,
    step_increase = 0.1,
    test = wilcox.test
  ) +
  ylim(-0.1, 1) +
  coord_fixed(ratio = 5) +
  ggtitle("CSF_ARscore_NR") +
  theme_classic() +
  theme(legend.position = "none")

# --- CSF: relapse ---
Cdata_R <- CdataARscore %>%
  filter(RNR == 'R') %>%
  mutate(Timepoint = factor(Timepoint, levels = c('BL','R1','R2','R3','R4')))
compaired <- list(
  c("R1","BL"),
  c("R1","R2"),
  c("R1","R3"),
  c("R1","R4")
)
p4 <- ggplot(Cdata_R, aes(x = Timepoint, y = ARscore)) +
  stat_boxplot(geom = "errorbar", width = 0.45, size = 1.2) +
  geom_boxplot(aes(fill = Timepoint), width = 0.45, linewidth = 1.2) +
  geom_jitter(aes(fill = Timepoint), width = 0.1, shape = 21, size = 2.5) +
  geom_signif(
    comparisons = compaired,
    step_increase = 0.25,
    test = wilcox.test
  ) +
  ylim(-0.1, 1) +
  coord_fixed(ratio = 5) +
  ggtitle("CSF_ARscore_R") +
  theme_classic() +
  theme(legend.position = "none")

# --- Combine and save ---
plots <- p1 + p2 + p3 + p4
ggsave(
  filename = './figures/NMO_ARscore_NR_R_boxplot.pdf',
  plot = plots,
  width = 20,
  height = 5
)

##############################################
# Heatmap visualization of expression levels across multiple samples
##############################################
library(readxl)
library(ggplot2)
library(dplyr)
library(tidyr)
# --- Read expression data ---
infile <- "./data/CUX2_HDAC5_Expdata.xlsx"
raw <- read_excel(infile, sheet = 1)
samples <- raw[[1]]

# --- Extract matrix ---
bh_cols <- colnames(raw)[2:9]
mat <- raw[, bh_cols]

# --- Convert to numeric ---
mat[mat == ""] <- NA
mat <- apply(mat, 2, as.numeric)
rownames(mat) <- samples

# --- Reshape to long format ---
mat_t <- t(mat)
df <- as.data.frame(mat_t) %>%
  mutate(peptide = rownames(mat_t)) %>%
  pivot_longer(-peptide, names_to = "sample", values_to = "value")

# --- Set factor levels ---
df$sample  <- factor(df$sample, levels = samples)
df$peptide <- factor(df$peptide, levels = rev(unique(df$peptide)))

# --- Normalize values ---
thr <- 0.595
df <- df %>%
  group_by(peptide) %>%
  mutate(
    has_hi = any(value > thr, na.rm = TRUE),
    min_hi = ifelse(has_hi, min(value[value > thr], na.rm = TRUE), NA_real_),
    max_hi = ifelse(has_hi, max(value[value > thr], na.rm = TRUE), NA_real_),
    
    # --- Normalize to [0.01, 1] ---
    value_norm = case_when(
      !has_hi ~ NA_real_,
      is.na(value) ~ NA_real_,
      value <= thr ~ NA_real_,
      max_hi > min_hi ~ 0.01 + 0.99 * (value - min_hi) / (max_hi - min_hi),
      TRUE ~ 1
    ),
    
    # --- Display mapping ---
    value_disp = case_when(
      is.na(value) ~ NA_real_,
      value <= thr ~ 0,
      TRUE ~ value_norm
    )
  ) %>%
  ungroup()

# --- Plot heatmap ---
p <- ggplot(df, aes(x = sample, y = peptide, fill = value_disp)) +
  geom_point(
    shape = 21,
    size  = 5,
    color = "white",
    stroke = 0.2
  ) +
  scale_fill_gradientn(
    colours = c("#3B51A0", "#ffffbf", "orange", "#d7191c"),
    values  = c(0, 0.01, 0.3, 1),
    limits  = c(0, 1),
    na.value = "#d9d9d9",
    name = "Normalized"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    axis.line  = element_blank(),
    panel.border = element_blank()
  )
ggsave(
  filename = './figures/CUX2_HDAC5_heatmap.pdf',
  plot = p,
  width = 15,
  height = 5
)



### Figure5&FigureS5
##############################################
# Prepare input data for pySCENIC analysis
# Export expression matrix and metadata
##############################################
library(Seurat)
library(Matrix)
# --- Subset target T cells ---
obj <- seurat_obj_T
Idents(obj) <- obj$label2
sub <- subset(obj, idents = c("Tpex", "Ttran", "Tex"))

# --- Ensure counts are in main assay (Seurat v5 compatibility) ---
try(sub <- JoinLayers(sub), silent = TRUE)

# --- Extract expression matrix ---
DefaultAssay(sub) <- "RNA"
mat <- GetAssayData(sub, slot = "counts")

# --- Export matrix and annotations ---
outdir <- "./data/Tpex_Ttran_Tex_pyscenic"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
writeMM(mat, file.path(outdir, "expr.mtx"))
write.table(rownames(mat), file.path(outdir, "genes.tsv"),
            quote=FALSE, row.names=FALSE, col.names=FALSE)
write.table(colnames(mat), file.path(outdir, "barcodes.tsv"),
            quote=FALSE, row.names=FALSE, col.names=FALSE)

# --- Export metadata ---
meta <- sub@meta.data
meta$cell_id <- rownames(meta)
write.csv(meta, file.path(outdir, "meta.csv"), row.names = FALSE)

###Bash pyscenic
# conda activate pyscenic2
# pyscenic grn \
# ./data/Tpex_Ttran_Tex_pyscenic/expr.mtx \
# ./data/pyscenic/Dataset/allTFs_hg38.txt \
# -o ./data/Tpex_Ttran_Tex_pyscenic/adj.tsv \
# --num_workers 20

# pyscenic ctx ./data/Tpex_Ttran_Tex_pyscenic/adj.tsv ./data/pyscenic/Dataset/hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.genes_vs_motifs.rankings.feather \
# --annotations_fname ./data/pyscenic/Dataset/motifs-v9-nr.hgnc-m0.001-o0.0.tbl \
# --expression_mtx_fname ./data/Tpex_Ttran_Tex_pyscenic/expr.mtx \
# --mode dask_multiprocessing --num_workers 20 \
# -o ./data/Tpex_Ttran_Tex_pyscenic/regulons.csv

# pyscenic aucell ./data/Tpex_Ttran_Tex_pyscenic/expr.mtx ./data/Tpex_Ttran_Tex_pyscenic/regulons.csv -o ./data/Tpex_Ttran_Tex_pyscenic/auc_mtx.csv --num_workers 20

##############################################
# Transcription factor regulatory analysis
# Visualize PRDX6 top transcription factors ranked by RP_score
##############################################
library(ggplot2)
library(dplyr)

dir.create('./figures', showWarnings = FALSE, recursive = TRUE)

# --- Load transcription factor activity data ---
PRDX6TF <- read.csv("./data/PRDX6_TF_RP_score.csv")
data <- data.frame(Factor = PRDX6TF$Factor,
                   RP_score = PRDX6TF$RP_score)
# --- Retain factors with multiple observations ---
filtered_data <- data %>%
  group_by(Factor) %>%
  filter(n() > 1)
# --- Rank factors by maximum RP_score ---
top_factors <- filtered_data %>%
  group_by(Factor) %>%
  summarise(max_RP_score = max(RP_score, na.rm = TRUE)) %>%
  arrange(desc(max_RP_score)) %>%
  head(30)
# --- Subset top factors and set plotting order ---
top_data <- filtered_data %>%
  filter(Factor %in% top_factors$Factor)

top_data$Factor <- factor(top_data$Factor,
                          levels = top_factors$Factor)
# --- Plot RP_score distribution for top factors ---
p <-
  ggplot(top_data, aes(x = Factor, y = RP_score)) +
  geom_point(size = 4, color = "blue") +
  labs(title = "",
       subtitle = "",
       x = "Transcription factors",
       y = "RP_score") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 10, face = "italic"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    panel.background = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_line(colour = "black"),
    axis.ticks = element_line(color = "black", size = 0.5)
  )
ggsave(filename = './figures/PRDX6_TFs.pdf',
       plot = p, width = 15, height = 5)

##############################################
# T cell clonotype dynamics and composition analysis
# Process metadata and visualize clonal expansion and cell-type proportions
##############################################
library(Seurat)
library(dplyr)
library(tidyverse)
library(ggplot2)

# --- Load Seurat object and extract metadata ---
load('./data/seurat_obj_scRNA_car_nocar_T.Rdata')
coln <- c('orig.ident','t_clonotype_id','t_cdr3s_aa','Phase','CAR','CD4CD8','label2',
          'patient','patient2')
tc_meta <- car_nocar_T@meta.data[, coln]

# --- Annotate tissue, patient, status, and timepoint ---
tc_meta <- tc_meta %>%
  mutate(
    tissue = case_when(
      str_starts(orig.ident, "B_") ~ "PBMC",
      str_starts(orig.ident, "C_") ~ "CSF",
      str_starts(orig.ident, "CT103A") ~ "IP",
      TRUE ~ NA_character_
    ),
    timepoint = case_when(
      str_detect(orig.ident, "CT103A") ~ "IP",
      str_detect(orig.ident, "7d") ~ "D7",
      str_detect(orig.ident, "pre") ~ "BL",
      str_detect(orig.ident, "14d") ~ "D14",
      str_detect(orig.ident, "21d") ~ "D21",
      str_detect(orig.ident, "28d") ~ "D28",
      str_detect(orig.ident, "3m") ~ "M3",
      TRUE ~ NA_character_
    ) %>% factor(levels = c("BL","IP","D7","D14","D21","D28","M3"))
  )

# --- Compute clonal expansion metrics ---
tc_meta <- tc_meta %>%
  group_by(orig.ident, t_clonotype_id) %>%
  mutate(clonalsize = n()) %>%
  ungroup() %>%
  mutate(
    clonegrade = case_when(
      clonalsize == 1 ~ "single(x=1)",
      clonalsize <=5 ~ "small_expansion(1<x<=5)",
      clonalsize <=10 ~ "large_expansion(5<x<=10)",
      clonalsize >10 ~ "hyper_expansion(x>10)"
    ),
    clonalsize2 = case_when(
      clonalsize == 1 ~ "1",
      clonalsize == 2 ~ "2",
      clonalsize >= 3 ~ ">=3"
    )
  )

# --- Filter samples and define grouping ---
tc_meta <- tc_meta %>%
  filter(tissue %in% c("PBMC","IP"), timepoint != "BL")
tc_meta$timepoint <- factor(tc_meta$timepoint,
                            levels = c("IP","D7","D14","D21","D28","M3"))
tc_meta$timepoint_car <- paste0(tc_meta$timepoint, "_", tc_meta$CAR)
write.csv(tc_meta, './data/tc_P3P4-R_P4P5-NR_ipbl3m_meta_process_filter.csv')

##############################################
# Visualize cell-type proportions (expanded clones)
##############################################
# --- Retain expanded clones ---
tc_meta_exp <- subset(tc_meta, clonalsize >= 5)
label_cluster <- c('CD4+ Tn','CD4+ Treg','CD4+ Tcm',
                   'CD4+ Tem1','CD4+ Tem2','CD4+ Te',
                   'CD4+ Cycling1','CD4+ Cycling2','CD4+ Cycling3',
                   'CD8+ Tn','CD8+ Tcm','CD8+ Tem1','CD8+ Tem2',
                   'CD8+ Te1','CD8+ Te2','CD8+ Te3',
                   'CD8+ Cycling1','CD8+ Cycling2','CD8+ Cycling3')
all_groups <- c('IP_no_car','IP_car',
                'D7_no_car','D7_car',
                'D14_no_car','D14_car',
                'D21_no_car','D21_car',
                'D28_no_car','D28_car',
                'M3_no_car','M3_car')
colors_celltype <- rev(c(
  '#a4a494','#e8d585','#3099b1',
  '#80beca','#c3dfe6','#c8d7c8',
  '#75ac74','#5aa94c','#549745',
  '#d2d3d4','#8480b5','#b099c9','#b0a3bd',
  '#dab6d1','#d69fc8','#c47bb4',
  '#f0b891','#eda97c','#ed9860'
))
patients <- unique(tc_meta_exp$patient)
for (patient_id in patients) {
  # --- Compute proportions ---
  df <- subset(tc_meta_exp, patient == patient_id)
  t <- as.data.frame(table(df$timepoint_car, df$label2))
  colnames(t) <- c('group','celltype','value')
  
  group <- t %>% pivot_wider(names_from = group, values_from = value)
  group_p1 <- group %>% mutate(across(-celltype, ~ .x / sum(.x)))
  
  data_long <- pivot_longer(group_p1,
                            cols = colnames(group)[-1],
                            names_to = "group",
                            values_to = "value")
  
  data_long$celltype <- factor(data_long$celltype, levels = rev(label_cluster))
  data_long$group <- factor(data_long$group, levels = rev(all_groups))
  
  data_long <- data_long %>%
    complete(group = factor(all_groups, levels = rev(all_groups)),
             celltype,
             fill = list(value = 0))
  # --- Plot ---
  p <- ggplot(data_long, aes(x = value, y = group, fill = celltype)) +
    geom_col(position = "stack", width = .6, color = "white") +
    scale_fill_manual(values = colors_celltype) +
    ggtitle(patient_id) +
    labs(x = "Group", y = "Proportion") +
    theme(panel.border = element_rect(fill = NA, color = "black"),
          panel.background = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1)) +
    guides(fill = guide_legend(title = NULL))
  
  dir.create('./figures/prop_label2/', recursive = TRUE, showWarnings = FALSE)
  pdf(paste0('./figures/prop_label2/', patient_id, '.pdf'), 8, 6)
  print(p)
  dev.off()
  write.csv(group_p1,
            paste0('./figures/prop_label2/', patient_id, '_prop.csv'))
}

##############################################
# Visualize clonal expansion (clonegrade / clonalsize)
##############################################
colors_size <- c('#3184c4','#e35717','#f3a811')
cell_types <- c('CD4','CD8')

for (patient_id in patients) {
  for (cell_type in cell_types) {
    
    df <- subset(tc_meta, patient == patient_id & CD4CD8 == cell_type)
    
    # --- Clone grade ---
    t1 <- as.data.frame(table(df$timepoint_car, df$clonegrade))
    colnames(t1) <- c('group','celltype','value')
    
    g1 <- t1 %>% pivot_wider(names_from = group, values_from = value)
    g1 <- g1 %>% mutate(across(-celltype, ~ .x / sum(.x)))
    d1 <- pivot_longer(g1, cols = colnames(g1)[-1],
                       names_to = "group", values_to = "value")
    
    d1$group <- factor(d1$group, levels = all_groups)
    
    d1 <- d1 %>%
      complete(group = factor(all_groups, levels = all_groups),
               celltype, fill = list(value = 0))
    
    p1 <- ggplot(d1, aes(x = group, y = value, fill = celltype)) +
      geom_col(position = "stack", width = 0.6) +
      scale_fill_viridis_d(direction = -1) +
      ggtitle(paste0(patient_id,"_",cell_type)) +
      theme(panel.border = element_rect(fill = NA, color = "black"),
            panel.background = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1)) +
      guides(fill = guide_legend(title = NULL))
    
    dir.create('./figures/prop_clonegrade', recursive = TRUE, showWarnings = FALSE)
    pdf(paste0('./figures/prop_clonegrade/', patient_id, '_', cell_type, '.pdf'), 8, 6)
    print(p1)
    dev.off()
    
    # --- Clone size ---
    t2 <- as.data.frame(table(df$timepoint_car, df$clonalsize2))
    colnames(t2) <- c('group','celltype','value')
    
    g2 <- t2 %>% pivot_wider(names_from = group, values_from = value)
    g2 <- g2 %>% mutate(across(-celltype, ~ .x / sum(.x)))
    d2 <- pivot_longer(g2, cols = colnames(g2)[-1],
                       names_to = "group", values_to = "value")
    
    d2$group <- factor(d2$group, levels = all_groups)
    d2 <- d2 %>%
      complete(group = factor(all_groups, levels = all_groups),
               celltype, fill = list(value = 0))
    
    p2 <- ggplot(d2, aes(x = group, y = value, fill = celltype)) +
      geom_col(position = "stack", width = 0.6, color = "white") +
      scale_fill_manual(values = colors_size) +
      ggtitle(paste0(patient_id,"_",cell_type)) +
      theme(panel.border = element_rect(fill = NA, color = "black"),
            panel.background = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1)) +
      guides(fill = guide_legend(title = NULL))
    
    dir.create('./figures/prop_clonalsize', recursive = TRUE, showWarnings = FALSE)
    pdf(paste0('./figures/prop_clonalsize/', patient_id, '_', cell_type, '.pdf'), 8, 6)
    print(p2)
    dev.off()
  }
}

##############################################
# Visualize clonotype composition using scatter pie plot
# Integrate clonal expansion, cell-type composition, and patient-level metrics
##############################################
library(dplyr)
library(tidyverse)
library(ggplot2)
library(scatterpie)

# --- Load metadata and annotate variables ---
tc_meta <- read.csv('./data/tc_P3P4-R_P4P5-NR_ipbl3m_meta_process_filter.csv', row.names = 1)

tc_meta <- tc_meta %>%
  mutate(
    clonalsize3 = case_when(
      clonalsize < 5 ~ "<5",
      clonalsize >= 5 ~ ">=5"
    ),
    CD4CD8 = case_when(
      grepl("CD4", label2) & !grepl("CD8", label2) ~ "CD4",
      grepl("CD8", label2) & !grepl("CD4", label2) ~ "CD8",
      TRUE ~ "Other"
    )
  ) %>%
  filter(!is.na(t_cdr3s_aa))

# --- Define color mapping ---
label_cluster <- c('CD4+ Tn','CD4+ Treg','CD4+ Tcm',
                   'CD4+ Tem1','CD4+ Tem2','CD4+ Te',
                   'CD4+ Cycling1','CD4+ Cycling2','CD4+ Cycling3',
                   'CD8+ Tn','CD8+ Tcm','CD8+ Tem1','CD8+ Tem2',
                   'CD8+ Te1','CD8+ Te2','CD8+ Te3',
                   'CD8+ Cycling1','CD8+ Cycling2','CD8+ Cycling3')

colors <- c(
  '#a4a494','#e8d585','#3099b1',
  '#80beca','#c3dfe6','#c8d7c8',
  '#75ac74','#5aa94c','#549745',
  '#d2d3d4','#8480b5','#b099c9','#b0a3bd',
  '#dab6d1','#d69fc8','#c47bb4',
  '#f0b891','#eda97c','#ed9860'
)
color_mapping <- setNames(colors, label_cluster)

# --- Compute y-axis metric (D14 CAR+ CD8 expanded clones) ---
y_coords <- tc_meta %>%
  filter(timepoint == "D14", CAR == "car") %>%
  group_by(patient) %>%
  summarise(
    total_count = n(),
    ge5_count = sum(clonalsize3 == ">=5" & CD4CD8 == "CD8"),
    y_position = ifelse(total_count > 0, ge5_count / total_count, 0),
    .groups = "drop"
  )

# --- Compute pie size (D7 non-CAR expanded clones) ---
pie_sizes <- tc_meta %>%
  filter(timepoint == "D7", CAR == "no_car") %>%
  group_by(patient) %>%
  summarise(
    total_count = n(),
    ge5_count = sum(clonalsize3 == ">=5"),
    proportion = ifelse(total_count > 0, ge5_count / total_count, 0),
    .groups = "drop"
  ) %>%
  mutate(
    pie_radius_log = log2(proportion + 2),
    pie_radius = ifelse(proportion > 0,
                        (pie_radius_log - min(pie_radius_log)) /
                          (max(pie_radius_log) - min(pie_radius_log)) * 0.8 + 0.2,
                        0)
  )

# --- Prepare pie composition data ---
pie_data_wide <- tc_meta %>%
  filter(timepoint == "D7", CAR == "no_car", clonalsize3 == ">=5") %>%
  group_by(patient, label2) %>%
  summarise(count = n(), .groups = "drop") %>%
  pivot_wider(names_from = label2, values_from = count, values_fill = 0)

# --- Merge plotting data ---
all_patients <- unique(tc_meta$patient)

plot_data <- data.frame(patient = all_patients,
                        x_position = 1:length(all_patients)) %>%
  left_join(y_coords, by = "patient") %>%
  left_join(pie_sizes, by = "patient") %>%
  left_join(pie_data_wide, by = "patient") %>%
  mutate(
    y_position = replace_na(y_position, 0),
    pie_radius = replace_na(pie_radius, 0)
  ) %>%
  filter(pie_radius > 0)

# --- Ensure all cell-type columns exist ---
for (label in label_cluster) {
  if (!label %in% colnames(plot_data)) {
    plot_data[[label]] <- 0
  }
}

label_cols <- intersect(label_cluster, colnames(plot_data))

# --- Compress x-axis spacing ---
propscale <- 0.25
plot_data <- plot_data %>%
  mutate(x_position = x_position * propscale)

# --- Plot scatter pie ---
p <- ggplot() +
  geom_scatterpie(
    data = plot_data,
    aes(x = x_position, y = y_position, r = pie_radius * 0.1),
    cols = label_cols,
    color = "white",
    size = 0,
    alpha = 0.8
  ) +
  labs(
    x = "Patient",
    y = "Proportion of D14 CAR+ CD8 clonalsize>=5",
    fill = "Cell Types"
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    legend.position = "right"
  ) +
  scale_x_continuous(
    limits = c(0, length(all_patients) * propscale + 0.1),
    breaks = (1:length(all_patients)) * propscale,
    labels = all_patients
  ) +
  scale_y_continuous(
    limits = c(-0.1, max(plot_data$y_position + plot_data$pie_radius * 0.3, na.rm = TRUE)),
    labels = scales::percent_format()
  ) +
  scale_fill_manual(values = color_mapping, breaks = label_cluster) +
  coord_fixed(ratio = 1, clip = "off")
ggsave(filename = './figures/clonotype_composition.pdf',
       plot = p, width = 15, height = 10)

##############################################
# Identify D7/D14 shared TCR clones and visualize clonal dynamics
# Generate multi-layer scatter pie plots for cell type and phase composition
##############################################
library(dplyr)
library(tidyverse)
library(ggplot2)
library(scatterpie)
library(patchwork)
library(scales)

# --- Load metadata and subset samples ---
tc_meta <- read.csv('./data/tc_P3P4-R_P4P5-NR_ipbl3m_meta_process_filter.csv', row.names = 1)

tc_meta <- tc_meta %>%
  filter(tissue %in% c("PBMC","IP"),
         patient2 %in% c("P3-R","P4-R","P4-NR","P5-NR"),
         CAR == "no_car") %>%
  mutate(
    CD48 = case_when(
      str_starts(label2, "CD4+") ~ "CD4",
      str_starts(label2, "CD8+") ~ "CD8"
    )
  ) %>%
  filter(CD48 == "CD4", !is.na(t_cdr3s_aa))

# --- Identify clones shared with baseline ---
label2_sel <- c('CD4+ Treg')
tc_meta <- tc_meta %>%
  mutate(cloneshare = "others",
         cloneshare_D7 = "others",
         cloneshare_D14 = "others")
for(p in unique(tc_meta$patient)) {
  bl_clones <- tc_meta %>%
    filter(patient == p, timepoint == "BL") %>%
    pull(t_cdr3s_aa)
  post_clones_D7 <- tc_meta %>%
    filter(patient == p,
           timepoint == "D7",
           label2 %in% label2_sel) %>%
    pull(t_cdr3s_aa)
  post_clones_D14 <- tc_meta %>%
    filter(patient == p,
           timepoint == "D14",
           label2 %in% label2_sel) %>%
    pull(t_cdr3s_aa)
  shared_D7 <- intersect(bl_clones, post_clones_D7)
  shared_D14 <- intersect(bl_clones, post_clones_D14)
  tc_meta <- tc_meta %>%
    mutate(cloneshare_D7 = ifelse(patient == p & t_cdr3s_aa %in% shared_D7,
                                  "shared", cloneshare_D7),
           cloneshare_D14 = ifelse(patient == p & t_cdr3s_aa %in% shared_D14,
                                   "shared", cloneshare_D14),
           cloneshare = ifelse(patient == p &
                                 (cloneshare_D7 == "shared" | cloneshare_D14 == "shared"),
                               "shared", cloneshare))
}
write.csv(tc_meta, './data/tc_meta_cloneshare_BL_all.csv')

# --- Prepare clonotype data for visualization ---
carp <- read.csv('./data/tc_meta_cloneshare_BL_all.csv', row.names = 1)
carp <- carp %>%
  mutate(
    CD4CD8 = case_when(
      grepl("CD4", label2) ~ "CD4T",
      grepl("CD8", label2) ~ "CD8T",
      TRUE ~ "Other"
    ),
    ident = timepoint,
    newcdr3 = t_cdr3s_aa
  )

cdr3_sel <- carp %>%
  filter(cloneshare_D7 == "shared" | cloneshare_D14 == "shared") %>%
  pull(newcdr3) %>% unique()

carp_sel <- subset(carp, newcdr3 %in% cdr3_sel)

# --- Define color mappings ---

celltype_colors <- c(
  'CD4+ Tn'='#a4a494','CD4+ Treg'='#e8d585','CD4+ Tcm'='#3099b1',
  'CD4+ Tem1'='#80beca','CD4+ Tem2'='#c3dfe6','CD4+ Te'='#c8d7c8',
  'CD4+ Cycling1'='#75ac74','CD4+ Cycling2'='#5aa94c','CD4+ Cycling3'='#549745',
  'CD8+ Tn'='#d2d3d4','CD8+ Tcm'='#8480b5','CD8+ Tem1'='#b099c9',
  'CD8+ Tem2'='#b0a3bd','CD8+ Te1'='#dab6d1','CD8+ Te2'='#d69fc8',
  'CD8+ Te3'='#c47bb4','CD8+ Cycling1'='#f0b891',
  'CD8+ Cycling2'='#eda97c','CD8+ Cycling3'='#ed9860'
)
phase_colors <- c("G1"="#5271a0","S"="#deb7b5","G2M"="#b86763")

# --- Generate multi-layer scatter pie visualization ---
create_pie_charts <- function(data_subset_name, data_subset, full_data) {
  
  ident_seq <- c('BL','IP','D7','D14','D21','D28','M3')
  # --- Rank clonotypes ---
  counts <- data_subset %>%
    group_by(newcdr3) %>%
    summarise(n = n(), .groups='drop') %>%
    arrange(desc(n))
  clones <- head(counts$newcdr3, 40)
  plots <- list()
  for(i in seq_along(clones)) {
    cd <- data_subset %>% filter(newcdr3 == clones[i])
    celltype_df <- cd %>%
      group_by(ident, label2) %>%
      summarise(n=n(), .groups='drop') %>%
      group_by(ident) %>%
      mutate(prop = n/sum(n))
    phase_df <- cd %>%
      group_by(ident, Phase) %>%
      summarise(n=n(), .groups='drop') %>%
      group_by(ident) %>%
      mutate(prop = n/sum(n))
    scatter_outer <- celltype_df %>%
      dplyr::select(ident, label2, prop) %>%
      pivot_wider(names_from = label2, values_from = prop, values_fill = 0) %>%
      mutate(x = match(ident, ident_seq),
             y = length(clones)-i+1,
             r = 0.2)
    scatter_inner <- phase_df %>%
      dplyr::select(ident, Phase, prop) %>%
      pivot_wider(names_from = Phase, values_from = prop, values_fill = 0) %>%
      mutate(x = match(ident, ident_seq),
             y = length(clones)-i+1,
             r = 0.08)
    p <- ggplot() +
      geom_scatterpie(aes(x=x,y=y,r=r), data=scatter_outer,
                      cols=intersect(names(celltype_colors), colnames(scatter_outer)),
                      color="black") +
      geom_scatterpie(aes(x=x,y=y,r=r), data=scatter_inner,
                      cols=intersect(names(phase_colors), colnames(scatter_inner)),
                      color="black") +
      scale_x_continuous(breaks=1:length(ident_seq), labels=ident_seq) +
      scale_fill_manual(values=c(celltype_colors, phase_colors)) +
      coord_fixed() +
      theme_minimal() +
      theme(axis.text.x = element_text(angle=45,hjust=1),
            axis.title = element_blank())
    plots[[i]] <- p
  }
  wrap_plots(plots, ncol = 1) +
    plot_annotation(title = data_subset_name)
}
# --- Run visualization ---
plot <- create_pie_charts('PBMC_D7_P_CD4', carp_sel, carp)
ggsave(filename = './figures/D7D14CloneTrack.pdf',
       plot = plot, width = 10, height = 10)

##############################################
# Cell-cell communication analysis using CellChat
# Compare signaling networks between non-relapse and relapse groups
##############################################
library(Seurat)
library(CellChat)
library(patchwork)

# --- Prepare CellChat objects for each condition --- 
load(file = './data/tc_IPto3m_P3P4-R_P4P5-NR_PBMC.Rdata')
tc_sel <- subset(tc, timepoint %in% c('D7','D14'))
labelseq <- c(
  "CD4+ Tn_no_car","CD4+ Tcm_no_car","CD4+ Tem1_no_car","CD4+ Tem2_no_car","CD4+ Treg_no_car","CD4+ Te_no_car","CD4+ Cycling1_no_car","CD4+ Cycling2_no_car","CD4+ Cycling3_no_car",
  "CD4+ Tn_car","CD4+ Tcm_car","CD4+ Tem1_car","CD4+ Tem2_car","CD4+ Treg_car","CD4+ Te_car","CD4+ Cycling1_car","CD4+ Cycling2_car","CD4+ Cycling3_car",
  "CD8+ Tn_no_car","CD8+ Tcm_no_car","CD8+ Tem1_no_car","CD8+ Tem2_no_car","CD8+ Te1_no_car","CD8+ Te2_no_car","CD8+ Te3_no_car","CD8+ Cycling1_no_car","CD8+ Cycling2_no_car","CD8+ Cycling3_no_car",
  "CD8+ Tn_car","CD8+ Tcm_car","CD8+ Tem1_car","CD8+ Tem2_car","CD8+ Treg_car","CD8+ Te_car","CD8+ Te1_car","CD8+ Te2_car","CD8+ Te3_car","CD8+ Cycling1_car","CD8+ Cycling2_car","CD8+ Cycling3_car"
)
tc_sel$label_car <- factor(tc_sel$label_car, levels = labelseq)
Idents(tc_sel) <- 'label_car'

# --- Run CellChat pipeline (function) --- 
run_cellchat <- function(seurat_obj) {
  
  cellchat <- createCellChat(object = seurat_obj, group.by = "ident", assay = "RNA")
  cellchat@DB <- CellChatDB.human
  
  cellchat <- subsetData(cellchat)
  
  options(future.globals.maxSize = 20 * 1024^3)
  future::plan("multisession", workers = 16)
  
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cellchat <- smoothData(cellchat, adj = PPI.human)
  cellchat <- computeCommunProb(cellchat, raw.use = TRUE)
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  
  future::plan("sequential")
  
  cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
  
  return(cellchat)
}

# --- Run for remission and relapse ---
cellchat_remission <- run_cellchat(subset(tc_sel, Re == 'remission'))
cellchat_relapse   <- run_cellchat(subset(tc_sel, Re == 'relapse'))

# --- Compare communication networks --- 
object.list <- list(remission = cellchat_remission,
                    relapse   = cellchat_relapse)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))

# --- Rank signaling pathways ---
colors <- c('#B3CC9C','#cea277')
gg1 <- rankNet(cellchat, mode = "comparison", measure = "weight",
               stacked = TRUE, color.use = colors, do.stat = TRUE)
gg2 <- rankNet(cellchat, mode = "comparison", measure = "weight",
               stacked = FALSE, color.use = colors, do.stat = TRUE)
gg1 + gg2

# --- Compare signaling roles across conditions ---
color_cluster <- c(
  '#a4a494','#3099b1','#80beca','#c3dfe6','#e8d585','#c8d7c8',
  '#75ac74','#5aa94c','#549745',
  '#d2d3d4','#8480b5','#b099c9','#b0a3bd','#dab6d1','#d69fc8',
  '#c47bb4','#f0b891','#eda97c','#ed9860'
)
num.link <- sapply(object.list, function(x) {
  rowSums(x@net$count) + colSums(x@net$count) - diag(x@net$count)
})
weight.MinMax <- range(num.link)
plots <- lapply(names(object.list), function(n) {
  netAnalysis_signalingRole_scatter(object.list[[n]],
                                    title = n,
                                    weight.MinMax = weight.MinMax,
                                    color.use = color_cluster)
})
wrap_plots(plots)

# --- Differential signaling analysis (DEA) --- 
pos.dataset <- "relapse"
features.name <- paste0(pos.dataset, ".merged")
cellchat <- identifyOverExpressedGenes(
  cellchat,
  group.dataset = "datasets",
  pos.dataset = pos.dataset,
  features.name = features.name,
  only.pos = FALSE,
  thresh.pc = 0.1,
  thresh.fc = 0.05,
  thresh.p = 0.05
)
net <- netMappingDEG(cellchat, features.name = features.name)
net.up <- subsetCommunication(cellchat, net = net, datasets = "relapse", ligand.logFC = 0.05)
net.down <- subsetCommunication(cellchat, net = net, datasets = "remission", ligand.logFC = -0.05)

# --- Remove HLA-related interactions ---
net.use <- subsetCommunication(cellchat, net = net, datasets = "relapse")
net.use <- net.use[!grepl("HLA", net.use$ligand, ignore.case = TRUE), ]

# --- Visualize ligand-receptor network ---
p <-
  netVisual_chord_gene(object.list[[2]],
                       sources.use = 5,
                       targets.use = c(31,33),
                       net = net.use,
                       slot.name = "net",
                       lab.cex = 0.5,
                       scale = TRUE)
ggsave(filename = './figures/Cellchat_D7D14_netVisual_chord.pdf',
       plot = p, width = 8, height = 8)


### Figure6&FigureS6&FigureS7
##############################################
# Identification of CCT-TCR clonotypes and functional characterization
# Analyze clonal distribution, expansion, and functional activity of CCT-TCR cells
##############################################
library(Seurat)
library(dplyr)
library(tidyverse)
library(ggplot2)
library(viridis)

# --- Load Seurat object ---
load(file = './data/scRNA_NMO_Recurrence_P2-R_vivo_vitro_CD8Tcells.Rdata')
scRNA_P2_R_CD8T <- get("scRNA_P2-R_CD8T")
# --- Define ordered labels ---
scRNA_P2_R_CD8T$label <- factor(scRNA_P2_R_CD8T@active.ident,
                                levels = c("T_CD8_CCR7","T_CD8_GZMK","T_CD8_FCGR3A","T_CD8_NKG7",
                                           "T_CD8_HAVCR2","Undefined","T_CD8_Cycling_PhaseS",
                                           "T_CD8_Cycling_PhaseG2M","T_CD8_Cycling_mix"))

# --- Identify CCT-TCR clonotypes across samples ---
b <- Reduce(intersect, list(
  subset(scRNA_P2_R_CD8T, SampleName=="PBMC_Baseline_2nd")$t_cdr3s_aa,
  subset(scRNA_P2_R_CD8T, SampleName=="Vitro_PBMC_2")$t_cdr3s_aa,
  subset(scRNA_P2_R_CD8T, SampleName=="Vitro_PBMC_CART_2")$t_cdr3s_aa
))
first_set <- unique(c(
  subset(scRNA_P2_R_CD8T, SampleName=="PBMC_Baseline")$t_cdr3s_aa,
  subset(scRNA_P2_R_CD8T, SampleName=="Vitro_PBMC_1")$t_cdr3s_aa,
  subset(scRNA_P2_R_CD8T, SampleName=="Vitro_PBMC_CART_1")$t_cdr3s_aa
))
CCT_TCR_clones <- setdiff(b, first_set)

# --- Annotate CCT-TCR cells ---
scRNA_P2_R_CD8T$CCT_TCR <- ifelse(
  scRNA_P2_R_CD8T$t_cdr3s_aa %in% CCT_TCR_clones,
  "CCT-TCR", "Others"
)

# --- Functional scoring (module score) ---
DefaultAssay(scRNA_P2_R_CD8T) <- "RNA"
gene_list <- read.csv("./data/genelist.csv")[,1]
scRNA_P2_R_CD8T <- AddModuleScore(
  scRNA_P2_R_CD8T,
  features = list(gene_list),
  ctrl = 100,
  name = "IFN_score"
)

# --- Compare CCT-TCR vs Others ---
VlnPlot(scRNA_P2_R_CD8T, "IFN_score1",
        group.by = "CCT_TCR",
        pt.size = 0,
        cols = c("#F94040","#C0C0C0"))

cd8t <- scRNA_P2_R_CD8T

# --- Proportion analysis (CCT-TCR across samples) ---
plot_prop <- function(df, group_var, fill_var, colors, levels=NULL) {
  
  t <- as.data.frame(table(df[[group_var]], df[[fill_var]]))
  colnames(t) <- c("group","celltype","value")
  
  group <- t %>%
    pivot_wider(names_from = group, values_from = value)
  
  group_p1 <- group %>%
    mutate(across(-celltype, ~ .x / sum(.x)))
  
  data_long <- pivot_longer(group_p1,
                            cols = colnames(group)[-1],
                            names_to = "group",
                            values_to = "value")
  
  if(!is.null(levels)) {
    data_long$group <- factor(data_long$group, levels = levels)
  }
  
  ggplot(data_long, aes(x = group, y = value, fill = celltype)) +
    geom_col(position = "stack", width = 0.4, color = "black") +
    scale_fill_manual(values = colors) +
    theme(panel.border = element_rect(fill = NA, color = "black"),
          panel.background = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1)) +
    guides(fill = guide_legend(title = NULL))
}

# --- Plot CCT-TCR proportion ---
p1 <-
  plot_prop(cd8t, "SampleName", "CCT_TCR",
            colors = c("lightgray","#FE5923"))

# --- Clonal expansion analysis ---
tcr_process <- cd8t@meta.data %>%
  group_by(SampleName, t_clonotype_id) %>%
  mutate(clonalsize = n()) %>%
  ungroup() %>%
  mutate(
    clonegrade = case_when(
      clonalsize == 1 ~ "single(x=1)",
      clonalsize <=5 ~ "small_expansion(1<x<=5)",
      clonalsize <=10 ~ "medium_expansion(5<x<=10)",
      clonalsize >10 ~ "large_expansion(x>10)"
    )
  )
p2 <- 
  plot_prop(tcr_process, "SampleName", "clonegrade",
            colors = c('#3184c4','#f3a811','#e35717','#b22222'))

plots <- p1 + p2
ggsave(filename = './figures/CCT-TCR_Clonalexpansion.pdf',
       plot = plots, width = 6, height = 8)

##############################################
# Visualization of selected clonotype composition
# Analyze cell-type and cell-cycle composition for specific clonotypes
##############################################
library(Seurat)
library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggforce)
library(ggnewscale)

# --- Load data and annotated CCT-TCR ---
load(file = './data/cd8t.Rdata')
colnames(cd8t@meta.data)[colnames(cd8t@meta.data) == "CCT-TCR"] <- "CCT_TCR"
cd8t_P2_R_IP <- get("cd8t_P2-R_IP")
CCT_TCR_tcr_id <- unique(cd8t$t_cdr3s_aa[cd8t$CCT_TCR == 'CCT-TCR'])
cd8t_P2_R_IP$CCT_TCR <- ifelse(cd8t_P2_R_IP$t_cdr3s_aa %in% CCT_TCR_tcr_id, "CCT-TCR", "Others")
cd8t_P2_R_IP$SampleName <- cd8t_P2_R_IP$orig.ident
cd8t_P2_R_IP$barcode <- colnames(cd8t_P2_R_IP)

# --- Merge metadata ---
col_name <- c('barcode','SampleName','CCT_TCR','t_clonotype_id','t_cdr3s_aa','label','Phase')
tcr_process <- rbind(
  cd8t@meta.data[, col_name],
  cd8t_P2_R_IP@meta.data[, col_name]
)

# --- Annotate selected clonotypes ---
tcr_process$special_clonotype <- "others"
target_clonotypes <- list(
  list(clono_id = "clonotype2", label = "special_clonotype2"),
  list(clono_id = "clonotype3", label = "special_clonotype3"),
  list(clono_id = "clonotype4", label = "special_clonotype4"),
  list(clono_id = "clonotype5", label = "special_clonotype5"),
  list(clono_id = "clonotype6", label = "special_clonotype6")
)
for (clono in target_clonotypes) {
  target_cdr3 <- tcr_process %>%
    filter(SampleName == "Vitro_PBMC_CART_2",
           t_clonotype_id == clono$clono_id) %>%
    pull(t_cdr3s_aa) %>% unique()
  if (length(target_cdr3) > 0) {
    tcr_process <- tcr_process %>%
      mutate(special_clonotype = ifelse(
        t_cdr3s_aa == target_cdr3,
        clono$label,
        special_clonotype
      ))
  }
}

# ---  Prepare composition data (outer: cell type, inner: phase) ---
special_clonotype <- subset(tcr_process, special_clonotype %in% c('special_clonotype2',
                                                                  'special_clonotype3',
                                                                  'special_clonotype4',
                                                                  'special_clonotype5',
                                                                  'special_clonotype6'))

# --- Cell-type composition ---
t <- as.data.frame(table(special_clonotype$SampleName, special_clonotype$label))
colnames(t) <- c('group','celltype','value')

# --- Phase composition ---
t2 <- as.data.frame(table(special_clonotype$SampleName, special_clonotype$Phase))
colnames(t2) <- c('group','phase','value')

# --- Normalize proportions ---
data_long <- t %>%
  pivot_wider(names_from = group, values_from = value, values_fill = 0) %>%
  mutate(across(-celltype, ~ .x/sum(.x))) %>%
  pivot_longer(-celltype, names_to = "group", values_to = "value")

data_long2 <- t2 %>%
  pivot_wider(names_from = group, values_from = value, values_fill = 0) %>%
  mutate(across(-phase, ~ .x/sum(.x))) %>%
  pivot_longer(-phase, names_to = "group", values_to = "value")

# --- Define group order ---
group_levels <- c("PBMC_Baseline","Vitro_PBMC_1","IP_P2-R","Vitro_PBMC_CART_1",
                  "PBMC_6M","PBMC_12M","PBMC_18M","PBMC_30M",
                  "PBMC_Baseline_2nd","Vitro_PBMC_2","IPP2-R_2nd","Vitro_PBMC_CART_2",
                  "BM_Baseline_2nd","PBMC_1M_2nd","PBMC_3M_2nd",
                  "BM_1M_2nd","BM_3M_2nd","CSF_3M_2nd")

data_long$group <- factor(data_long$group, levels = group_levels)
data_long2$group <- factor(data_long2$group, levels = group_levels)

# --- Compute frequency and pie radius ---
group_counts <- t %>%
  group_by(group) %>%
  summarise(total_value = sum(value)) %>%
  left_join(
    tcr_process %>% group_by(SampleName) %>% summarise(sample_count = n()),
    by = c("group" = "SampleName")
  ) %>%
  mutate(
    frequency = ifelse(is.na(sample_count), 0, total_value / sample_count),
    radius = sqrt(frequency * 100 / 4) * 3,
    x0 = (as.numeric(factor(group, levels = group_levels)) - 1) * 8
  )

# --- Merge coordinates ---
data_long <- data_long %>% left_join(group_counts, by = "group")
data_long2 <- data_long2 %>% left_join(group_counts, by = "group")

# --- Plot dual-layer pie chart ---
colors_celltype <- c("#AFD8E8","#5FB2D2","#FEFE9F","#EDC806","#EA8A23",
                     "#D88591","#53A251","#B3CC9C","#FE5923")
colors_phase <- c("white","#B99F97","#FAD7B5")

p <- ggplot() +
  theme_void() +
  # --- Outer layer: cell type ---
  geom_arc_bar(
    data = data_long,
    aes(x0 = x0, y0 = 0, r0 = radius*0.4, r = radius,
        amount = value, fill = celltype),
    stat = "pie", color = "white"
  ) +
  scale_fill_manual(values = colors_celltype, name = "Cell Type") +
  new_scale_fill() +
  # --- Inner layer: cell cycle ---
  geom_arc_bar(
    data = data_long2,
    aes(x0 = x0, y0 = 0, r0 = 0, r = radius*0.4,
        amount = value, fill = phase),
    stat = "pie", color = "white"
  ) +
  scale_fill_manual(values = colors_phase, name = "Cell Cycle") +
  # --- Labels ---
  geom_text(
    data = group_counts,
    aes(x = x0, y = -radius*1.5,
        label = paste0(group, "\nFreq: ", round(frequency, 3))),
    size = 3, angle = 30
  ) +
  coord_fixed() +
  labs(title = "Cell Type and Cell Cycle Composition") +
  expand_limits(y = c(-max(group_counts$radius)*2,
                      max(group_counts$radius)))
ggsave(filename = './figures/Selected_clonotype_composition.pdf',
       plot = p, width = 6, height = 8)

##############################################
# TCR integration and GLIPH2 clustering analysis
# Construct TCR dataset, perform clustering, and visualize cluster composition
##############################################
library(scRepertoire)
library(immunarch)
library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggforce)
library(ggseqlogo)

# --- Load scRNA-seq metadata and TCR data ---
load(file = './data/cd8t_P2-R_anno_barcode.Rdata')
colnames(cd8t@meta.data)[colnames(cd8t@meta.data) == "CCT-TCR"] <- "CCT_TCR"
tcr.dir <- './data/tcr_P2-R_all/'
samples <- list.dirs(path = tcr.dir, full.names = FALSE, recursive = FALSE)

# --- Read TCR files ---
tcr <- list()
for (sample in samples) {
  csv_path <- paste0(tcr.dir, sample, '/filtered_contig_annotations.csv')
  if (file.exists(csv_path)) {
    tcr[[sample]] <- read.csv(csv_path)
  }
}

# --- Combine TCR and integrate with Seurat object ---
combined.TCR <- combineTCR(
  tcr,
  samples = names(tcr),
  removeNA = FALSE,
  removeMulti = FALSE,
  filterMulti = FALSE
)
sce <- combineExpression(
  combined.TCR,
  cd8t,
  cloneCall = "gene",
  group.by = "sample",
  proportion = TRUE
)

# --- Prepare GLIPH2 input ---
library(turboGliph)
tcr_all <- do.call(rbind, tcr)
# --- Split V(D)J annotations ---
tcr_all <- tcr_all %>%
  separate(TCR1, into = c("TRAV", "TRAJ", "TRAC"), sep = "\\.") %>%
  separate(TCR2, into = c("TRBV", "TRBD", "TRBJ", "TRBC"), sep = "\\.")

# --- Add metadata ---
meta <- cd8t@meta.data[, c('barcode','label','CCT_TCR','t_cdr3s_aa','Phase')]
tcr_all <- tcr_all %>%
  left_join(meta, by = "barcode") %>%
  filter(!is.na(label))

# --- Add clonotype annotation ---
tcr_all <- tcr_all %>%
  left_join(tcr_process[, c('barcode','special_clonotype')], by = "barcode")

# --- Standardize column names ---
colnames(tcr_all) <- c(
  "barcode","sample","TRAV","TRAJ","TRAC","CDR3a","cdr3_nt1",
  "TRBV","TRBJ","TRBD","TRBC","CDR3b","cdr3_nt2",
  "CTgene","CTnt","CTaa","CTstrict",
  "label","CCT_TCR","t_cdr3s_aa","Phase"
)

# --- GLIPH2 clustering ---
res_gliph <- turboGliph::gliph_combined(
  cdr3_sequences = tcr_all,
  n_cores = 32
)

# --- GLIPH network visualization ---
custom_palette <- function(n) {
  cols <- c("#FE5923", "#C4A6C8")
  cols[1:n]
}
p1 <-
  plot_network(
    clustering_output = res_gliph,
    color_info = "CCT_TCR",
    cluster_min_size = 1,
    local_edge_color = "lightgrey",
    global_edge_color = "darkgray",
    color_palette = custom_palette,
    show_additional_columns = c("CCT_TCR"),
    n_cores = 32
  )
ggsave(filename = './figures/CCT-TCR_GLIPH_network.pdf',
       plot = p1, width = 6, height = 8)

# --- Inspect selected clusters ---
cluster_list <- res_gliph$cluster_list
# --- Example clusters ---
cluster1 <- cluster_list$`CRG-CSVEAGWGQETQYF`
cluster2 <- cluster_list$`CRG-CASSQDSYEQYF`
table(cluster1$sample)
table(cluster1$label)
table(cluster1$Phase)
table(cluster1$CCT_TCR)
table(cluster1$special_clonotype)

# --- Sequence motif visualization ---
Cluster_aa <- cluster1$CDR3b
ggseqlogo(Cluster_aa)

# --- Cluster composition (cell type) ---
t <- as.data.frame(table(cluster2$sample, cluster2$label))
colnames(t) <- c('group','celltype','value')
data_long <- t %>%
  pivot_wider(names_from = group, values_from = value) %>%
  mutate(across(-celltype, ~ .x / sum(.x))) %>%
  pivot_longer(-celltype, names_to = "group", values_to = "value")

data_long$celltype <- factor(data_long$celltype,
                             levels = c("T_CD8_CCR7","T_CD8_GZMK","T_CD8_FCGR3A","T_CD8_NKG7",
                                        "T_CD8_HAVCR2","Undefined",
                                        "T_CD8_Cycling_PhaseS","T_CD8_Cycling_PhaseG2M","T_CD8_Cycling_mix"))
data_long$group <- factor(data_long$group,
                          levels = c("PBMC_Baseline","Vitro_PBMC_1","Vitro_PBMC_CART_1",
                                     "PBMC_6M","PBMC_12M","PBMC_18M","PBMC_30M",
                                     "PBMC_Baseline_2nd","Vitro_PBMC_2","Vitro_PBMC_CART_2",
                                     "BM_Baseline_2nd","PBMC_1M_2nd","PBMC_3M_2nd",
                                     "BM_1M_2nd","BM_3M_2nd","CSF_3M_2nd"))
data_long <- data_long %>%
  complete(group, celltype, fill = list(value = 0))
colors <- c("#AFD8E8","#5FB2D2","#FEFE9F","#EDC806","#EA8A23",
            "#D88591","#53A251","#B3CC9C","#FE5923")
p2 <-
  ggplot(data_long, aes(x = group, y = value, fill = celltype)) +
  geom_col(width = 0.4, color = "black") +
  scale_fill_manual(values = colors) +
  labs(x = "Sample", y = "Proportion",
       title = "Cluster composition") +
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(fill = NA, color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
ggsave(filename = './figures/TTC-TCR_celltype_proportion.pdf',
       plot = p2, width = 6, height = 8)

# --- CCT-TCR proportion (pie chart) ---
A <- as.data.frame(table(cluster1$CCT_TCR))
colnames(A) <- c('celltype', 'prop')
p3 <-
  ggplot() +
  geom_arc_bar(
    data = A,
    stat = "pie",
    aes(x0 = 0, y0 = 0, r0 = 1, r = 2,
        amount = prop, fill = celltype),
    color = "white"
  ) +
  scale_fill_manual(values = c("#FE5923","grey")) +
  coord_fixed() +
  theme_void() +
  labs(title = "CCT-TCR composition")
ggsave(filename = './figures/TTC-TCR_proportion.pdf',
       plot = p3, width = 6, height = 8)

##############################################
# Differential expression and GSEA analysis of TTC-TCR CD8 T cells
##############################################
library(Seurat)
library(ggplot2)
library(org.Hs.eg.db)
library(clusterProfiler)
library(msigdbr)
library(dplyr)
library(stringr)
library(ggrepel)

# --- Load Seurat object  ---
load(file = './data/cd8t_P2-R_seurat&tcr_autotcr.Rdata')

# --- Prepare GO gene sets ---
m_t2g <- msigdbr(
  species = "Homo sapiens",
  category = "C5",
  subcategory = "GO:BP"
) %>% 
  dplyr::select(gs_name, entrez_gene)

# --- Clean GO term names ---
m_t2g$gs_name <- str_replace(m_t2g$gs_name, "GOBP_", "")
m_t2g$gs_name <- gsub("_", " ", m_t2g$gs_name)
m_t2g$gs_name <- tolower(m_t2g$gs_name)

# --- DEG analysis ---
deg <- FindMarkers(
  object = cd8t,
  only.pos = FALSE,
  min.pct = 0.2,
  logfc.threshold = 0.1,
  group.by = 'TTC-TCR',
  test.use = 'MAST',
  latent.vars = 'orig.ident',
  ident.1 = 'TTC-TCR',
  ident.2 = 'Others'
)

# --- Convert SYMBOL to ENTREZ ID ---
gene_entrezid <- bitr(
  geneID = rownames(deg),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# --- Match logFC to ENTREZ IDs ---
gene_entrezid$logFC <- deg$avg_log2FC[match(gene_entrezid$SYMBOL, rownames(deg))]

# --- Prepare ranked gene list for GSEA ---
genelist <- gene_entrezid$logFC
names(genelist) <- gene_entrezid$ENTREZID
genelist <- sort(genelist, decreasing = TRUE)

# --- Run GSEA ---
gsea_res <- GSEA(
  genelist,
  TERM2GENE = m_t2g,
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH"
)
gs <- gsea_res@result
gs$ngene <- sapply(strsplit(gs$core_enrichment, "/"), length)
gs2 <- gs[, c('Description', 'NES', 'pvalue', 'qvalue', 'ngene')]
gs3 <- subset(gs2, pvalue < 0.1)

# --- Volcano plot of differential expression ---
data <- deg %>% 
  mutate(
    change = as.factor(ifelse(
      p_val_adj < 0.01 & abs(avg_log2FC) > 0.5,
      ifelse(avg_log2FC > 0.5, 'Up', 'Down'),
      'No change'
    ))
  )
data$gene <- rownames(data)
data$log_pval_adj <- -log10(pmax(data$p_val_adj, 1e-300))

# --- Limit extreme values for visualization ---
data <- subset(data, log_pval_adj < 200)
custom_colors <- c(
  "Up" = '#EA8A23',
  "Down" = '#53A251',
  "No change" = "grey80"
)
genetoshow <- c(
  'FGFBP2','GZMH','CD160','ADGRG1','S1PR5','KLRD1','CX3CR1',
  'ZEB2','NKG7','TBX21','ZNF683','TOX','MAL','CCR7','LEF1',
  'IL7R','CD27','LTB','SELL','FOS','TCF7'
)

# --- Plot volcano ---
p1 <-
  ggplot(data, aes(avg_log2FC, log_pval_adj)) +
  geom_hline(yintercept = -log10(0.01), linetype = "dashed", color = "#999999") +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "#999999") +
  geom_point(aes(color = change), size = 2, alpha = 0.5) +
  scale_color_manual(values = custom_colors) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(), legend.position = 'right') +
  geom_text_repel(
    data = filter(data, gene %in% genetoshow),
    max.overlaps = getOption("ggrepel.max.overlaps", 30),
    aes(label = gene, color = change),
    size = 3
  ) +
  xlab("Log2FC") +
  ylab("-Log10(q-value)")
ggsave(filename = './figures/volcano_plot.pdf',
       plot = p1, width = 8, height = 8)

# --- GSEA bubble plot visualization ---
dat_plot <- data.frame(
  Description = gs$Description,
  NES = gs$NES,
  X.log10pvalue = -log10(gs$pvalue),
  setSize = gs$ngene
)
dat_plot$threshold <- factor(
  ifelse(dat_plot$NES > 0, 'Up', 'Down'),
  levels = c('Up', 'Down')
)
dat_plot <- dat_plot %>% arrange(NES)
dat_plot$Description <- factor(dat_plot$Description, levels = dat_plot$Description)

# --- Plot ---
p2 <- ggplot(dat_plot, aes(x = NES, y = X.log10pvalue, color = threshold)) + 
  geom_point(aes(size = setSize)) +
  scale_color_manual(values = c('Up' = '#EA8A23', 'Down' = '#53A251')) +
  scale_size(range = c(5, 10)) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  xlab('NES') +
  ylab('-Log10(P-value)') +
  geom_text_repel(aes(label = Description), size = 3) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.5, alpha = 0.3) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black", linewidth = 0.5, alpha = 0.3)
ggsave(filename = './figures/GSEA_plot.pdf',
       plot = p2, width = 8, height = 8)

##############################################
# CDR3 length distribution heatmap visualization
##############################################
library(dplyr)
library(tidyverse)
library(ComplexHeatmap)
library(grid)

# --- Load data ---
tcr_all_cd8t <- read.csv('./data/tcr_all_cd8t_TTC-TCR.csv', row.names = 1, check.names = FALSE)
colnames(tcr_all_cd8t)[colnames(tcr_all_cd8t) == "TTC-TCR"] <- "TTC_TCR"

# --- Compute CDR3 length distribution ---
length_counts <- tcr_all_cd8t %>%
  mutate(TRB_length = nchar(CDR3b)) %>%
  group_by(TTC_TCR, TRB_length) %>%
  summarise(count = n(), .groups = 'drop')
colnames(length_counts) <- c("sample", "TRB_length", "count")

# --- Convert to matrix format ---
length_matrix <- length_counts %>%
  pivot_wider(
    names_from = TRB_length,
    values_from = count,
    values_fill = list(count = 0)
  ) %>%
  as.data.frame()
rownames(length_matrix) <- length_matrix$sample
length_matrix <- length_matrix[, colnames(length_matrix) != "NA"]
length_matrix <- length_matrix[, colnames(length_matrix) != "sample"]

# --- Order columns by numeric CDR3 length ---
length_matrix <- length_matrix[, order(as.numeric(colnames(length_matrix)))]

# --- Prepare heatmap data ---
heatmap_data <- as.matrix(length_matrix)
heatmap_data_zscore <- t(scale(t(heatmap_data)))
my_colors <- colorRampPalette(c("#F1CCCC", "#B22222"))(100)

# --- Plot heatmap ---
p <-
  Heatmap(
    heatmap_data_zscore,
    name = "Count",
    row_title = "Sample",
    column_title = "CDR3b aa length",
    col = my_colors,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    height = unit(12, "cm"),
    width = unit(18, "cm"),
    column_gap = unit(1, "mm"),
    show_heatmap_legend = FALSE,
    cell_fun = function(j, i, x, y, width, height, fill) {
      grid.rect(
        x = x, y = y,
        width = width, height = height,
        gp = gpar(col = "white", fill = fill)
      )
    }
  )
pdf('./figures/CDR3length_heatmap.pdf', width = 8, height = 6)
ComplexHeatmap::draw(p)
dev.off()

##############################################
# Spatial kernel density visualization of gene expression with cells
##############################################
library(Seurat)
library(ks)
library(ggplot2)
library(scales)

# --- Load data ---
load(file = './data/STrna_seurat_obj.Rdata')
seurat_obj <- STrna_obj

# --- Extract spatial coordinates and gene expression ---
coords <- Embeddings(seurat_obj, "spatial")
gene_expr <- FetchData(seurat_obj, vars = "CXCL13")[, 1]

cell <- data.frame(
  spatial_1 = coords[, 1],
  spatial_2 = coords[, 2],
  label = seurat_obj$label
)

# --- Kernel density estimation (weighted by expression) ---
kde_result <- kde(
  x = coords,
  w = gene_expr / sum(gene_expr),
  gridsize = c(500, 500),
  binned = TRUE,
  bgridsize = c(1000, 1000)
  # H = diag(c(100, 100))  # optional bandwidth control
)

# --- Convert KDE result to data frame ---
density_df <- expand.grid(
  x = kde_result$eval.points[[1]],
  y = kde_result$eval.points[[2]]
)
density_df$density <- as.vector(kde_result$estimate)

# --- Define color scale range ---
color_min <- min(density_df$density)
color_max <- quantile(density_df$density, 0.99)

# --- Spatial density visualization ---
p <-
  ggplot() +
  # Density layer
  geom_raster(
    data = density_df,
    aes(x, y, fill = density),
    interpolate = TRUE,
    alpha = 0.5
  ) +
  scale_fill_gradientn(
    colors = c("#B4D0DE", "#D6C448", "#E7A011", "#D84E17"),
    values = rescale(c(0, 0.4, 0.7, 1)),
    limits = c(color_min, color_max),
    oob = squish
  ) +
  geom_point(
    data = as.data.frame(cell),
    aes(x = spatial_1, y = spatial_2, color = label),
    size = 0.3
  )+
  theme_void() +
  theme(
    panel.background = element_blank(),
    plot.background = element_blank(),
    legend.background = element_blank()
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))
ggsave(filename = './figures/CXCL13_Spatial_density.pdf',
       plot = p, width = 8, height = 8)

##############################################
# Boxplot of CXCL13 spatial density across cell types
##############################################
library(ggplot2)
library(dplyr)
library(ggsignif)
# --- Load data ---
datadis <- read.csv("./data/Celltype2PCdistance.csv") %>% data.frame()

# --- Define pairwise comparisons ---
groups <- unique(datadis$Celltype)
all_pairs <- combn(groups, 2, simplify = FALSE)

# --- Boxplot visualization ---
p_cxcl13_box <- ggplot(datadis, aes(x = Celltype, y = MedianCXCL13spatialDensity)) +
  stat_boxplot(
    geom = "errorbar",
    width = 0.25,
    color = 'black',
    size = 1
  ) +
  geom_boxplot(
    aes(fill = Celltype),
    width = 0.6,
    size = 0.5,
    linewidth = 1
  ) +
  geom_jitter(
    aes(fill = Celltype),
    width = 0,
    shape = 21,
    size = 3.5
  ) +
  scale_fill_manual(
    values = c('#345C7D','#FA8071','#ADD3E2','grey','#E9B48F')
  ) +
  scale_x_discrete(
    limits = c('IFITM1+B','IFITM1-B','Tfh','Non_Tfh_CD4T','Other')
  ) +
  theme(
    panel.background = element_blank(),
    panel.grid = element_blank(),
    legend.position = "none",
    axis.line = element_line(colour = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    aspect.ratio = 1.25
  )
ggsave(filename = './figures/CXCL13_spatial_density_boxplot.pdf',
       plot = p_cxcl13_box, width = 6, height = 6)
