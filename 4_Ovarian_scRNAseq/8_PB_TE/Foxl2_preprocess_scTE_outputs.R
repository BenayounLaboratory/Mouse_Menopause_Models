setwd("~/Dropbox/Benayoun_lab/Projects/Menopause_model_project/Data/For_Github/4_Ovarian_scRNAseq/8_PB_TE/Foxl2_preprocess_scTE_outputs.R")

library(Seurat)
library(SeuratDisk)
library(Matrix)
library(ggplot2)

rm(list=ls())

###############################################################
# Preprocess scTE output for TE analysis
# Foxl2 dataset
###############################################################

###############################################################
# 1. Import data files and combine data
###############################################################

# Load annotated Seurat object
load("/Volumes/MKimbackup1/Menopause_model_project/Sequencing/Analysis/3_Celltype_annotation/Foxl2/2025-11-05_10x_ovary_Benayoun_lab_Foxl2_Seurat_object_with_final_annotation.RData")

# Extract RNA counts
ovary.Foxl2.RNA.counts <- ovary.Foxl2@assays$RNA@counts

# Read scTE files

# WT Young
wt_young_1_TEs <- read_h5ad("../scTE_out_Foxl2_wt_young_1.h5ad")
wt_young_1_TEs <- CreateSeuratObject(counts = t(as.matrix(wt_young_1_TEs$X)))

wt_young_2_TEs <- read_h5ad("../scTE_out_Foxl2_wt_young_2.h5ad")
wt_young_2_TEs <- CreateSeuratObject(counts = t(as.matrix(wt_young_2_TEs$X)))

wt_young_3_TEs <- read_h5ad("../scTE_out_Foxl2_wt_young_3.h5ad")
wt_young_3_TEs <- CreateSeuratObject(counts = t(as.matrix(wt_young_3_TEs$X)))

# WT Midage

wt_midage_0_TEs <- read_h5ad("../scTE_out_Foxl2_wt.h5ad")
wt_midage_0_TEs <- CreateSeuratObject(counts = t(as.matrix(wt_midage_0_TEs$X)))

wt_midage_1_TEs <- read_h5ad("../scTE_out_Foxl2_wt_midage_1.h5ad")
wt_midage_1_TEs <- CreateSeuratObject(counts = t(as.matrix(wt_midage_1_TEs$X)))

wt_midage_2_TEs <- read_h5ad("../scTE_out_Foxl2_wt_midage_2.h5ad")
wt_midage_2_TEs <- CreateSeuratObject(counts = t(as.matrix(wt_midage_2_TEs$X)))

wt_midage_3_TEs <- read_h5ad("../scTE_out_Foxl2_wt_midage_3.h5ad")
wt_midage_3_TEs <- CreateSeuratObject(counts = t(as.matrix(wt_midage_3_TEs$X)))

# WT Old
wt_old_3_TEs <- read_h5ad("../scTE_out_Foxl2_wt_old_3.h5ad")
wt_old_3_TEs <- CreateSeuratObject(counts = t(as.matrix(wt_old_3_TEs$X)))

# HET Young
het_young_1_TEs <- read_h5ad("../scTE_out_Foxl2_het_young_1.h5ad")
het_young_1_TEs <- CreateSeuratObject(counts = t(as.matrix(het_young_1_TEs$X)))

het_young_2_TEs <- read_h5ad("../scTE_out_Foxl2_het_young_2.h5ad")
het_young_2_TEs <- CreateSeuratObject(counts = t(as.matrix(het_young_2_TEs$X)))

het_young_3_TEs <- read_h5ad("../scTE_out_Foxl2_het_young_3.h5ad")
het_young_3_TEs <- CreateSeuratObject(counts = t(as.matrix(het_young_3_TEs$X)))

# HET Midage
het_midage_0_TEs <- read_h5ad("../scTE_out_Foxl2_het.h5ad")
het_midage_0_TEs <- CreateSeuratObject(counts = t(as.matrix(het_midage_0_TEs$X)))

het_midage_1_TEs <- read_h5ad("../scTE_out_Foxl2_het_midage_1.h5ad")
het_midage_1_TEs <- CreateSeuratObject(counts = t(as.matrix(het_midage_1_TEs$X)))

het_midage_2_TEs <- read_h5ad("../scTE_out_Foxl2_het_midage_2.h5ad")
het_midage_2_TEs <- CreateSeuratObject(counts = t(as.matrix(het_midage_2_TEs$X)))

het_midage_3_TEs <- read_h5ad("../scTE_out_Foxl2_het_midage_3.h5ad")
het_midage_3_TEs <- CreateSeuratObject(counts = t(as.matrix(het_midage_3_TEs$X)))

# HET Old
het_old_3_TEs <- read_h5ad("../scTE_out_Foxl2_het_old_3.h5ad")
het_old_3_TEs <- CreateSeuratObject(counts = t(as.matrix(het_old_3_TEs$X)))

# Rename colnames to match Seurat object
# WT Young
wt_young_1_TEs <- RenameCells(
  wt_young_1_TEs,
  new.names = paste0("Foxl2_wt_young_1_", colnames(wt_young_1_TEs), "-1")
)

wt_young_2_TEs <- RenameCells(
  wt_young_2_TEs,
  new.names = paste0("Foxl2_wt_young_2_", colnames(wt_young_2_TEs), "-1")
)

wt_young_3_TEs <- RenameCells(
  wt_young_3_TEs,
  new.names = paste0("Foxl2_wt_young_3_", colnames(wt_young_3_TEs), "-1")
)

# WT Midage (including the unassigned age as midage_0)
wt_midage_0_TEs <- RenameCells(
  wt_midage_0_TEs,
  new.names = paste0("Foxl2_wt_midage_0_", colnames(wt_midage_0_TEs), "-1")
)

wt_midage_1_TEs <- RenameCells(
  wt_midage_1_TEs,
  new.names = paste0("Foxl2_wt_midage_1_", colnames(wt_midage_1_TEs), "-1")
)

wt_midage_2_TEs <- RenameCells(
  wt_midage_2_TEs,
  new.names = paste0("Foxl2_wt_midage_2_", colnames(wt_midage_2_TEs), "-1")
)

wt_midage_3_TEs <- RenameCells(
  wt_midage_3_TEs,
  new.names = paste0("Foxl2_wt_midage_3_", colnames(wt_midage_3_TEs), "-1")
)

# WT Old
wt_old_3_TEs <- RenameCells(
  wt_old_3_TEs,
  new.names = paste0("Foxl2_wt_old_3_", colnames(wt_old_3_TEs), "-1")
)


# HET Young
het_young_1_TEs <- RenameCells(
  het_young_1_TEs,
  new.names = paste0("Foxl2_het_young_1_", colnames(het_young_1_TEs), "-1")
)

het_young_2_TEs <- RenameCells(
  het_young_2_TEs,
  new.names = paste0("Foxl2_het_young_2_", colnames(het_young_2_TEs), "-1")
)

het_young_3_TEs <- RenameCells(
  het_young_3_TEs,
  new.names = paste0("Foxl2_het_young_3_", colnames(het_young_3_TEs), "-1")
)

# HET Midage (including unassigned as midage_0)
het_midage_0_TEs <- RenameCells(
  het_midage_0_TEs,
  new.names = paste0("Foxl2_het_midage_0_", colnames(het_midage_0_TEs), "-1")
)

het_midage_1_TEs <- RenameCells(
  het_midage_1_TEs,
  new.names = paste0("Foxl2_het_midage_1_", colnames(het_midage_1_TEs), "-1")
)

het_midage_2_TEs <- RenameCells(
  het_midage_2_TEs,
  new.names = paste0("Foxl2_het_midage_2_", colnames(het_midage_2_TEs), "-1")
)

het_midage_3_TEs <- RenameCells(
  het_midage_3_TEs,
  new.names = paste0("Foxl2_het_midage_3_", colnames(het_midage_3_TEs), "-1")
)

# HET Old
het_old_3_TEs <- RenameCells(
  het_old_3_TEs,
  new.names = paste0("Foxl2_het_old_3_", colnames(het_old_3_TEs), "-1")
)

# Select cell barcodes detected by both RNA and scTE
# WT Young
joint.bcs.wt_young_1 <- intersect(colnames(wt_young_1_TEs), colnames(ovary.Foxl2))
joint.bcs.wt_young_2 <- intersect(colnames(wt_young_2_TEs), colnames(ovary.Foxl2))
joint.bcs.wt_young_3 <- intersect(colnames(wt_young_3_TEs), colnames(ovary.Foxl2))

# WT Old
joint.bcs.wt_midage_0   <- intersect(colnames(wt_midage_0_TEs),   colnames(ovary.Foxl2))
joint.bcs.wt_midage_1   <- intersect(colnames(wt_midage_1_TEs),   colnames(ovary.Foxl2))
joint.bcs.wt_midage_2   <- intersect(colnames(wt_midage_2_TEs),   colnames(ovary.Foxl2))
joint.bcs.wt_midage_3   <- intersect(colnames(wt_midage_3_TEs),   colnames(ovary.Foxl2))

# WT Super-old
joint.bcs.wt_old_3 <- intersect(colnames(wt_old_3_TEs), colnames(ovary.Foxl2))

# HET Young
joint.bcs.het_young_1 <- intersect(colnames(het_young_1_TEs), colnames(ovary.Foxl2))
joint.bcs.het_young_2 <- intersect(colnames(het_young_2_TEs), colnames(ovary.Foxl2))
joint.bcs.het_young_3 <- intersect(colnames(het_young_3_TEs), colnames(ovary.Foxl2))

# HET Old
joint.bcs.het_midage_0   <- intersect(colnames(het_midage_0_TEs),   colnames(ovary.Foxl2))
joint.bcs.het_midage_1   <- intersect(colnames(het_midage_1_TEs),   colnames(ovary.Foxl2))
joint.bcs.het_midage_2   <- intersect(colnames(het_midage_2_TEs),   colnames(ovary.Foxl2))
joint.bcs.het_midage_3   <- intersect(colnames(het_midage_3_TEs),   colnames(ovary.Foxl2))

# HET Super-old
joint.bcs.het_old_3 <- intersect(colnames(het_old_3_TEs), colnames(ovary.Foxl2))


# Select overlapping barcodes from scTE for merging
# WT Young
ovary.Foxl2.wt_young_1   <- wt_young_1_TEs[, joint.bcs.wt_young_1]
ovary.Foxl2.wt_young_2   <- wt_young_2_TEs[, joint.bcs.wt_young_2]
ovary.Foxl2.wt_young_3   <- wt_young_3_TEs[, joint.bcs.wt_young_3]

# WT Old
ovary.Foxl2.wt_midage_0     <- wt_midage_0_TEs[, joint.bcs.wt_midage_0]
ovary.Foxl2.wt_midage_1     <- wt_midage_1_TEs[, joint.bcs.wt_midage_1]
ovary.Foxl2.wt_midage_2     <- wt_midage_2_TEs[, joint.bcs.wt_midage_2]
ovary.Foxl2.wt_midage_3     <- wt_midage_3_TEs[, joint.bcs.wt_midage_3]

# WT Super-old
ovary.Foxl2.wt_old_3  <- wt_old_3_TEs[, joint.bcs.wt_old_3]

# HET Young
ovary.Foxl2.het_young_1  <- het_young_1_TEs[, joint.bcs.het_young_1]
ovary.Foxl2.het_young_2  <- het_young_2_TEs[, joint.bcs.het_young_2]
ovary.Foxl2.het_young_3  <- het_young_3_TEs[, joint.bcs.het_young_3]

# HET Old
ovary.Foxl2.het_midage_0    <- het_midage_0_TEs[, joint.bcs.het_midage_0]
ovary.Foxl2.het_midage_1    <- het_midage_1_TEs[, joint.bcs.het_midage_1]
ovary.Foxl2.het_midage_2    <- het_midage_2_TEs[, joint.bcs.het_midage_2]
ovary.Foxl2.het_midage_3    <- het_midage_3_TEs[, joint.bcs.het_midage_3]

# HET Super-old
ovary.Foxl2.het_old_3 <- het_old_3_TEs[, joint.bcs.het_old_3]

# Check if row names of all objects are of same order before merging
te.list <- list(
  ovary.Foxl2.wt_young_1, ovary.Foxl2.wt_young_2, ovary.Foxl2.wt_young_3,
  ovary.Foxl2.wt_midage_0,   ovary.Foxl2.wt_midage_1,   ovary.Foxl2.wt_midage_2,
  ovary.Foxl2.wt_midage_3,   ovary.Foxl2.wt_old_3,
  ovary.Foxl2.het_young_1, ovary.Foxl2.het_young_2, ovary.Foxl2.het_young_3,
  ovary.Foxl2.het_midage_0,   ovary.Foxl2.het_midage_1,   ovary.Foxl2.het_midage_2,
  ovary.Foxl2.het_midage_3,   ovary.Foxl2.het_old_3
)

ref.rows       <- rownames(te.list[[1]])
all_same_order <- all(vapply(te.list, function(x) identical(rownames(x), ref.rows), logical(1)))
print(all_same_order)   # TRUE

# Combine scTE results
ovary.Foxl2.scTE <- merge(
  ovary.Foxl2.wt_young_1,
  c(
    ovary.Foxl2.wt_young_2, ovary.Foxl2.wt_young_3,
    ovary.Foxl2.wt_midage_0,   ovary.Foxl2.wt_midage_1,
    ovary.Foxl2.wt_midage_2,   ovary.Foxl2.wt_midage_3,
    ovary.Foxl2.wt_old_3,
    ovary.Foxl2.het_young_1, ovary.Foxl2.het_young_2, ovary.Foxl2.het_young_3,
    ovary.Foxl2.het_midage_0,   ovary.Foxl2.het_midage_1,   ovary.Foxl2.het_midage_2,
    ovary.Foxl2.het_midage_3,
    ovary.Foxl2.het_old_3
  )
)

# Filter unique TEs (exclude feature names found in the original Seurat object)
my.scTE.unique <- setdiff(rownames(ovary.Foxl2.scTE), rownames(ovary.Foxl2.RNA.counts))
length(my.scTE.unique)
my.ovary.Foxl2.scTE.unique <- ovary.Foxl2.scTE[my.scTE.unique, ]

# Add prefix to TE names
assay_obj <- my.ovary.Foxl2.scTE.unique@assays[["RNA"]]

# Use counts as the canonical feature list
old <- rownames(assay_obj@counts)
new <- paste0("TE_", old)

# Rename in counts
rownames(assay_obj@counts) <- new

# Also rename in data / scale.data if present
if (!is.null(assay_obj@data) && nrow(assay_obj@data) == length(old)) {
  rownames(assay_obj@data) <- new
}
if (!is.null(assay_obj@scale.data) && nrow(assay_obj@scale.data) == length(old)) {
  rownames(assay_obj@scale.data) <- new
}

# Put the assay back
my.ovary.Foxl2.scTE.unique@assays[["RNA"]] <- assay_obj

# Combine my.ovary.Foxl2 and scTE data
# Check that colnames are in the same order
if (!identical(colnames(ovary.Foxl2.RNA.counts), colnames(assay_obj))) {
  # Reorder the TE counts to match the RNA counts
  assay_obj <- assay_obj[, colnames(ovary.Foxl2.RNA.counts)]
}

all_same_order <- identical(colnames(ovary.Foxl2.RNA.counts), colnames(assay_obj))
print(all_same_order)     # [1] TRUE

# Combine datasets
ovary.Foxl2.genes.TEs.combined <- rbind(ovary.Foxl2.RNA.counts, assay_obj)

ovary.Foxl2.genes.TEs.combined.seurat <- CreateSeuratObject(counts = ovary.Foxl2.genes.TEs.combined)

# Transfer metadata from ovary.Foxl2 - Age, Library, Genotype, Batch, celltype.level1, celltype.level2

all_same_order <- identical(colnames(ovary.Foxl2), colnames(ovary.Foxl2.genes.TEs.combined.seurat))
print(all_same_order)     # [1] TRUE

ovary.Foxl2.genes.TEs.combined.seurat$Age <- ovary.Foxl2$Age
ovary.Foxl2.genes.TEs.combined.seurat$Library <- ovary.Foxl2$Library
ovary.Foxl2.genes.TEs.combined.seurat$Genotype <- ovary.Foxl2$Genotype
ovary.Foxl2.genes.TEs.combined.seurat$Batch <- ovary.Foxl2$Batch
ovary.Foxl2.genes.TEs.combined.seurat$celltype.level1 <- ovary.Foxl2$celltype.level1
ovary.Foxl2.genes.TEs.combined.seurat$celltype.level2 <- ovary.Foxl2$celltype.level2
ovary.Foxl2.genes.TEs.combined.seurat$decontX_contamination <- ovary.Foxl2$decontX_contamination

###############################################################
# 2. Process and QC combined Seurat object
###############################################################

############### QC - mitochondrial genes & TE proportions ###############
ovary.Foxl2.genes.TEs.combined.seurat[["percent.mito"]] <- PercentageFeatureSet(ovary.Foxl2.genes.TEs.combined.seurat, pattern = "^mt-")

# Save data
save(ovary.Foxl2.genes.TEs.combined.seurat, file = paste(Sys.Date(),"Foxl2_Seurat_object_scTE_combined.RData",sep = "_"))

# Normalize data & SCTransform
ovary.Foxl2.genes.TEs.combined.seurat <- NormalizeData(ovary.Foxl2.genes.TEs.combined.seurat, normalization.method = "LogNormalize", scale.factor = 10000)
ovary.Foxl2.genes.TEs.combined.seurat <- SCTransform(object = ovary.Foxl2.genes.TEs.combined.seurat, vars.to.regress = c("nFeature_RNA", "percent.mito", "decontX_contamination", "Library", "Batch"))

save(ovary.Foxl2.genes.TEs.combined.seurat, file = paste0(Sys.Date(),"_Foxl2_Seurat_object_scTE_combined_postSCT.RData"))

ovary.Foxl2.genes.TEs.combined.seurat <- RunPCA(ovary.Foxl2.genes.TEs.combined.seurat, npcs = 50)

# Determine the ‘dimensionality’ of the dataset
pdf(paste0(Sys.Date(), "_Foxl2_scTE_combined_ElbowPlot.pdf"))
ElbowPlot(ovary.Foxl2.genes.TEs.combined.seurat, ndims = 50)
dev.off()

################################################################################
# https://hbctraining.github.io/scRNA-seq/lessons/elbow_plot_metric.html
# To give us an idea of the number of PCs needed to be included:
# We can calculate where the principal components start to elbow by taking the larger value of:
#    - The point where the principal components only contribute 5% of standard deviation
#    - The principal components cumulatively contribute 90% of the standard deviation.
#    - The point where the percent change in variation between the consecutive PCs is less than 0.1%.

# Determine percent of variation associated with each PC
pct <- ovary.Foxl2.genes.TEs.combined.seurat[["pca"]]@stdev / sum(ovary.Foxl2.genes.TEs.combined.seurat[["pca"]]@stdev) * 100

# Calculate cumulative percents for each PC
cumu <- cumsum(pct)

# Determine which PC exhibits cumulative percent greater than 90% and % variation associated with the PC as less than 5
co1 <- which(cumu > 90 & pct < 5)[1]
co1

# Determine the difference between variation of PC and subsequent PC
co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1

# last point where change of % of variation is more than 0.1%.
co2

# Minimum of the two calculation
pcs <- min(co1, co2)
pcs

# Based on these metrics, first 16 PCs to generate the clusters.
# We can plot the elbow plot again and overlay the information determined using our metrics:

# Create a dataframe with values
plot_df <- data.frame(pct  = pct,
                      cumu = cumu,
                      rank = 1:length(pct))

# Elbow plot to visualize
pdf(paste0(Sys.Date(), "_Foxl2_scTE_combined_elbowplot_threshmidage_analysis.pdf"), height = 5, width= 6)
ggplot(plot_df, aes(cumu, pct, label = rank, color = rank > pcs)) +
  geom_text() +
  geom_vline(xintercept = 90, color = "grey") +
  geom_hline(yintercept = min(pct[pct > 5]), color = "grey") +
  theme_bw()
dev.off()

###############################################################################
# run dimensionality reduction algorithm
ovary.Foxl2.genes.TEs.combined.seurat <- RunUMAP(ovary.Foxl2.genes.TEs.combined.seurat, dims = 1:pcs)
ovary.Foxl2.genes.TEs.combined.seurat <- FindNeighbors(ovary.Foxl2.genes.TEs.combined.seurat, dims = 1:pcs)
ovary.Foxl2.genes.TEs.combined.seurat <- FindClusters(object = ovary.Foxl2.genes.TEs.combined.seurat, resolution = 2)

save(ovary.Foxl2.genes.TEs.combined.seurat, file = paste0(Sys.Date(),"_Foxl2_Seurat_object_scTE_combined_FINAL.RData"))

################################################################################################################################################################
sink(file = paste(Sys.Date(),"_Foxl2_scTE_combined_Seurat_QC_and_filter_processing_session_Info.txt", sep =""))
sessionInfo()
sink()
