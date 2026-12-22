setwd("~/Dropbox/Benayoun_lab/Projects/Menopause_model_project/Data/For_Github/4_Ovarian_scRNAseq/8_PB_TE")

library(Seurat)
library(SeuratDisk)
library(Matrix)

###############################################################
# Preprocess scTE output for TE analysis
# Aging model dataset
###############################################################

###############################################################
# 1. Import data files and combine data
###############################################################

# Load annotated Seurat object
load("/Volumes/MKimbackup1/Menopause_model_project/Sequencing/Analysis/3_Celltype_annotation/Aging/2025-11-05_10x_ovary_Benayoun_lab_AC_Seurat_object_with_final_annotation.RData")

# Extract RNA counts
ovary.AC.RNA.counts <- ovary.AC@assays$RNA@counts

# Read scTE files
YF1_TEs <- read_h5ad("../scTE_out_YF_1.h5ad")
YF1_TEs <- CreateSeuratObject(counts = t(as.matrix(YF1_TEs$X)))

YF2_TEs <- read_h5ad("../scTE_out_YF_2.h5ad")
YF2_TEs <- CreateSeuratObject(counts = t(as.matrix(YF2_TEs$X)))

YF3_TEs <- read_h5ad("../scTE_out_YF_3.h5ad")
YF3_TEs <- CreateSeuratObject(counts = t(as.matrix(YF3_TEs$X)))

OF1_TEs <- read_h5ad("../scTE_out_OF_1.h5ad")
OF1_TEs <- CreateSeuratObject(counts = t(as.matrix(OF1_TEs$X)))

OF2_TEs <- read_h5ad("../scTE_out_OF_2.h5ad")
OF2_TEs <- CreateSeuratObject(counts = t(as.matrix(OF2_TEs$X)))

OF3_TEs <- read_h5ad("../scTE_out_OF_3.h5ad")
OF3_TEs <- CreateSeuratObject(counts = t(as.matrix(OF3_TEs$X)))

dim(YF1_TEs)     # [1] 56422  4919
dim(YF2_TEs)     # [1] 56422  4795
dim(YF3_TEs)     # [1] 56422  5610
dim(OF1_TEs)     # [1] 56422  4079
dim(OF2_TEs)     # [1] 56422  1899
dim(OF3_TEs)     # [1] 56422  4795

# Rename colnames to match Seurat object
YF1_TEs <- RenameCells(
  YF1_TEs,
  new.names = paste0("YF_1_", colnames(YF1_TEs), "-1")
)

YF2_TEs <- RenameCells(
  YF2_TEs,
  new.names = paste0("YF_2_", colnames(YF2_TEs), "-1")
)

YF3_TEs <- RenameCells(
  YF3_TEs,
  new.names = paste0("YF_3_", colnames(YF3_TEs), "-1")
)

OF1_TEs <- RenameCells(
  OF1_TEs,
  new.names = paste0("OF_1_", colnames(OF1_TEs), "-1")
)

OF2_TEs <- RenameCells(
  OF2_TEs,
  new.names = paste0("OF_2_", colnames(OF2_TEs), "-1")
)

OF3_TEs <- RenameCells(
  OF3_TEs,
  new.names = paste0("OF_3_", colnames(OF3_TEs), "-1")
)

# Select cell barcodes detected by both RNA and scTE
joint.bcs.YF1 <- intersect(colnames(YF1_TEs), colnames(ovary.AC))
joint.bcs.YF2 <- intersect(colnames(YF2_TEs), colnames(ovary.AC))
joint.bcs.YF3 <- intersect(colnames(YF3_TEs), colnames(ovary.AC))

joint.bcs.OF1 <- intersect(colnames(OF1_TEs), colnames(ovary.AC))
joint.bcs.OF2 <- intersect(colnames(OF2_TEs), colnames(ovary.AC))
joint.bcs.OF3 <- intersect(colnames(OF3_TEs), colnames(ovary.AC))

# Select overlapping barcodes from scTE for merging
ovary.AC.YF1           <- YF1_TEs[, joint.bcs.YF1]
ovary.AC.YF2           <- YF2_TEs[, joint.bcs.YF2]
ovary.AC.YF3           <- YF3_TEs[, joint.bcs.YF3]

ovary.AC.OF1           <- OF1_TEs[, joint.bcs.OF1]
ovary.AC.OF2           <- OF2_TEs[, joint.bcs.OF2]
ovary.AC.OF3           <- OF3_TEs[, joint.bcs.OF3]

# Check if row names of all objects are of same order before merging
all_same_order <- identical(rownames(ovary.AC.YF1), rownames(ovary.AC.YF2)) &&
                  identical(rownames(ovary.AC.YF1), rownames(ovary.AC.YF3)) &&
                  identical(rownames(ovary.AC.YF1), rownames(ovary.AC.OF1)) &&
                  identical(rownames(ovary.AC.YF1), rownames(ovary.AC.OF2)) &&
                  identical(rownames(ovary.AC.YF1), rownames(ovary.AC.OF3))
print(all_same_order)     # [1] TRUE

# Combine scTE results
ovary.AC.scTE <- merge(ovary.AC.YF1,
                       c(ovary.AC.YF2,ovary.AC.YF3,
                       ovary.AC.OF1,ovary.AC.OF2,ovary.AC.OF3))

# Filter unique TEs (exclude feature names found in the original Seurat object)
my.scTE.unique <- setdiff(rownames(ovary.AC.scTE), rownames(ovary.AC.RNA.counts))
length(my.scTE.unique)     # [1] 35483
my.ovary.AC.scTE.unique <- ovary.AC.scTE[my.scTE.unique,]

# Add prefix to TE names
assay_obj  <- my.ovary.AC.scTE.unique@assays[['RNA']]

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
my.ovary.AC.scTE.unique@assays[["RNA"]] <- assay_obj

# Combine my.ovary.AC and scTE data
# Check that colnames are in the same order
if (!identical(colnames(ovary.AC.RNA.counts), colnames(assay_obj))) {
  # Reorder the TE counts to match the RNA counts
  assay_obj <- assay_obj[, colnames(ovary.AC.RNA.counts)]
}

all_same_order <- identical(colnames(ovary.AC.RNA.counts), colnames(assay_obj))
print(all_same_order)     # [1] TRUE

# Combine datasets
ovary.AC.genes.TEs.combined <- rbind(ovary.AC.RNA.counts, assay_obj@counts)

ovary.AC.genes.TEs.combined.seurat <- CreateSeuratObject(counts = ovary.AC.genes.TEs.combined)

# Transfer metadata from ovary.AC - Age, Library, celltype.level1, celltype.level2
all_same_order <- identical(colnames(ovary.AC), colnames(ovary.AC.genes.TEs.combined.seurat))
print(all_same_order)     # [1] TRUE

ovary.AC.genes.TEs.combined.seurat$Age <- ovary.AC$Age
ovary.AC.genes.TEs.combined.seurat$Library <- ovary.AC$Library
ovary.AC.genes.TEs.combined.seurat$celltype.level1 <- ovary.AC$celltype.level1
ovary.AC.genes.TEs.combined.seurat$celltype.level2 <- ovary.AC$celltype.level2
ovary.AC.genes.TEs.combined.seurat$decontX_contamination <- ovary.AC$decontX_contamination
ovary.AC.genes.TEs.combined.seurat$Batch <- ovary.AC$Batch

ovary.AC.genes.TEs.combined.seurat$Age <- factor(ovary.AC.genes.TEs.combined.seurat$Age, levels = c("YF","OF"))

###############################################################
# 2. Process and QC combined Seurat object
###############################################################

############### QC ###############
ovary.AC.genes.TEs.combined.seurat[["percent.mito"]] <- PercentageFeatureSet(ovary.AC.genes.TEs.combined.seurat, pattern = "^mt-")

# Save data
save(ovary.AC.genes.TEs.combined.seurat, file = paste(Sys.Date(),"Aging_Seurat_object_scTE_combined.RData",sep = "_"))

# Normalize data & SCTransform
ovary.AC.genes.TEs.combined.seurat <- NormalizeData(ovary.AC.genes.TEs.combined.seurat, normalization.method = "LogNormalize", scale.factor = 10000)
ovary.AC.genes.TEs.combined.seurat <- SCTransform(object = ovary.AC.genes.TEs.combined.seurat, vars.to.regress = c("nFeature_RNA", "percent.mito", "decontX_contamination", "Library"))

save(ovary.AC.genes.TEs.combined.seurat, file = paste0(Sys.Date(),"_Aging_Seurat_object_scTE_combined_postSCT.RData"))

ovary.AC.genes.TEs.combined.seurat <- RunPCA(ovary.AC.genes.TEs.combined.seurat, npcs = 50)

# Determine the ‘dimensionality’ of the dataset
pdf(paste0(Sys.Date(), "_Aging_scTE_combined_ElbowPlot.pdf"))
ElbowPlot(ovary.AC.genes.TEs.combined.seurat, ndims = 50)
dev.off()

################################################################################
# https://hbctraining.github.io/scRNA-seq/lessons/elbow_plot_metric.html
# To give us an idea of the number of PCs needed to be included:
# We can calculate where the principal components start to elbow by taking the larger value of:
#    - The point where the principal components only contribute 5% of standard deviation
#    - The principal components cumulatively contribute 90% of the standard deviation.
#    - The point where the percent change in variation between the consecutive PCs is less than 0.1%.

# Determine percent of variation associated with each PC
pct <- ovary.AC.genes.TEs.combined.seurat[["pca"]]@stdev / sum(ovary.AC.genes.TEs.combined.seurat[["pca"]]@stdev) * 100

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
pdf(paste0(Sys.Date(), "_Aging_scTE_combined_elbowplot_threshold_analysis.pdf"), height = 5, width= 6)
ggplot(plot_df, aes(cumu, pct, label = rank, color = rank > pcs)) +
  geom_text() +
  geom_vline(xintercept = 90, color = "grey") +
  geom_hline(yintercept = min(pct[pct > 5]), color = "grey") +
  theme_bw()
dev.off()

###############################################################################
# run dimensionality reduction algorithm
ovary.AC.genes.TEs.combined.seurat <- RunUMAP(ovary.AC.genes.TEs.combined.seurat, dims = 1:pcs)
ovary.AC.genes.TEs.combined.seurat <- FindNeighbors(ovary.AC.genes.TEs.combined.seurat, dims = 1:pcs)
ovary.AC.genes.TEs.combined.seurat <- FindClusters(object = ovary.AC.genes.TEs.combined.seurat, resolution = 2)

Idents(ovary.AC.genes.TEs.combined.seurat) <- "celltype.level2"

save(ovary.AC.genes.TEs.combined.seurat, file = paste0(Sys.Date(),"_Aging_Seurat_object_scTE_combined_FINAL.RData"))

################################################################################################################################################################
sink(file = paste(Sys.Date(),"_Aging_scTE_combined_Seurat_QC_and_filter_processing_session_Info.txt", sep =""))
sessionInfo()
sink()
