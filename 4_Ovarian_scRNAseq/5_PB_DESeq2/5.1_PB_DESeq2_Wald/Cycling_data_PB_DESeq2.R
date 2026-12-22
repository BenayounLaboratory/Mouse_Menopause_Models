# Load necessary libraries
library('Seurat')
library('muscat')
library('sctransform')
library('DESeq2')
library('ggplot2')
library('ComplexHeatmap')
library('pheatmap')
library('parallel')
library(RColorBrewer)

library(SingleCellExperiment)
library(sva)
library(limma)
library(dplyr)

theme_set(theme_bw())

rm(list = ls())

################################################################################
# Perform PB & DESeq2 - Cycling ovary data (PMID: 36205477) -> only Granulosa cells
# Counts matrix downloaded from: https://osf.io/924fz/overview
################################################################################

################################################################################
# 1. Load data
################################################################################

# Load data
ovary.cycling <- readRDS("/Volumes/jinho01/Benayoun_lab/Projects/Menopause_model_project/Data/Ovarian_scRNAseq/PB_DESeq2/Cycling_ovary_data/ovary_0.rds")

# Subset granulosa cells in P, E, M or D
ovary.cycling.Granulosa <- subset(ovary.cycling, subset = Level0 == "Granulosa")
ovary.cycling.Granulosa.cl <- subset(ovary.cycling.Granulosa, subset = condition %in% c("P", "E", "M", "D"))

DefaultAssay(ovary.cycling.Granulosa.cl) <- "RNA"

# Extract metdata
meta <- ovary.cycling.Granulosa.cl@meta.data

mouse_lookup <- meta %>%
  group_by(mouse) %>%
  summarise(
    condition = unique(condition),
    mouse = unique(mouse),
    n_cells = n()
  ) %>%
  ungroup()

# Define output directories
output_dirs <- list(
  results = file.path("./DESeq2_results"),
  summary = file.path("./Summary")
)

# Create directories
for (dir in output_dirs) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
}

################################################################################
# 2. Aggregate Counts by Cell Type
################################################################################

# convert to SingleCellExperiment
# https://satijalab.org/seurat/archive/v3.1/conversion_vignette.html
sce <- as.SingleCellExperiment(ovary.cycling.Granulosa.cl)

rm(ovary.cycling, ovary.cycling.Granulosa)

# Prepare data for aggregation
sce <- prepSCE(sce, 
               kid = "Level0",  # Cell type variable
               gid = "condition",        # Group variable (e.g., condition)
               sid = "mouse",            # Sample variable
               drop = TRUE)              # Drop other colData columns

# store cluster and sample IDs, as well as the number of clusters and samples into the following simple variables:
nk  <- length(kids <- levels(sce$cluster_id))
ns  <- length(sids <- levels(sce$sample_id))
names(kids) <- kids; names(sids) <- sids

# Aggregation of single-cell to pseudobulk data
pb <- aggregateData(sce, assay = "counts", fun = "sum", by = c("cluster_id", "sample_id"))

# nb. of cells per cluster-sample
cell.per.samp.tab <- t(table(sce$cluster_id, sce$sample_id))

celltype.qc <- colnames(cell.per.samp.tab)[apply(cell.per.samp.tab > 25, 2, sum) >= 12]

### extract pseudobulk information for samples that pass the cell number cutoff
counts.pb <- pb@assays@data[celltype.qc]

save(counts.pb, file = paste0(Sys.Date(), "_MeMo_cycling_data_processed_counts_list.RData"))

################################################################################
# 3. Perform Pseudobulk DESeq2 Analysis for Each Cell Type
################################################################################

# Prepare lists to store results
sva.cleaned.counts <- vector(mode = "list", length = length(counts.pb))
names(sva.cleaned.counts) <- names(counts.pb)

vst.counts <- vector("list", length(counts.pb))
names(vst.counts) <- names(counts.pb)

deseq.res.list <- vector("list", length(counts.pb))
names(deseq.res.list) <- names(counts.pb)

significant_gene_counts <- list() 

for (cell_type in names(counts.pb)) {
  
  my.outprefix <- paste0(Sys.Date(), "_10x_cycling_ovary_PB_DEseq2_", cell_type)
  
  # Filter counts for the current cell type
  counts <- counts.pb[[cell_type]]
  
  # Filter genes expressed in at least 12 samples
  good_genes <- rowSums(counts > 0) >= 12
  counts <- counts[good_genes, ]
  
  mouse_lookup_for_design <- mouse_lookup %>%
    filter(mouse %in% colnames(counts)) %>%
    arrange(match(mouse, colnames(counts)))

  # Create DESeq2 dataset
  dataDesign <- data.frame(
    row.names = colnames(counts),
    condition = mouse_lookup_for_design$condition
  )
  
  # Build design matrix (null and alternative models)
  mod1 <- model.matrix(~ condition, data = dataDesign)
  n.sv <- num.sv(counts, mod1, method = "be")
  
  # Apply SVAseq algorithm
  my.svseq <- svaseq(as.matrix(counts), mod1, n.sv = n.sv, constant = 0.1)     # 1
  
  my.clean <- removeBatchEffect(
    log2(counts + 0.1), 
    covariates = my.svseq$sv,
    design = mod1[,1:2]
  )
  
  # Convert back to count format for DESeq2
  my.filtered.sva <- round(2^my.clean - 0.1)
  sva.cleaned.counts[[cell_type]] <- my.filtered.sva
  
  # Run DESeq2 
  dds <- DESeqDataSetFromMatrix(
    countData = sva.cleaned.counts[[cell_type]],
    colData = dataDesign,
    design = ~ condition
  )
  dds$condition <- relevel(dds$condition, ref = "P")
  
  dds <- DESeq(dds)
  
  # Extract DESeq2 results
  res <- results(dds, c("condition", "P", "E"))
  
  res <- res[!is.na(res$padj), ]
  
  # Store filtered TE results
  deseq.res.list[[cell_type]] <- res
  
  # Variance-stabilized data
  vst_data <- getVarianceStabilizedData(dds)
  vst.counts[[cell_type]] <- vst_data

  # MDS Plot
  colors_cycle <- c(
    "E" = "#56B4E9",  # blue
    "P" = "#E69F00",  # orange
    "M" = "#009E73",  # green
    "D" = "#D55E00"   # reddish
  )
  
  mds.result <- cmdscale(1 - cor(vst.counts[[cell_type]], method = "spearman"), k = 2)

  cond_by_mouse <- setNames(mouse_lookup_for_design$condition,
                            mouse_lookup_for_design$mouse)
  
  cond_vec <- cond_by_mouse[rownames(mds.result)]

  my.colors <- colors_cycle[cond_vec]
  
  pdf(file.path(output_dirs$mds_plots, paste0(my.outprefix, "_MDS_plot.pdf")))
  plot(
    mds.result[, 1], mds.result[, 2],
    xlab = "MDS dimension 1", ylab = "MDS dimension 2",
    main = paste0(cell_type, " MDS"),
    cex = 3, pch = 16, col = my.colors
  )
  legend(
    "topright",                                
    legend = names(colors_cycle),             
    col = colors_cycle,                       
    pch = 16,
    pt.cex = 2,
    title = "Estrous stage"
  )
  dev.off()
  
  # PCA plot
  my.pos.var <- apply(vst_data,1,var) > 0
  my.pca <- prcomp(t(vst_data[my.pos.var,]),scale = TRUE)
  
  cond_vec <- cond_by_mouse[rownames(my.pca$x)]
  
  my.colors <- colors_cycle[cond_vec]
  
  x <- my.pca$x[,1]
  y <- my.pca$x[,2]
  
  my.summary <- summary(my.pca)
  
  my.pca.out <- paste(my.outprefix,"PCA_plot.pdf",sep="_")
  pdf(my.pca.out)
  plot(x,y,
       cex=3, pch = 16, col = colors_cycle,
       xlab = paste('PC1 (', round(100*my.summary$importance[,1][2],1),"%)", sep=""),
       ylab = paste('PC2 (', round(100*my.summary$importance[,2][2],1),"%)", sep=""),
       xlim = c(-120,120),
       ylim = c(-100,100),
       cex.lab = 1.5,
       cex.axis = 1.5) 
  legend(
    "topright",                                 
    legend = names(colors_cycle),               
    col = colors_cycle,                        
    pch = 16,
    pt.cex = 2,
    title = "Estrous stage"
  )
  dev.off()
  
}

# Save results
save(vst.counts, file = file.path(output_dirs$results, paste0(Sys.Date(), "_MeMo_cycling_ovary_Granulosa_PB_VST_counts.RData")))
save(deseq.res.list, file = file.path(output_dirs$results, paste0(Sys.Date(), "_MeMo_cycling_ovary_Granulosa_PB_DESeq2_object.RData")))

################################################################################
# 4. Generate summary plot - strip plot
################################################################################

set.seed(123123123)

############################
# Load data
############################

# Aging
load("/Volumes/jinho01/Benayoun_lab/Projects/Menopause_model_project/Data/Ovarian_scRNAseq/PB_DESeq2/Without_scTE/AC/2025-11-05/DESeq2_results/2025-11-05_10x_ovary_Benayoun_lab_AC_PB_DESeq2_object.RData")
Aging.Granulosa <- deseq.res.list$Granulosa

# Foxl2
load("/Volumes/jinho01/Benayoun_lab/Projects/Menopause_model_project/Data/Ovarian_scRNAseq/PB_DESeq2/Without_scTE/Foxl2/2025-11-05/DESeq2_results/2025-11-05_10x_ovary_Benayoun_lab_Foxl2_NULL_PB_DESeq2_object.RData")
Foxl2.Granulosa <- deseq.res.list$Granulosa

#VCD
load("/Volumes/jinho01/Benayoun_lab/Projects/Menopause_model_project/Data/Ovarian_scRNAseq/PB_DESeq2/Without_scTE/VCD/2025-01-15/DESeq2_results/2025-01-15_10x_ovary_Benayoun_lab_VCD_PB_DESeq2_object.RData")
VCD.Granulosa <- deseq.res.list$Granulosa

############################
# Combine DESeq2 results
############################

prep_deseq_df <- function(res_obj, contrast_label) {
  df <- as.data.frame(res_obj)
  df$gene       <- rownames(df)
  df$contrast   <- contrast_label
  df$neglog10p  <- -log10(df$padj)
  
  df
}

# Prepare result tables for all four datasets
res_cycling <- prep_deseq_df(res,               "Cycling P vs E")
res_aging   <- prep_deseq_df(Aging.Granulosa,   "Aging OF vs YF")
res_foxl2   <- prep_deseq_df(Foxl2.Granulosa,   "Foxl2 het vs wt")
res_vcd     <- prep_deseq_df(VCD.Granulosa,     "VCD vs CTL")

# Combined table
df_all <- dplyr::bind_rows(res_cycling, res_aging, res_foxl2, res_vcd)

############################
# Generate plot
############################

# Fix dataset order
dataset_order <- c(
  "Cycling P vs E",
  "Aging OF vs YF",
  "Foxl2 het vs wt",
  "VCD vs CTL"
)

# Colors assignment
my_colors <- c(
  "Cycling P vs E" = "black",
  "Aging OF vs YF" = "deeppink1",
  "Foxl2 het vs wt" = "springgreen",
  "VCD vs CTL"      = "yellow"
)

# Build a DESeq2 result list
deseq.res.list <- lapply(dataset_order, function(ct) {
  subset(df_all, contrast == ct)
})
names(deseq.res.list) <- dataset_order

# Initialize x-axis labels
xlab <- character(length = length(deseq.res.list))
for (i in seq_along(deseq.res.list)) {
  current_result <- deseq.res.list[[i]]
  sig_genes <- sum(current_result$padj < 0.05, na.rm = TRUE)
  xlab[i] <- paste(dataset_order[i], "\n(", sig_genes, " sig.)", sep = "")
}

# y-lim
all_lfc <- unlist(lapply(deseq.res.list, function(x) x$log2FoldChange))
ymin <- floor(min(all_lfc, na.rm = TRUE))
ymax <- ceiling(max(all_lfc, na.rm = TRUE))

# Generate plot
pdf(
  file.path(
    output_dirs$summary,
    paste0(Sys.Date(), "_stripplot_log2FC_all_datasets.pdf")
  ),
  width = 6, height = 5
)

par(mar = c(3.1, 4.1, 1, 1))
par(oma = c(6, 2, 1, 1))

# Initialize
plot(
  x = 1, y = 1,
  type = "n",
  xlim = c(0.5, length(deseq.res.list) + 0.5),
  ylim = c(ymin, ymax),
  axes = FALSE,
  xlab = "",
  ylab = "Log2 fold change"
)

# Loop through each dataset and plot jittered points
for (i in seq_along(deseq.res.list)) {
  current_result <- deseq.res.list[[i]]
  
  # Identify significant genes (FDR < 0.05)
  sig_genes <- current_result$padj < 0.05
  
  # Base color
  colors <- rep(
    rgb(153, 153, 153, maxColorValue = 255, alpha = 70),
    nrow(current_result)
  )
  
  # Use dataset-specific color for significant genes
  dataset_col <- my_colors[names(deseq.res.list)[i]]
  colors[sig_genes & !is.na(sig_genes)] <- dataset_col
  
  # Plot the jittered points
  points(
    x = jitter(rep(i, nrow(current_result)), amount = 0.2),
    y = current_result$log2FoldChange,
    pch = 16, col = colors, cex = 0.5, bg = colors
  )
}

# Add x-axis labels
axis(
  1,
  at = 1:length(deseq.res.list),
  tick = FALSE, las = 2, lwd = 0,
  labels = xlab,
  cex.axis = 0.7
)

# Add y-axis labels
axis(2, las = 1)

box()
dev.off()

################################################################################
sink(file = paste(Sys.Date(), "_Cycling_PB_DESeq2_analysis_Session_Info.txt"))
sessionInfo()
sink()