setwd("/Volumes/Benayoun_lab/Projects/Menopause_model_project/Data/Ovarian_scRNAseq/PB_DESeq2/Without_scTE/Foxl2/2026-02-09_LRT")

# Load necessary libraries
library('Seurat')
library('muscat')
library('sctransform')
library('DESeq2')
library(DEGreport)
library('ggplot2')
library('ComplexHeatmap')
library('pheatmap')
library(patchwork)
library(RColorBrewer)
library(SingleCellExperiment)
library(sva)
library(limma)
library(dplyr)
library(clusterProfiler)
library(org.Mm.eg.db)

theme_set(theme_bw())

rm(list = ls())

################################################################################
# Perform PB & DESeq2 LRT + ORA - Foxl2 cohort
# With additional data
################################################################################

################################################################################
# 1. Load data & set up
################################################################################

# Load Seurat object
load("/Volumes/Benayoun_lab/Projects/Menopause_model_project/Data/Ovarian_scRNAseq/0_Annotated_Seurat_objects/Without_scTE/2025-11-05_10x_ovary_Benayoun_lab_Foxl2_Seurat_object_with_final_annotation.RData")

DefaultAssay(ovary.Foxl2) <- "RNA"

# Extract metadata

# Subset only the relevant columns for pseudobulk analysis
metadata <- ovary.Foxl2@meta.data %>%
  dplyr::select(Library, Age, Genotype, Batch) %>%
  distinct()

# Rename columns to match the required format
colnames(metadata) <- c("sample_id", "Age", "Genotype", "Batch")

# Set rownames to match sample IDs
rownames(metadata) <- metadata$sample_id

# Define output directories
output_dirs <- list(
  results = file.path("./DESeq2_results"),
  heatmaps = file.path("./Heatmaps"),
  mds_plots = file.path("./MDS_Plots"),
  summary = file.path("./Summary")
)

group_colors <- c(
  "4m_wt" = "deeppink1",
  "9m_wt" = "#B10D66",
  "17m_wt" = "#600938",
  "4m_het" = "springgreen2",
  "9m_het" = "springgreen4",
  "17m_het" = "#115151"
)

# Create directories if they don’t exist
for (dir in output_dirs) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
}

################################################################################
# 2. Aggregate data
################################################################################

# convert to SingleCellExperiment
sce <- as.SingleCellExperiment(ovary.Foxl2)

rm(ovary.Foxl2)

# Prepare data for aggregation
sce <- prepSCE(
  sce, 
  kid = "celltype.level2",  # Cell type variable
  gid = "Genotype",         # Group variable (e.g., condition)
  sid = "Library",          # Sample variable
  drop = TRUE               # Drop other colData columns
)

# store cluster and sample IDs, as well as the number of clusters and samples:
nk  <- length(kids <- levels(sce$cluster_id))
ns  <- length(sids <- levels(sce$sample_id))
names(kids) <- kids; names(sids) <- sids

# nb. of cells per cluster-sample
t(table(sce$cluster_id, sce$sample_id))

# Aggregation of single-cell to pseudobulk data
pb <- aggregateData(
  sce, assay = "counts", fun = "sum", by = c("cluster_id", "sample_id")
)

# nb. of cells per cluster-sample
cell.per.samp.tab <- t(table(sce$cluster_id, sce$sample_id))

# cell types with at least 25 cells from at least 12 samples (75%)
celltype.qc <- colnames(cell.per.samp.tab)[apply(cell.per.samp.tab > 25, 2, sum) > 12]

### extract pseudobulk information for samples that pass the cell number cutoff
counts.pb <- pb@assays@data[celltype.qc]

# Subset for granulosa and theca cells
counts.pb <- counts.pb[c("Granulosa", "Theca")]

################################################################################
# 3. Perform Pseudobulk DESeq2 LRT Analysis for Each Cell Type
################################################################################

# Prepare lists to store results
sva.cleaned.counts <- vector(mode = "list", length = length(counts.pb))
names(sva.cleaned.counts) <- names(counts.pb)

vst.counts <- vector("list", length(counts.pb))
names(vst.counts) <- names(counts.pb)

deseq.res.list <- vector("list", length(counts.pb))  # LRT results per cell type
names(deseq.res.list) <- names(counts.pb)

significant_gene_counts <- list() 

for (cell_type in names(counts.pb)) {
  
  my.outprefix <- paste0(Sys.Date(), "_10x_ovary_Benayoun_lab_Foxl2_NULL_PB_DEseq2_LRT_", cell_type)
  
  # Extract count matrix
  counts <- counts.pb[[cell_type]]
  
  # Filter genes expressed in at least 12 samples
  good_genes <- rowSums(counts > 0) >= 12
  counts <- counts[good_genes, ]
  
  # Define sample metadata
  dataDesign <- data.frame(
    row.names = colnames(counts),
    age = ifelse(grepl("young", colnames(counts)), "4m",
                 ifelse(grepl("supold", colnames(counts)), "17m", "9m")),
    genotype = ifelse(grepl("_wt_", colnames(counts)), "wt", "het"),
    batch = metadata[colnames(counts), "Batch"]
  )
  
  dataDesign$genotype <- factor(dataDesign$genotype, levels = c("wt", "het"))
  
  # Build design matrix (null and alternative models for SVA)
  mod1 <- model.matrix(~ age + genotype + batch, data = dataDesign)
  n.sv <- num.sv(counts, mod1, method = "be")
  
  # Apply SVAseq algorithm
  my.svseq <- svaseq(as.matrix(counts), mod1, n.sv = n.sv, constant = 0.1)
  
  if (my.svseq$n.sv > 0) {
    my.clean <- removeBatchEffect(
      log2(counts + 0.1), 
      batch = dataDesign$batch, 
      covariates = my.svseq$sv,
      design = mod1[, 1:4]
    )
  } else {
    my.clean <- removeBatchEffect(
      log2(counts + 0.1), 
      batch = dataDesign$batch, 
      design = mod1[, 1:4]
    )
  }
  
  # Convert back to count format for DESeq2
  my.filtered.sva <- round(2^my.clean - 0.1)
  sva.cleaned.counts[[cell_type]] <- my.filtered.sva
  
  # Run DESeq2
  dds <- DESeqDataSetFromMatrix(
    countData = sva.cleaned.counts[[cell_type]],
    colData = dataDesign,
    design = ~ genotype + age
  )
  
  dds_lrt <- DESeq(dds, test = "LRT", reduced = ~ 1)
  
  # Extract results
  res <- results(dds_lrt)
  res <- res[!is.na(res$padj), ]
  
  # Variance-stabilized data
  vst_data <- getVarianceStabilizedData(dds_lrt)

  # Store results
  deseq.res.list[[cell_type]] <- res
  vst.counts[[cell_type]] <- vst_data
  
  # Run degPatterns clustering with fixed sample order
  sample_info <- colData(dds)[colnames(vst.counts[[cell_type]]), c("age", "genotype")]
  
  # Normalized counts from DESeq2
  norm_counts <- counts(dds_lrt, normalized = TRUE)
  norm_counts <- norm_counts[, rownames(sample_info), drop = FALSE]
  
  # Metadata for degPatterns
  meta <- data.frame(
    sample     = colnames(norm_counts),
    sampletype = paste(sample_info$age, sample_info$genotype, sep = "_")
  )
  rownames(meta) <- meta$sample
  
  # Fix global order of samples
  sampletype_order <- c(
    "4m_wt", "9m_wt", "17m_wt",
    "4m_het", "9m_het","17m_het"
  )
  meta$sampletype <- factor(meta$sampletype, levels = sampletype_order)
  
  padj.cutoff <- 0.00001
  
  # Pick LRT-significant genes
  res_df <- as.data.frame(res)
  res_df$gene <- rownames(res_df)
  
  clustering_sig_genes <- res_df %>%
    dplyr::filter(padj < padj.cutoff) %>%
    dplyr::arrange(padj) %>%
    dplyr::pull(gene)
  
  clustering_sig_genes <- intersect(clustering_sig_genes, rownames(norm_counts))
  
  if (length(clustering_sig_genes) >= 5) {
    # log2 normalized count matrix
    cluster_log2 <- log2(norm_counts[clustering_sig_genes, , drop = FALSE] + 1)
    
    # Drop genes with zero variance
    gene_sd <- apply(cluster_log2, 1, sd, na.rm = TRUE)
    cluster_log2 <- cluster_log2[gene_sd > 0, , drop = FALSE]
    
    if (nrow(cluster_log2) >= 50) {

      ordered_samples <- rownames(meta)[order(meta$sampletype)]
      ordered_samples <- ordered_samples[ordered_samples %in% colnames(cluster_log2)]
      
      cluster_log2 <- cluster_log2[, ordered_samples, drop = FALSE]
      meta         <- meta[ordered_samples, , drop = FALSE]
      
      # Run degPatterns
      clusters <- degPatterns(
        ma      = cluster_log2,
        metadata = meta,
        time     = "sampletype",
        col      = NULL,  
        minc     = 100,
        reduce   = FALSE)
      
      # Custom plotting with age–genotype colors and n genes per cluster
      norm_df <- clusters[["normalized"]]
      norm_df$sampletype <- factor(norm_df$sampletype, levels = sampletype_order)
      
      # Number of genes per cluster
      cluster_gene_counts <- clusters$df %>%
        dplyr::group_by(cluster) %>%
        dplyr::summarise(n_genes = dplyr::n_distinct(genes), .groups = "drop")
      
      norm_df <- norm_df %>%
        dplyr::left_join(cluster_gene_counts, by = "cluster") %>%
        dplyr::mutate(
          cluster_label = paste0("Cluster ", cluster,
                                 "\n(n = ", n_genes, " genes)")
        )
      
      # Age–genotype specific colors from group_colors
      sampletype_colors <- group_colors[levels(norm_df$sampletype)]
      
      p_deg <- ggplot(
        norm_df,
        aes(x = sampletype, y = value, fill = sampletype)
      ) +
        geom_boxplot(
          width = 0.6,
          colour = "black",
          linewidth = 0.6,
          fatten = 2.2,
          outlier.shape = NA
        ) +
        stat_boxplot(
          geom = "errorbar",
          width = 0.35,
          colour = "black",
          linewidth = 0.6
        ) +
        geom_point(
          position = position_jitter(width = 0.1, height = 0),
          size = 0.6,
          colour = "black",
          alpha = 0.5
        ) +
        scale_fill_manual(values = sampletype_colors) +
        facet_wrap(~ cluster_label, scales = "free_y") +
        theme_classic(base_size = 11) +
        theme(
          axis.text.x = element_text(angle = 45, hjust = 1),
          strip.background = element_blank(),
          strip.text = element_text(size = 10),
          legend.position = "none"
        ) +
        labs(
          x = "Group (age_genotype)",
          y = "log2(normalized count + 1)",
          title = paste0(
            cell_type,
            " – degPatterns clusters (LRT padj < ", padj.cutoff, ")"
          )
        )

      # Save plot
      pdf(file.path(
        output_dirs$heatmaps,
        paste0(cell_type,
               "_degPatterns_LRT_custom_clusters_padj", padj.cutoff, ".pdf")
      ), width = 15, height = 5)
      print(p_deg)
      dev.off()
      
      # 7) Save cluster membership
      cluster_df_file <- file.path(
        output_dirs$results,
        paste0(my.outprefix,
               "_degPatterns_LRT_clusters_padj", padj.cutoff, ".txt")
      )
      write.table(
        clusters$df,
        file = cluster_df_file,
        sep = "\t", quote = FALSE, row.names = FALSE
      )
    } 
  } 
  
}

# Save Final Objects
save(
  vst.counts,
  file = file.path(output_dirs$results, paste0(Sys.Date(), "_10x_ovary_Benayoun_lab_Foxl2_NULL_PB_VST_counts_LRT.RData"))
)
save(
  deseq.res.list,
  file = file.path(output_dirs$results, paste0(Sys.Date(), "_10x_ovary_Benayoun_lab_Foxl2_NULL_PB_DESeq2_LRT_object.RData"))
)

################################################################################
# 5. Perform ORA for identified gene clusters
################################################################################

# Load gene lists - Granulosa, Theca, Stroma

Granulosa.list <- read.table("/Volumes/Benayoun_lab/Projects/Menopause_model_project/Data/Ovarian_scRNAseq/PB_DESeq2/Without_scTE/Foxl2/2026-02-09_LRT/DESeq2_results/2026-02-09_10x_ovary_Benayoun_lab_Foxl2_NULL_PB_DEseq2_LRT_Granulosa_degPatterns_LRT_clusters_padj1e-05.txt",
                          header = TRUE)

Theca.list <- read.table("/Volumes/Benayoun_lab/Projects/Menopause_model_project/Data/Ovarian_scRNAseq/PB_DESeq2/Without_scTE/Foxl2/2026-02-09_LRT/DESeq2_results/2026-02-09_10x_ovary_Benayoun_lab_Foxl2_NULL_PB_DEseq2_LRT_Theca_degPatterns_LRT_clusters_padj1e-05.txt",
                          header = TRUE)

# Perform ORA

celltypes <- c("Granulosa", "Theca")

# list to store all enrichGO results
ora_list <- list()

for (ct in celltypes) {
  
  # Get gene list + universe
  if (ct == "Granulosa") {
    my.list     <- Granulosa.list
    my.universe <- rownames(deseq.res.list$Granulosa)
  } else if (ct == "Theca") {
    my.list     <- Theca.list 
    my.universe <- rownames(deseq.res.list$Theca)
  } 
  
  # Unique cluster IDs
  clusters <- sort(unique(my.list$cluster))
  
  for (i in clusters) {
    
    my.gene.list <- my.list[my.list$cluster == i, ]
    
    # Assess only gene lists with more than 50 genes
    if (length(my.gene.list$genes) <= 50) next
    
    enriched_GO <- enrichGO(
      gene          = my.gene.list$genes, 
      OrgDb         = org.Mm.eg.db, 
      keyType       = "SYMBOL", 
      universe      = my.universe, 
      ont           = "BP", 
      qvalueCutoff  = 0.05
    )
    
    # Skip if nothing enriched
    if (is.null(enriched_GO) || nrow(as.data.frame(enriched_GO)) == 0) next
    
    # Tag with metadata
    enriched_GO@result$CellType <- ct
    enriched_GO@result$Cluster  <- i
    
    # Store in list
    ora_list[[paste(ct, i, sep = "_cluster_")]] <- enriched_GO
  }
}

# Save
save(ora_list, file = paste0(Sys.Date(), "_ORA_GO_BP_byCelltypeCluster.RData"))

################################################################################
sink(file = paste0(Sys.Date(), "_MeMo_Foxl2_PB_DESeq2_LRT_analysis_session_info.txt"))
sessionInfo()
sink()
