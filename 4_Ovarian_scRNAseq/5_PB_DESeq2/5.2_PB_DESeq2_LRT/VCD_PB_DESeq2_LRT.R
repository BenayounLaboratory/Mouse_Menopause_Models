setwd("/Volumes/Benayoun_lab/Projects/Menopause_model_project/Data/Ovarian_scRNAseq/PB_DESeq2/Without_scTE/VCD/LRT/")

# Load libraries
library('Seurat')
library('sctransform')
library(SingleCellExperiment)
library('muscat')
library(sva)
library(limma)
library('DESeq2')
library(DEGreport)
library(clusterProfiler)
library(org.Mm.eg.db)
library(dplyr)
library('ggplot2')
library('ComplexHeatmap')
library('pheatmap')
library(scales)
library(RColorBrewer)

rm(list = ls())

################################################################################
# Perform PB & DESeq2 LRT - VCD cohort
# Analyze granulosa & theca cells only
################################################################################

################################################################################
# 1. Load data & set up
################################################################################

# Seurat object to extract metadata
load("/Volumes/Benayoun_lab/Projects/Menopause_model_project/Data/Ovarian_scRNAseq/0_Annotated_Seurat_objects/Without_scTE/2024-10-24_10x_ovary_Benayoun_lab_VCD_Seurat_object_with_final_annotation.RData")

# Extract metadata
metadata <- ovary.VCD@meta.data %>%
  dplyr::select(Library, Age, Treatment, Duration, Batch) %>%
  distinct()

# Rename columns to match the required format
colnames(metadata) <- c("sample_id", "Age", "Treatment", "Duration", "Batch")

# Set color scheme for plotting
group_colors <- c(
  "3m_CTL_30d" = "deeppink1",
  "3m_CTL_90d" = "#CB0F75",
  "10m_CTL_30d" = "#A40C5E",
  "10m_CTL_90d" = "#970B57",
  "3m_VCD_30d" = "#FFD700",
  "3m_VCD_90d" = "#D8B102",
  "10m_VCD_30d" = "#B18B05",
  "10m_VCD_90d" = "#8B6508"
)

# Output dirs
base_dirs <- list(
  results  = "./DESeq2_results_LRT",
  summary  = "./Summary_LRT"
)
for (d in base_dirs) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

################################################################################
# 2. Aggregate data
################################################################################

# Aggregate counts by cell type
sce <- as.SingleCellExperiment(ovary.VCD)
rm(ovary.VCD)
sce <- prepSCE(sce, kid = "celltype.level2", gid = "Treatment", sid = "Library", drop = TRUE)

# Pseudobulk aggregation
pb <- aggregateData(sce, assay = "counts", fun = "sum", by = c("cluster_id", "sample_id"))

# QC: ≥25 cells in ≥12 samples
cell.per.samp.tab <- t(table(sce$cluster_id, sce$sample_id))
celltype.qc <- colnames(cell.per.samp.tab)[apply(cell.per.samp.tab > 25, 2, sum) >= 12]
counts.pb <- pb@assays@data[celltype.qc]

# Subset for granulosa and theca cells
counts.pb <- counts.pb[c("Granulosa","Theca")]

################################################################################
# 3. Run DESeq2 - LRT
################################################################################

# Create lists to store results
sva.cleaned.counts <- vector(mode = "list", length = length(counts.pb))
names(sva.cleaned.counts) <- names(counts.pb)

vst.counts <- vector("list", length(counts.pb))
names(vst.counts) <- names(counts.pb)

deseq.res.list <- vector("list", length(counts.pb))
names(deseq.res.list) <- names(counts.pb)

significant_gene_counts <- list() 

# Define column order
ordered_cols_fun <- function(vst_data) {
  c(
    grep("CTL_3m_30d",  colnames(vst_data), value = TRUE),
    grep("CTL_3m_90d",  colnames(vst_data), value = TRUE),
    grep("CTL_10m_30d", colnames(vst_data), value = TRUE),
    grep("CTL_10m_90d", colnames(vst_data), value = TRUE),
    grep("VCD_3m_30d",  colnames(vst_data), value = TRUE),
    grep("VCD_3m_90d",  colnames(vst_data), value = TRUE),
    grep("VCD_10m_30d", colnames(vst_data), value = TRUE),
    grep("VCD_10m_90d", colnames(vst_data), value = TRUE)
  )
}

for (cell_type in names(counts.pb)) {

  my.outprefix <- paste0(Sys.Date(), "_10x_ovary_Benayoun_lab_VCD_PB_DESeq2_LRT_", cell_type)
  
  # Counts for this cell type
  counts <- counts.pb[[cell_type]]
  good_genes <- rowSums(counts > 0) >= 14
  counts <- counts[good_genes, ]
  
  # Sample metadata
  dataDesign <- data.frame(
    row.names = colnames(counts),
    age       = ifelse(grepl("3m",  colnames(counts)), "3m",  "10m"),
    treatment = ifelse(grepl("CTL", colnames(counts)), "CTL", "VCD"),
    duration  = ifelse(grepl("30d", colnames(counts)), "30d", "90d"),
    batch     = metadata[colnames(counts), "Batch"]
  )
  
  dataDesign$age       <- factor(dataDesign$age, levels = c("3m","10m"))
  dataDesign$treatment <- factor(dataDesign$treatment, levels = c("CTL","VCD"))
  dataDesign$duration  <- factor(dataDesign$duration, levels = c("30d","90d"))
  
  # Run SVA
  mod1 <- model.matrix(~ age + treatment + duration + batch, data = dataDesign)
  n.sv <- num.sv(counts, mod1, method = "be")
  my.svseq <- svaseq(as.matrix(counts), mod1, n.sv = n.sv, constant = 0.1)
  
  # Run removeBatchEffect
  if (my.svseq$n.sv > 0) {
    my.clean <- removeBatchEffect(
      log2(counts + 0.1),
      batch = dataDesign$batch,
      covariates = my.svseq$sv,
      design = mod1[, 1:3] 
    )
  } else {
    my.clean <- removeBatchEffect(
      log2(counts + 0.1),
      batch = dataDesign$batch,
      design = mod1[, 1:3]
    )
  }
  
  # Back-transform for DESeq2
  adj_counts <- round(2^my.clean - 0.1)
  
  dds_lrt <- DESeqDataSetFromMatrix(countData = adj_counts,
                                    colData   = dataDesign,
                                    design    = ~ age + treatment + duration)
  
  dds_lrt <- DESeq(dds_lrt, test = "LRT",
                   reduced = ~ 1)
  
  # Extract results
  res <- results(dds_lrt)
  
  # Variance-stabilized data
  vst_data <- getVarianceStabilizedData(dds_lrt)
  
  # Store results
  deseq.res.list[[cell_type]] <- res
  vst.counts[[cell_type]] <- vst_data
  
  # Run degPatterns clustering
  sample_info <- colData(dds_lrt)[colnames(vst.counts[[cell_type]]), c("age", "treatment", "duration")]
  
  # Get normalized counts from DESeq2
  norm_counts <- counts(dds_lrt, normalized = TRUE)
  norm_counts <- norm_counts[, rownames(sample_info), drop = FALSE]
  
  # Get metadata for degPatterns
  meta <- data.frame(
    sample     = colnames(norm_counts),
    sampletype = paste(sample_info$age, sample_info$treatment, sample_info$duration, sep = "_")
  )
  rownames(meta) <- meta$sample
  
  # Define order
  sampletype_order <- c(
    "3m_CTL_30d", "3m_CTL_90d",
    "10m_CTL_30d", "10m_CTL_90d",
    "3m_VCD_30d", "3m_VCD_90d",
    "10m_VCD_30d", "10m_VCD_90d"
  )
  meta$sampletype <- factor(meta$sampletype, levels = sampletype_order)

  # Define padj cutoff for LRT filtering  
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
    
    cluster_log2 <- log2(norm_counts[clustering_sig_genes, , drop = FALSE] + 1)
    
    # Drop genes with zero variance
    gene_sd <- apply(cluster_log2, 1, sd, na.rm = TRUE)
    cluster_log2 <- cluster_log2[gene_sd > 0, , drop = FALSE]
    
    if (nrow(cluster_log2) >= 50) {
      # Enforce sample order
      ordered_samples <- rownames(meta)[order(meta$sampletype)]
      ordered_samples <- ordered_samples[ordered_samples %in% colnames(cluster_log2)]
      
      cluster_log2 <- cluster_log2[, ordered_samples, drop = FALSE]
      meta         <- meta[ordered_samples, , drop = FALSE]
      
      # Run degPatterns
      clusters <- degPatterns(
        ma       = cluster_log2,
        metadata = meta,
        time     = "sampletype",
        col      = NULL,  
        minc     = 100,
        reduce   = FALSE)
      
      # Plot data
      norm_df <- clusters[["normalized"]]
      norm_df$sampletype <- factor(norm_df$sampletype, levels = sampletype_order)
      
      cluster_gene_counts <- clusters$df %>%
        dplyr::group_by(cluster) %>%
        dplyr::summarise(n_genes = dplyr::n_distinct(genes), .groups = "drop")
      
      norm_df <- norm_df %>%
        dplyr::left_join(cluster_gene_counts, by = "cluster") %>%
        dplyr::mutate(
          cluster_label = paste0("Cluster ", cluster,
                                 "\n(n = ", n_genes, " genes)")
        )
      
      # Assign colors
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
      pdf(file.path(paste0(cell_type, "_degPatterns_LRT_custom_clusters_padj", padj.cutoff, ".pdf")), width = 17, height = 5)
      print(p_deg)
      dev.off()
      
      # Save cluster
      cluster_df_file <- file.path(paste0(my.outprefix, "_degPatterns_LRT_clusters_padj", padj.cutoff, ".txt"))
      write.table(clusters$df, file = cluster_df_file, sep = "\t", quote = FALSE, row.names = FALSE)
    } 
  } 
}
  
# Save 
save(vst.counts, file = file.path(paste0(Sys.Date(), "_10x_ovary_Benayoun_lab_VCD_PB_VST_counts_LRT.RData")))
save(deseq.res.list, file = file.path(paste0(Sys.Date(), "_10x_ovary_Benayoun_lab_VCD_PB_DESeq2_LRT_object.RData")))
  
################################################################################
# 4. Perform ORA for identified gene clusters - Granulosa and Theca
################################################################################

# Load gene lists - Granulosa, Theca
Granulosa.list <- read.table("/Volumes/Benayoun_lab/Projects/Menopause_model_project/Data/Ovarian_scRNAseq/PB_DESeq2/Without_scTE/VCD/2026-02-08_LRT/2026-02-09_10x_ovary_Benayoun_lab_VCD_PB_DESeq2_LRT_Granulosa_degPatterns_LRT_clusters_padj1e-05.txt",
                             header = TRUE)
Theca.list     <- read.table("/Volumes/Benayoun_lab/Projects/Menopause_model_project/Data/Ovarian_scRNAseq/PB_DESeq2/Without_scTE/VCD/2026-02-08_LRT/2026-02-09_10x_ovary_Benayoun_lab_VCD_PB_DESeq2_LRT_Theca_degPatterns_LRT_clusters_padj1e-05.txt",
                             header = TRUE)

# Perform ORA

celltypes <- c("Granulosa", "Theca")

# Create list to store all enrichGO results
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
      qvalueCutoff  = 0.05,
      pvalueCutoff  = 1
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

# Plot data

# Flatten all ORA results into one df
ora_df_all <- bind_rows(
  lapply(names(ora_list), function(nm) {
    res <- ora_list[[nm]]
    df  <- as.data.frame(res)
    
    df$neglog10padj <- -log10(df$p.adjust)
    df$ORA_name <- nm 
    df
  })
)

# Handle any Inf p.adjust
finite_max <- max(ora_df_all$neglog10padj[is.finite(ora_df_all$neglog10padj)], na.rm = TRUE)
ora_df_all$neglog10padj[!is.finite(ora_df_all$neglog10padj)] <- finite_max

# Set global limits for consistent scales
max_neglog10padj <- max(ora_df_all$neglog10padj, na.rm = TRUE)
max_count        <- max(ora_df_all$FoldEnrichment, na.rm = TRUE)

# Cap count to max_count globally
ora_df_all$Count_capped <- pmin(ora_df_all$Count, max_count)

# Cap neglog10padj for consistency
ora_df_all$neglog10padj_capped <- pmin(ora_df_all$neglog10padj, max_neglog10padj)

prefix <- as.character(Sys.Date())

for (nm in unique(ora_df_all$ORA_name)) {
  plot_df <- ora_df_all %>%
    filter(ORA_name == nm) %>%
    filter(p.adjust <= 0.05)
  
  if (nrow(plot_df) == 0) next
  
  plot_df <- plot_df %>% arrange(desc(neglog10padj_capped)) %>% slice_head(n = 10)
  plot_df$Description <- factor(plot_df$Description, levels = rev(unique(plot_df$Description)))
  
  ct <- unique(plot_df$CellType)
  cl <- unique(plot_df$Cluster)
  
  p <- ggplot(plot_df, aes(x = FoldEnrichment, y = Description)) +
    geom_point(aes(
      size = neglog10padj_capped,
      colour = FoldEnrichment
    )) +
    
    scale_size_continuous(
      name   = "-log10(FDR)",
      limits = c(0, max_neglog10padj),
      range  = c(2, 10)
    ) +
    
    scale_colour_gradientn(
      name   = "Count",
      colours = c("darkorange2", "purple"),
      limits = c(0, max_count),
    ) +
    
    theme_bw(base_size = 11) +
    theme(
      axis.text.y = element_text(size = 8),
      panel.grid.major.y = element_blank()
    ) +
    ggtitle(paste0(ct, " cluster ", cl, " - ORA (GO BP)"))
  
  pdf_file <- paste0(
    Sys.Date(), "_", ct, "_cluster_", cl, "_ORA_GOBP_bubble.pdf"
  )
  
  pdf(pdf_file, width = 8, height = 6)
  print(p)
  dev.off()
}

################################################################################
sink(file = paste0(Sys.Date(), "_MeMo_VCD_PB_DESeq2_LRT_analysis_session_info.txt"))
sessionInfo()
sink()