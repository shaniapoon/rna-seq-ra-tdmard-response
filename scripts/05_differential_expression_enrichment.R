#!/usr/bin/env Rscript

# Differential expression, pathway enrichment, visualization, and STRING network analysis.
# Run after scripts/04_featurecounts.R has generated raw_counts.txt and sample_metadata.txt.

required_cran <- c("ggplot2", "pheatmap", "igraph")
required_bioc <- c("edgeR", "AnnotationDbi", "org.Hs.eg.db", "clusterProfiler", "enrichplot", "STRINGdb")

install_if_missing <- function(pkg, bioc = FALSE) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg)
    }
  }
}

invisible(lapply(required_cran, install_if_missing, bioc = FALSE))
invisible(lapply(required_bioc, install_if_missing, bioc = TRUE))

suppressPackageStartupMessages({
  library(edgeR)
  library(ggplot2)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(clusterProfiler)
  library(enrichplot)
  library(pheatmap)
  library(STRINGdb)
  library(igraph)
})

# Resolve project directory when run from repository root or scripts/.
if (basename(getwd()) == "scripts") {
  project_dir <- normalizePath(file.path(getwd(), ".."), mustWork = TRUE)
} else {
  project_dir <- normalizePath(getwd(), mustWork = TRUE)
}

results_dir <- file.path(project_dir, "results")
figures_dir <- file.path(project_dir, "figures")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)

count_file <- file.path(results_dir, "raw_counts.txt")
metadata_file <- file.path(results_dir, "sample_metadata.txt")

if (!file.exists(count_file)) stop("Count file not found: ", count_file)
if (!file.exists(metadata_file)) stop("Sample metadata file not found: ", metadata_file)

counts <- read.delim(count_file, row.names = 1, check.names = FALSE)
sample_info <- read.delim(metadata_file, stringsAsFactors = FALSE)

# Ensure count matrix columns match metadata rows.
counts <- counts[, sample_info$Sample]
sample_info$Condition <- factor(sample_info$Condition, levels = c("baseline", "post"))
sample_info$Subject <- factor(sample_info$Subject)

# Raw library-size plot.
library_sizes <- colSums(counts)
pdf(file.path(figures_dir, "raw_library_sizes.pdf"), width = 14, height = 6)
par(mar = c(11, 5, 4, 2))
barplot(library_sizes, las = 2, cex.names = 0.55, ylab = "Library size", main = "Raw sample library sizes")
dev.off()

# edgeR object, filtering, normalization.
dge_raw <- DGEList(counts = counts)

pdf(file.path(figures_dir, "raw_mds_plot.pdf"), width = 7, height = 6)
plotMDS(dge_raw, col = as.numeric(sample_info$Condition), pch = 16, main = "MDS plot before filtering")
legend("topright", legend = levels(sample_info$Condition), col = seq_along(levels(sample_info$Condition)), pch = 16)
dev.off()

dge <- DGEList(counts = counts)
keep <- filterByExpr(dge, group = sample_info$Condition)
write.csv(data.frame(Kept = keep), file.path(results_dir, "gene_filtering_status.csv"))
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge)

group <- sample_info$Condition

pdf(file.path(figures_dir, "normalized_mds_plot.pdf"), width = 6, height = 5)
plotMDS(dge, col = as.numeric(group), pch = 16, main = "MDS plot after filtering and normalization")
legend("topright", legend = levels(group), col = seq_along(levels(group)), pch = 16)
dev.off()

logCPM <- cpm(dge, log = TRUE)

pdf(file.path(figures_dir, "logCPM_boxplot.pdf"), width = 12, height = 6)
boxplot(logCPM, las = 2, cex.axis = 0.6, main = "logCPM distribution after normalization", ylab = "logCPM")
dev.off()

# Paired design: model subject-specific baseline differences and test post-treatment effect.
design <- model.matrix(~ Subject + Condition, data = sample_info)

dge <- estimateDisp(dge, design)

pdf(file.path(figures_dir, "bcv_plot.pdf"), width = 6, height = 5)
plotBCV(dge)
dev.off()

fit <- glmQLFit(dge, design)
qlf <- glmQLFTest(fit, coef = "Conditionpost")
de <- topTags(qlf, n = Inf)$table

# Annotate Ensembl IDs.
de$ENSEMBL <- sub("\\..*$", "", rownames(de))
annotation <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(de$ENSEMBL),
  keytype = "ENSEMBL",
  columns = c("SYMBOL", "ENTREZID")
)
annotation <- annotation[!duplicated(annotation$ENSEMBL), ]
de_annot <- merge(de, annotation, by = "ENSEMBL", all.x = TRUE)
de_annot <- de_annot[order(de_annot$FDR), ]

write.csv(de_annot, file.path(results_dir, "differential_expression_results_annotated.csv"), row.names = FALSE)
write.csv(head(de_annot, 20), file.path(results_dir, "top20_differentially_expressed_genes.csv"), row.names = FALSE)

# DEG counts.
deg_summary <- data.frame(
  threshold = c("FDR < 0.05", "FDR < 0.05 and |logFC| > 1"),
  n_genes = c(
    sum(de_annot$FDR < 0.05, na.rm = TRUE),
    sum(de_annot$FDR < 0.05 & abs(de_annot$logFC) > 1, na.rm = TRUE)
  )
)
write.csv(deg_summary, file.path(results_dir, "deg_count_summary.csv"), row.names = FALSE)

# Volcano plot.
de_annot$Significant <- de_annot$FDR < 0.05
volcano <- ggplot(de_annot, aes(x = logFC, y = -log10(FDR), color = Significant)) +
  geom_point(alpha = 0.6, size = 1.2) +
  theme_minimal() +
  labs(title = "Differential Expression: Post-treatment vs Baseline", x = "log2 fold change", y = "-log10(FDR)") +
  theme(legend.position = "bottom")
ggsave(file.path(figures_dir, "volcano_plot.pdf"), volcano, width = 7, height = 5)

# MA plot.
pdf(file.path(figures_dir, "ma_plot.pdf"), width = 7, height = 5)
plotMD(qlf, status = decideTestsDGE(qlf), main = "MA plot: post-treatment vs baseline")
abline(h = c(-1, 1), col = "blue")
dev.off()

# PCA plot.
pca <- prcomp(t(logCPM), scale. = FALSE)
pca_df <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  Condition = sample_info$Condition,
  Subject = sample_info$Subject
)
pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Condition)) +
  geom_point(size = 2) +
  theme_minimal() +
  labs(
    title = "PCA plot after filtering and normalization",
    x = paste0("PC1 (", round(100 * summary(pca)$importance[2, 1], 1), "%)"),
    y = paste0("PC2 (", round(100 * summary(pca)$importance[2, 2], 1), "%)")
  )
ggsave(file.path(figures_dir, "pca_plot.pdf"), pca_plot, width = 6, height = 5)

# Heatmap of top 50 DE genes.
top_genes <- rownames(de)[order(de$FDR)][1:min(50, nrow(de))]
mat <- logCPM[top_genes, ]
annotation_col <- data.frame(Condition = sample_info$Condition)
rownames(annotation_col) <- colnames(mat)

pdf(file.path(figures_dir, "top50_de_genes_heatmap.pdf"), width = 9, height = 10)
pheatmap(
  mat,
  scale = "row",
  annotation_col = annotation_col,
  show_rownames = FALSE,
  fontsize_col = 8,
  main = "Top 50 differentially expressed genes"
)
dev.off()

# GO overrepresentation analysis.
sig_genes <- unique(na.omit(de_annot$ENTREZID[de_annot$FDR < 0.05]))

if (length(sig_genes) > 0) {
  go <- enrichGO(
    gene = sig_genes,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    readable = TRUE
  )
  write.csv(as.data.frame(go), file.path(results_dir, "go_enrichment_results.csv"), row.names = FALSE)
  pdf(file.path(figures_dir, "go_dotplot.pdf"), width = 8, height = 10)
  print(dotplot(go, showCategory = 20))
  dev.off()
}

# GSEA using ranked logFC values.
gsea_df <- de_annot[!is.na(de_annot$ENTREZID), ]
gsea_df <- gsea_df[order(abs(gsea_df$logFC), decreasing = TRUE), ]
gsea_df <- gsea_df[!duplicated(gsea_df$ENTREZID), ]

gene_list <- gsea_df$logFC
names(gene_list) <- gsea_df$ENTREZID
gene_list <- sort(gene_list, decreasing = TRUE)

if (length(gene_list) > 0) {
  gsea_go <- gseGO(
    geneList = gene_list,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    minGSSize = 10,
    maxGSSize = 500,
    pvalueCutoff = 0.05,
    verbose = FALSE
  )
  write.csv(as.data.frame(gsea_go), file.path(results_dir, "gsea_go_results.csv"), row.names = FALSE)
  pdf(file.path(figures_dir, "gsea_dotplot.pdf"), width = 8, height = 10)
  print(dotplot(gsea_go, showCategory = 15) + ggtitle("GSEA of GO Biological Processes"))
  dev.off()

  if (nrow(as.data.frame(gsea_go)) > 0) {
    pdf(file.path(figures_dir, "gsea_enrichment_curve_top_pathway.pdf"), width = 8, height = 6)
    print(gseaplot2(gsea_go, geneSetID = 1, title = gsea_go@result$Description[1]))
    dev.off()
  }
}

# STRING network analysis.
sig_de <- de_annot[de_annot$FDR <= 0.05 & !is.na(de_annot$ENTREZID), ]

if (nrow(sig_de) > 0) {
  string_db <- STRINGdb$new(
    version = "11.5",
    species = 9606,
    score_threshold = 400,
    input_directory = file.path(results_dir, "stringdb")
  )

  string_input <- data.frame(
    ENTREZID = as.character(sig_de$ENTREZID),
    SYMBOL = sig_de$SYMBOL,
    logFC = sig_de$logFC,
    FDR = sig_de$FDR,
    stringsAsFactors = FALSE
  )

  mapped <- string_db$map(string_input, "ENTREZID", removeUnmappedRows = TRUE)
  write.csv(mapped, file.path(results_dir, "string_mapped_genes.csv"), row.names = FALSE)

  top_string <- mapped[order(mapped$FDR), ]
  top_string <- top_string[1:min(50, nrow(top_string)), ]

  if (nrow(top_string) > 1) {
    pdf(file.path(figures_dir, "string_network_top50.pdf"), width = 10, height = 10)
    string_db$plot_network(top_string$STRING_id)
    dev.off()

    string_interactions <- string_db$get_interactions(top_string$STRING_id)
    write.csv(string_interactions, file.path(results_dir, "string_interactions_top50.csv"), row.names = FALSE)

    if (nrow(string_interactions) > 0) {
      g <- graph_from_data_frame(string_interactions[, c("from", "to")], directed = FALSE)
      deg_cent <- degree(g, mode = "all")
      hub_table <- data.frame(
        STRING_id = names(deg_cent),
        Degree = as.numeric(deg_cent),
        stringsAsFactors = FALSE
      )
      hub_table <- hub_table[order(hub_table$Degree, decreasing = TRUE), ]
      hub_table_annot <- merge(
        hub_table,
        unique(mapped[, c("STRING_id", "SYMBOL", "logFC", "FDR")]),
        by = "STRING_id",
        all.x = TRUE
      )
      write.csv(hub_table_annot, file.path(results_dir, "string_hub_genes.csv"), row.names = FALSE)
    }
  }
}

message("Differential expression and enrichment workflow complete.")
message("Results saved to: ", results_dir)
message("Figures saved to: ", figures_dir)
