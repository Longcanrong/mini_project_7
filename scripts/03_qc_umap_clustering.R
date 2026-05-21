#!/usr/bin/env Rscript

args <- commandArgs(FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(script_arg) > 0) sub("^--file=", "", script_arg[[1]]) else "scripts/03_qc_umap_clustering.R"
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
if (basename(root_dir) == "Code_and_documentation") {
  root_dir <- normalizePath(file.path(root_dir, ".."), mustWork = TRUE)
}
invisible(lapply(file.path(root_dir, c("data/processed", "results/qc", "logs")), dir.create, recursive = TRUE, showWarnings = FALSE))
log_file <- file.path(root_dir, "logs", "03_qc_umap_clustering.log")
log_con <- file(log_file, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")
on.exit({ sink(type = "message"); sink(); close(log_con) }, add = TRUE)

log_msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "-", ..., "\n")
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})
set.seed(7)
options(future.globals.maxSize = 8 * 1024^3)

counts <- readRDS(file.path(root_dir, "data", "processed", "pbmc_ch_counts.rds"))
metadata <- read.delim(file.path(root_dir, "data", "processed", "pbmc_ch_metadata.tsv"), stringsAsFactors = FALSE)
rownames(metadata) <- metadata$barcode
counts <- counts[, metadata$barcode, drop = FALSE]

log_msg("Creating Seurat object")
obj <- CreateSeuratObject(counts = counts, meta.data = metadata)
mt_genes <- grep("^MT-|^mt-", rownames(obj), value = TRUE)
if (length(mt_genes) == 0) {
  warning("No mitochondrial genes matching ^MT- or ^mt- were found; percent.mt set to 0")
  obj$percent.mt <- 0
} else {
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-|^mt-")
}

pre_n_cells <- ncol(obj)
pre_n_genes <- nrow(obj)
pre_doublets <- sum(obj$ground_truth_binary == 1, na.rm = TRUE)
obj <- subset(obj, subset = nFeature_RNA > 200 & percent.mt < 20)
post_n_cells <- ncol(obj)
post_n_genes <- nrow(obj)
post_doublets <- sum(obj$ground_truth_binary == 1, na.rm = TRUE)

log_msg("QC retained", post_n_cells, "of", pre_n_cells, "cells")
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, verbose = FALSE)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:30, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.5, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:30, verbose = FALSE)

saveRDS(obj, file.path(root_dir, "data", "processed", "pbmc_ch_seurat_qc.rds"))
summary_df <- data.frame(
  metric = c("pre_filter_cells", "post_filter_cells", "pre_filter_genes", "post_filter_genes",
             "pre_filter_doublets", "post_filter_doublets", "pre_filter_doublet_rate", "post_filter_doublet_rate",
             "filter_rule", "mt_genes_detected"),
  value = c(pre_n_cells, post_n_cells, pre_n_genes, post_n_genes, pre_doublets, post_doublets,
            sprintf("%.6f", pre_doublets / pre_n_cells), sprintf("%.6f", post_doublets / post_n_cells),
            "nFeature_RNA > 200; percent.mt < 20", length(mt_genes)),
  stringsAsFactors = FALSE
)
write_tsv(summary_df, file.path(root_dir, "results", "qc", "pbmc_ch_qc_summary.tsv"))

p1 <- DimPlot(obj, group.by = "ground_truth", reduction = "umap", pt.size = 0.2) + ggtitle("pbmc-ch ground truth")
p2 <- DimPlot(obj, group.by = "seurat_clusters", reduction = "umap", label = TRUE, pt.size = 0.2) + ggtitle("pbmc-ch Seurat clusters")
ggsave(file.path(root_dir, "results", "qc", "pbmc_ch_umap_ground_truth.pdf"), p1, width = 7, height = 5)
ggsave(file.path(root_dir, "results", "qc", "pbmc_ch_umap_clusters.pdf"), p2, width = 7, height = 5)
log_msg("Finished QC, UMAP, clustering")
