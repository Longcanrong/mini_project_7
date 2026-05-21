#!/usr/bin/env Rscript

args <- commandArgs(FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(script_arg) > 0) sub("^--file=", "", script_arg[[1]]) else "scripts/08_downstream_before_after.R"
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
if (basename(root_dir) == "Code_and_documentation") {
  root_dir <- normalizePath(file.path(root_dir, ".."), mustWork = TRUE)
}
invisible(lapply(file.path(root_dir, c("results/figures", "results/benchmark", "logs")), dir.create, recursive = TRUE, showWarnings = FALSE))
log_file <- file.path(root_dir, "logs", "08_downstream_before_after.log")
log_con <- file(log_file, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")
on.exit({ sink(type = "message"); sink(); close(log_con) }, add = TRUE)

log_msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "-", ..., "\n")
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})
set.seed(7)
options(future.globals.maxSize = 8 * 1024^3)

obj <- readRDS(file.path(root_dir, "data/processed/pbmc_ch_seurat_qc.rds"))
pred <- read.delim(file.path(root_dir, "results/benchmark/pbmc_ch_all_method_predictions.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
metrics <- read.delim(file.path(root_dir, "results/benchmark/pbmc_ch_benchmark_metrics.tsv"), stringsAsFactors = FALSE)
if (nrow(metrics) == 0 || all(is.na(metrics$F1))) stop("No benchmarked method with F1 score is available")
best <- metrics$method[which.max(metrics$F1)]
log_msg("Best method by F1:", best)

score_col <- paste0(best, "_score")
pred_col <- paste0(best, "_pred_binary")
pred_sub <- pred[match(colnames(obj), pred$barcode), ]
obj$best_method <- best
obj$best_method_pred_binary <- pred_sub[[pred_col]]
obj$best_method_prediction <- ifelse(obj$best_method_pred_binary == 1, "predicted_doublet", "predicted_singlet")
obj$best_method_score <- pred_sub[[score_col]]

run_standard <- function(x) {
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, verbose = FALSE)
  x <- ScaleData(x, verbose = FALSE)
  x <- RunPCA(x, npcs = 30, verbose = FALSE)
  x <- FindNeighbors(x, dims = 1:30, verbose = FALSE)
  x <- FindClusters(x, resolution = 0.5, verbose = FALSE)
  x <- RunUMAP(x, dims = 1:30, verbose = FALSE)
  x
}

before <- run_standard(obj)
after <- subset(obj, cells = colnames(obj)[obj$best_method_pred_binary == 0])
after <- run_standard(after)

pA <- DimPlot(before, group.by = "ground_truth", reduction = "umap", pt.size = 0.2) + ggtitle("A. Ground truth")
pB <- DimPlot(before, group.by = "best_method_prediction", reduction = "umap", pt.size = 0.2) + ggtitle(paste("B.", best, "prediction"))
pC <- FeaturePlot(before, features = "best_method_score", reduction = "umap", pt.size = 0.2) + ggtitle(paste("C.", best, "score"))
pD <- DimPlot(before, group.by = "seurat_clusters", reduction = "umap", label = TRUE, pt.size = 0.2) + ggtitle("D. Clusters")
ggsave(file.path(root_dir, "results/figures/Figure1_umap_doublet_detection.pdf"), (pA | pB) / (pC | pD), width = 12, height = 9)

p_before <- DimPlot(before, group.by = "seurat_clusters", reduction = "umap", label = TRUE, pt.size = 0.2) + ggtitle("A. Before removal")
p_after <- DimPlot(after, group.by = "seurat_clusters", reduction = "umap", label = TRUE, pt.size = 0.2) + ggtitle("B. After removal")
ggsave(file.path(root_dir, "results/figures/Figure2_before_after_clustering.pdf"), p_before | p_after, width = 12, height = 5)

summary_df <- rbind(
  data.frame(dataset = "before_removal", method = best, n_cells = ncol(before), n_clusters = length(unique(before$seurat_clusters)),
             predicted_doublets_removed = 0, true_doublet_rate = mean(before$ground_truth_binary == 1, na.rm = TRUE)),
  data.frame(dataset = "after_removal", method = best, n_cells = ncol(after), n_clusters = length(unique(after$seurat_clusters)),
             predicted_doublets_removed = ncol(before) - ncol(after), true_doublet_rate = mean(after$ground_truth_binary == 1, na.rm = TRUE))
)
write_tsv(summary_df, file.path(root_dir, "results/benchmark/pbmc_ch_before_after_cluster_summary.tsv"))
saveRDS(before, file.path(root_dir, "data/processed/pbmc_ch_seurat_before_removal.rds"))
saveRDS(after, file.path(root_dir, "data/processed/pbmc_ch_seurat_after_removal.rds"))
log_msg("Finished downstream before/after analysis")
