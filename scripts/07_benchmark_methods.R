#!/usr/bin/env Rscript

args <- commandArgs(FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(script_arg) > 0) sub("^--file=", "", script_arg[[1]]) else "scripts/07_benchmark_methods.R"
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
if (basename(root_dir) == "Code_and_documentation") {
  root_dir <- normalizePath(file.path(root_dir, ".."), mustWork = TRUE)
}
invisible(lapply(file.path(root_dir, c("results/benchmark", "logs")), dir.create, recursive = TRUE, showWarnings = FALSE))
log_file <- file.path(root_dir, "logs", "07_benchmark_methods.log")
log_con <- file(log_file, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")
on.exit({ sink(type = "message"); sink(); close(log_con) }, add = TRUE)

log_msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "-", ..., "\n")
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
suppressPackageStartupMessages(library(ggplot2))

metadata <- read.delim(file.path(root_dir, "data/processed/pbmc_ch_metadata.tsv"), stringsAsFactors = FALSE)
all_pred <- metadata[, c("barcode", "ground_truth", "ground_truth_binary")]

add_method <- function(df, path, method, score_col, pred_col, binary_col = NULL) {
  if (!file.exists(path)) {
    log_msg(method, "prediction file missing:", path)
    return(df)
  }
  pred <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!score_col %in% colnames(pred)) stop(method, " score column missing: ", score_col)
  if (!is.null(binary_col) && binary_col %in% colnames(pred)) {
    bin <- pred[[binary_col]]
  } else {
    bin <- ifelse(tolower(as.character(pred[[pred_col]])) %in% c("doublet", "true", "1", "doublets"), 1L, 0L)
  }
  tmp <- data.frame(barcode = pred$barcode, score = pred[[score_col]], binary = as.integer(bin), stringsAsFactors = FALSE)
  colnames(tmp)[2:3] <- paste0(method, c("_score", "_pred_binary"))
  merge(df, tmp, by = "barcode", all.x = TRUE)
}

all_pred <- add_method(all_pred, file.path(root_dir, "results/doublet_detection/pbmc_ch_scrublet_predictions.tsv"), "scrublet", "scrublet_score", "scrublet_pred", "scrublet_pred_binary")
all_pred <- add_method(all_pred, file.path(root_dir, "results/doublet_detection/pbmc_ch_scdblfinder_predictions.tsv"), "scDblFinder", "scDblFinder.score", "scDblFinder.class", "scDblFinder.pred_binary")
all_pred <- add_method(all_pred, file.path(root_dir, "results/doublet_detection/pbmc_ch_doubletfinder_predictions.tsv"), "DoubletFinder", "pANN_score", "DF.classification", "DF.pred_binary")
write_tsv(all_pred, file.path(root_dir, "results/benchmark/pbmc_ch_all_method_predictions.tsv"))

metric_one <- function(method) {
  col <- paste0(method, "_pred_binary")
  keep <- !is.na(all_pred[[col]]) & !is.na(all_pred$ground_truth_binary)
  truth <- all_pred$ground_truth_binary[keep]
  pred <- all_pred[[col]][keep]
  tp <- sum(pred == 1 & truth == 1)
  fp <- sum(pred == 1 & truth == 0)
  tn <- sum(pred == 0 & truth == 0)
  fn <- sum(pred == 0 & truth == 1)
  precision <- ifelse(tp + fp == 0, NA, tp / (tp + fp))
  recall <- ifelse(tp + fn == 0, NA, tp / (tp + fn))
  f1 <- ifelse(is.na(precision) || is.na(recall) || precision + recall == 0, NA, 2 * precision * recall / (precision + recall))
  specificity <- ifelse(tn + fp == 0, NA, tn / (tn + fp))
  data.frame(method = method, n_cells = length(truth), TP = tp, FP = fp, TN = tn, FN = fn,
             Precision = precision, Recall = recall, F1 = f1, Specificity = specificity,
             Predicted_doublet_rate = mean(pred == 1), True_doublet_rate = mean(truth == 1),
             stringsAsFactors = FALSE)
}
methods <- c("scrublet", "scDblFinder", "DoubletFinder")
methods <- methods[paste0(methods, "_pred_binary") %in% colnames(all_pred)]
methods <- methods[vapply(methods, function(m) sum(!is.na(all_pred[[paste0(m, "_pred_binary")]])) > 0, logical(1))]
metrics <- do.call(rbind, lapply(methods, metric_one))
write_tsv(metrics, file.path(root_dir, "results/benchmark/pbmc_ch_benchmark_metrics.tsv"))

if (nrow(metrics) > 0) {
  plot_df <- reshape(metrics[, c("method", "Precision", "Recall", "F1", "Specificity")],
                     varying = c("Precision", "Recall", "F1", "Specificity"),
                     v.names = "value", timevar = "metric", times = c("Precision", "Recall", "F1", "Specificity"),
                     direction = "long")
  p <- ggplot(plot_df, aes(x = method, y = value, fill = metric)) +
    geom_col(position = "dodge") +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = NULL, y = "Metric value", title = "pbmc-ch doublet detection benchmark") +
    theme_bw()
  ggsave(file.path(root_dir, "results/benchmark/pbmc_ch_benchmark_metrics.pdf"), p, width = 7, height = 4.5)
}
log_msg("Finished benchmark")
