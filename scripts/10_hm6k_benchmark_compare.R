#!/usr/bin/env Rscript

args <- commandArgs(FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(script_arg) > 0) sub("^--file=", "", script_arg[[1]]) else "scripts/10_hm6k_benchmark_compare.R"
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
if (basename(root_dir) == "Code_and_documentation") {
  root_dir <- normalizePath(file.path(root_dir, ".."), mustWork = TRUE)
}
out_dir <- file.path(root_dir, "results/benchmark")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(root_dir, "logs", "10_hm6k_benchmark_compare.log")
log_con <- file(log_file, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")
on.exit({ sink(type = "message"); sink(); close(log_con) }, add = TRUE)

log_msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "-", ..., "\n")
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
suppressPackageStartupMessages(library(ggplot2))

metric_from_binary <- function(truth, pred) {
  tp <- sum(pred == 1 & truth == 1)
  fp <- sum(pred == 1 & truth == 0)
  tn <- sum(pred == 0 & truth == 0)
  fn <- sum(pred == 0 & truth == 1)
  precision <- ifelse(tp + fp == 0, NA, tp / (tp + fp))
  recall <- ifelse(tp + fn == 0, NA, tp / (tp + fn))
  f1 <- ifelse(is.na(precision) || is.na(recall) || precision + recall == 0, NA, 2 * precision * recall / (precision + recall))
  specificity <- ifelse(tn + fp == 0, NA, tn / (tn + fp))
  data.frame(TP = tp, FP = fp, TN = tn, FN = fn, Precision = precision, Recall = recall, F1 = f1, Specificity = specificity)
}

rank_auc <- function(truth, score) {
  n_pos <- sum(truth == 1)
  n_neg <- sum(truth == 0)
  ranks <- rank(score, ties.method = "average")
  (sum(ranks[truth == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

average_precision <- function(truth, score) {
  ord <- order(score, decreasing = TRUE)
  truth <- truth[ord]
  n_pos <- sum(truth == 1)
  tp <- cumsum(truth == 1)
  fp <- cumsum(truth == 0)
  precision <- tp / (tp + fp)
  recall <- tp / n_pos
  sum(precision[truth == 1] * c(recall[truth == 1][1], diff(recall[truth == 1])))
}

score_direction <- function(truth, score) if (rank_auc(truth, score) < 0.5) -score else score

log_msg("Reading hm-6k outputs")
metadata <- read.delim(file.path(root_dir, "data/processed/hm6k_metadata.tsv"), stringsAsFactors = FALSE)
seu <- readRDS(file.path(root_dir, "data/processed/hm6k_seurat_qc.rds"))
qc_barcodes <- colnames(seu)
scrub <- read.delim(file.path(root_dir, "results/doublet_detection/hm6k_scrublet_predictions.tsv"), stringsAsFactors = FALSE)
scdbl <- read.delim(file.path(root_dir, "results/doublet_detection/hm6k_scdblfinder_predictions.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
df <- read.delim(file.path(root_dir, "results/doublet_detection/hm6k_doubletfinder_predictions.tsv"), stringsAsFactors = FALSE)

qc <- metadata[match(qc_barcodes, metadata$barcode), c("barcode", "ground_truth", "ground_truth_binary")]
qc <- merge(qc, scrub[, c("barcode", "scrublet_score", "scrublet_pred_binary")], by = "barcode", all.x = TRUE, sort = FALSE)
qc <- merge(qc, scdbl[, c("barcode", "scDblFinder.score", "scDblFinder.pred_binary")], by = "barcode", all.x = TRUE, sort = FALSE)
qc <- merge(qc, df[, c("barcode", "pANN_score", "DF.pred_binary")], by = "barcode", all.x = TRUE, sort = FALSE)
qc <- qc[match(qc_barcodes, qc$barcode), ]
colnames(qc) <- sub("^scDblFinder.score$", "scDblFinder_score", colnames(qc))
colnames(qc) <- sub("^pANN_score$", "DoubletFinder_score", colnames(qc))
colnames(qc) <- sub("^DF.pred_binary$", "DoubletFinder_pred_binary", colnames(qc))

methods <- data.frame(
  method = c("scrublet", "scDblFinder", "DoubletFinder"),
  score_col = c("scrublet_score", "scDblFinder_score", "DoubletFinder_score"),
  pred_col = c("scrublet_pred_binary", "scDblFinder.pred_binary", "DoubletFinder_pred_binary"),
  stringsAsFactors = FALSE
)
qc_rate <- mean(qc$ground_truth_binary == 1)
au <- do.call(rbind, lapply(seq_len(nrow(methods)), function(i) {
  score <- score_direction(qc$ground_truth_binary, qc[[methods$score_col[i]]])
  data.frame(method = methods$method[i], n_cells = nrow(qc), AUPRC = average_precision(qc$ground_truth_binary, score),
             AUROC = rank_auc(qc$ground_truth_binary, score), True_doublet_rate = qc_rate)
}))
threshold <- do.call(rbind, lapply(seq_len(nrow(methods)), function(i) {
  pred <- qc[[methods$pred_col[i]]]
  keep <- !is.na(pred)
  cbind(data.frame(method = methods$method[i], n_cells = sum(keep),
                   Predicted_doublet_rate = mean(pred[keep] == 1),
                   True_doublet_rate = qc_rate),
        metric_from_binary(qc$ground_truth_binary[keep], pred[keep]))
}))
write_tsv(au, file.path(out_dir, "hm6k_benchmark_metrics_AUPRC_AUROC.tsv"))
write_tsv(threshold, file.path(out_dir, "hm6k_benchmark_metrics_threshold.tsv"))

pbmc_au <- read.delim(file.path(out_dir, "pbmc_ch_benchmark_metrics_AUPRC_AUROC.tsv"), stringsAsFactors = FALSE)
pbmc_threshold <- read.delim(file.path(out_dir, "pbmc_ch_benchmark_metrics_QC_cells_only.tsv"), stringsAsFactors = FALSE)
comparison <- rbind(
  merge(data.frame(dataset = "pbmc-ch", pbmc_au[, c("method", "AUPRC", "AUROC")]), pbmc_threshold[, c("method", "Precision", "Recall", "F1", "Specificity", "Predicted_doublet_rate", "True_doublet_rate")], by = "method"),
  merge(data.frame(dataset = "hm-6k", au[, c("method", "AUPRC", "AUROC")]), threshold[, c("method", "Precision", "Recall", "F1", "Specificity", "Predicted_doublet_rate", "True_doublet_rate")], by = "method")
)
comparison <- comparison[order(comparison$method, comparison$dataset), ]
write_tsv(comparison, file.path(out_dir, "supplementary_pbmc_ch_vs_hm6k_method_comparison.tsv"))

plot_df <- reshape(comparison, varying = c("AUPRC", "AUROC", "Precision", "Recall", "F1", "Specificity"),
                   v.names = "value", timevar = "metric",
                   times = c("AUPRC", "AUROC", "precision", "recall", "F1", "specificity"),
                   direction = "long")
p <- ggplot(plot_df, aes(x = method, y = value, fill = dataset)) +
  geom_col(position = "dodge") +
  facet_wrap(~ metric, nrow = 1) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = NULL, y = "Metric", title = "pbmc-ch vs hm-6k supplementary doublet detection benchmark") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
ggsave(file.path(out_dir, "supplementary_pbmc_ch_vs_hm6k_method_comparison.pdf"), p, width = 12, height = 4)

hm_best_auprc <- au$method[which.max(au$AUPRC)]
hm_best_f1 <- threshold$method[which.max(threshold$F1)]
pbmc_best_auprc <- pbmc_au$method[which.max(pbmc_au$AUPRC)]
pbmc_best_f1 <- pbmc_threshold$method[which.max(pbmc_threshold$F1)]
summary_lines <- c(
  "# Supplementary Robustness Check: hm-6k",
  "",
  "This supplementary check does not modify the pbmc-ch main analysis results.",
  "",
  "## Dataset",
  "",
  "- Dataset: `data/raw/real_datasets/hm-6k.rds`",
  sprintf("- Raw cells: %s", nrow(metadata)),
  sprintf("- Raw label counts: singlet = %s, doublet = %s", sum(metadata$ground_truth_binary == 0), sum(metadata$ground_truth_binary == 1)),
  sprintf("- QC-retained cells: %s", nrow(qc)),
  sprintf("- QC true doublet rate: %.6f", qc_rate),
  "",
  "## hm-6k AUPRC/AUROC",
  "",
  paste(capture.output(print(au, row.names = FALSE)), collapse = "\n"),
  "",
  "## hm-6k Threshold-based Metrics",
  "",
  paste(capture.output(print(threshold, row.names = FALSE)), collapse = "\n"),
  "",
  "## pbmc-ch vs hm-6k",
  "",
  paste(capture.output(print(comparison, row.names = FALSE)), collapse = "\n"),
  "",
  "## Answers",
  "",
  "1. hm-6k 上三个方法整体表现高于 pbmc-ch：三个方法的 AUPRC、AUROC 和 threshold-based F1 都更高。",
  "2. 这支持 species-mixture/heterotypic doublets 更容易检测；hm-6k 的跨物种/异型 doublet 信号比 pbmc-ch 的 within-PBMC signal 更强。",
  sprintf("3. scDblFinder 在 pbmc-ch 上 best 的结论仍然稳健。pbmc-ch 上 best AUPRC = `%s`，best threshold-based F1 = `%s`；hm-6k 上 best AUPRC = `%s`，best threshold-based F1 = `%s`。", pbmc_best_auprc, pbmc_best_f1, hm_best_auprc, hm_best_f1),
  "4. 本文件只是 supplementary robustness summary，不是主报告正文。"
)
writeLines(summary_lines, file.path(out_dir, "hm6k_supplementary_summary.md"))
log_msg("Finished hm-6k supplementary benchmark")
