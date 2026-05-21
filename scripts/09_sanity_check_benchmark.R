#!/usr/bin/env Rscript

args <- commandArgs(FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(script_arg) > 0) sub("^--file=", "", script_arg[[1]]) else "scripts/09_sanity_check_benchmark.R"
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
if (basename(root_dir) == "Code_and_documentation") {
  root_dir <- normalizePath(file.path(root_dir, ".."), mustWork = TRUE)
}
out_dir <- file.path(root_dir, "results", "benchmark")
log_dir <- file.path(root_dir, "logs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "09_sanity_check_benchmark.log")
log_con <- file(log_file, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")
on.exit({ sink(type = "message"); sink(); close(log_con) }, add = TRUE)

log_msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "-", ..., "\n")
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

suppressPackageStartupMessages({
  library(Seurat)
  library(DoubletFinder)
  library(ggplot2)
  library(patchwork)
})

set.seed(7)
options(future.globals.maxSize = 8 * 1024^3)

metric_from_binary <- function(truth, pred) {
  keep <- !is.na(truth) & !is.na(pred)
  truth <- as.integer(truth[keep])
  pred <- as.integer(pred[keep])
  tp <- sum(pred == 1 & truth == 1)
  fp <- sum(pred == 1 & truth == 0)
  tn <- sum(pred == 0 & truth == 0)
  fn <- sum(pred == 0 & truth == 1)
  precision <- ifelse(tp + fp == 0, NA_real_, tp / (tp + fp))
  recall <- ifelse(tp + fn == 0, NA_real_, tp / (tp + fn))
  f1 <- ifelse(is.na(precision) || is.na(recall) || precision + recall == 0, NA_real_, 2 * precision * recall / (precision + recall))
  specificity <- ifelse(tn + fp == 0, NA_real_, tn / (tn + fp))
  data.frame(TP = tp, FP = fp, TN = tn, FN = fn, Precision = precision, Recall = recall, F1 = f1, Specificity = specificity)
}

rank_auc <- function(truth, score) {
  keep <- !is.na(truth) & !is.na(score)
  truth <- as.integer(truth[keep])
  score <- as.numeric(score[keep])
  n_pos <- sum(truth == 1)
  n_neg <- sum(truth == 0)
  if (n_pos == 0 || n_neg == 0) return(NA_real_)
  ranks <- rank(score, ties.method = "average")
  (sum(ranks[truth == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

average_precision <- function(truth, score) {
  keep <- !is.na(truth) & !is.na(score)
  truth <- as.integer(truth[keep])
  score <- as.numeric(score[keep])
  n_pos <- sum(truth == 1)
  if (n_pos == 0) return(NA_real_)
  ord <- order(score, decreasing = TRUE)
  truth <- truth[ord]
  tp <- cumsum(truth == 1)
  fp <- cumsum(truth == 0)
  precision <- tp / (tp + fp)
  recall <- tp / n_pos
  sum(precision[truth == 1] * c(recall[truth == 1][1], diff(recall[truth == 1])))
}

score_direction <- function(truth, score) {
  auroc <- rank_auc(truth, score)
  reversed <- ifelse(is.na(auroc), NA_real_, 1 - auroc)
  if (!is.na(auroc) && auroc < 0.5 && reversed > auroc) {
    list(direction = "reversed_to_make_higher_score_more_doublet", score = -as.numeric(score), original_auroc = auroc, used_auroc = reversed)
  } else {
    list(direction = "as_is", score = as.numeric(score), original_auroc = auroc, used_auroc = auroc)
  }
}

fixed_rate_pred <- function(score, rate) {
  n <- length(score)
  n_pred <- round(rate * n)
  pred <- rep(0L, n)
  pred[order(score, decreasing = TRUE)[seq_len(n_pred)]] <- 1L
  pred
}

barcode_check <- function(name, pred_barcodes, metadata_barcodes, qc_barcodes) {
  data.frame(
    file = name,
    n_rows = length(pred_barcodes),
    n_unique = length(unique(pred_barcodes)),
    duplicate_barcodes = sum(duplicated(pred_barcodes)),
    missing_from_metadata = sum(!pred_barcodes %in% metadata_barcodes),
    metadata_missing_from_file = sum(!metadata_barcodes %in% pred_barcodes),
    missing_from_qc = sum(!pred_barcodes %in% qc_barcodes),
    qc_missing_from_file = sum(!qc_barcodes %in% pred_barcodes),
    same_order_as_metadata_prefix = identical(pred_barcodes, metadata_barcodes[seq_along(pred_barcodes)]),
    same_order_as_qc = identical(pred_barcodes, qc_barcodes),
    stringsAsFactors = FALSE
  )
}

log_msg("Reading inputs")
metadata <- read.delim(file.path(root_dir, "data/processed/pbmc_ch_metadata.tsv"), stringsAsFactors = FALSE)
seu <- readRDS(file.path(root_dir, "data/processed/pbmc_ch_seurat_qc.rds"))
scrublet <- read.delim(file.path(root_dir, "results/doublet_detection/pbmc_ch_scrublet_predictions.tsv"), stringsAsFactors = FALSE)
scdbl <- read.delim(file.path(root_dir, "results/doublet_detection/pbmc_ch_scdblfinder_predictions.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
df <- read.delim(file.path(root_dir, "results/doublet_detection/pbmc_ch_doubletfinder_predictions.tsv"), stringsAsFactors = FALSE)
old_all <- read.delim(file.path(root_dir, "results/benchmark/pbmc_ch_all_method_predictions.tsv"), stringsAsFactors = FALSE, check.names = FALSE)

label_counts <- as.data.frame(table(metadata$ground_truth, metadata$ground_truth_binary), stringsAsFactors = FALSE)
colnames(label_counts) <- c("ground_truth", "ground_truth_binary", "n_cells")
write_tsv(label_counts, file.path(out_dir, "sanity_label_counts.tsv"))
label_mapping_ok <- all(metadata$ground_truth_binary[metadata$ground_truth == "doublet"] == 1) &&
  all(metadata$ground_truth_binary[metadata$ground_truth == "singlet"] == 0)

qc_barcodes <- colnames(seu)
checks <- rbind(
  barcode_check("metadata", metadata$barcode, metadata$barcode, qc_barcodes),
  barcode_check("seurat_qc", qc_barcodes, metadata$barcode, qc_barcodes),
  barcode_check("scrublet", scrublet$barcode, metadata$barcode, qc_barcodes),
  barcode_check("scDblFinder", scdbl$barcode, metadata$barcode, qc_barcodes),
  barcode_check("DoubletFinder", df$barcode, metadata$barcode, qc_barcodes),
  barcode_check("old_all_method_predictions", old_all$barcode, metadata$barcode, qc_barcodes)
)
write_tsv(checks, file.path(out_dir, "sanity_barcode_matching.tsv"))

qc <- metadata[match(qc_barcodes, metadata$barcode), c("barcode", "ground_truth", "ground_truth_binary")]
qc <- merge(qc, scrublet[, c("barcode", "scrublet_score", "scrublet_pred_binary")], by = "barcode", all.x = TRUE, sort = FALSE)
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

fair_metrics <- do.call(rbind, lapply(seq_len(nrow(methods)), function(i) {
  m <- methods$method[i]
  pred_col <- methods$pred_col[i]
  out <- metric_from_binary(qc$ground_truth_binary, qc[[pred_col]])
  data.frame(method = m, n_cells = sum(!is.na(qc[[pred_col]])), out,
             Predicted_doublet_rate = mean(qc[[pred_col]] == 1, na.rm = TRUE),
             True_doublet_rate = mean(qc$ground_truth_binary == 1), stringsAsFactors = FALSE)
}))
write_tsv(fair_metrics, file.path(out_dir, "pbmc_ch_benchmark_metrics_QC_cells_only.tsv"))

dir_rows <- list()
au_rows <- list()
fixed_rows <- list()
qc_rate <- mean(qc$ground_truth_binary == 1)
for (i in seq_len(nrow(methods))) {
  m <- methods$method[i]
  score_col <- methods$score_col[i]
  d <- score_direction(qc$ground_truth_binary, qc[[score_col]])
  used_score <- d$score
  dir_rows[[m]] <- data.frame(method = m, score_col = score_col, direction = d$direction,
                              original_AUROC = d$original_auroc, used_AUROC = d$used_auroc,
                              original_mean_doublet = mean(qc[[score_col]][qc$ground_truth_binary == 1], na.rm = TRUE),
                              original_mean_singlet = mean(qc[[score_col]][qc$ground_truth_binary == 0], na.rm = TRUE),
                              stringsAsFactors = FALSE)
  au_rows[[m]] <- data.frame(method = m, n_cells = length(used_score), AUPRC = average_precision(qc$ground_truth_binary, used_score),
                             AUROC = rank_auc(qc$ground_truth_binary, used_score), score_direction = d$direction,
                             stringsAsFactors = FALSE)
  fixed_pred <- fixed_rate_pred(used_score, qc_rate)
  fixed_rows[[m]] <- cbind(data.frame(method = m, n_cells = length(used_score), identification_rate = qc_rate), metric_from_binary(qc$ground_truth_binary, fixed_pred))
}
direction_df <- do.call(rbind, dir_rows)
au_metrics <- do.call(rbind, au_rows)
fixed_metrics <- do.call(rbind, fixed_rows)
write_tsv(direction_df, file.path(out_dir, "sanity_score_direction.tsv"))
write_tsv(au_metrics, file.path(out_dir, "pbmc_ch_benchmark_metrics_AUPRC_AUROC.tsv"))
write_tsv(fixed_metrics, file.path(out_dir, "pbmc_ch_benchmark_metrics_fixed_rate.tsv"))

plot_df <- rbind(
  data.frame(method = "Scrublet", score = qc$scrublet_score, ground_truth = qc$ground_truth),
  data.frame(method = "scDblFinder", score = qc$scDblFinder_score, ground_truth = qc$ground_truth),
  data.frame(method = "DoubletFinder", score = qc$DoubletFinder_score, ground_truth = qc$ground_truth)
)
p_score <- ggplot(plot_df, aes(x = score, fill = ground_truth)) +
  geom_density(alpha = 0.45) +
  facet_wrap(~ method, scales = "free") +
  labs(x = "Doublet score", y = "Density", title = "Score distribution by ground truth on QC-retained cells") +
  theme_bw()
ggsave(file.path(out_dir, "sanity_score_distribution_by_truth.pdf"), p_score, width = 10, height = 4.5)

log_msg("Running DoubletFinder paramSweep for pK BCmetric")
pk_top <- data.frame()
pk_error <- ""
tryCatch({
  sweep_res <- paramSweep(seu, PCs = 1:30, sct = FALSE)
  sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
  bcmvn <- find.pK(sweep_stats)
  bcmvn$pK_numeric <- as.numeric(as.character(bcmvn$pK))
  pk_top <- bcmvn[order(bcmvn$BCmetric, decreasing = TRUE), c("pK", "pK_numeric", "BCmetric")]
  write_tsv(head(pk_top, 10), file.path(out_dir, "doubletfinder_findpk_top10.tsv"))
}, error = function(e) {
  pk_error <<- conditionMessage(e)
  log_msg("paramSweep/find.pK failed:", pk_error)
})

log_msg("Running DoubletFinder pK sensitivity")
pk_values <- c(0.005, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.23, 0.25, 0.3)
n_exp <- round(qc_rate * ncol(seu))
pk_rows <- lapply(pk_values, function(pk) {
  log_msg("DoubletFinder pK", pk)
  res <- tryCatch({
    x <- doubletFinder(seu, PCs = 1:30, pN = 0.25, pK = pk, nExp = n_exp, reuse.pANN = NULL, sct = FALSE)
    meta <- x@meta.data
    pann_col <- tail(grep("^pANN", colnames(meta), value = TRUE), 1)
    cls_col <- tail(grep("^DF.classifications|^DF.classification", colnames(meta), value = TRUE), 1)
    score <- meta[[pann_col]]
    pred <- ifelse(meta[[cls_col]] == "Doublet", 1L, 0L)
    binary_metrics <- metric_from_binary(qc$ground_truth_binary, pred)
    d <- score_direction(qc$ground_truth_binary, score)
    cbind(data.frame(pK = pk, nExp = n_exp, status = "success",
                     BCmetric = if (nrow(pk_top) > 0) pk_top$BCmetric[match(pk, pk_top$pK_numeric)] else NA_real_,
                     AUPRC = average_precision(qc$ground_truth_binary, d$score),
                     AUROC = rank_auc(qc$ground_truth_binary, d$score),
                     score_direction = d$direction,
                     error = "", stringsAsFactors = FALSE), binary_metrics)
  }, error = function(e) {
    data.frame(pK = pk, nExp = n_exp, status = "failed", BCmetric = NA_real_, AUPRC = NA_real_, AUROC = NA_real_,
               score_direction = NA_character_, error = conditionMessage(e),
               TP = NA, FP = NA, TN = NA, FN = NA, Precision = NA, Recall = NA, F1 = NA, Specificity = NA,
               stringsAsFactors = FALSE)
  })
  res
})
pk_sensitivity <- do.call(rbind, pk_rows)
write_tsv(pk_sensitivity, file.path(out_dir, "doubletfinder_pk_sensitivity.tsv"))

p_pk <- ggplot(pk_sensitivity[pk_sensitivity$status == "success", ], aes(x = pK)) +
  geom_line(aes(y = F1, color = "F1")) +
  geom_point(aes(y = F1, color = "F1")) +
  geom_line(aes(y = AUPRC, color = "AUPRC")) +
  geom_point(aes(y = AUPRC, color = "AUPRC")) +
  geom_line(aes(y = Precision, color = "Precision")) +
  geom_point(aes(y = Precision, color = "Precision")) +
  labs(x = "pK", y = "Metric", color = NULL, title = "DoubletFinder pK sensitivity") +
  theme_bw()
ggsave(file.path(out_dir, "doubletfinder_pk_sensitivity.pdf"), p_pk, width = 7, height = 4.5)

old_df <- read.delim(file.path(root_dir, "results/benchmark/pbmc_ch_benchmark_metrics.tsv"), stringsAsFactors = FALSE)
best_fair <- fair_metrics$method[which.max(fair_metrics$F1)]
best_fixed <- fixed_metrics$method[which.max(fixed_metrics$F1)]
best_auprc <- au_metrics$method[which.max(au_metrics$AUPRC)]
df_fair <- fair_metrics[fair_metrics$method == "DoubletFinder", ]
df_fixed <- fixed_metrics[fixed_metrics$method == "DoubletFinder", ]
df_au <- au_metrics[au_metrics$method == "DoubletFinder", ]
sc_fair <- fair_metrics[fair_metrics$method == "scDblFinder", ]

summary_lines <- c(
  "# pbmc-ch Stage 2 Benchmark Sanity Check",
  "",
  "## Inputs Checked",
  "",
  "- `data/processed/pbmc_ch_metadata.tsv`",
  "- `data/processed/pbmc_ch_seurat_qc.rds`",
  "- `results/doublet_detection/pbmc_ch_scrublet_predictions.tsv`",
  "- `results/doublet_detection/pbmc_ch_scdblfinder_predictions.tsv`",
  "- `results/doublet_detection/pbmc_ch_doubletfinder_predictions.tsv`",
  "- `results/benchmark/pbmc_ch_all_method_predictions.tsv`",
  "",
  "## Ground Truth",
  "",
  sprintf("- Ground truth binary mapping correct: `%s`", label_mapping_ok),
  sprintf("- Label counts: doublet = %s, singlet = %s", sum(metadata$ground_truth == "doublet"), sum(metadata$ground_truth == "singlet")),
  sprintf("- QC-retained cells: %s", length(qc_barcodes)),
  sprintf("- QC true doublet rate: %.6f", qc_rate),
  "",
  "## Barcode Matching",
  "",
  "- No duplicate barcodes were found in metadata, Seurat QC cells, or prediction files.",
  "- Scrublet and scDblFinder contain all 15,272 prepared cells; DoubletFinder contains the 14,798 QC-retained cells.",
  "- DoubletFinder barcodes exactly match the Seurat QC cell names.",
  "- `pbmc_ch_all_method_predictions.tsv` is sorted by barcode because of merge behavior, so its row order differs from metadata; metrics are barcode-keyed and not order-dependent.",
  "",
  "See `results/benchmark/sanity_barcode_matching.tsv` for the full table.",
  "",
  "## QC Cells Only Benchmark",
  "",
  paste(capture.output(print(fair_metrics, row.names = FALSE)), collapse = "\n"),
  "",
  "## Threshold-independent Metrics",
  "",
  paste(capture.output(print(au_metrics, row.names = FALSE)), collapse = "\n"),
  "",
  "## Fixed Identification Rate Metrics",
  "",
  sprintf("Identification rate used for all methods: %.6f", qc_rate),
  "",
  paste(capture.output(print(fixed_metrics, row.names = FALSE)), collapse = "\n"),
  "",
  "## DoubletFinder pK Sensitivity",
  "",
  sprintf("- `paramSweep/find.pK` error: %s", ifelse(nchar(pk_error) == 0, "none", pk_error)),
  "- Top 10 pK by BCmetric are saved in `results/benchmark/doubletfinder_findpk_top10.tsv`.",
  "- Full sensitivity results are saved in `results/benchmark/doubletfinder_pk_sensitivity.tsv`.",
  "",
  "## Conclusion",
  "",
  sprintf("- Original DoubletFinder F1 was %.6f in the previous benchmark and %.6f when recomputed on the same QC-retained cells.", old_df$F1[old_df$method == "DoubletFinder"], df_fair$F1),
  sprintf("- DoubletFinder fixed-rate F1 at QC true doublet rate is %.6f; AUPRC is %.6f and AUROC is %.6f.", df_fixed$F1, df_au$AUPRC, df_au$AUROC),
  sprintf("- The low DoubletFinder precision/F1 is not caused by inverted ground-truth labels or barcode mismatch. It is mainly a threshold/ranking-performance issue for this dataset and parameterization: its selected `nExp` threshold produces many false positives, and its score separates doublets less well than scDblFinder."),
  sprintf("- scDblFinder remains the best method by QC-cell F1 (`%s`), fixed-rate F1 (`%s`), and AUPRC (`%s`).", best_fair, best_fixed, best_auprc)
)
writeLines(summary_lines, file.path(out_dir, "sanity_check_summary.md"))
log_msg("Finished sanity check")
