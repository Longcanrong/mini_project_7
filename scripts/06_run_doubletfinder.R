#!/usr/bin/env Rscript

args <- commandArgs(FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(script_arg) > 0) sub("^--file=", "", script_arg[[1]]) else "scripts/06_run_doubletfinder.R"
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
if (basename(root_dir) == "Code_and_documentation") {
  root_dir <- normalizePath(file.path(root_dir, ".."), mustWork = TRUE)
}
invisible(lapply(file.path(root_dir, c("results/doublet_detection", "logs")), dir.create, recursive = TRUE, showWarnings = FALSE))
log_file <- file.path(root_dir, "logs", "06_run_doubletfinder.log")
log_con <- file(log_file, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")
on.exit({ sink(type = "message"); sink(); close(log_con) }, add = TRUE)

log_msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "-", ..., "\n")
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
fail <- function(msg) {
  write_tsv(data.frame(method = "DoubletFinder", status = "failed", reason = msg), file.path(root_dir, "results/doublet_detection/pbmc_ch_doubletfinder_summary.tsv"))
  stop(msg)
}

if (!requireNamespace("DoubletFinder", quietly = TRUE)) fail("DoubletFinder package is unavailable")
suppressPackageStartupMessages({
  library(Seurat)
  library(DoubletFinder)
  library(ggplot2)
})
set.seed(7)
options(future.globals.maxSize = 8 * 1024^3)

log_msg("Starting DoubletFinder")
obj <- readRDS(file.path(root_dir, "data/processed/pbmc_ch_seurat_qc.rds"))
true_rate <- mean(obj$ground_truth_binary == 1, na.rm = TRUE)
n_exp <- round(true_rate * ncol(obj))
log_msg("Using nExp", n_exp, "from true doublet rate", sprintf("%.6f", true_rate))

pk <- 0.09
pk_status <- "default"
sweep_error <- NA_character_
try_result <- tryCatch({
  sweep_res <- paramSweep(obj, PCs = 1:30, sct = FALSE)
  sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
  bcmvn <- find.pK(sweep_stats)
  pk_candidate <- as.numeric(as.character(bcmvn[which.max(bcmvn$BCmetric), "pK", drop = TRUE]))
  if (length(pk_candidate) == 1 && is.finite(pk_candidate)) {
    pk <- pk_candidate
    pk_status <- "paramSweep"
  } else {
    pk_status <- "default_after_invalid_paramSweep"
    sweep_error <<- "paramSweep finished but did not return a finite scalar pK"
  }
  TRUE
}, error = function(e) {
  sweep_error <<- conditionMessage(e)
  log_msg("paramSweep failed; using default pK", pk, "reason:", sweep_error)
  FALSE
})

df_error <- NA_character_
obj <- tryCatch(
  doubletFinder(obj, PCs = 1:30, pN = 0.25, pK = pk, nExp = n_exp, reuse.pANN = NULL, sct = FALSE),
  error = function(e) {
    df_error <<- conditionMessage(e)
    log_msg("DoubletFinder failed with pK", pk, "reason:", df_error)
    if (pk != 0.09) {
      pk <<- 0.09
      pk_status <<- paste0(pk_status, "_fallback_default_after_doubletFinder_error")
      log_msg("Retrying DoubletFinder with default pK", pk)
      return(doubletFinder(obj, PCs = 1:30, pN = 0.25, pK = pk, nExp = n_exp, reuse.pANN = NULL, sct = FALSE))
    }
    stop(e)
  }
)
meta <- obj@meta.data
pann_col <- grep("^pANN", colnames(meta), value = TRUE)
class_col <- grep("^DF.classifications|^DF.classification", colnames(meta), value = TRUE)
if (length(pann_col) == 0 || length(class_col) == 0) fail("Could not identify DoubletFinder pANN or classification output columns")
pann_col <- tail(pann_col, 1)
class_col <- tail(class_col, 1)
out <- data.frame(
  barcode = rownames(meta),
  pANN_score = meta[[pann_col]],
  DF.classification = meta[[class_col]],
  DF.pred_binary = ifelse(meta[[class_col]] == "Doublet", 1L, 0L),
  stringsAsFactors = FALSE
)
write_tsv(out, file.path(root_dir, "results/doublet_detection/pbmc_ch_doubletfinder_predictions.tsv"))
p <- ggplot(out, aes(x = pANN_score)) +
  geom_histogram(bins = 60, fill = "#E15759", color = "white") +
  labs(x = "DoubletFinder pANN score", y = "Cells", title = "pbmc-ch DoubletFinder scores") +
  theme_bw()
ggsave(file.path(root_dir, "results/doublet_detection/pbmc_ch_doubletfinder_score_histogram.pdf"), p, width = 6, height = 4)
write_tsv(data.frame(method = "DoubletFinder", status = "success", predicted_doublet_rate = mean(out$DF.pred_binary),
                     n_cells = nrow(out), nExp = n_exp, pK = pk, pK_status = pk_status,
                     sweep_error = ifelse(is.na(sweep_error), "", sweep_error),
                     doubletFinder_error = ifelse(is.na(df_error), "", df_error)),
          file.path(root_dir, "results/doublet_detection/pbmc_ch_doubletfinder_summary.tsv"))
log_msg("Finished DoubletFinder")
