#!/usr/bin/env Rscript

args <- commandArgs(FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(script_arg) > 0) sub("^--file=", "", script_arg[[1]]) else "scripts/05_run_scdblfinder.R"
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
if (basename(root_dir) == "Code_and_documentation") {
  root_dir <- normalizePath(file.path(root_dir, ".."), mustWork = TRUE)
}
invisible(lapply(file.path(root_dir, c("results/doublet_detection", "logs")), dir.create, recursive = TRUE, showWarnings = FALSE))
log_file <- file.path(root_dir, "logs", "05_run_scdblfinder.log")
log_con <- file(log_file, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")
on.exit({ sink(type = "message"); sink(); close(log_con) }, add = TRUE)

log_msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "-", ..., "\n")
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
fail <- function(msg) {
  write_tsv(data.frame(method = "scDblFinder", status = "failed", reason = msg), file.path(root_dir, "results/doublet_detection/pbmc_ch_scdblfinder_summary.tsv"))
  stop(msg)
}

if (!requireNamespace("SingleCellExperiment", quietly = TRUE)) fail("SingleCellExperiment package is unavailable")
if (!requireNamespace("scDblFinder", quietly = TRUE)) fail("scDblFinder package is unavailable")
suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(scDblFinder)
  library(ggplot2)
})
set.seed(7)

log_msg("Starting scDblFinder")
counts <- readRDS(file.path(root_dir, "data/processed/pbmc_ch_counts.rds"))
metadata <- read.delim(file.path(root_dir, "data/processed/pbmc_ch_metadata.tsv"), stringsAsFactors = FALSE)
counts <- counts[, metadata$barcode, drop = FALSE]
sce <- SingleCellExperiment(assays = list(counts = counts), colData = metadata)
sce <- scDblFinder(sce)

out <- data.frame(
  barcode = colnames(sce),
  scDblFinder.score = colData(sce)$scDblFinder.score,
  scDblFinder.class = colData(sce)$scDblFinder.class,
  scDblFinder.pred_binary = ifelse(colData(sce)$scDblFinder.class == "doublet", 1L, 0L),
  stringsAsFactors = FALSE
)
write_tsv(out, file.path(root_dir, "results/doublet_detection/pbmc_ch_scdblfinder_predictions.tsv"))
p <- ggplot(out, aes(x = scDblFinder.score)) +
  geom_histogram(bins = 60, fill = "#59A14F", color = "white") +
  labs(x = "scDblFinder score", y = "Cells", title = "pbmc-ch scDblFinder scores") +
  theme_bw()
ggsave(file.path(root_dir, "results/doublet_detection/pbmc_ch_scdblfinder_score_histogram.pdf"), p, width = 6, height = 4)
write_tsv(data.frame(method = "scDblFinder", status = "success", predicted_doublet_rate = mean(out$scDblFinder.pred_binary), n_cells = nrow(out)),
          file.path(root_dir, "results/doublet_detection/pbmc_ch_scdblfinder_summary.tsv"))
log_msg("Finished scDblFinder")
