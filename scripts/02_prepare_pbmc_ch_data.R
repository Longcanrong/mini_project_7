#!/usr/bin/env Rscript

args <- commandArgs(FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(script_arg) > 0) sub("^--file=", "", script_arg[[1]]) else "scripts/02_prepare_pbmc_ch_data.R"
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
if (basename(root_dir) == "Code_and_documentation") {
  root_dir <- normalizePath(file.path(root_dir, ".."), mustWork = TRUE)
}

dirs <- file.path(root_dir, c("data/processed", "data/metadata", "logs"))
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
log_file <- file.path(root_dir, "logs", "02_prepare_pbmc_ch_data.log")
log_con <- file(log_file, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")
on.exit({ sink(type = "message"); sink(); close(log_con) }, add = TRUE)

log_msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "-", ..., "\n")
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

log_msg("Starting pbmc-ch preparation")
candidate_paths <- c(
  file.path(root_dir, "data", "raw", "pbmc-ch.rds"),
  file.path(root_dir, "data", "raw", "real_datasets", "pbmc-ch.rds")
)
rds_path <- candidate_paths[file.exists(candidate_paths)][1]
if (is.na(rds_path)) stop("Could not find pbmc-ch.rds under data/raw or data/raw/real_datasets")

inspection_paths <- c(
  file.path(root_dir, "metadata", "pbmc_ch_inspection.txt"),
  file.path(root_dir, "data", "metadata", "pbmc_ch_inspection.txt"),
  file.path(root_dir, "data", "metadata", "r_dataset_inspection_summary.tsv")
)
label_summary_paths <- c(
  file.path(root_dir, "metadata", "pbmc_ch_label_summary.tsv"),
  file.path(root_dir, "data", "metadata", "pbmc_ch_label_summary.tsv")
)
log_msg("Using RDS:", rds_path)
log_msg("Inspection files found:", paste(inspection_paths[file.exists(inspection_paths)], collapse = ", "))
log_msg("Label summary files found:", paste(label_summary_paths[file.exists(label_summary_paths)], collapse = ", "))

suppressPackageStartupMessages({
  library(Matrix)
})

obj <- readRDS(rds_path)
if (!is.list(obj) || length(obj) < 2) stop("Expected pbmc-ch.rds to be a list with count matrix and labels")

find_count_matrix <- function(x) {
  for (i in seq_along(x)) {
    item <- x[[i]]
    if (is.matrix(item) || inherits(item, "Matrix")) return(list(index = i, matrix = item))
  }
  stop("No matrix-like count object found in pbmc-ch.rds")
}

find_labels <- function(x, n_cells) {
  label_pattern <- "doublet|singlet|ambiguous|unassigned|negative|multiplet"
  for (i in seq_along(x)) {
    item <- x[[i]]
    if ((is.character(item) || is.factor(item) || is.logical(item)) && length(item) == n_cells) {
      vals <- unique(tolower(as.character(item)))
      if (any(grepl(label_pattern, vals))) return(list(index = i, labels = as.character(item)))
    }
  }
  stop("No ground truth label vector matching cell count was found")
}

count_hit <- find_count_matrix(obj)
counts <- count_hit$matrix
if (!inherits(counts, "dgCMatrix")) counts <- as(counts, "dgCMatrix")

if (is.null(rownames(counts))) rownames(counts) <- paste0("gene_", seq_len(nrow(counts)))
if (is.null(colnames(counts))) colnames(counts) <- paste0("cell_", seq_len(ncol(counts)))

labels_hit <- find_labels(obj, ncol(counts))
labels <- labels_hit$labels

orientation <- "genes_x_cells"
if (length(labels) == nrow(counts) && length(labels) != ncol(counts)) {
  counts <- Matrix::t(counts)
  orientation <- "cells_x_genes_transposed_to_genes_x_cells"
}
if (length(labels) != ncol(counts)) {
  stop(sprintf("Label count (%s) does not match count matrix cells (%s)", length(labels), ncol(counts)))
}

barcodes <- colnames(counts)
label_lower <- tolower(trimws(labels))
ground_truth_binary <- rep(NA_integer_, length(label_lower))
ground_truth_binary[label_lower == "doublet"] <- 1L
ground_truth_binary[label_lower == "singlet"] <- 0L
benchmark_keep <- !is.na(ground_truth_binary)
if (!all(benchmark_keep)) {
  log_msg("Non singlet/doublet labels excluded from benchmark:", paste(sort(unique(labels[!benchmark_keep])), collapse = ", "))
}

metadata <- data.frame(
  barcode = barcodes,
  ground_truth = labels,
  ground_truth_binary = ground_truth_binary,
  benchmark_keep = benchmark_keep,
  stringsAsFactors = FALSE
)
metadata <- metadata[metadata$benchmark_keep, , drop = FALSE]
counts <- counts[, metadata$barcode, drop = FALSE]

stopifnot(identical(colnames(counts), metadata$barcode))

saveRDS(counts, file.path(root_dir, "data", "processed", "pbmc_ch_counts.rds"))
write_tsv(metadata, file.path(root_dir, "data", "processed", "pbmc_ch_metadata.tsv"))
Matrix::writeMM(counts, file.path(root_dir, "data", "processed", "pbmc_ch_counts.mtx"))
write_tsv(data.frame(gene = rownames(counts)), file.path(root_dir, "data", "processed", "pbmc_ch_genes.tsv"))
write_tsv(data.frame(barcode = colnames(counts)), file.path(root_dir, "data", "processed", "pbmc_ch_barcodes.tsv"))

summary_df <- data.frame(
  field = c(
    "input_rds", "count_list_index", "label_list_index", "count_orientation",
    "n_genes", "n_cells", "n_singlets", "n_doublets", "true_doublet_rate",
    "benchmark_labels"
  ),
  value = c(
    sub(paste0("^", root_dir, "/?"), "", rds_path), count_hit$index, labels_hit$index, orientation,
    nrow(counts), ncol(counts), sum(metadata$ground_truth_binary == 0), sum(metadata$ground_truth_binary == 1),
    sprintf("%.6f", mean(metadata$ground_truth_binary == 1)), "singlet,doublet"
  ),
  stringsAsFactors = FALSE
)
write_tsv(summary_df, file.path(root_dir, "data", "metadata", "pbmc_ch_prepared_summary.tsv"))

inspection_txt <- file.path(root_dir, "data", "metadata", "pbmc_ch_inspection.txt")
writeLines(c(
  "pbmc-ch.rds inspection summary",
  sprintf("input_rds: %s", sub(paste0("^", root_dir, "/?"), "", rds_path)),
  sprintf("object_class: %s", paste(class(obj), collapse = ",")),
  sprintf("count_matrix: list element %s, %s x %s, genes x cells", count_hit$index, nrow(counts), ncol(counts)),
  sprintf("ground_truth_labels: list element %s", labels_hit$index),
  sprintf("label_counts: %s", paste(names(table(labels)), as.integer(table(labels)), sep = "=", collapse = "; "))
), inspection_txt)
label_summary <- as.data.frame(table(metadata$ground_truth), stringsAsFactors = FALSE)
colnames(label_summary) <- c("ground_truth", "n_cells")
write_tsv(label_summary, file.path(root_dir, "data", "metadata", "pbmc_ch_label_summary.tsv"))

log_msg("Finished pbmc-ch preparation")
