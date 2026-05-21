#!/usr/bin/env Rscript

args <- commandArgs(FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(script_arg) > 0) sub("^--file=", "", script_arg[[1]]) else "scripts/10_hm6k_prepare_qc_scdblfinder_doubletfinder.R"
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
if (basename(root_dir) == "Code_and_documentation") {
  root_dir <- normalizePath(file.path(root_dir, ".."), mustWork = TRUE)
}
invisible(lapply(file.path(root_dir, c("data/processed", "data/metadata", "results/benchmark", "results/doublet_detection", "logs")), dir.create, recursive = TRUE, showWarnings = FALSE))

log_file <- file.path(root_dir, "logs", "10_hm6k_prepare_qc_scdblfinder_doubletfinder.log")
log_con <- file(log_file, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")
on.exit({ sink(type = "message"); sink(); close(log_con) }, add = TRUE)

log_msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "-", ..., "\n")
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
})
set.seed(7)
options(future.globals.maxSize = 8 * 1024^3)

raw_path <- file.path(root_dir, "data/raw/real_datasets/hm-6k.rds")
if (!file.exists(raw_path)) {
  zip_path <- file.path(root_dir, "data/raw/real_datasets.zip")
  if (file.exists(zip_path)) {
    log_msg("hm-6k.rds missing; trying to extract from real_datasets.zip")
    unzip(zip_path, files = "real_datasets/hm-6k.rds", exdir = file.path(root_dir, "data/raw"))
  }
}
if (!file.exists(raw_path)) stop("hm-6k.rds was not found under data/raw/real_datasets")

log_msg("Reading hm-6k:", raw_path)
obj <- readRDS(raw_path)
counts <- obj[[1]]
labels <- as.character(obj[[2]])
if (!inherits(counts, "dgCMatrix")) counts <- as(counts, "dgCMatrix")
if (length(labels) == nrow(counts) && length(labels) != ncol(counts)) counts <- Matrix::t(counts)
if (length(labels) != ncol(counts)) stop("Labels do not match count matrix cells")
if (is.null(rownames(counts))) rownames(counts) <- paste0("gene_", seq_len(nrow(counts)))
if (is.null(colnames(counts))) colnames(counts) <- paste0("cell_", seq_len(ncol(counts)))

label_lower <- tolower(trimws(labels))
metadata <- data.frame(
  barcode = colnames(counts),
  ground_truth = labels,
  ground_truth_binary = ifelse(label_lower == "doublet", 1L, ifelse(label_lower == "singlet", 0L, NA_integer_)),
  benchmark_keep = label_lower %in% c("doublet", "singlet"),
  stringsAsFactors = FALSE
)
metadata <- metadata[metadata$benchmark_keep, , drop = FALSE]
counts <- counts[, metadata$barcode, drop = FALSE]
stopifnot(identical(colnames(counts), metadata$barcode))

saveRDS(counts, file.path(root_dir, "data/processed/hm6k_counts.rds"))
write_tsv(metadata, file.path(root_dir, "data/processed/hm6k_metadata.tsv"))
Matrix::writeMM(counts, file.path(root_dir, "data/processed/hm6k_counts.mtx"))
write_tsv(data.frame(gene = rownames(counts)), file.path(root_dir, "data/processed/hm6k_genes.tsv"))
write_tsv(data.frame(barcode = colnames(counts)), file.path(root_dir, "data/processed/hm6k_barcodes.tsv"))
write_tsv(data.frame(
  field = c("input_rds", "n_genes", "n_cells", "n_singlets", "n_doublets", "true_doublet_rate"),
  value = c("data/raw/real_datasets/hm-6k.rds", nrow(counts), ncol(counts), sum(metadata$ground_truth_binary == 0),
            sum(metadata$ground_truth_binary == 1), sprintf("%.6f", mean(metadata$ground_truth_binary == 1)))
), file.path(root_dir, "data/metadata/hm6k_prepared_summary.tsv"))

log_msg("Running Seurat QC")
rownames(metadata) <- metadata$barcode
seu <- CreateSeuratObject(counts = counts, meta.data = metadata)
mt_genes <- grep("^MT-|^mt-|^mt\\.", rownames(seu), value = TRUE)
if (length(mt_genes) == 0) {
  warning("No mitochondrial genes were recognized for hm-6k; percent.mt set to 0")
  seu$percent.mt <- 0
} else {
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, features = mt_genes)
}
pre_n <- ncol(seu)
pre_d <- sum(seu$ground_truth_binary == 1)
seu <- subset(seu, subset = nFeature_RNA > 200 & percent.mt < 20)
post_n <- ncol(seu)
post_d <- sum(seu$ground_truth_binary == 1)
seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(seu, verbose = FALSE)
seu <- ScaleData(seu, verbose = FALSE)
seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
seu <- FindNeighbors(seu, dims = 1:30, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.5, verbose = FALSE)
seu <- RunUMAP(seu, dims = 1:30, verbose = FALSE)
saveRDS(seu, file.path(root_dir, "data/processed/hm6k_seurat_qc.rds"))
write_tsv(data.frame(metric = c("pre_filter_cells", "post_filter_cells", "pre_filter_doublets", "post_filter_doublets",
                                "pre_filter_doublet_rate", "post_filter_doublet_rate", "mt_genes_detected"),
                     value = c(pre_n, post_n, pre_d, post_d, sprintf("%.6f", pre_d / pre_n),
                               sprintf("%.6f", post_d / post_n), length(mt_genes))),
          file.path(root_dir, "results/benchmark/hm6k_qc_summary.tsv"))

log_msg("Running scDblFinder")
suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(scDblFinder)
})
sce <- SingleCellExperiment(assays = list(counts = counts), colData = metadata)
sce <- scDblFinder(sce)
sc_out <- data.frame(
  barcode = colnames(sce),
  scDblFinder.score = SingleCellExperiment::colData(sce)$scDblFinder.score,
  scDblFinder.class = SingleCellExperiment::colData(sce)$scDblFinder.class,
  scDblFinder.pred_binary = ifelse(SingleCellExperiment::colData(sce)$scDblFinder.class == "doublet", 1L, 0L),
  stringsAsFactors = FALSE
)
write_tsv(sc_out, file.path(root_dir, "results/doublet_detection/hm6k_scdblfinder_predictions.tsv"))

log_msg("Running DoubletFinder")
suppressPackageStartupMessages(library(DoubletFinder))
qc_rate <- mean(seu$ground_truth_binary == 1)
n_exp <- round(qc_rate * ncol(seu))
pk <- 0.09
pk_status <- "default"
tryCatch({
  sweep_res <- paramSweep(seu, PCs = 1:30, sct = FALSE)
  sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
  bcmvn <- find.pK(sweep_stats)
  bcmvn$pK_numeric <- as.numeric(as.character(bcmvn$pK))
  write_tsv(bcmvn[order(bcmvn$BCmetric, decreasing = TRUE), c("pK", "pK_numeric", "BCmetric")],
            file.path(root_dir, "results/benchmark/hm6k_doubletfinder_findpk.tsv"))
  pk_candidate <- bcmvn$pK_numeric[which.max(bcmvn$BCmetric)]
  if (length(pk_candidate) == 1 && is.finite(pk_candidate)) {
    pk <- pk_candidate
    pk_status <- "paramSweep"
  }
}, error = function(e) {
  log_msg("DoubletFinder paramSweep failed; using default pK", pk, "reason:", conditionMessage(e))
})
seu_df <- doubletFinder(seu, PCs = 1:30, pN = 0.25, pK = pk, nExp = n_exp, reuse.pANN = NULL, sct = FALSE)
meta <- seu_df@meta.data
pann_col <- tail(grep("^pANN", colnames(meta), value = TRUE), 1)
class_col <- tail(grep("^DF.classifications|^DF.classification", colnames(meta), value = TRUE), 1)
df_out <- data.frame(
  barcode = rownames(meta),
  pANN_score = meta[[pann_col]],
  DF.classification = meta[[class_col]],
  DF.pred_binary = ifelse(meta[[class_col]] == "Doublet", 1L, 0L),
  stringsAsFactors = FALSE
)
write_tsv(df_out, file.path(root_dir, "results/doublet_detection/hm6k_doubletfinder_predictions.tsv"))
write_tsv(data.frame(method = "DoubletFinder", pK = pk, pK_status = pk_status, nExp = n_exp,
                     predicted_doublet_rate = mean(df_out$DF.pred_binary)),
          file.path(root_dir, "results/doublet_detection/hm6k_doubletfinder_summary.tsv"))
log_msg("Finished hm-6k R steps")
