#!/usr/bin/env Rscript

args <- commandArgs(FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(script_arg) > 0) sub("^--file=", "", script_arg[[1]]) else "scripts/11_generate_final_figures.R"
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
if (basename(root_dir) == "Code_and_documentation") {
  root_dir <- normalizePath(file.path(root_dir, ".."), mustWork = TRUE)
}
out_dir <- file.path(root_dir, "results", "final_figures")
downstream_dir <- file.path(root_dir, "results", "downstream_extended")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(downstream_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(patchwork)
})

write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
rel <- function(path) sub(paste0("^", root_dir, "/?"), "", normalizePath(path, mustWork = FALSE))

method_levels <- c("Scrublet", "scDblFinder", "DoubletFinder")
dataset_levels <- c("pbmc-ch", "hm-6k")
dataset_cols <- c("pbmc-ch" = "#4C78A8", "hm-6k" = "#F58518")
truth_cols <- c("singlet" = "#8A8F98", "doublet" = "#D64F4F")
pred_cols <- c("predicted_singlet" = "#8A8F98", "predicted_doublet" = "#D64F4F")
cluster_fill <- "#4C78A8"
fmt_num <- function(x) sprintf("%.2f", x)

theme_final <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0, size = base_size + 1),
      axis.text.x = element_text(angle = 35, hjust = 1),
      legend.position = "right",
      strip.background = element_rect(fill = "grey95", color = "grey75")
    )
}

save_both <- function(plot, filename, width, height) {
  pdf_path <- file.path(out_dir, paste0(filename, ".pdf"))
  png_path <- file.path(out_dir, paste0(filename, ".png"))
  ggsave(pdf_path, plot, width = width, height = height, device = cairo_pdf)
  ggsave(png_path, plot, width = width, height = height, dpi = 300)
  c(pdf = pdf_path, png = png_path)
}

panel_bar <- function(df, metric, title, ylab = "Metric value", show_legend = TRUE) {
  df$label_value <- fmt_num(df[[metric]])
  df$label_y <- pmin(df[[metric]] + 0.055, 1.075)
  p <- ggplot(df, aes(x = method, y = .data[[metric]], fill = dataset)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.62, color = "grey25", linewidth = 0.15) +
    geom_label(aes(y = label_y, label = label_value, group = dataset),
               position = position_dodge(width = 0.72), size = 3.1,
               label.size = 0.15, label.padding = unit(0.10, "lines"),
               fill = "white", color = "black") +
    scale_fill_manual(values = dataset_cols, breaks = dataset_levels) +
    scale_y_continuous(limits = c(0, 1.12), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(ylim = c(0, 1.12), clip = "off") +
    labs(x = NULL, y = ylab, title = title, fill = "Dataset") +
    theme_final()
  if (!show_legend) p <- p + theme(legend.position = "none")
  p
}

table_figure <- function(df) {
  table_df <- df[, c("dataset", "method", "AUPRC", "AUROC", "Precision", "Recall", "F1", "Specificity", "Predicted_doublet_rate", "True_doublet_rate")]
  table_df$dataset <- as.character(table_df$dataset)
  table_df$method <- as.character(table_df$method)
  table_df <- table_df[order(factor(table_df$dataset, levels = dataset_levels), factor(table_df$method, levels = method_levels)), ]
  display <- data.frame(
    Dataset = table_df$dataset,
    Method = table_df$method,
    AUPRC = sprintf("%.3f", table_df$AUPRC),
    AUROC = sprintf("%.3f", table_df$AUROC),
    Precision = sprintf("%.3f", table_df$Precision),
    Recall = sprintf("%.3f", table_df$Recall),
    F1 = sprintf("%.3f", table_df$F1),
    Specificity = sprintf("%.3f", table_df$Specificity),
    `Pred rate` = sprintf("%.3f", table_df$Predicted_doublet_rate),
    `True rate` = sprintf("%.3f", table_df$True_doublet_rate),
    check.names = FALSE
  )
  n_rows <- nrow(display)
  n_cols <- 10
  display$row_id <- seq_len(n_rows)
  display$y <- n_rows - display$row_id + 1
  long <- reshape(display, varying = colnames(display)[1:10], v.names = "value",
                  timevar = "column", times = colnames(display)[1:10],
                  idvar = "row_id", direction = "long")
  long$column <- factor(long$column, levels = colnames(display)[1:10])
  long$x <- as.numeric(long$column)
  long$y <- display$y[match(long$row_id, display$row_id)]
  long$dataset <- display$Dataset[match(long$row_id, display$row_id)]
  long$is_metric <- long$column %in% c("AUPRC", "AUROC", "Precision", "Recall", "F1", "Specificity", "Pred rate", "True rate")
  long$numeric_value <- suppressWarnings(as.numeric(long$value))
  best_columns <- c("AUPRC", "AUROC", "Precision", "Recall", "F1", "Specificity")
  long$is_best <- FALSE
  for (dataset_name in dataset_levels) {
    for (col in best_columns) {
      idx <- long$dataset == dataset_name & long$column == col
      long$is_best[idx] <- long$numeric_value[idx] == max(long$numeric_value[idx], na.rm = TRUE)
    }
  }
  label_df <- subset(long, !is_metric)
  label_df$label_fill <- ifelse(
    label_df$column == "Dataset" & label_df$dataset == "pbmc-ch", "#DCEBFA",
    ifelse(label_df$column == "Dataset" & label_df$dataset == "hm-6k", "#FCE2C4", "#F4F6F8")
  )
  header <- data.frame(
    x = seq_len(n_cols),
    y = n_rows + 1,
    column = factor(colnames(display)[1:10], levels = colnames(display)[1:10]),
    value = colnames(display)[1:10],
    stringsAsFactors = FALSE
  )
  metric_df <- subset(long, is_metric)
  metric_df$metric_fill <- ifelse(metric_df$is_best, "#E8F4EF", "grey98")
  divider_y <- n_rows - sum(display$Dataset == dataset_levels[1]) + 0.5
  ggplot() +
    geom_tile(data = label_df, aes(x = x, y = y), fill = label_df$label_fill, color = "white", linewidth = 0.7, width = 1, height = 1) +
    geom_tile(data = metric_df, aes(x = x, y = y), fill = metric_df$metric_fill, color = "white", linewidth = 0.7, width = 1, height = 1) +
    geom_tile(data = header, aes(x = x, y = y), fill = "#243B53", color = "white", linewidth = 0.7, width = 1, height = 1) +
    geom_rect(data = subset(metric_df, is_best), aes(xmin = x - 0.5, xmax = x + 0.5, ymin = y - 0.5, ymax = y + 0.5),
              fill = NA, color = "#1B7F79", linewidth = 0.45) +
    geom_hline(yintercept = divider_y, color = "#1F2933", linewidth = 0.75) +
    geom_text(data = long, aes(x = x, y = y, label = value, fontface = ifelse(is_best, "bold", "plain")),
              size = 3.35, color = "#111827") +
    geom_text(data = header, aes(x = x, y = y, label = value), size = 3.45, color = "white", fontface = "bold") +
    scale_x_continuous(breaks = seq_len(n_cols), labels = colnames(display)[1:10], expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.5, n_rows + 1.5), expand = c(0, 0)) +
    labs(title = "Figure 1. Benchmark metrics across pbmc-ch and hm-6k", x = NULL, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      plot.title = element_text(face = "bold", size = 13, hjust = 0),
      legend.position = "none",
      plot.margin = margin(10, 15, 10, 15)
    )
}

manifest <- data.frame(figure = character(), panel = character(), input_file = character(), output_file = character(), notes = character())
add_manifest <- function(figure, panel, inputs, outputs, notes = "") {
  rows <- expand.grid(input_file = inputs, output_file = outputs, stringsAsFactors = FALSE)
  rows <- data.frame(figure = figure, panel = panel, rows, notes = notes, stringsAsFactors = FALSE)
  manifest <<- rbind(manifest, rows)
}

# Main Figure 1
comparison_path <- file.path(root_dir, "results/benchmark/supplementary_pbmc_ch_vs_hm6k_method_comparison.tsv")
comparison <- read.delim(comparison_path, stringsAsFactors = FALSE)
comparison$method <- factor(ifelse(comparison$method == "scrublet", "Scrublet", comparison$method), levels = method_levels)
comparison$dataset <- factor(comparison$dataset, levels = dataset_levels)
fig1 <- table_figure(comparison)
fig1_files <- save_both(fig1, "Figure1_benchmark_metrics", 12, 4.8)
add_manifest("Figure1_benchmark_metrics", "table", rel(comparison_path), rel(fig1_files), "full benchmark table: dataset x method x metrics")

# Main Figure 2 source summaries
seurat_path <- file.path(root_dir, "data/processed/pbmc_ch_seurat_qc.rds")
pred_path <- file.path(root_dir, "results/benchmark/pbmc_ch_all_method_predictions.tsv")
obj <- readRDS(seurat_path)
pred <- read.delim(pred_path, stringsAsFactors = FALSE, check.names = FALSE)
cell_df <- obj@meta.data
cell_df$barcode <- rownames(cell_df)
cell_df <- merge(cell_df, pred[, c("barcode", "scDblFinder_score", "scDblFinder_pred_binary")], by = "barcode", all.x = TRUE, sort = FALSE)
cell_df <- cell_df[match(colnames(obj), cell_df$barcode), ]
cell_df$cluster <- as.character(cell_df$seurat_clusters)
cell_df$scDblFinder_prediction <- ifelse(cell_df$scDblFinder_pred_binary == 1, "predicted_doublet", "predicted_singlet")

# Main Figure 2: doublet UMAPs
fig2_umap <- as.data.frame(Embeddings(obj, "umap"))
colnames(fig2_umap) <- c("UMAP_1", "UMAP_2")
fig2_umap$barcode <- rownames(fig2_umap)
fig2_umap <- merge(fig2_umap, cell_df[, c("barcode", "ground_truth", "ground_truth_binary", "scDblFinder_prediction", "scDblFinder_score", "scDblFinder_pred_binary")], by = "barcode", all.x = TRUE, sort = FALSE)
fig2_umap <- fig2_umap[match(colnames(obj), fig2_umap$barcode), ]
fig2_umap$ground_truth <- factor(fig2_umap$ground_truth, levels = c("singlet", "doublet"))
fig2_umap$scDblFinder_prediction <- factor(fig2_umap$scDblFinder_prediction, levels = c("predicted_singlet", "predicted_doublet"))
fig2_umap$error_category <- ifelse(
  fig2_umap$ground_truth_binary == 1 & fig2_umap$scDblFinder_pred_binary == 1, "TP: correctly predicted doublets",
  ifelse(fig2_umap$ground_truth_binary == 1 & fig2_umap$scDblFinder_pred_binary == 0, "FN: missed true doublets",
         ifelse(fig2_umap$ground_truth_binary == 0 & fig2_umap$scDblFinder_pred_binary == 1, "FP: predicted-only doublets", "Other cells"))
)
fig2_umap$error_category <- factor(fig2_umap$error_category, levels = c("Other cells", "TP: correctly predicted doublets", "FN: missed true doublets", "FP: predicted-only doublets"))

umap_theme <- theme_final() +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(), legend.position = "right")
umap_point <- function(mapping_col, title, cols) {
  ggplot(fig2_umap, aes(x = UMAP_1, y = UMAP_2, color = .data[[mapping_col]])) +
    geom_point(size = 0.16, alpha = 0.78) +
    scale_color_manual(values = cols, drop = FALSE) +
    labs(x = "UMAP 1", y = "UMAP 2", color = NULL, title = title) +
    umap_theme
}
fig2_overlap <- rbind(
  subset(fig2_umap, error_category == "Other cells"),
  subset(fig2_umap, error_category != "Other cells")
)
fig2 <- (
  umap_point("ground_truth", "A. Ground-truth labels", truth_cols) |
    umap_point("scDblFinder_prediction", "B. scDblFinder prediction", pred_cols)
) / (
  ggplot(fig2_umap, aes(x = UMAP_1, y = UMAP_2, color = scDblFinder_score)) +
    geom_point(size = 0.16, alpha = 0.78) +
    scale_color_viridis_c(option = "magma", name = "Score") +
    labs(x = "UMAP 1", y = "UMAP 2", title = "C. scDblFinder score") +
    umap_theme |
    ggplot(fig2_overlap, aes(x = UMAP_1, y = UMAP_2, color = error_category)) +
    geom_point(size = ifelse(fig2_overlap$error_category == "Other cells", 0.12, 0.24),
               alpha = ifelse(fig2_overlap$error_category == "Other cells", 0.35, 0.9)) +
    scale_color_manual(values = c(
      "Other cells" = "#D0D3D8",
      "TP: correctly predicted doublets" = "#1B9E77",
      "FN: missed true doublets" = "#D95F02",
      "FP: predicted-only doublets" = "#7570B3"
    ), drop = FALSE) +
    labs(x = "UMAP 1", y = "UMAP 2", color = NULL, title = "D. Ground truth vs prediction") +
    umap_theme
) +
  plot_annotation(title = "UMAP visualization of experimental and scDblFinder-identified doublets in pbmc-ch") &
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 13))
fig2_files <- save_both(fig2, "Figure2_pbmc_ch_doublet_umap", 10, 8)
for (panel in c("A", "B", "C", "D")) add_manifest("Figure2_pbmc_ch_doublet_umap", panel, c(rel(seurat_path), rel(pred_path)), rel(fig2_files), "same UMAP coordinates with doublet-focused coloring")

# Supplementary Figure 1: dataset overview, QC, and label composition
pbmc_meta_path <- file.path(root_dir, "data/processed/pbmc_ch_metadata.tsv")
pbmc_qc_path <- file.path(root_dir, "results/qc/pbmc_ch_qc_summary.tsv")
hm_meta_path <- file.path(root_dir, "data/processed/hm6k_metadata.tsv")
hm_qc_path <- file.path(root_dir, "results/benchmark/hm6k_qc_summary.tsv")
pbmc_meta <- read.delim(pbmc_meta_path, stringsAsFactors = FALSE)
pbmc_qc <- read.delim(pbmc_qc_path, stringsAsFactors = FALSE)
hm_meta <- read.delim(hm_meta_path, stringsAsFactors = FALSE)
hm_qc <- read.delim(hm_qc_path, stringsAsFactors = FALSE)
qc_value <- function(qc_df, key) {
  hit <- qc_df$value[qc_df$metric == key]
  if (length(hit) == 0) return(NA_real_)
  suppressWarnings(as.numeric(hit[[1]]))
}
label_fill <- c("singlet" = "#A9ADB5", "doublet" = "#DF7777")
overview_df <- data.frame(
  Feature = c("Biological\nsystem", "Ground-truth\nannotation", "Benchmark\nmeaning"),
  `pbmc-ch` = c("human PBMCs\nfrom 8 donors", "CD45 cell\nhashing", "realistic immune-cell\nhashing benchmark"),
  `hm-6k` = c("human HEK293T\n+ mouse NIH3T3\nmixture", "human + mouse\nexpression signal", "species-mixture\nheterotypic benchmark"),
  check.names = FALSE
)
overview_col_labels <- c("Dataset feature", "pbmc-ch", "hm-6k")
overview_long <- reshape(
  data.frame(row_id = seq_len(nrow(overview_df)), overview_df, check.names = FALSE),
  varying = colnames(overview_df),
  v.names = "value",
  timevar = "column",
  times = colnames(overview_df),
  idvar = "row_id",
  direction = "long"
)
overview_long$column <- factor(overview_long$column, levels = colnames(overview_df))
overview_long$x <- as.numeric(overview_long$column)
overview_long$y <- nrow(overview_df) - overview_long$row_id + 1
overview_header <- data.frame(
  x = seq_along(colnames(overview_df)),
  y = nrow(overview_df) + 1,
  value = overview_col_labels
)
overview_panel <- ggplot() +
  geom_tile(data = overview_long, aes(x = x, y = y), fill = "grey98", color = "white", linewidth = 0.7, width = 1, height = 1) +
  geom_tile(data = overview_header, aes(x = x, y = y), fill = "#243B53", color = "white", linewidth = 0.7, width = 1, height = 1) +
  geom_text(data = overview_long, aes(x = x, y = y, label = value), size = 2.8, lineheight = 0.90, color = "#111827") +
  geom_text(data = overview_header, aes(x = x, y = y, label = value), size = 2.95, lineheight = 0.92, fontface = "bold", color = "white") +
  scale_x_continuous(limits = c(0.5, length(colnames(overview_df)) + 0.5), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.5, nrow(overview_df) + 1.5), expand = c(0, 0)) +
  labs(title = "A. Dataset overview", x = NULL, y = NULL) +
  theme_void(base_size = 10) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 11), plot.margin = margin(8, 8, 8, 8))

pbmc_qc_df <- obj@meta.data[, c("nFeature_RNA", "nCount_RNA", "percent.mt")]
pbmc_qc_long <- rbind(
  data.frame(metric = "nFeature_RNA", value = pbmc_qc_df$nFeature_RNA),
  data.frame(metric = "nCount_RNA", value = pbmc_qc_df$nCount_RNA),
  data.frame(metric = "percent.mt", value = pbmc_qc_df$percent.mt)
)
pbmc_qc_long$metric <- factor(pbmc_qc_long$metric, levels = c("nFeature_RNA", "nCount_RNA", "percent.mt"))
threshold_df <- data.frame(
  metric = factor(c("nFeature_RNA", "percent.mt"), levels = levels(pbmc_qc_long$metric)),
  threshold = c(200, 20)
)
qc_panel <- ggplot(pbmc_qc_long, aes(x = value)) +
  geom_histogram(bins = 45, fill = "#6B8FB8", color = "white", linewidth = 0.15) +
  geom_vline(data = threshold_df, aes(xintercept = threshold), linetype = "dashed", color = "#C44E52", linewidth = 0.45) +
  facet_wrap(~metric, scales = "free", nrow = 1) +
  labs(title = "B. pbmc-ch QC distributions", x = "QC metric value", y = "Cells") +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0, size = 11),
    strip.background = element_rect(fill = "grey95", color = "grey75"),
    legend.position = "none"
  )

pbmc_before_counts <- table(factor(pbmc_meta$ground_truth, levels = c("singlet", "doublet")))
pbmc_after_counts <- table(factor(obj@meta.data$ground_truth, levels = c("singlet", "doublet")))
pbmc_comp <- rbind(
  data.frame(dataset = "pbmc-ch", stage = "before QC", label = names(pbmc_before_counts), count = as.integer(pbmc_before_counts)),
  data.frame(dataset = "pbmc-ch", stage = "after QC", label = names(pbmc_after_counts), count = as.integer(pbmc_after_counts))
)
pbmc_comp$stage <- factor(pbmc_comp$stage, levels = c("before QC", "after QC"))
pbmc_totals <- aggregate(count ~ stage, data = pbmc_comp, sum)
pbmc_comp$total <- pbmc_totals$count[match(pbmc_comp$stage, pbmc_totals$stage)]
pbmc_comp$proportion <- pbmc_comp$count / pbmc_comp$total
pbmc_rates <- aggregate(count ~ stage, data = subset(pbmc_comp, label == "doublet"), sum)
pbmc_rates$total <- pbmc_totals$count[match(pbmc_rates$stage, pbmc_totals$stage)]
pbmc_rates$rate <- pbmc_rates$count / pbmc_rates$total
pbmc_rates$label <- sprintf("doublet %.2f%%", 100 * pbmc_rates$rate)
pbmc_rates$y <- 1.05
composition_panel <- function(comp_df, rate_df, title) {
  ggplot(comp_df, aes(x = stage, y = proportion, fill = label)) +
    geom_col(width = 0.62, color = "grey30", linewidth = 0.2) +
    geom_text(aes(label = count), position = position_stack(vjust = 0.5), size = 3.0, color = "black") +
    geom_text(data = rate_df, aes(x = stage, y = y, label = label), inherit.aes = FALSE, size = 3.0, color = "#111827") +
    scale_fill_manual(values = label_fill, breaks = c("singlet", "doublet")) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1.13), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(ylim = c(0, 1.13), clip = "off") +
    labs(title = title, x = NULL, y = "Cell proportion", fill = NULL) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0, size = 11),
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      legend.position = "bottom"
    )
}
pbmc_comp_panel <- composition_panel(pbmc_comp, pbmc_rates, "C. pbmc-ch label composition")

hm_before_counts <- table(factor(hm_meta$ground_truth, levels = c("singlet", "doublet")))
hm_after_counts <- hm_before_counts
hm_comp <- rbind(
  data.frame(stage = "before QC", label = names(hm_before_counts), count = as.integer(hm_before_counts)),
  data.frame(stage = "after QC", label = names(hm_after_counts), count = as.integer(hm_after_counts))
)
hm_comp$stage <- factor(hm_comp$stage, levels = c("before QC", "after QC"))
hm_totals <- aggregate(count ~ stage, data = hm_comp, sum)
hm_comp$total <- hm_totals$count[match(hm_comp$stage, hm_totals$stage)]
hm_comp$proportion <- hm_comp$count / hm_comp$total
hm_rate <- aggregate(count ~ stage, data = subset(hm_comp, label == "doublet"), sum)
hm_rate$total <- hm_totals$count[match(hm_rate$stage, hm_totals$stage)]
hm_rate$rate <- hm_rate$count / hm_rate$total
hm_rate$label <- sprintf("doublet %.2f%%", 100 * hm_rate$rate)
hm_rate$y <- 1.05
hm_comp_panel <- composition_panel(hm_comp, hm_rate, "D. hm-6k label composition") +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

sup1 <- (
  overview_panel |
    qc_panel
) / (
  pbmc_comp_panel |
    hm_comp_panel
) +
  plot_annotation(title = "Dataset overview, quality control and label composition") &
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 13))
sup1_files <- save_both(sup1, "Supplementary_Figure1_QC_labels", 12, 8)
add_manifest("Supplementary_Figure1_QC_labels", "A", c(rel(pbmc_meta_path), rel(hm_meta_path)), rel(sup1_files), "dataset overview table")
add_manifest("Supplementary_Figure1_QC_labels", "B", c(rel(seurat_path), rel(pbmc_qc_path)), rel(sup1_files), "pbmc-ch QC metric histograms; dashed lines mark nFeature_RNA > 200 and percent.mt < 20")
add_manifest("Supplementary_Figure1_QC_labels", "C", c(rel(pbmc_meta_path), rel(seurat_path), rel(pbmc_qc_path)), rel(sup1_files), "pbmc-ch singlet/doublet composition before and after QC")
add_manifest("Supplementary_Figure1_QC_labels", "D", c(rel(hm_meta_path), rel(hm_qc_path)), rel(sup1_files), "hm-6k singlet/doublet composition before and after QC; no cells removed by QC")

# Supplementary Figure 2: score diagnostics
diag_df <- pred
if (!"ground_truth" %in% colnames(diag_df)) {
  stop("Supplementary Figure 2 requires a ground_truth column in ", pred_path)
}
if (!all(c("singlet", "doublet") %in% unique(diag_df$ground_truth))) {
  stop("ground_truth must contain singlet and doublet labels in ", pred_path)
}
diag_df$ground_truth <- factor(diag_df$ground_truth, levels = c("singlet", "doublet"))
find_score_col <- function(df, candidates, method_name) {
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit) > 0) return(hit[[1]])
  lower_names <- tolower(colnames(df))
  lower_candidates <- tolower(candidates)
  hit_idx <- match(lower_candidates, lower_names, nomatch = 0)
  hit_idx <- hit_idx[hit_idx > 0]
  if (length(hit_idx) > 0) return(colnames(df)[hit_idx[[1]]])
  stop("Could not identify score column for ", method_name, ". Checked: ", paste(candidates, collapse = ", "))
}
scrublet_score_col <- find_score_col(diag_df, c("scrublet_score", "Scrublet_score", "scrublet.doublet_score"), "Scrublet")
scdbl_score_col <- find_score_col(diag_df, c("scDblFinder_score", "scDblFinder.score", "scdblfinder_score"), "scDblFinder")
df_score_col <- find_score_col(
  diag_df,
  c("DoubletFinder_score", "doubletfinder_score", "pANN_score", "pANN", "DF.score", "DF_score", "doubletfinder.pANN"),
  "DoubletFinder"
)
score_violin <- function(score_col, title, ylab) {
  plot_df <- diag_df[is.finite(diag_df[[score_col]]), ]
  set.seed(7)
  point_df <- plot_df[sample(seq_len(nrow(plot_df)), size = min(3000, nrow(plot_df))), ]
  ggplot(plot_df, aes(x = ground_truth, y = .data[[score_col]], fill = ground_truth)) +
    geom_violin(width = 0.78, alpha = 0.72, color = "grey35", linewidth = 0.25, trim = TRUE, scale = "width") +
    geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white", color = "grey20", linewidth = 0.32) +
    geom_jitter(
      data = point_df,
      aes(x = ground_truth, y = .data[[score_col]], color = ground_truth),
      width = 0.12, height = 0, size = 0.22, alpha = 0.22, inherit.aes = FALSE, show.legend = FALSE
    ) +
    scale_fill_manual(values = truth_cols, breaks = c("singlet", "doublet")) +
    scale_color_manual(values = truth_cols, breaks = c("singlet", "doublet")) +
    labs(x = "Experimental label", y = ylab, fill = NULL, title = title) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0, size = 11),
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      legend.position = "bottom"
    )
}
pk_path <- file.path(root_dir, "results/benchmark/doubletfinder_pk_sensitivity.tsv")
pk_df <- read.delim(pk_path, stringsAsFactors = FALSE, check.names = FALSE)
find_pk_col <- function(df, candidates, label) {
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit) > 0) return(hit[[1]])
  lower_names <- tolower(colnames(df))
  lower_candidates <- tolower(candidates)
  hit_idx <- match(lower_candidates, lower_names, nomatch = 0)
  hit_idx <- hit_idx[hit_idx > 0]
  if (length(hit_idx) > 0) return(colnames(df)[hit_idx[[1]]])
  stop("Could not identify ", label, " column in ", pk_path)
}
pk_col <- find_pk_col(pk_df, c("pK", "pk", "p.k"), "pK")
f1_col <- find_pk_col(pk_df, c("F1", "f1", "F1_score", "F1.score"), "F1")
auprc_col <- find_pk_col(pk_df, c("AUPRC", "auprc", "average_precision"), "AUPRC")
pk_plot <- data.frame(
  pK = as.numeric(pk_df[[pk_col]]),
  F1 = as.numeric(pk_df[[f1_col]]),
  AUPRC = as.numeric(pk_df[[auprc_col]])
)
pk_plot <- pk_plot[is.finite(pk_plot$pK) & is.finite(pk_plot$F1) & is.finite(pk_plot$AUPRC), ]
if (nrow(pk_plot) == 0) stop("No finite pK/F1/AUPRC values found in ", pk_path)
selected_pk <- if ("BCmetric" %in% colnames(pk_df)) {
  as.numeric(pk_df[[pk_col]][which.max(as.numeric(pk_df$BCmetric))])
} else if (any(abs(pk_plot$pK - 0.23) < 1e-8)) {
  0.23
} else {
  NA_real_
}
best_idx <- which.max(pk_plot$F1)
best_pk <- pk_plot$pK[[best_idx]]
best_f1 <- pk_plot$F1[[best_idx]]
annotation_y <- min(0.98, max(pk_plot$F1, pk_plot$AUPRC, na.rm = TRUE) + 0.12)
pk_long <- rbind(
  data.frame(pK = pk_plot$pK, metric = "AUPRC", value = pk_plot$AUPRC),
  data.frame(pK = pk_plot$pK, metric = "F1", value = pk_plot$F1)
)
sup2 <- (
  score_violin(scrublet_score_col, "A. Scrublet", "Scrublet score") |
    score_violin(scdbl_score_col, "B. scDblFinder", "scDblFinder score")
) / (
  score_violin(df_score_col, "C. DoubletFinder", "DoubletFinder score") |
    ggplot(pk_long, aes(x = pK, y = value, color = metric)) +
    { if (is.finite(selected_pk)) geom_vline(xintercept = selected_pk, linetype = "dashed", linewidth = 0.45, color = "grey35") } +
    geom_vline(xintercept = best_pk, linetype = "dashed", linewidth = 0.45, color = "#3A7D44") +
    geom_line(linewidth = 0.72) +
    geom_point(size = 1.9) +
    geom_point(data = data.frame(pK = best_pk, value = best_f1, metric = "F1"), size = 2.7, color = "#3A7D44", inherit.aes = FALSE, aes(x = pK, y = value)) +
    { if (is.finite(selected_pk)) annotate("label", x = selected_pk, y = annotation_y, label = sprintf("selected pK = %.2f", selected_pk),
                                           size = 3.0, fill = "white", color = "grey20", vjust = 0.5) } +
    annotate("label", x = best_pk, y = min(0.90, best_f1 + 0.18),
             label = sprintf("best tested pK = %.3g\nbest F1 = %.2f", best_pk, best_f1),
             size = 3.0, fill = "white", color = "#24512B", hjust = -0.02, vjust = 0.5) +
    scale_color_manual(values = c("F1" = "#4C78A8", "AUPRC" = "#E45756")) +
    scale_y_continuous(limits = c(0, 1.03), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.02))) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.22))) +
    coord_cartesian(ylim = c(0, 1.03), clip = "off") +
    labs(x = "DoubletFinder pK", y = "Metric value", color = NULL, title = "D. DoubletFinder pK sensitivity") +
    theme_bw(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0, size = 11),
      legend.position = "bottom"
    )
) +
  plot_annotation(title = "Method score distributions and DoubletFinder pK sensitivity in pbmc-ch") +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold", hjust = 0, size = 13)
  )
sup2_files <- save_both(sup2, "Supplementary_Figure2_pbmc_ch_method_diagnostics", 10, 7)
for (panel in c("A", "B", "C")) add_manifest("Supplementary_Figure2_pbmc_ch_method_diagnostics", panel, rel(pred_path), rel(sup2_files), "violin and boxplot score distribution by experimental label")
add_manifest("Supplementary_Figure2_pbmc_ch_method_diagnostics", "D", rel(pk_path), rel(sup2_files), "DoubletFinder pK sensitivity")
sup2_summary <- c(
  "# Supplementary Figure 2 Plot Summary",
  "",
  paste0("- Scrublet score column: `", scrublet_score_col, "`"),
  paste0("- scDblFinder score column: `", scdbl_score_col, "`"),
  paste0("- DoubletFinder score column: `", df_score_col, "`"),
  paste0("- Singlet cells: ", sum(diag_df$ground_truth == "singlet", na.rm = TRUE)),
  paste0("- Doublet cells: ", sum(diag_df$ground_truth == "doublet", na.rm = TRUE)),
  paste0("- Selected pK: ", ifelse(is.finite(selected_pk), sprintf("%.3g", selected_pk), "NA")),
  paste0("- Best tested pK by F1: ", sprintf("%.3g", best_pk)),
  paste0("- Best F1 value: ", sprintf("%.3f", best_f1)),
  paste0("- Output PDF: `", rel(sup2_files[["pdf"]]), "`"),
  paste0("- Output PNG: `", rel(sup2_files[["png"]]), "`")
)
writeLines(sup2_summary, file.path(out_dir, "Supplementary_Figure2_plot_summary.md"))

# Supplementary Figure 3: hm-6k DoubletFinder UMAPs
hm_seurat_path <- file.path(root_dir, "data/processed/hm6k_seurat_qc.rds")
hm_df_path <- file.path(root_dir, "results/doublet_detection/hm6k_doubletfinder_predictions.tsv")
hm_obj <- readRDS(hm_seurat_path)
hm_pred <- read.delim(hm_df_path, stringsAsFactors = FALSE, check.names = FALSE)
hm_cell_df <- hm_obj@meta.data
hm_cell_df$barcode <- rownames(hm_cell_df)
hm_cell_df <- merge(hm_cell_df, hm_pred[, c("barcode", "pANN_score", "DF.pred_binary")], by = "barcode", all.x = TRUE, sort = FALSE)
hm_cell_df <- hm_cell_df[match(colnames(hm_obj), hm_cell_df$barcode), ]
hm_cell_df$DoubletFinder_prediction <- ifelse(hm_cell_df$DF.pred_binary == 1, "predicted_doublet", "predicted_singlet")

hm_umap <- as.data.frame(Embeddings(hm_obj, "umap"))
colnames(hm_umap) <- c("UMAP_1", "UMAP_2")
hm_umap$barcode <- rownames(hm_umap)
hm_umap <- merge(
  hm_umap,
  hm_cell_df[, c("barcode", "ground_truth", "ground_truth_binary", "DoubletFinder_prediction", "pANN_score", "DF.pred_binary")],
  by = "barcode", all.x = TRUE, sort = FALSE
)
hm_umap <- hm_umap[match(colnames(hm_obj), hm_umap$barcode), ]
hm_umap$ground_truth <- factor(hm_umap$ground_truth, levels = c("singlet", "doublet"))
hm_umap$DoubletFinder_prediction <- factor(hm_umap$DoubletFinder_prediction, levels = c("predicted_singlet", "predicted_doublet"))
hm_umap$error_category <- ifelse(
  hm_umap$ground_truth_binary == 1 & hm_umap$DF.pred_binary == 1, "TP: correctly predicted doublets",
  ifelse(hm_umap$ground_truth_binary == 1 & hm_umap$DF.pred_binary == 0, "FN: missed true doublets",
         ifelse(hm_umap$ground_truth_binary == 0 & hm_umap$DF.pred_binary == 1, "FP: predicted-only doublets", "Other cells"))
)
hm_umap$error_category <- factor(hm_umap$error_category, levels = c("Other cells", "TP: correctly predicted doublets", "FN: missed true doublets", "FP: predicted-only doublets"))

hm_umap_point <- function(mapping_col, title, cols) {
  ggplot(hm_umap, aes(x = UMAP_1, y = UMAP_2, color = .data[[mapping_col]])) +
    geom_point(size = 0.16, alpha = 0.78) +
    scale_color_manual(values = cols, drop = FALSE) +
    labs(x = "UMAP 1", y = "UMAP 2", color = NULL, title = title) +
    umap_theme
}
hm_overlap <- rbind(
  subset(hm_umap, error_category == "Other cells"),
  subset(hm_umap, error_category != "Other cells")
)
sup3 <- (
  hm_umap_point("ground_truth", "A. Ground-truth labels", truth_cols) |
    hm_umap_point("DoubletFinder_prediction", "B. DoubletFinder prediction", pred_cols)
) / (
  ggplot(hm_umap, aes(x = UMAP_1, y = UMAP_2, color = pANN_score)) +
    geom_point(size = 0.16, alpha = 0.78) +
    scale_color_viridis_c(option = "magma", name = "Score") +
    labs(x = "UMAP 1", y = "UMAP 2", title = "C. DoubletFinder score") +
    umap_theme |
    ggplot(hm_overlap, aes(x = UMAP_1, y = UMAP_2, color = error_category)) +
    geom_point(size = ifelse(hm_overlap$error_category == "Other cells", 0.12, 0.24),
               alpha = ifelse(hm_overlap$error_category == "Other cells", 0.35, 0.9)) +
    scale_color_manual(values = c(
      "Other cells" = "#D0D3D8",
      "TP: correctly predicted doublets" = "#1B9E77",
      "FN: missed true doublets" = "#D95F02",
      "FP: predicted-only doublets" = "#7570B3"
    ), drop = FALSE) +
    labs(x = "UMAP 1", y = "UMAP 2", color = NULL, title = "D. Ground truth vs prediction") +
    umap_theme
) +
  plot_annotation(title = "UMAP visualization of experimental and DoubletFinder-identified doublets in hm-6k") &
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 13))
sup3_files <- save_both(sup3, "Supplementary_Figure3_hm6k_doublet_umap", 10, 8)
for (panel in c("A", "B", "C", "D")) add_manifest("Supplementary_Figure3_hm6k_doublet_umap", panel, c(rel(hm_seurat_path), rel(hm_df_path)), rel(sup3_files), "same hm-6k UMAP coordinates with DoubletFinder-focused coloring")

legend_md <- c(
  "# Figure Legends Draft",
  "",
  "## Figure 1. Benchmarking performance across pbmc-ch and hm-6k.",
  "Full benchmark table comparing doublet detection performance across pbmc-ch and hm-6k. Rows show dataset-method combinations; columns show AUPRC, AUROC, threshold-based precision, recall, F1, specificity, predicted doublet rate, and true doublet rate.",
  "",
  "## Figure 2. UMAP visualization of experimental and scDblFinder-identified doublets in pbmc-ch.",
  "UMAP panels use the same coordinates from the pbmc-ch QC-retained Seurat object. Cells are colored by ground-truth singlet/doublet labels (A), scDblFinder predicted singlet/doublet labels (B), scDblFinder score (C), and overlap/error categories between ground truth and scDblFinder prediction (D).",
  "",
  "## Supplementary Figure 1. Dataset overview, quality control and label composition.",
  "(A) Overview of the two labelled benchmark datasets used in this project. (B) Quality-control metric distributions for pbmc-ch. (C) Singlet and doublet label composition in pbmc-ch before and after quality control. (D) Singlet and doublet label composition in hm-6k.",
  "",
  "## Supplementary Figure 2. Method score distributions and DoubletFinder pK sensitivity in pbmc-ch.",
  "(A-C) Doublet score distributions for Scrublet, scDblFinder and DoubletFinder, grouped by experimental singlet/doublet labels. Scores are shown on each method's native scale and are not directly comparable across methods. (D) AUPRC and F1 values for DoubletFinder across tested pK values.",
  "",
  "## Supplementary Figure 3. UMAP visualization of experimental and DoubletFinder-identified doublets in hm-6k.",
  "UMAP panels use the same coordinates from the hm-6k QC-retained Seurat object. Cells are colored by ground-truth singlet/doublet labels (A), DoubletFinder predicted singlet/doublet labels (B), DoubletFinder pANN score (C), and overlap/error categories between ground truth and DoubletFinder prediction (D)."
)
writeLines(legend_md, file.path(out_dir, "figure_legends_draft.md"))
write_tsv(manifest, file.path(out_dir, "figure_file_manifest.tsv"))

cat("Generated final figures in", out_dir, "\n")
