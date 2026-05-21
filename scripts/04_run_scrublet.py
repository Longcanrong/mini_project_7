#!/usr/bin/env python3

from pathlib import Path
import os
import sys
import logging

ROOT = Path(__file__).resolve().parents[1]
if ROOT.name == "Code_and_documentation":
    ROOT = ROOT.parent
for d in ["results/doublet_detection", "logs"]:
    (ROOT / d).mkdir(parents=True, exist_ok=True)

log_path = ROOT / "logs" / "04_run_scrublet.log"
logging.basicConfig(
    filename=log_path,
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
)
console = logging.StreamHandler(sys.stdout)
console.setFormatter(logging.Formatter("%(asctime)s - %(levelname)s - %(message)s"))
logging.getLogger().addHandler(console)

os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "logs" / "matplotlib"))
(ROOT / "logs" / "matplotlib").mkdir(parents=True, exist_ok=True)

import numpy as np
import pandas as pd
import scipy.io
import scrublet as scr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

logging.info("Starting Scrublet")
counts = scipy.io.mmread(ROOT / "data/processed/pbmc_ch_counts.mtx").tocsc()
barcodes = pd.read_csv(ROOT / "data/processed/pbmc_ch_barcodes.tsv", sep="\t")["barcode"].astype(str).to_numpy()
metadata = pd.read_csv(ROOT / "data/processed/pbmc_ch_metadata.tsv", sep="\t")
counts_cells_by_genes = counts.T.tocsr()

if counts_cells_by_genes.shape[0] != len(barcodes):
    raise ValueError(f"Cell count mismatch: matrix has {counts_cells_by_genes.shape[0]} cells, barcodes has {len(barcodes)}")

true_rate = float((metadata["ground_truth_binary"] == 1).mean())
expected_rate = true_rate if 0 < true_rate < 0.5 else 0.06
logging.info("Using expected_doublet_rate %.6f", expected_rate)

scrub = scr.Scrublet(counts_cells_by_genes, expected_doublet_rate=expected_rate, random_state=7)
scores, preds = scrub.scrub_doublets()

out = pd.DataFrame({
    "barcode": barcodes,
    "scrublet_score": scores,
    "scrublet_pred": np.where(preds, "doublet", "singlet"),
    "scrublet_pred_binary": preds.astype(int),
})
out.to_csv(ROOT / "results/doublet_detection/pbmc_ch_scrublet_predictions.tsv", sep="\t", index=False)

plt.figure(figsize=(6, 4))
plt.hist(scores, bins=60, color="#4C78A8", edgecolor="white")
plt.xlabel("Scrublet score")
plt.ylabel("Cells")
plt.title("pbmc-ch Scrublet scores")
plt.tight_layout()
plt.savefig(ROOT / "results/doublet_detection/pbmc_ch_scrublet_score_histogram.pdf")
plt.close()

summary = pd.DataFrame({
    "method": ["scrublet"],
    "status": ["success"],
    "predicted_doublet_rate": [float(preds.mean())],
    "threshold": [getattr(scrub, "threshold_", np.nan)],
    "n_cells": [len(barcodes)],
})
summary.to_csv(ROOT / "results/doublet_detection/pbmc_ch_scrublet_summary.tsv", sep="\t", index=False)
logging.info("Finished Scrublet; predicted doublet rate %.6f", float(preds.mean()))
