#!/usr/bin/env python3

from pathlib import Path
import logging
import os
import sys

ROOT = Path(__file__).resolve().parents[1]
if ROOT.name == "Code_and_documentation":
    ROOT = ROOT.parent
(ROOT / "results/doublet_detection").mkdir(parents=True, exist_ok=True)
(ROOT / "logs/matplotlib").mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "logs/matplotlib"))

logging.basicConfig(filename=ROOT / "logs/10_hm6k_run_scrublet.log", level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
console = logging.StreamHandler(sys.stdout)
console.setFormatter(logging.Formatter("%(asctime)s - %(levelname)s - %(message)s"))
logging.getLogger().addHandler(console)

import numpy as np
import pandas as pd
import scipy.io
import scrublet as scr

logging.info("Reading hm-6k matrix")
counts = scipy.io.mmread(ROOT / "data/processed/hm6k_counts.mtx").tocsc()
barcodes = pd.read_csv(ROOT / "data/processed/hm6k_barcodes.tsv", sep="\t")["barcode"].astype(str).to_numpy()
metadata = pd.read_csv(ROOT / "data/processed/hm6k_metadata.tsv", sep="\t")
matrix = counts.T.tocsr()
if matrix.shape[0] != len(barcodes):
    raise ValueError("hm-6k matrix/barcode cell count mismatch")
expected_rate = float((metadata["ground_truth_binary"] == 1).mean())
logging.info("Running Scrublet with expected_doublet_rate %.6f", expected_rate)
scrub = scr.Scrublet(matrix, expected_doublet_rate=expected_rate, random_state=7)
scores, preds = scrub.scrub_doublets()
pd.DataFrame({
    "barcode": barcodes,
    "scrublet_score": scores,
    "scrublet_pred": np.where(preds, "doublet", "singlet"),
    "scrublet_pred_binary": preds.astype(int),
}).to_csv(ROOT / "results/doublet_detection/hm6k_scrublet_predictions.tsv", sep="\t", index=False)
pd.DataFrame({
    "method": ["scrublet"],
    "predicted_doublet_rate": [float(preds.mean())],
    "threshold": [getattr(scrub, "threshold_", np.nan)],
    "n_cells": [len(barcodes)],
}).to_csv(ROOT / "results/doublet_detection/hm6k_scrublet_summary.tsv", sep="\t", index=False)
logging.info("Finished Scrublet")
