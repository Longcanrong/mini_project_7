# Miniproject 7: doublet detection code and notes

This folder contains the scripts and short documentation needed to reproduce the analyses used in the final figures.

It is a trimmed copy of the working project. Early inspection scripts, scratch files, logs, and draft report material are not included.

## Folder contents

- `scripts/`: analysis and plotting scripts kept for reproducibility.
- `documentation/`: concise notes, figure legends, and file manifests.
- `tables/`: final benchmark table used for reporting.
- `final_figures/`: final PDF and PNG figure files.

## Main scripts

Run these from the project root:

```bash
cd /Users/Zhuanz/Documents/CMML/ICA2
```

Main pbmc-ch analysis:

```bash
bash Code_and_documentation/scripts/run_stage2_pipeline.sh
```

hm-6k supplementary benchmark:

```bash
bash Code_and_documentation/scripts/run_hm6k_supplementary.sh
```

Final figures:

```bash
/miniconda3/envs/doublet_r/bin/Rscript Code_and_documentation/scripts/11_generate_final_figures.R
```

The figure script reads existing result files and does not rerun doublet detection.

## Data used

- `data/raw/real_datasets/pbmc-ch.rds`
- `data/raw/real_datasets/hm-6k.rds`

Prepared metadata, QC summaries, predictions, and benchmark tables are read from the project `data/` and `results/` folders.
