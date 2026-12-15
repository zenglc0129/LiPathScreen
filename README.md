# How path representation limits the reliability of model agreement in lithium migration screening

This repository contains the derived data and Python scripts for the statistical analyses and figures in the paper. The test set contains 362 migration events from 119 host groups. A separate set of 168 development events supports exploratory analyses.

## Paired comparison

Path A uses archived DFT geometries. Path B uses seven linearly interpolated images between relaxed endpoints. For each path, the prediction is the median of three model-specific maximum energy rises relative to the first image. The spread is their range.

Among the 68 events with a spread of at most 0.10 eV on path B, 15 predictions on A and 51 on B had an absolute error of at least 0.15 eV. The paired risk difference (B minus A) was 52.9 percentage points (95% host bootstrap interval, 37.9 to 66.7). Selecting the 73 lowest-spread events separately on each path gives different lists.

## Group assignment and reproducibility

The original split used seed `20261211`. Define H as the lowercase hexadecimal SHA-256 digest of a UTF-8 string. Within each connected component of the LiTraj index, take the lexicographically smallest original `edge_id`. The group key is `g-` followed by the first 16 characters of H(`20261211|group|` + edge_id). Sort groups in ascending order of H(`20261211|split|` + group_key). The cumulative boundaries are the floors of 0.4, 0.6, 0.7, 0.8 and 1.0 times 594. In order, the five partitions contain 237, 119, 59, 60 and 119 groups.

These instructions describe the original split from the upstream identifiers. The released event keys are already hashed. For the statistical analysis use the supplied host codes and event keys directly. The separate bootstrap seed is `491215`.

The [table guide](PROVENANCE_MAP.md) uses the manuscript numbering. For reproducibility, archived scripts and intermediate files retain their original identifiers. In order, S5b, S5c, S6, S7, S8, S8b, S8c and S9 in these files correspond to Tables S6 through S13 in the supplementary material.

## Reproducing the analysis

Use Python 3.12.10 in a fresh virtual environment. Run these commands from the repository root with a writable parent directory.

```sh
python -m pip install -r requirements-lock.txt
python -B scripts/paired_analysis.py . --out ../paired_results.json
```

Compare the output with [the reference estimates](evidence/paired_results.json). In full.low_B, the four counts correspond to neither path having a large error, B alone, A alone and both. The analysis uses 5,000 host resamples with seed 491215. The seven-image subset uses the same seed in a separate draw sequence.

### Figures 1 to 4 and S1

```sh
python -B scripts/plot_results.py
python -B scripts/verify_figures.py
```

The figures are written to paper/figures/ in PDF, SVG and 600 dpi PNG formats.

### Tables and supporting analyses

The [source guide](PROVENANCE_MAP.md) relates the tables and figures to individual files. Run the relevant commands separately to examine the archived estimates.

```sh
python -B scripts/freeze_evidence.py
python -B scripts/check_counts.py
python -B scripts/replay_risks.py
python -B scripts/grid_check.py
python -B scripts/analyze_dev_mechanisms.py
python -B scripts/diagnostics.py
python -B scripts/case_tables.py
python -B scripts/peak_check.py
python -B scripts/supplement_tables.py
python -B scripts/historical_crosscheck.py
```

## Data and scope

See the [test fields](data/TEST_FIELDS.md) and [development fields](data/DEVELOPMENT_FIELDS.md) for units and identifiers. Hashed identifiers may be linkable to public records. The [LiTraj source archive](https://github.com/AIRI-Institute/LiTraj/tree/c3ca5c2afbc13ffc823306f546dcee24486ade2a) and model checkpoints are distributed separately under their respective terms.

The calculations start from fixed scalar predictions. They cannot repeat atomistic inference, recover missing calibration scores or supply matched DFT energies for the interpolated paths. The reference measures the maximum discrete energy rise along the archived path. It does not establish a saddle point or ionic conductivity.
