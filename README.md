# How path representation limits the reliability of model agreement in lithium migration screening

This repository contains the derived data and Python scripts for the statistical analyses and figures in the paper. The test set contains 362 migration events from 119 host groups. A separate set of 168 development events supports exploratory analyses.

## Paired comparison

Path A uses archived DFT geometries. Path B uses seven linearly interpolated images between relaxed endpoints. For each path, the prediction is the median of three model-specific maximum energy rises relative to the first image. The spread is their range.

Among the 68 events with a spread of at most 0.10 eV on path B, 15 predictions on A and 51 on B had an absolute error of at least 0.15 eV. The paired risk difference (B minus A) was 52.9 percentage points (95% host bootstrap interval, 37.9 to 66.7). Selecting the 73 lowest-spread events separately on each path gives different lists.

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
