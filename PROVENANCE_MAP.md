# Provenance of the tables, figures and supporting analyses

Paths refer to the repository root. Scripts are in scripts/, reference tables in evidence/ and generated figures in paper/figures/.

## Inputs and identifiers

| File | Contents and use |
| --- | --- |
| `data/test_362_anonymized_paired_scalars.csv` | One row per directed test event in 119 host groups. Each row pairs six checkpoint maxima with one archived forward DFT reference `y`. See `public_receipt.json` for column definitions, flag rules, source digests and checkpoint identifiers. |
| `data/dev_168_events_paired.csv` | The same 168 rows in 59 groups as `dev_low_spread_physics.csv`. This is a derived event table. Its energy summaries can be recalculated from `dev_profiles.csv`. |
| `data/dev_image_profiles_P01_P12_C01_C11.csv` | The rows of `dev_profiles.csv` with a case label. This extract covers all 23 selected development events. Use the full evidence file for the other 145 events. |
| `dev_profiles.csv`, `dev_geometry.csv`, `dev_grid.csv` | Development image series, band geometry summaries and event membership. Join on `event_id` (`event_sha256` in the grid file) and band where relevant. Curve keys also include model and zero-based image index. Geometry definitions are in `dev_geometry.json`. |
| `prior_development_pairs.csv`, `geometry_stress_events.csv` | Historical P and C rosters with pseudonymous event keys. Preserve file order for the case numbers. |
| `history/README.md` | Inventory of historical aggregate records, their origins and the limits of the checks for the original hypotheses. |

`freeze_evidence.py` verifies the files listed in `analysis_pins.json`. A matching SHA-256 digest establishes file identity. The numerical checks below separately test what can be recovered from those files.

## Processing graph

Arrows show dependencies, independent of the order in which the scripts check archived tables and recomputes their contents.

```mermaid
flowchart TD
  T["362 test pairs"] --> R["replay_risks.py"]
  R --> F["Five risk CSV files"]
  F --> M["Table I and Figs. 2 and 3"]
  F --> S["supplement_tables.py"]
  T --> J["matched.py and check_counts.py"]
  J --> N["matched_7img_stats.json"]
  N --> S
  T --> I["identity.py"]
  F --> I
  N --> I
  I --> E["shift_identity.json and Eq. (5)"]
  P["Development profiles"] --> G["grid_check.py and dev_grid.csv"]
  P --> D["analyze_dev_mechanisms.py"]
  G --> D
  C["P and C rosters"] --> D
  C --> S
  A["Development geometry"] --> D
  S --> X["Tables S2 through S8 including S5b and S5c"]
  D --> Y["Development event and case tables"]
  Y --> B["case_tables.py"]
  P --> B
  B --> Q["Tables S8b and S8c and peak_check.py"]
  Y --> U["diagnostics.py"]
  Y --> V["Fig. 4"]
  P --> V
  P --> W["Fig. S1"]
  L["Protocol definitions"] --> Z["Fig. 1"]
  H["Historical aggregates"] --> K["historical_crosscheck.py"]
  F --> K
  K --> O["Table I, Tables S1 and S9, H1 through H3"]
```

## Common analysis rules

The three checkpoint columns are MACE-MP, MACE-OMAT and CHGNet, in that order. For each band, take the discrete maximum above the first image separately for each checkpoint, including both endpoints. The median of those three predictions is q and their range is s. Use the archived A reference y for both bands. Low spread means s ≤ 0.10 eV. Large error means absolute error a = abs(q − y) ≥ 0.15 eV. D compares low minus higher risk within a band. The inclusive cutoffs allow 10⁻¹² eV for numerical precision. O and U require all three signed errors to reach +0.15 eV or higher and −0.15 eV or lower, respectively.

The primary test estimates weight events equally. `replay_risks.py` also checks the equal-host sensitivity analysis. With NumPy `default_rng(491215)`, sample whole hosts with replacement 5,000 times from the sorted host codes. Draw 119 hosts per replicate for the full analysis and 48 within the seven-image stratum. Keep multiplicities paired across bands. Recalculate selection in every draw, ranking by increasing s then increasing `event_id` (already the SHA-256 tie key) and keeping the ceiling of the target fraction times the resampled event count. Use the 2.5th and 97.5th percentiles of finite estimates for pointwise intervals. Record empty denominators as missing.

For a given band, R is full risk, K is retained risk and G = K − R. A reduction in risk has negative G. `identity.py` checks the invariance of s to a common shift on 724 triplets and the paired identity ΔK = ΔR + ΔG at 20% retention, with Δ defined as B minus A. `matched.py` checks the same risk identity within the seven-image stratum. Subtract before rounding.

## Display map

`supplement_tables.py` compares S2–S8 against the corresponding grids in `R49_supplement.md` and S5b/S5c against `S5b.md`. `case_tables.py` checks both added P tables in `S8b.md`. `plot_results.py` calls all five drawing functions. `verify_figures.py` checks the SVG, vector PDF and 600 dpi PNG outputs, including selected case labels and plot limits.

| Display | Input or intermediate | Script and selection |
| --- | --- | --- |
| Table I | `risk_summary.csv`, `history/historical_outcomes.json` | `replay_risks.py` computes event-weighted risks for all, low and higher spread on A and B. `historical_crosscheck.py` checks the six rows, including event and host counts, large errors, U, O and interval support. |
| Fig. 1 | Protocol definitions | `plot_protocol.py` draws `fig1_protocol`. Image positions are schematic. A has five or seven images and B has seven. |
| Fig. 2 | `risk_coverage.csv` | `plot_results.py` draws `fig2_retention` from event-weighted A and B rows at 10, 20, 30 and 50% retention. Panel (a) shows K and reference R. Panel (b) shows G. |
| Fig. 3 | `paired_path_summary.csv` | `plot_results.py` draws `fig3_paired`. Panel (a) uses the four full-cohort transition counts, A first. Panel (b) uses B minus A risk in all events and the four low-spread membership strata. |
| Fig. 4 | `dev_profiles.csv`, `dev_low_spread_physics.csv` | `plot_physics.py` draws `Fig4_mechanisms`. Panels (a,b) use P03 and P05, A detour and host RMS, and relative energies at j/(n − 1). Panel (c) uses `B_dmin`, `B_s` and `B_class` for all 168 events. Three spreads below 0.001 eV share the plotting floor. |
| Table S1 | `history/historical_outcomes.json` | `historical_crosscheck.py` checks registered and usable event and host counts across five partitions. One training event failed. Development and test retained all pairs. |
| Table S2 | `risk_summary.csv` | `supplement_tables.py` uses both bands and all, low and higher arms for risk, bias, MAE and absolute-error percentiles 50, 90 and 95. |
| Table S3 | `paired_path_summary.csv` | `supplement_tables.py` uses the five populations of Fig. 3(b), paired counts and the median of within-event changes in a. |
| Table S4 | `risk_coverage.csv` | `supplement_tables.py` uses the four Fig. 2 targets, including B minus A differences in K and G. Retention at 20% selects 73 events per band. |
| Table S5 | `threshold_sensitivity.csv` | `supplement_tables.py` crosses s cutoffs 0.05, 0.10 and 0.20 eV with a cutoffs 0.10, 0.15 and 0.20 eV for each band. |
| Table S5b | `matched_7img_stats.json` | `matched.py` tabulates `composition` for all 362 events, 277 with five A images and 85 with seven. `check_counts.py` verifies counts. Hosts can recur across strata. |
| Table S5c | `matched_7img_stats.json` | `matched.py` restricts to `nA=7`, keeps 17 per band at 20% and records arms, transitions, estimates and valid draws. `check_counts.py` independently checks counts and denominator support and calls the interval replay. Only five A events and two B events had low spread. Their one shared event supports counts only. |
| Table S6 | `risk_strata.csv` | `supplement_tables.py` uses oxide and proxy presence or absence, then the subsets free of endpoint flags, winding flags or both. Subsets overlap. |
| Table S7 | `geometry_stress_events.csv` | `supplement_tables.py` numbers C01–C11 in file order. All 11 events from eight groups have `B_dmin` < 1 Å. Compare B and IDPP using the linear minimum pair species and the change in absolute error. |
| Table S8 | `prior_development_pairs.csv` | `supplement_tables.py` takes the `mp` row of each triplet for its repeated three-model summary. P01–P04 are low O, P05–P07 low U, P08 the higher-spread substitute and P09–P12 the controls. The 12 events span 12 groups. |
| Table S8b | `case_physics.csv` | `case_tables.py` selects P geometry and signed errors. `analyze_dev_mechanisms.py` checks (qB − y) = (qB − qA) + (qA − y) before rounding. |
| Table S8c | `case_physics.csv`, `dev_profiles.csv` | `case_tables.py` checks the directed maxima for P01–P12 and reports y and the three checkpoint values on A, B and IDPP. |
| Table S9 | `history/replay_seeds.csv`, `history/historical_outcomes.json` | `historical_crosscheck.py` checks the four policies at 32, 64 and 128 labels. The normalized trapezoidal area uses weights 1/6, 1/2 and 1/3. Paired intervals use control minus candidate. |
| Fig. S1 | `dev_profiles.csv` | `plot_s1.py` draws `FigS1_paired_profiles` for every P01–P07 case, with five A and seven B and IDPP images. DFT curves occur only on A. The other panels repeat the A maximum as a guide. |

## Development checks and limits

- `grid_check.py` reconstructs `dev_grid.csv` and the summaries in `dev_grid.json` for all 168 events and each A image count. It uses B indices [0,1,3,5,6] and [0,2,3,4,6] to measure the effect of deleting images from the seven-point grid. The two grids have nonuniform spacing.
- `analyze_dev_mechanisms.py` checks 1,245 profiles, including the A DFT references and the 23 sets of IDPP predictions. It reconstructs `dev_low_spread_physics.csv`, `case_physics.csv` and `dev_physics_summary.json`. `diagnostics.py` checks the sign, contact and subgroup summaries in `dev_diagnostics.json`. The 23 IDPP cases and the 23 low-spread B events with large error are different selections.
- `case_tables.py` checks `case_crosswalk.md` and the first occurrence of each model maximum in `dev_peak_locations.csv`. `peak_check.py` uses these locations and the paired event table to verify `peak_check.json`, including 504 A/B endpoint comparisons. The reference maximum may be an endpoint.
- Geometry and per-image maximum force norms are inputs in Å and eV/Å, respectively. The interior minimum over all distinct pairs is `dmin`. The interior minimum involving the mobile Li is `li_min`. This package omits atomic coordinates, force vectors and checkpoint weights. It cannot rerun geometry construction, electronic-structure calculations or model inference. DFT energies on B and IDPP are unavailable. The measured prediction shift cannot isolate a change in DFT energy along the alternative path.

## Original hypotheses and archived results

`historical_crosscheck.py` checks the exports against `history/provenance.json` and the original decisions in `history/historical_outcomes.json`. The checks use saved aggregate values. Model fitting, calibration scores and individual acquisition trajectories are outside this replay.

| Analysis | Evidence and interpretation |
| --- | --- |
| H1 | `history/agreement_support.csv` gives eight common underestimates in five test hosts among 68 low-spread B events. The positive class fell below the required 20 events and ten hosts. Ranking remains inconclusive. |
| H2 | The B correction gave −6.52% relative MAE improvement. Both predictors missed the required screening coverage. Candidate intervals covered 329/362 events and 95/119 entire hosts (79.83%), below the 90% host target. The historical calibration order statistic cannot be reconstructed from the saved radius. |
| H3 | `history/replay_seeds.csv` supplies 60 policy-by-seed-by-budget MAEs for seeds 1201–1205. Table S9 area means can be recomputed. The candidate had the largest mean area. Each archived named-control interval includes zero. The original comparison against the best control selected within each draw also failed. These intervals are historical summaries. |