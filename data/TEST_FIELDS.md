# Paired test scalars

One row is a directed event. All 362 rows contain complete triplets on both representations. Rows are sorted by event_id. No calibration or acquisition labels are included. Numeric values use full precision.

| Field | Meaning |
|---|---|
| event_id | Unsalted lowercase SHA-256 of the UTF-8 archive event key. Used only as an opaque identifier and tie breaker. |
| host | Pseudonym G001 through G119 for the transitive event cluster. The numbering preserves the sorted order of the grouping keys. |
| nA | Number of archived images including the endpoints. B always has seven. |
| oxide | One for the oxide family, zero for all other anion classes. |
| u_proxy | One for co-occurrence of O or F and any of V, Cr, Mn, Fe, Co, Ni, Mo and W. This conveys no record-specific Hubbard parameter. |
| endpoint | One for a second Li displacement at least 80% of the largest or an alternative periodic image within 0.05 Å of the shortest. |
| winding | One if the norm of the difference in net displacements between archived and straight paths exceeds 0.05 Å. Requires archive information. |
| A_mp, A_omat, A_chgnet | Forward maxima on archived images, in eV per event relative to the starting cell. |
| B_mp, B_omat, B_chgnet | Forward maxima on linear images in the same order and units. |
| y | Archived DFT maximum relative to the initial energy, in eV per event. |

Models are MACE-MP-0a large, MACE-OMAT-0 medium and CHGNet 0.3.0. The prediction is the median of three maxima. The range is largest minus smallest. Thresholds use the original inclusive tolerance of 10⁻¹² eV. A large error starts at 0.15 eV and low spread ends at 0.10 eV.

For the matched stratum restrict to nA = 7 before drawing groups. Use the sorted unique host codes with NumPy default_rng(491215) and draw as many groups as are observed with replacement 5000 times. Count each event with its sampled group multiplicity and retain the ceiling of 20% of each draw in ascending spread order with ties resolved by event_id. For the full cohort restart the generator with the same seed and all 119 groups. Pointwise intervals use the 2.5th and 97.5th percentiles among nonempty draws. The five full-cohort tables include the original equal-host sensitivity analysis.

These research keys are pseudonyms. Someone with the original public identifiers could link hashes. The CSV excludes upstream identifiers, per-atom and image-level test data, coordinates, cells, forces and model weights.
