# Development data dictionary

The development cohort contains 168 directed lithium hops from 59 host groups. Each hop keeps its original atom order and endpoints. Energies are in eV per simulated cell, distances in ångströms (Å), and forces in eV/Å. Image and atom indices start at zero. A blank field denotes an unavailable measurement or an inapplicable category. Zero is a measured or calculated value.

## Path representations and files

| Band | Geometry and coverage | Energy and force sources |
|---|---|---|
| A | Archived DFT-relaxed band, including endpoints. There are 141 five-image and 27 seven-image development events. | Archived DFT and the three machine-learning interatomic potentials (MLIPs) evaluated on those images. |
| B | Seven images from direct, per-atom minimum-image linear interpolation between the ordered endpoints, for all 168 events. | Three MLIPs. |
| IDPP | Seven-image image-dependent pair potential interpolation with the same endpoints, periodic cell and atom ordering, for 23 cases. | Three MLIPs evaluated on the IDPP geometries. The reported forces are from the MLIPs. |

`data/dev_168_events_paired.csv` is the event-level table, also named `evidence/dev_low_spread_physics.csv` in the analysis. `data/dev_image_profiles_P01_P12_C01_C11.csv` contains the 23 case events from `evidence/dev_profiles.csv`. The full profile table includes development A and B for all 168 events. The release provides scalar energy, force and geometry reductions. Raw Cartesian coordinates and atomic force vectors are absent. Independent geometric measurements or new force projections require the original structures or vectors.

## Event identifiers and shared fields

| Field | Definition |
|---|---|
| `event_id` | Lowercase hexadecimal SHA-256 of the source path identifier encoded in UTF-8. Use it to join events across development files. In the grid table this same identifier is called `event_sha256`. |
| `dev_id` | `DEV001`–`DEV168`, in ascending order of `event_id`. |
| `host` | Development host group, `D001`–`D059`, assigned in ascending order of the source group identifiers. The grid table calls this field `dev_group`. Several events may share a host. |
| `case` | P01–P12 or C01–C11. Blank for the other 145 events. P cases were selected using B predictions and development references, with one event per host. C cases comprise the 11 B paths with an interior any-pair separation below 1 Å. The sets are disjoint and were fixed before their respective IDPP model evaluations. |
| `formula`, `family` | GCD-reduced stoichiometry of the simulated cell, including its Li vacancy, and the inherited element-based family. The cohort contains oxide, sulfide, mixed and other labels. Li–Sr–N belongs to the inherited “other” group. |
| `nA` | Number of A images, including endpoints. B and IDPP each have seven images. |
| `y` | Archived DFT forward discrete maximum on A, including both endpoints, relative to the initial DFT image. All bands use this event-level reference. The archive supplies DFT energies only on A. |
| `endpoint` | Endpoint ambiguity indicator. The next shortest periodic image of the migrating Li is within 0.05 Å of its shortest jump, or another Li jump is at least 80% as long. |
| `winding` | 1 when the Euclidean norm of the difference between the A and B net unwrapped displacement arrays, over all atoms and components, exceeds 0.05 Å. |
| `dft_force_peak` | Largest archived DFT atomic force norm over all A images and atoms, including endpoints. Its image can differ from the energy maximum. |

## Event-level fields repeated by band

Replace `t` with `A`, `B` or `IDPP`. Model codes `mp`, `omat`, and `chgnet` denote MACE-MP, MACE-OMAT and CHGNet. Event fields for IDPP are populated only on the 23 case rows. The forward barrier estimate for each model is its largest sampled total-cell energy minus its initial-image energy. Each model contributes one maximum, and those maxima can occur on different images.

| Field | Definition |
|---|---|
| `t_mp`, `t_omat`, `t_chgnet` | Individual forward barrier estimates (eV). |
| `t_q`, `t_s`, `t_e` | Median of the three individual forward estimates, their range (maximum minus minimum), and the signed error `q − y`, respectively (eV). |
| `t_L`, `t_Z` | Binary indicators for low spread (`s ≤ 0.10 eV`) and large absolute median error (`abs(e) ≥ 0.15 eV`). These and the common-sign thresholds include a numerical tolerance of 10⁻¹² eV. |
| `t_sign` | `O` when each model exceeds the reference by at least 0.15 eV, or `U` when each falls below by at least 0.15 eV. Otherwise `other` means the median has a large error, and `within` means its error is inside the margin. |
| `t_mp_force_peak`, `t_omat_force_peak`, `t_chgnet_force_peak` | Per-model maximum atomic force norm over all atoms and images, including endpoints (eV/Å). |
| `t_dmin` | Shortest distance between two distinct atom identities over all interior images under three-dimensional periodic boundary conditions. Either atom can be the migrating Li. |
| `t_li_min`, `t_li_x` | Smallest distance from the migrating Li to any distinct atom over interior images, and the element of that neighbor. The migrating Li is the first Li with the largest minimum-image displacement between ordered endpoints. |
| `t_li_anion`, `t_li_anion_x` | Smallest interior distance from migrating Li to a site of element O, S, F, Cl or N, and the element of that site. Element membership is an anion proxy. The measurement does not assign oxidation states. |
| `t_detour` | Greatest perpendicular distance of the sequentially unwrapped migrating Li positions from the line through that band’s own unwrapped endpoints. |
| `t_peak_image`, `t_peak_at_endpoint` | First discrete energy peak index and a binary endpoint flag. A uses archived DFT energies. B and IDPP use the per-image median across the three MLIP relative-energy curves to locate a frame. The median of the modelwise maxima remains the predictor `t_q`. |
| `t_host_rms`, `t_host_max` | At `t_peak_image`, RMS and largest individual minimum-image displacement of all atoms except the migrating Li, relative to direct linear interpolation at the same normalized image index. Other Li atoms are included. The B reference gives zero on B. |
| `t_host_rms_max` | Maximum of that host RMS over interior images, including when the energy peak is an endpoint. |
| `t_gate_delta` | Half-separation change for two anion sites at peak progress. The linear Li environment selects the two nearest distinct proxy-anion sites and their periodic images. Their half-separation on the current band minus their linear half-separation is positive for opening. This local two-site proxy measures one pair, and establishes neither a specific coordination polyhedron nor a conducting aperture. |

## Paired diagnostics

| Field | Definition |
|---|---|
| `shift` | `B_q − A_q` in eV. The identity `B_e = shift + A_e` holds per event. Path geometry, spacing and sampling can all contribute. |
| `B_class` | `higher` when B exceeds the low-spread cutoff, otherwise the B common-sign or within-margin category. |
| `transition` | Populated for low-spread, large-error B events. `new` means A was within tolerance, `persistent` means A had a large error of the same sign, and `reversal` means A had a large error of the opposite sign. |
| `template_check` | Retrospective signature check for those same events. `positive shift` requires B common O, A within tolerance and `shift > 0.20` eV. `negative residual` requires B common U, A common U and `A_e ≤ −0.19` eV. `outside` indicates that neither signature applies. These labels describe observed values and have no predictive validation. |

## Image profiles

One row describes one method on one image of one band. Join on `event_id`; identify a profile by `event_id, band, model`. `case` carries the historical case label. `model` takes `mp`, `omat`, `chgnet`, or `dft` (A only).

| Field | Definition |
|---|---|
| `image`, `n` | Zero-based image index and total image count, including both endpoints. The normalized index is `image/(n−1)`. Equal index increments do not guarantee equal arc length. |
| `energy_eV` | Total cell energy of this image minus the same method’s initial-image energy on the same band. Negative values occur when an image is below its starting energy. |
| `force_eVA` | Maximum, over all atoms in this image, of the Euclidean norm of the Cartesian force vector (eV/Å). These are unprojected atomic force magnitudes. No force components, atom identities, tangents or convergence residuals can be reconstructed from this scalar alone. |

## Development grid check

`evidence/dev_grid.csv` reports the complete A and B7 estimates and the B5 estimates from cached seven-image B at indices [0, 1, 3, 5, 6] and [0, 2, 3, 4, 6], named `B5_01356` and `B5_02346`. Both subsets retain the endpoints and midpoint and have nonuniform spacing. `y_eV` is the archived A DFT reference, `q_*_eV` the modelwise-maxima median, `error_*_eV` its signed error, `abs_error_*_eV` its magnitude, and `Z_*` the large-error indicator. `nB` is seven. The two `B7_minus_B5_*_eV` columns measure the decrease in predicted barrier on coarsening; `abs_B7_minus_A_eV` measures the absolute full-band prediction difference. `scripts/grid_check.py` reproduces these columns and all full-cohort, A5 and A7 summaries from the development image profiles.
