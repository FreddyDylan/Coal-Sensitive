# CT Segmentation, Boundary-Condition, and Voxel-Removal Study

This directory provides the native-resolution CT segmentation routines, boundary-condition comparisons, derived 3-D binary masks, and numerical summary tables accompanying *Effects of X-Ray CT Segmentation on Attributing the Stress Sensitivity of Coal Permeability to Individual Fractures*.

## Quick Reproduction Commands

Run all commands from this directory with Python 3.10+, NumPy, SciPy (1.12 or later), and `scikit-image`:

```bash
# 1. Synthetic 16-bit CT segmentation, label matching, and flow demonstration
python example.py

# 2. Reproduce manuscript Table VI (R07 voxel removal in original and enlarged 60/F039 subvolumes)
python reproduce_r07.py

# 3. Cross-check R07 results using the standalone finite-volume solver
python check_r07_independent.py .

# 4. Reproduce Fig. 9, Supplementary Fig. S5, and all 18 fixed-mask partitions in Table S8 (100/F172)
python reproduce_f172.py --geometry f172_geometry.npz

# 5. Reproduce all 100 heterogeneous dual-function rows and six calibration checks in Table S9
python reproduce_table_s9.py
```

## Scripts and Derived Geometry

| File | Role |
|---|---|
| `ct_network.py` | Native-grid MAD–Otsu (`segment`), 3-D multiscale Hessian sheetness (`segment_hessian`), 3-D local adaptive thresholding (`segment_local_adaptive`), six-connected label matching, 3-D finite-volume solver (`solve_x`, supporting linear and no-flow lateral boundaries), and matched voxel-removal controls |
| `endpoint_solver.py` | Standalone finite-volume solver supporting linear boundary pressure on all faces and no-flow lateral boundaries |
| `example.py` | Self-contained synthetic 16-bit CT volume demonstration checking homogeneous analytical accuracy and fracture-gap sensitivity |
| `reproduce_r07.py`, `r07_geometry.npz` | Derived binary masks (`original` and `+6`-voxel `extended`), cell widths in meters, cut coordinates, and 20 MPa parameters reproducing Table VI |
| `check_r07_independent.py` | Cross-checks `endpoint_solver.py` against `r07_boundaries.csv` |
| `reproduce_f172.py`, `f172_geometry.npz` | Derived 3-D fracture labels (`0` background, `171` F171, `172` F172), cell widths in meters, and solver verification reproducing Fig. 9, Fig. S5, and Table S8 |
| `reproduce_table_s9.py` | Standalone offline verification of all 100 heterogeneous dual-function rows (`f172_heterogeneous.csv`) and all six calibration sensitivity variants in Table S9 |

All 3-D arrays follow `(z, y, x)` axis ordering, with `ct_network.solve_x` applying the pressure gradient along the last axis. Full double-precision 20 MPa parameters (`BX-2` fracture and `BX-5` background permeabilities and sensitivities) are stored inside `r07_geometry.npz` and `f172_geometry.npz`.

## Numerical Tables

### Specimens and CT Site Assessments

| File | Contents |
|---|---|
| `first_loading.csv` | First-loading pressures (MPa) and apparent axial nitrogen permeabilities (mD) for BX-2, BX-4, BX-8, and BX-5 (Table S1) |
| `flow_rates.csv` | Calculated outlet flow rates, nominal fracture velocities, and particle Reynolds numbers for a 10 μm grain size (Table S6) |
| `site_ratings.csv` | Continuity ratings at sites R01–R07 across all three interpreters (Table S2) |
| `intensity_profiles.csv` | Reconstructed 16-bit intensities (DN) along central $x$-directed lines across seven consecutive axial sections per site (Figs. S2–S4) |

### Segmentation and Fracture-Contribution Rankings

| File | Contents |
|---|---|
| `segmentation_windows.csv` | Summary of the 23 distinct native CT subvolumes, intensity thresholds, retained component counts, and Dice similarity coefficients |
| `adaptive_window_hydraulics.csv` | Native reference vs. MAD–Otsu hydraulics across the 12 axially stratified subvolumes, two focal subvolumes, and two background controls |
| `adaptive_rankings.csv` | Fracture contributions and rankings under MAD–Otsu thresholding across all nine multilabel subvolumes (including alternative equidistant-voxel tie breaking) |
| `common_intensity_rankings.csv` | Corresponding rankings under fixed-interval thresholding across the nine multilabel subvolumes |
| `boundary_rankings.csv` | All 138 directional solutions at 20 MPa across native, MAD–Otsu, and fixed-interval masks under linear and no-flow lateral boundaries (Table S3) |
| `f172_dissipation.csv`, `f172_label_boundary.csv` | Viscous dissipation fractions and all 18 fixed-mask F171/F172 label-boundary partitions in 100/F172 (Table S8) |
| `f172_heterogeneous.csv` | Heterogeneous dual-function sensitivity tests on 100/F172 (BX-2 paired with BX-4 or BX-8 in both label assignments across the reference, fixed-interval, and 18 fixed-mask partitions; Table S9) |
| `multilabel_baselines_summary.csv`, `multilabel_baselines_rankings.csv` | Comparison of MAD–Otsu, fixed-interval, 3-D multiscale Hessian sheetness (bright and unsigned), and 3-D local adaptive thresholding across all nine multilabel subvolumes under both boundary conditions (Table S10) |
| `madotsu_all_212.csv` | Full 212-subvolume (636 directional pairs) native-grid MAD–Otsu versus reference audit under linear and no-flow lateral boundaries (Table S10) |
| `nested_scaling_r07.csv`, `nested_scaling_multilabel.csv` | Same-resolution nested subvolume scaling and oversampling (skin-zone) benchmarks for 60/F039 ($40^3$–$120^3$), 100/F172 ($40^3$–$80^3$), and 60/F006 ($40^3$–$80^3$) (Table S11) |

### Boundary Conditions, Contrast, and Matched Voxel Removal

| File | Contents |
|---|---|
| `boundary_endpoints_212.csv` | 3.70 and 20 MPa endpoint solutions across all 212 reference subvolumes, three fracture functions, three axes, and both lateral boundary conditions |
| `contrast_sensitivity.csv` | Fracture-to-background permeability contrast scaling from $1$ to $10^{-4}$ at 20 MPa (Table S5) |
| `permeability_contrast.csv` | Fracture permeability multipliers of 0.5, 1, and 2 across the six matched MAD–Otsu multilabel subvolumes |
| `fixed_weight_errors.csv` | Signed relative errors of initial-weight sensitivity estimates across 636 subvolume–direction pairs per fracture function |
| `matched_removals.csv` | Minimum-cut and 20 connectivity-preserving matched control removals on one-voxel growth masks in 100/F007 and 60/F039 |
| `r07_congruent_controls.csv` | Congruent three-voxel connectivity-preserving control placement in 60/F039 |
| `r07_boundaries.csv` | Original and enlarged (`+6` voxels per face) MAD–Otsu R07 removal results under linear and no-flow lateral boundaries (Table VI) |
