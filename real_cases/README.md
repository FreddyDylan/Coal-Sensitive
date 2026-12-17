# Subvolume Cases and 212-Subvolume Reference Tables

This directory contains two downsampled CT subvolumes (`100/F007` and `60/F039`), the shared first-loading calibration curves and specimen dimensions, and the 20 MPa reference endpoint tables for all 212 fracture-centered subvolumes under linear boundary pressure. For the native-resolution segmentation comparisons, no-flow lateral boundary calculations, and R07 / 100/F172 reproduction scripts, see [`../segmentation_study/`](../segmentation_study/README.md).

## Subvolume Cases

- **Case 1 — `100/F007` (100 mm parent core, BX-2 fracture function)**: the only subvolume in the 212-subvolume inventory containing three labeled fractures (`F005`, `F006`, and `F007`). Assigning the same local permeability function to all three isolates the effect of network position on fracture contributions.
- **Case 2 — `60/F039` (62 mm subcore, BX-2 fracture function, $x$ direction)**: the subvolume exhibiting the largest shift in fracture dissipation fraction between 3.70 and 20.00 MPa across all subvolumes, fracture functions, and directions under linear boundary pressure.

## Geometry and Provenance

- **CT volumes**: 100 mm parent core and 62 mm subcore downsampled to isotropic voxel spacings of 87.035 and 45.265 μm, respectively; each $20^3$-voxel subvolume spans 1.741 mm (parent core) or 0.905 mm (subcore).
- **`case_*/labels.npy`**: downsampled `int32` label arrays in `(z, y, x)` order, where `0` denotes ordinary background, `5`/`6`/`7` (or `39`) denote labeled fractures, and `1000000` denotes unassigned high-attenuation voxels assigned the effective background function.
- **`calibration/calibration_curves.csv`**: first-loading effective stress and apparent axial nitrogen permeability for filled splits BX-2, BX-4, and BX-8 and the split, re-mated unfilled control BX-5.
- **`results_212/`**: 20 MPa endpoint tables across all 212 fracture-centered subvolumes and two background controls under linear boundary pressure.

## Files

| File | Contents |
|---|---|
| `calibration/calibration_curves.csv` | First-loading specimen curves: sample, branch, effective stress (MPa), permeability (mD), and gauge confining and inlet pressures (MPa) |
| `calibration/calibration_geometry.json` | Specimen dimensions, nominal fracture widths, and cross-sectional fracture area fractions |
| `case_100_F007/labels.npy` | $20^3$ label array (`int32`, `(z, y, x)` order) |
| `case_100_F007/case_config.json` | Subvolume geometry, stress path, phase assignments, and calibration constants |
| `case_100_F007/results_series.csv` | Ten stress states × three axes: $K$, retention, loss, $S$, background contribution, and fracture dissipation fraction |
| `case_100_F007/results_contributions.csv` | Stress state × direction × label: dissipation weights and contributions $J$ |
| `case_60_F039/...` | Corresponding files for subvolume `60/F039` |
| `results_212/results_212_directional.csv` | 20 MPa directional endpoints for 212 fracture subvolumes and two controls (1,914 rows) |
| `results_212/results_212_medians.csv` | Subvolume medians across three axes for each fracture function (636 rows) |
| `results_212/results_212_summary.csv` | Mean and sample standard deviation by CT scan and fracture function (6 rows) |
| `run_real_cases.py` | Reproduction script (`--verify` checks outputs against the shipped CSV tables) |

## Running the Reproduction Script

```bash
cd real_cases
python run_real_cases.py --output results --verify
```

The script reconstructs the stress-dependent conductances from `calibration/`, solves the face-eliminated voxel network at all ten stress states, writes series and contribution tables to `--output`, and verifies agreement with the shipped tables (worst relative deviation below $10^{-10}$).

## Key Conventions

- Effective stress is defined as $\sigma = P_c - (P_{\mathrm{in}} + P_{\mathrm{out}}) / 2$ along the common first-loading interval of 3.70--20.00 MPa ($P_{\mathrm{out}} = 0$ gauge, 0.1 MPa absolute).
- Unit conversion uses $1\;\mathrm{mD} = 9.869233\times10^{-16}\;\mathrm{m}^2$.
- At 20 MPa under linear boundary pressure with BX-2 fracture properties, `100/F007` yields $K_z = 4.00\;\mathrm{mD}$ and $S_z = 0.4154\;\mathrm{MPa}^{-1}$ ($J_{\mathrm{F007},z} = 6.4\times10^{-7}\;\mathrm{MPa}^{-1}$), while `60/F039` along $x$ shows the fracture dissipation fraction dropping from 0.6907 at 3.70 MPa to 0.4145 at 20 MPa ($S_x = 0.2458\;\mathrm{MPa}^{-1}$).

## License

Covered by the repository [MIT License](../LICENSE).
