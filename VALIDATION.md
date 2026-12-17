# Verification Record

Version: `0.3.0` (2026-12-17).

## 1. Core Network Package (`coal_sensitive.py`)

Run the automated test suite and synthetic verification benchmarks from the repository root:

```bash
python -m unittest -v test_coal_sensitive
python run_examples.py
coal-sensitive example_case.json --output results/series.json
```

The 24 unit tests and five synthetic examples verify:

- Closed-form permeability and stress sensitivity for series, parallel, and homogeneous voxel domains (maximum relative error $< 10^{-15}$).
- Exact agreement between the explicit hydraulic graph and the condensed face-eliminated voxel solver on permeability tensors, stress derivatives, and individual fracture contributions (maximum relative discrepancy $< 10^{-13}$).
- Agreement between analytical dissipation-weighted tensor derivatives and central finite differences within smooth intervals ($< 10^{-9}$) and one-sided differences at interpolation knots ($< 2\times10^{-6}$ for $\Delta\sigma = 10^{-5}$ MPa).
- Interior flow conservation and equality between boundary work and total viscous dissipation across heterogeneous networks ($< 10^{-11}$).

## 2. Downsampled Subvolume Cases (`real_cases/`)

```bash
cd real_cases
python run_real_cases.py --output results --verify
```

Reconstructs the first-loading conductances from the calibration data and verifies all 10 stress states and 3 Cartesian directions for `100/F007` and `60/F039` against the archived CSV tables (worst relative deviation $< 3\times10^{-11}$).

## 3. Native-Resolution Segmentation and Boundary Study (`segmentation_study/`)

```bash
cd segmentation_study
python example.py
python reproduce_r07.py
python check_r07_independent.py .
python reproduce_f172.py --geometry f172_geometry.npz
```

These scripts verify:

- End-to-end synthetic 16-bit CT segmentation, label matching, homogeneous analytical check, and cross-section removal under linear and no-flow lateral boundaries (`example.py`).
- Exact reproduction of manuscript Table VI for junction R07 in `60/F039` across original and enlarged subvolumes under both boundary conditions (`reproduce_r07.py`) and independent solver cross-check (`check_r07_independent.py`, worst relative deviation $< 10^{-11}$).
- Full 3-D pressure solutions reproducing Fig. 9, Supplementary Fig. S5, and all 18 fixed-mask F171/F172 label-boundary partitions in Supplementary Table S8 (`reproduce_f172.py --geometry f172_geometry.npz`).

All checks confirm internal numerical consistency and reproducibility of the manuscript tables from the released derived inputs; independent experimental validation on other coal samples requires matched flow tests and CT scans on the same specimens.
