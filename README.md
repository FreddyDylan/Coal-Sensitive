# Coal-Sensitive

**Hydraulic network modeling of coal permeability, stress sensitivity, and fracture-level contributions from X-ray CT.**

Coal-Sensitive links laboratory stress-dependent permeability measurements to three-dimensional CT-derived fracture networks. It solves linear single-phase flow under both linear boundary pressure and no-flow lateral boundaries, decomposes the logarithmic stress sensitivity of directional permeability into dissipation-weighted contributions of individual labeled fractures, and evaluates how CT segmentation, internal label boundaries, and boundary conditions alter fracture rankings.

This repository provides:

1. The core Python package (`coal_sensitive.py`) with explicit-graph and face-eliminated voxel solvers, analytical benchmarks, and synthetic examples.
2. Two downsampled CT subvolume cases (`real_cases/`), experimental calibration curves, and 212-subvolume endpoint tables along the first-loading path.
3. The native-resolution CT segmentation, boundary-condition, label-boundary, and voxel-removal reproduction suite (`segmentation_study/`) supporting the accompanying IEEE TGRS manuscript.

## Quick start

Python 3.10 or newer is required (Python 3.12 recommended). The core package depends only on NumPy and SciPy; the native-grid CT segmentation routines in `segmentation_study/` also use `scikit-image`.

```bash
git clone https://github.com/FreddyDylan/Coal-Sensitive.git
cd Coal-Sensitive
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[segmentation]"
python -m unittest -v test_coal_sensitive
python run_examples.py
```

On Windows, activate the virtual environment with `.venv\Scripts\Activate.ps1` in PowerShell.

Run the standalone JSON benchmark with either command:

```bash
python -m coal_sensitive example_case.json --output results/series.json
coal-sensitive example_case.json --output results/series.json
```

Reproduce the bundled CT subvolume cases and the native-resolution segmentation comparisons:

```bash
# Two downsampled CT subvolumes (100/F007 and 60/F039)
cd real_cases
python run_real_cases.py --output results --verify

# Native-resolution segmentation, R07 (Table VI), 100/F172 (Table S8), and Table S9 checks
cd ../segmentation_study
python example.py
python reproduce_r07.py
python check_r07_independent.py .
python reproduce_f172.py --geometry f172_geometry.npz
python reproduce_table_s9.py
```

## Model formulation

### Experimentally constrained local permeability functions

On a fixed network topology, the conductance of center-to-face edge $e$ varies with effective stress $\sigma$ as

$$g_e(\sigma)=g_e(\sigma_0)\frac{k_{a(e)}(\sigma)}{k_{a(e)}(\sigma_0)},$$

where $a(e)$ denotes its assigned fracture or background permeability function. `LogLinearResponse` interpolates positive permeability measurements in log space and evaluates the local sensitivity $c_e=-\partial\ln g_e/\partial\sigma$.

For an axially split specimen with fracture area fraction $f$ and parallel flow through the filled fracture strip and surrounding coal, `SeparatedResponse` infers effective fracture permeability from the specimen curve $k_{\mathrm{bulk}}(\sigma)$ and the re-mated unfilled control $k_b(\sigma)$:

$$k_f(\sigma)=\frac{k_{\mathrm{bulk}}(\sigma)-(1-f)k_b(\sigma)}{f}.$$

Both curves are interpolated on their respective measurement intervals before subtraction, and analytical differentiation yields the local fracture stress sensitivity.

### Network solution and dissipation-weighted fracture contributions

Let $B$ be the node--edge incidence matrix, $G=\mathrm{diag}(g_e)$, and $Y$ the three harmonic-coordinate fields obtained under prescribed boundary pressures and interior flow conservation. With $Z=B^T Y$, viscosity $\mu$, and domain volume $V$,

$$\mathbf K=\frac{\mu}{V}Z^T G Z, \qquad
\frac{\partial\mathbf K}{\partial\sigma}=-\frac{\mu}{V}Z^T\mathrm{diag}(g_e c_e)Z.$$

For a unit pressure-gradient direction $\mathbf d$, the directional permeability is $K_d=\mathbf d^T\mathbf K\mathbf d$ and its logarithmic stress sensitivity decomposes exactly as

$$S_d=-\frac{\partial\ln K_d}{\partial\sigma}=\sum_e w_{e,d}c_e, \qquad
w_{e,d}=\frac{g_e(Z_e\mathbf d)^2}{\sum_j g_j(Z_j\mathbf d)^2}.$$

Summing $w_{e,d}c_e$ over the edges of a labeled fracture gives its contribution $J_{F,d}$ to directional stress sensitivity, while background edges complete the sum. Under no-flow lateral boundaries (`segmentation_study/ct_network.py` and `endpoint_solver.py`), the interior pressure field likewise minimizes viscous dissipation and the same additive decomposition holds for apparent axial permeability $K_{\mathrm{app},d}$ and sensitivity $S_{\mathrm{app},d}$.

### Voxel discretization

`graph_from_labels` constructs an explicit finite-volume graph from an integer array in `(z, y, x)` order, while `CondensedVoxel` eliminates interior face nodes algebraically and recovers exact half-edge dissipations from interface fluxes. In `coal_sensitive.py`, exterior faces carry linear boundary pressures; the routines in `segmentation_study/` support both linear boundary pressure on all faces and zero normal flux on the four lateral faces.

## Verification and benchmarks

The five verification cases in `run_examples.py` use **synthetic** inputs specified directly in this repository:

| Case | Reference check | Purpose |
|---|---|---|
| Two channels in series | Reciprocal resistance sum and resistance-weighted sensitivity | Verify bottleneck control and flow redistribution |
| Two channels in parallel | Conductance sum and conductance-weighted sensitivity | Verify parallel flow paths |
| Homogeneous voxel volume | $\mathbf K=k\mathbf I$ | Verify discretization, units, and boundary treatment |
| Heterogeneous voxel volume | Explicit graph vs. condensed voxel solver; finite differences | Verify tensor derivatives and individual fracture contributions |
| Specimen component separation | Reconstructed bulk permeability and derivative | Verify separation of fracture and background functions |

Additional unit tests (`test_coal_sensitive.py`) verify flow conservation, boundary work vs. internal dissipation, tensor symmetry and positive semidefiniteness, disconnected components, coordinate transformations, one-sided knot derivatives, contribution closure, and the CLI. See [`VALIDATION.md`](VALIDATION.md) for verification tolerances and outputs.

## Subvolume datasets and segmentation study

- [`real_cases/`](real_cases/README.md) contains two downsampled $20^3$-voxel subvolumes (`100/F007` and `60/F039`), shared calibration curves, and 212-subvolume endpoint tables under linear boundary pressure.
- [`segmentation_study/`](segmentation_study/README.md) contains the native-resolution MAD–Otsu, fixed-interval, 3-D multiscale Hessian, and local adaptive segmentation routines (`ct_network.py`), linear vs. no-flow lateral boundary comparisons across all 212 subvolumes, heterogeneous dual-function and permeability-contrast tests, same-resolution nested scaling and oversampling benchmarks, matched voxel-removal controls, derived binary masks (`r07_geometry.npz` and `f172_geometry.npz`), and scripts reproducing Table VI and Supplementary Tables S8 and S9.

Complete raw CT volumes and laboratory records remain outside this repository and are available from the corresponding author upon reasonable request under applicable data agreements.

## Using your own data

For an explicit graph, follow [`example_case.json`](example_case.json):

| Field | Meaning / unit |
|---|---|
| `coordinates_m` | Node coordinates, $N\times3$, meters |
| `edges` | Zero-based node pairs, $M\times2$ |
| `boundary` | Boolean mask identifying prescribed-pressure boundary nodes |
| `g0_m3_Pa_s` | Reference conductance at `reference_MPa`, m³ Pa⁻¹ s⁻¹ |
| `response_classes` | Key in `responses` assigned to each edge |
| `fracture_ids` | Physical fracture identifier per edge (`null` for background) |
| `volume_m3` | Modeled domain volume, m³ |
| `viscosity_Pa_s` | Dynamic viscosity, Pa s |
| `responses` | Stress knots (MPa) and permeability values in one consistent unit |
| `stress_path_MPa` | Nondecreasing first-loading path starting at `reference_MPa` |
| `directions` | Named nonzero direction vectors (normalized internally) |

For a labeled voxel array:

```python
import numpy as np
from coal_sensitive import PhasePrior, graph_from_labels, solve

labels = np.zeros((4, 5, 6), dtype=int)
labels[:, 2, :] = 1
phases = {
    0: PhasePrior("background", 2e-14, None, "synthetic background"),
    1: PhasePrior("fracture", 8e-13, "F1", "synthetic fracture plane"),
}
graph = graph_from_labels(labels, [1e-3, 1e-3, 1e-3], phases, 1e-3)
solution = solve(graph)
print(solution.permeability_m2)
```

## Repository layout

| Path | Contents |
|---|---|
| `coal_sensitive.py` | Core explicit-graph and face-eliminated voxel solvers, calibration, and CLI |
| `test_coal_sensitive.py` | Automated numerical and input-validation unit tests |
| `run_examples.py` | Five synthetic verification benchmarks |
| `example_case.json`, `expected_series.json` | Standalone series-network benchmark and analytical reference |
| `real_cases/` | Downsampled subvolumes (`100/F007`, `60/F039`), calibration data, and 212-subvolume summaries |
| `segmentation_study/` | Native-resolution CT segmentation, boundary-condition comparisons, R07 and 100/F172 reproduction scripts, derived `.npz` masks, and summary tables |
| `pyproject.toml`, `requirements.txt` | Package metadata and runtime dependencies |
| `VALIDATION.md` | Summary of automated checks and reproduction tolerances |
| `CITATION.cff`, `LICENSE` | Citation metadata and MIT license |

## Scope and limitations

The solvers assume linear, quasi-steady, single-phase Darcy flow on a fixed voxel topology during first loading, with stress entering through local conductance functions. Unloading hysteresis, sorption-induced matrix deformation, evolving fracture aperture topology, and multiphase transport are outside the scope of this release.

## Research context and citation

This repository accompanies the manuscript *Effects of X-Ray CT Segmentation on Attributing the Stress Sensitivity of Coal Permeability to Individual Fractures* by Yu Fang, Minjun Chen, Xueni Chen, Yan Chen, and Xin Wang.

Please cite this software with its release tag and commit identifier (GitHub's **Cite this repository** menu reads [`CITATION.cff`](CITATION.cff)). Corresponding author: **Yu Fang**, Southwest Petroleum University ([fangyu@swpu.edu.cn](mailto:fangyu@swpu.edu.cn)).

## License

Distributed under the [MIT License](LICENSE).
