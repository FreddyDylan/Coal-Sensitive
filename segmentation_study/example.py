"""Run the complete calculation on a synthetic 16-bit volume."""
import numpy as np
from ct_network import segment, filter_components, attribute, solve_x

rng = np.random.default_rng(452)
raw = rng.integers(16000, 20000, (16, 20, 24), dtype=np.uint16)
raw[7, 4:16, :] = 40000
raw[7, 8, 12] = 43500
reference = np.zeros_like(raw, dtype=int)
reference[7, 4:16, :8] = 1
reference[7, 4:16, 16:] = 2
mask, stats = segment(raw)
labels, _, info = attribute(mask, reference)
assert sorted(info["components_by_id"]) == [1, 2]
fixed, _ = filter_components((raw > 38000) & (raw <= 44000))
np.testing.assert_array_equal(fixed, mask)
widths = [np.ones(n) for n in raw.shape]
for sealed in [False, True]:
    args = (widths, [0.07, 1050.], [0.12, 0.42])
    baseline = solve_x(np.zeros_like(mask), *args, sealed_sides=sealed)
    np.testing.assert_allclose(baseline, [0.07, 0.12], rtol=1e-7)
    after = labels.copy()
    after[7, :, 12] = 0
    for name, geometry in [("intact", labels), ("gap", after)]:
        permeability, sensitivity, contributions = solve_x(
            geometry, *args, sealed_sides=sealed, contributions=True)
        print(name, "sealed" if sealed else "affine", "K (mD)", permeability,
              "S (1/MPa)", sensitivity, "fracture contributions (1/MPa)", contributions)
