"""Reproduce Table VI from the two registered R07 binary masks."""
import argparse
import csv
from pathlib import Path

import numpy as np

from ct_network import solve_x


def main():
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("geometry", type=Path, nargs="?", default=root / "r07_geometry.npz")
    args = parser.parse_args()
    with (root / "r07_boundaries.csv").open() as stream:
        targets = {
            (int(r["padding_voxels"]), r["boundary"]): r
            for r in csv.DictReader(stream)
            if float(r["fracture_permeability_multiplier"]) == 1
        }
    with np.load(args.geometry, allow_pickle=False) as data:
        np.testing.assert_array_equal(data["mask_original"], data["mask_extended"][6:-6, 6:-6, 6:-6])
        for name, padding in [("original", 0), ("extended", 6)]:
            mask = data["mask_" + name]
            indices = tuple((data["cut_local_zyx"] + padding).T)
            assert mask.dtype == bool and mask[indices].all()
            cut = mask.copy()
            cut[indices] = False
            widths = [data[f"{name}_width_{axis}"] for axis in "zyx"]
            parameters = widths, data["permeabilities_mD"], data["sensitivities_per_MPa"]
            for boundary in ("affine", "sealed"):
                whole, removed = [
                    solve_x(volume, *parameters, sealed_sides=(boundary == "sealed"))
                    for volume in (mask, cut)
                ]
                delta = 100 * (1 - removed / whole)
                expected = targets[padding, boundary]
                fields = ["intact_K_mD", "intact_S_per_MPa", "cut_K_mD", "cut_S_per_MPa",
                          "K_decrease_percent", "S_decrease_percent"]
                np.testing.assert_allclose(np.r_[whole, removed, delta],
                                           [float(expected[k]) for k in fields], rtol=2e-6, atol=1e-8)
                print(f"{name:8} {boundary:6}  K decrease {delta[0]:.6f}%  S decrease {delta[1]:.6f}%")


if __name__ == "__main__":
    main()
