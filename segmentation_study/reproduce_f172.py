"""Reconstruct Table S8 contributions and, with --geometry, solve the 3-D flow problem."""
import argparse
import csv
import json
from pathlib import Path
from math import isclose

ROOT = Path(__file__).resolve().parent


def read_rows(filename):
    with (ROOT / filename).open(encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def check(actual, expected, partition):
    if not isclose(actual, expected, rel_tol=1e-8, abs_tol=1e-12):
        raise ValueError(f"{partition}: {actual} differs from {expected}")


def main(geometry):
    expected = {}
    for r in read_rows("boundary_rankings.csv"):
        if (r["scan"], r["window"], r["axis"], r["pressure_boundary"]) == ("core100", "F172", "x", "all_face_affine"):
            j = json.loads(r["J_by_label_per_MPa"])
            expected[r["segmentation"]] = (float(r["K_mD"]), float(r["S_per_MPa"]), j["171"], j["172"])
    for r in read_rows("f172_label_boundary.csv"):
        expected[r["variant"]] = tuple(float(r[key]) for key in ("Kx_mD", "Sx_per_MPa", "J171_per_MPa", "J172_per_MPa"))
    rows = read_rows("f172_dissipation.csv")
    if len(expected) != 21 or len(rows) != 21 or {r["partition"] for r in rows} != set(expected):
        raise ValueError("Expected three segmentations and 18 fixed-mask partitions.")
    for r in rows:
        name = r["partition"]
        wb, wa, wc, sb, sf = (float(r[key]) for key in ("W_background", "W_F171", "W_F172", "s_background_per_MPa", "s_fracture_per_MPa"))
        ja, jc = wa * sf, wc * sf
        sensitivity = wb * sb + ja + jc
        for actual, target in zip((wb + wa + wc, sensitivity, ja, jc), (1, *expected[name][1:])):
            check(actual, target, name)
        print(f"{name:32s}  S={sensitivity:.5f}  delta J={ja-jc:+.5f}  first=F{171 if ja > jc else 172}")
    if geometry:
        import numpy as np
        from ct_network import solve_x
        with np.load(geometry, allow_pickle=False) as data:
            widths = [data["widths_" + axis] for axis in "zyx"]
            for name, values in expected.items():
                key = "tie171_baseline" if name == "adaptive" else name
                k, s, j = solve_x(data[key], widths, data["permeabilities_mD"], data["sensitivities_per_MPa"], sealed_sides=False, contributions=True)
                for actual, target in zip((k, s, j[171], j[172]), values):
                    check(actual, target, name)
        print("Verified K, S and both fracture contributions from the 3-D label arrays.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geometry", type=Path, help="path to f172_geometry.npz")
    main(parser.parse_args().geometry)
