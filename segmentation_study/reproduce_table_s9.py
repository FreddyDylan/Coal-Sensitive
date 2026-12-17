"""Reproduce Table S9 (heterogeneous dual-function 100/F172 and calibration checks).

Runs offline from first_loading.csv, f172_geometry.npz, r07_geometry.npz,
f172_heterogeneous.csv, and endpoint_solver.py in the same directory.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

import endpoint_solver as es

ROOT = Path(__file__).resolve().parent

SPECIMEN_GEOMETRY = {
    "BX-2": (0.25, 24.78),
    "BX-4": (0.25, 24.81),
    "BX-8": (0.42, 26.01),
}


def area_fraction(width_mm, diameter_mm):
    eta = width_mm / diameter_mm
    return float((2.0 / np.pi) * (eta * np.sqrt(1.0 - eta**2) + np.arcsin(eta)))


def load_first_loading():
    curves = {}
    with (ROOT / "first_loading.csv").open(encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            curves.setdefault(row["sample"], []).append(
                (float(row["stress_MPa"]), float(row["K_mD"]))
            )
    for key in curves:
        curves[key].sort()
    return curves


def eval_piecewise_loglinear(points, stress):
    xs = np.array([p[0] for p in points], dtype=float)
    ys = np.log(np.array([p[1] for p in points], dtype=float))
    idx = int(np.searchsorted(xs, stress, side="right") - 1)
    idx = min(max(idx, 0), len(xs) - 2)
    slope = -(ys[idx + 1] - ys[idx]) / (xs[idx + 1] - xs[idx])
    k_val = float(np.exp(ys[idx] - slope * (stress - xs[idx])))
    return k_val, float(slope)


def eval_smooth_fit(points, stress, mode):
    xs = np.array([p[0] for p in points], dtype=float)
    ys = np.log(np.array([p[1] for p in points], dtype=float))
    if mode == "pchip":
        interp = PchipInterpolator(xs, ys)
        return float(np.exp(interp(stress))), float(-interp.derivative()(stress))
    if mode == "quad":
        coeffs = np.polyfit(xs, ys, 2)
        return float(np.exp(np.polyval(coeffs, stress))), float(-(2.0 * coeffs[0] * stress + coeffs[1]))
    if mode == "exp":
        coeffs = np.polyfit(xs, ys, 1)
        return float(np.exp(np.polyval(coeffs, stress))), float(-coeffs[0])
    raise ValueError(f"Unknown fit mode: {mode}")


def separate_fracture(k_obs, s_obs, k_bg, s_bg, f_area):
    k_f = (k_obs - (1.0 - f_area) * k_bg) / f_area
    s_f = (k_obs * s_obs - (1.0 - f_area) * k_bg * s_bg) / (k_obs - (1.0 - f_area) * k_bg)
    return float(k_f), float(s_f)


def main():
    curves = load_first_loading()
    k_b20, s_b20 = eval_piecewise_loglinear(curves["BX-5"], 20.0)
    local_20 = {"BX-5": (k_b20, s_b20)}
    for spec, (w_mm, d_mm) in SPECIMEN_GEOMETRY.items():
        ko, so = eval_piecewise_loglinear(curves[spec], 20.0)
        local_20[spec] = separate_fracture(ko, so, k_b20, s_b20, area_fraction(w_mm, d_mm))

    with np.load(ROOT / "f172_geometry.npz", allow_pickle=False) as f172_npz:
        widths_f172 = [f172_npz["widths_" + a] for a in "zyx"]
        f172_arrays = {
            k: f172_npz[k]
            for k in f172_npz.files
            if not k.startswith("widths_") and k not in ("permeabilities_mD", "sensitivities_per_MPa")
        }

    with np.load(ROOT / "r07_geometry.npz", allow_pickle=False) as r07_npz:
        r07_mask = r07_npz["mask_original"].astype(bool)
        r07_widths = [r07_npz["original_width_" + a] for a in "zyx"]
        r07_cut = r07_mask.copy()
        r07_cut[tuple(r07_npz["cut_local_zyx"].T)] = False

    # Part 1: Verify all 100 rows of f172_heterogeneous.csv (5 configs x 20 partitions)
    config_map = {
        "Homogeneous (BX-2 / BX-2)": (local_20["BX-2"], local_20["BX-2"]),
        "Heterogeneous A (F171=BX-2, F172=BX-4)": (local_20["BX-2"], local_20["BX-4"]),
        "Heterogeneous B (F171=BX-4, F172=BX-2)": (local_20["BX-4"], local_20["BX-2"]),
        "Heterogeneous C (F171=BX-2, F172=BX-8)": (local_20["BX-2"], local_20["BX-8"]),
        "Heterogeneous D (F171=BX-8, F172=BX-2)": (local_20["BX-8"], local_20["BX-2"]),
    }

    with (ROOT / "f172_heterogeneous.csv").open(encoding="utf-8-sig") as stream:
        het_rows = list(csv.DictReader(stream))
    assert len(het_rows) == 100, f"Expected 100 rows in f172_heterogeneous.csv, got {len(het_rows)}"

    print("Table S9 (top): Heterogeneous dual-function 100/F172 verification")
    summary_by_cfg = {}
    for row in het_rows:
        cfg = row["config"]
        part = row["partition"]
        (k171, s171), (k172, s172) = config_map[cfg]
        lab = f172_arrays[part]
        kcell = np.full(lab.shape, k_b20, dtype=float)
        m171 = lab == 171
        m172 = lab == 172
        kcell[m171] = k171
        kcell[m172] = k172
        K, wgt = es.solve(kcell, widths_f172, "x", "affine")
        j171 = float(wgt[m171].sum() * s171)
        j172 = float(wgt[m172].sum() * s172)
        jb = float(wgt[lab == 0].sum() * s_b20)
        S = j171 + j172 + jb
        leader = "F171" if j171 > j172 else "F172"
        np.testing.assert_allclose(
            [K, S, j171, j172, jb],
            [float(row["K_mD"]), float(row["S_per_MPa"]), float(row["J171"]), float(row["J172"]), float(row["Jb"])],
            rtol=1e-6, atol=1e-9,
        )
        assert leader == row["leader"], f"Leader mismatch for {cfg} / {part}"
        summary_by_cfg.setdefault(cfg, []).append((part, K, S, leader))

    for cfg in config_map:
        items = summary_by_cfg[cfg]
        p18 = [t for t in items if t[0] not in ("native_reference", "reference_interval_seed_free")]
        ks = [t[1] for t in p18]
        ss = [t[2] for t in p18]
        n172 = sum(1 for t in p18 if t[3] == "F172")
        print(
            f"  {cfg:40s}  Kx={min(ks):.2f}-{max(ks):.2f} mD ({100*(max(ks)-min(ks))/min(ks):.1f}%)  "
            f"Sx={min(ss):.4f}-{max(ss):.4f} ({100*(max(ss)-min(ss))/min(ss):.1f}%)  F172={n172}/18"
        )
    print("Verified all 100 rows of f172_heterogeneous.csv.")

    # Part 2: Verify all six calibration sensitivity variants on 100/F172 and 60/F039 (R07)
    f_bx2 = area_fraction(*SPECIMEN_GEOMETRY["BX-2"])
    k_b37, s_b37 = eval_piecewise_loglinear(curves["BX-5"], 3.7)
    k_o2_37, s_o2_37 = eval_piecewise_loglinear(curves["BX-2"], 3.7)
    k_f37, _ = separate_fracture(k_o2_37, s_o2_37, k_b37, s_b37, f_bx2)

    k_b10, s_b10 = eval_piecewise_loglinear(curves["BX-5"], 10.0)
    k_o2_10, s_o2_10 = eval_piecewise_loglinear(curves["BX-2"], 10.0)
    k_f10, s_f10 = separate_fracture(k_o2_10, s_o2_10, k_b10, s_b10, f_bx2)

    k_f20, s_f20 = local_20["BX-2"]
    r_cub = (k_f20 / k_f37) ** (1.0 / 3.0)
    k_fcub, s_fcub = k_f20 / r_cub, s_f20 * (2.0 / 3.0)

    variants = [
        ("Piecewise log-linear (20 MPa)", k_f20, k_b20, s_f20, s_b20),
        ("Constant inlet P (10 MPa)", k_f10, k_b10, s_f10, s_b10),
    ]
    for label, mode in [
        ("PCHIP monotone cubic (20 MPa)", "pchip"),
        ("Quadratic log-stress (20 MPa)", "quad"),
        ("Single exponential (20 MPa)", "exp"),
    ]:
        k5m, s5m = eval_smooth_fit(curves["BX-5"], 20.0, mode)
        k2m, s2m = eval_smooth_fit(curves["BX-2"], 20.0, mode)
        kfm, sfm = separate_fracture(k2m, s2m, k5m, s5m, f_bx2)
        variants.append((label, kfm, k5m, sfm, s5m))
    variants.append(("Cubic-law closure f(sigma) (20 MPa)", k_fcub, k_b20, s_fcub, s_b20))

    print("\nTable S9 (bottom): Calibration sensitivity verification (100/F172 and R07)")
    ref_lab = f172_arrays["native_reference"]
    mad_lab = f172_arrays["tie171_baseline"]
    for label, kf, kb, sf, sb in variants:
        r_ref = es.response(ref_lab > 0, kf, kb, sf, sb, widths_f172, "x", "affine", owners=ref_lab)
        r_mad = es.response(mad_lab > 0, kf, kb, sf, sb, widths_f172, "x", "affine", owners=mad_lab)
        lead_ref = "F171" if r_ref["owners"][171]["J"] > r_ref["owners"][172]["J"] else "F172"
        lead_mad = "F171" if r_mad["owners"][171]["J"] > r_mad["owners"][172]["J"] else "F172"
        assert lead_ref == "F172" and lead_mad == "F171", f"Expected F172->F171 reversal for {label}"
        ds_pct = 100.0 * (r_mad["S"] / r_ref["S"] - 1.0)
        assert abs(ds_pct) < 0.1, f"Unexpected |dS|={ds_pct:.4f}% for {label}"
        r_int = es.response(r07_mask, kf, kb, sf, sb, r07_widths, "x", "affine")
        r_cut = es.response(r07_cut, kf, kb, sf, sb, r07_widths, "x", "affine")
        dk_pct = 100.0 * (1.0 - r_cut["K"] / r_int["K"])
        print(
            f"  {label:36s}  contrast={kf/kb:7,.0f}  s_f={sf:.4f}  "
            f"F172={lead_ref}->{lead_mad} (dS={ds_pct:+.3f}%)  R07 dK={dk_pct:.2f}%"
        )
    print("Verified all six calibration variants on 100/F172 and 60/F039 (R07).")


if __name__ == "__main__":
    main()
