#!/usr/bin/env python
"""Injection-recovery + null RECOVER script (kill-and-recover half).

Reads the on-disk append-only logs written by ``injection_run.py`` and produces:
  * the per-grid-point recovery table (median amplitude bias + apex error) and the overall
    D7 PASS/FAIL against RECOVERY_BIAS_MAX / RECOVERY_APEX_ERR_MAX_DEG;
  * the null excess-statistic tail fit (chi_3 vs GEV), KS/AD goodness-of-fit, the bootstrap
    extrapolation uncertainty, and the detectable-excess-at-5-sigma amplitude.

Usage:
    python scripts/injection_recover.py [--json OUT.json]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.constants import (  # noqa: E402
    INJECTION_DIRECTIONS_LB,
    RECOVERY_APEX_ERR_MAX_DEG,
    RECOVERY_BIAS_MAX,
)
from cosmic_dipole.nulls import detectable_excess_at_5sigma, fit_tail  # noqa: E402
from cosmic_dipole.sky import angsep_deg, lb_to_unitvec  # noqa: E402

LOG_DIR = Path(__file__).resolve().parent.parent / "state" / "logs"
GRID_LOG = LOG_DIR / "injection_grid.log"
NULL_LOG = LOG_DIR / "null_T.log"


def _load(path: Path) -> np.ndarray:
    return np.genfromtxt(path, delimiter=",", names=True, comments="#", dtype=None,
                         encoding="utf-8")


def recover_grid() -> dict:
    rows = _load(GRID_LOG)
    out_points = []
    worst_bias = 0.0
    worst_apex = 0.0
    for dir_idx, (l_inj, b_inj) in enumerate(INJECTION_DIRECTIONS_LB):
        u_inj = lb_to_unitvec(l_inj, b_inj)
        sel_dir = rows["dir_idx"] == dir_idx
        for amp_factor in sorted(set(rows["amp_factor"][sel_dir])):
            sel = sel_dir & (rows["amp_factor"] == amp_factor)
            d_true = float(np.median(rows["D_true"][sel]))
            amp_rec = rows["amp_rec"][sel]
            med_amp = float(np.median(amp_rec))
            n = int(sel.sum())

            # median recovered direction (vector-mean of unit vectors, then renormalize)
            uvecs = np.array([lb_to_unitvec(l, b) for l, b in
                              zip(rows["l_rec"][sel], rows["b_rec"][sel])])
            mean_u = uvecs.mean(axis=0)
            apex_err = angsep_deg(mean_u, u_inj) if d_true > 0 else float("nan")

            if d_true > 0:
                frac_bias = (med_amp - d_true) / d_true
                worst_bias = max(worst_bias, abs(frac_bias))
                worst_apex = max(worst_apex, apex_err)
            else:
                frac_bias = float("nan")  # amp=0: report noise-floor amplitude, no fractional bias

            out_points.append({
                "dir_idx": dir_idx, "l_inj": l_inj, "b_inj": b_inj,
                "amp_factor": float(amp_factor), "D_true": d_true,
                "median_amp_rec": med_amp, "frac_bias": frac_bias,
                "apex_err_deg": apex_err, "n": n,
            })

    passed = (worst_bias <= RECOVERY_BIAS_MAX) and (worst_apex <= RECOVERY_APEX_ERR_MAX_DEG)
    return {"points": out_points, "worst_abs_frac_bias": worst_bias,
            "worst_apex_err_deg": worst_apex, "D7_PASS": passed}


def recover_tail() -> dict:
    rows = _load(NULL_LOG)
    t = np.asarray(rows["T"], float)
    tail = fit_tail(t)
    return {
        "n_nulls": int(len(t)),
        "T_mean": float(t.mean()), "T_std": float(t.std()), "T_max": float(t.max()),
        "chi3_scale": tail.chi3_scale,
        "gev_params": list(tail.gev_params),
        "ks_chi3_stat": tail.ks_chi3[0], "ks_chi3_p": tail.ks_chi3[1],
        "ad_chi3_stat": tail.ad_chi3,
        "detectable_excess_5sigma": detectable_excess_at_5sigma(tail),
        "t5_chi3": tail.t5_chi3, "t5_gev": tail.t5_gev,
        "t5_chi3_boot_std": tail.t5_chi3_boot_std,
        "sigma_model_spread_at_t5": tail.sigma_model_spread,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", type=str, default=None)
    args = ap.parse_args()

    grid = recover_grid()
    tail = recover_tail()

    print("=== D7 INJECTION-RECOVERY (grid) ===")
    print(f"{'dir':>3} {'amp/Dkin':>8} {'D_true':>11} {'med_rec':>11} "
          f"{'frac_bias':>10} {'apex_err':>9} {'n':>4}")
    for p in grid["points"]:
        fb = "    nan  " if np.isnan(p["frac_bias"]) else f"{p['frac_bias']:+.4f}"
        ae = "   nan " if np.isnan(p["apex_err_deg"]) else f"{p['apex_err_deg']:6.3f}"
        print(f"{p['dir_idx']:>3} {p['amp_factor']:>8.2f} {p['D_true']:>11.4e} "
              f"{p['median_amp_rec']:>11.4e} {fb:>10} {ae:>9} {p['n']:>4}")
    print(f"\nworst |frac bias| = {grid['worst_abs_frac_bias']:.4f} "
          f"(thr {RECOVERY_BIAS_MAX}); worst apex err = {grid['worst_apex_err_deg']:.3f} deg "
          f"(thr {RECOVERY_APEX_ERR_MAX_DEG})")
    print(f"D7 GATE: {'PASS' if grid['D7_PASS'] else 'FAIL'}")

    print("\n=== NULL EXCESS-STATISTIC TAIL ===")
    print(f"n_nulls={tail['n_nulls']}  T mean={tail['T_mean']:.4e} std={tail['T_std']:.4e} "
          f"max={tail['T_max']:.4e}")
    print(f"chi_3 scale={tail['chi3_scale']:.4e}  KS stat={tail['ks_chi3_stat']:.4f} "
          f"p={tail['ks_chi3_p']:.3f}  AD={tail['ad_chi3_stat']:.3f}")
    print(f"detectable excess @5sigma = {tail['detectable_excess_5sigma']:.4e}")
    print(f"  T5 chi_3 = {tail['t5_chi3']:.4e} +/- {tail['t5_chi3_boot_std']:.4e} (boot)")
    print(f"  T5 GEV   = {tail['t5_gev']:.4e}   sigma model-spread @T5 = "
          f"{tail['sigma_model_spread_at_t5']:.3f}")

    if args.json:
        Path(args.json).write_text(json.dumps({"grid": grid, "tail": tail}, indent=2))
        print(f"\nwrote {args.json}")


if __name__ == "__main__":
    main()
