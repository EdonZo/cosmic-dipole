#!/usr/bin/env python
"""Session-3 re-validation RECOVER (kill-and-recover half) for amendments A1 + A2.

Reads the on-disk revalidation logs and:
  * applies the A1 amended D7 acceptance (vector gate all amps; magnitude/apex gate amp>=D_kin)
    and reports per-grid-point statistics + the overall PASS/FAIL;
  * applies the A2 tail models (generalized-chi + GP-POT), reports KS/AD GoF, the corrected
    5-sigma threshold T5 with uncertainty, and the power forecast vs the Secrest-level excess.

Usage: python scripts/revalidate_recover.py [--json OUT.json]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.acceptance import (  # noqa: E402
    MAGNITUDE_GATE_MIN_AMP_FACTOR,
    VECTOR_GATE_NSIGMA,
    GridPointResult,
    d7_passes,
    evaluate_grid_point,
)
from cosmic_dipole.constants import D_KIN_FIDUCIAL, RECOVERY_BIAS_MAX  # noqa: E402
from cosmic_dipole.sky import build_geometry, lb_to_unitvec  # noqa: E402
from cosmic_dipole.tail import GOF_P_MIN, validate_tail  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
LOG_DIR = ROOT / "state" / "logs"
GRID_LOG = LOG_DIR / "revalidation_grid.log"
NULL_LOG = LOG_DIR / "revalidation_null.log"
SECREST_EXCESS = 0.01554 - D_KIN_FIDUCIAL  # ~8.3e-3, literature excess over the kinematic dipole


def recover_grid() -> tuple[list[GridPointResult], bool]:
    rows = np.genfromtxt(GRID_LOG, delimiter=",", names=True, comments="#", encoding="utf-8")
    results = []
    for dir_idx in sorted(set(rows["dir_idx"].astype(int))):
        sel_d = rows["dir_idx"] == dir_idx
        for amp_factor in sorted(set(rows["amp_factor"][sel_d])):
            sel = sel_d & (rows["amp_factor"] == amp_factor)
            l_inj = float(rows["l_inj"][sel][0]); b_inj = float(rows["b_inj"][sel][0])
            d_true = float(np.median(rows["D_true"][sel]))
            true_vec = d_true * lb_to_unitvec(l_inj, b_inj)
            rec_vecs = np.column_stack([rows["vx"][sel], rows["vy"][sel], rows["vz"][sel]])
            rec_lb = np.column_stack([rows["l_rec"][sel], rows["b_rec"][sel]])
            results.append(evaluate_grid_point(
                true_vec, rec_vecs, rows["amp_deb"][sel], rec_lb,
                float(amp_factor), int(dir_idx)))
    return results, d7_passes(results)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", type=str, default=None)
    args = ap.parse_args()

    results, passed = recover_grid()
    print("=== A1 AMENDED D7 INJECTION-RECOVERY ===")
    print(f"vector gate: |z|<= {VECTOR_GATE_NSIGMA} (all amps); "
          f"magnitude/apex gate: amp_factor >= {MAGNITUDE_GATE_MIN_AMP_FACTOR}")
    print(f"{'dir':>3} {'amp':>5} {'D_true':>10} {'max|z|':>7} {'vec':>4} "
          f"{'frac_bias':>10} {'apex':>6} {'mag':>4}")
    for r in results:
        fb = "    -    " if np.isnan(r.frac_bias) else f"{r.frac_bias:+.4f}"
        ae = "  -  " if np.isnan(r.apex_err_deg) else f"{r.apex_err_deg:5.2f}"
        print(f"{r.dir_idx:>3} {r.amp_factor:>5.2f} {r.d_true:>10.3e} {r.max_abs_z:>7.2f} "
              f"{'OK' if r.vector_pass else 'XX':>4} {fb:>10} {ae:>6} "
              f"{('OK' if r.magnitude_pass else 'XX') if r.magnitude_applies else '-':>4}")
    worst_z = max(r.max_abs_z for r in results)
    in_scope = [r for r in results if r.magnitude_applies]
    worst_bias = max(abs(r.frac_bias) for r in in_scope)
    worst_apex = max(r.apex_err_deg for r in in_scope)
    print(f"\nworst |z| (vector) = {worst_z:.2f} (thr {VECTOR_GATE_NSIGMA}); "
          f"worst |frac bias| (amp>=Dkin) = {worst_bias:.4f} (thr {RECOVERY_BIAS_MAX}); "
          f"worst apex = {worst_apex:.2f} deg")
    print(f"A1 D7 GATE: {'PASS' if passed else 'FAIL'}")

    # --- A2 tail ---
    null = np.genfromtxt(NULL_LOG, delimiter=",", names=True, comments="#", encoding="utf-8")
    t = np.asarray(null["T"], float)
    geom = build_geometry()
    tv = validate_tail(t, geom)

    print("\n=== A2 TAIL VALIDATION ===")
    print(f"n_nulls={len(t)}  eigen-sigmas (sqrt lam) = "
          f"{', '.join(f'{np.sqrt(x):.3e}' for x in tv.lam)}")
    print(f"generalized-chi: KS stat={tv.genchi_ks[0]:.4f} p={tv.genchi_ks[1]:.3f} "
          f"AD={tv.genchi_ad:.3f}  -> {'PASS' if tv.genchi_pass else 'FAIL'} (p>={GOF_P_MIN})")
    print(f"GP-POT (u@{tv.pot['u']:.3e}, c={tv.pot['c']:+.3f}, n_exc={tv.pot['n_exc']}): "
          f"KS p={tv.pot_ks[1]:.3f} -> {'PASS' if tv.pot_pass else 'FAIL'}")
    print(f"T5(gen-chi) = {tv.t5_genchi:.4e}")
    print(f"T5(GP-POT)  = {tv.t5_pot:.4e} +/- {tv.t5_pot_boot_std:.2e} (boot)")
    print(f"T5 model spread (gen-chi vs POT) = {tv.t5_spread:.2e}")
    print(f"A2 GoF GATE (both pass): {'PASS' if tv.both_pass else 'FAIL'}")

    # --- power forecast ---
    t5 = tv.t5_genchi
    t5_hi = max(tv.t5_genchi, tv.t5_pot) + tv.t5_pot_boot_std  # conservative upper edge
    print("\n=== POWER FORECAST (5-sigma-global) ===")
    print(f"detectable excess @5sigma (gen-chi) = {t5:.4e}  "
          f"(conservative upper {t5_hi:.4e})")
    print(f"Secrest-level excess |D_obs-D_kin| ~ {SECREST_EXCESS:.4e}")
    verdict = "PRELIM (below 5-sigma threshold)" if SECREST_EXCESS < t5 else "RESULT-eligible"
    print(f"-> literature excess lands: {verdict}")

    if args.json:
        out = {
            "a1": {"d7_pass": passed, "worst_abs_z": worst_z,
                   "worst_frac_bias_in_scope": worst_bias, "worst_apex_in_scope": worst_apex,
                   "points": [r.__dict__ for r in results]},
            "a2": {"lam": list(tv.lam), "genchi_ks": list(tv.genchi_ks),
                   "genchi_ad": tv.genchi_ad, "genchi_pass": tv.genchi_pass,
                   "pot": tv.pot, "pot_ks": list(tv.pot_ks), "pot_pass": tv.pot_pass,
                   "t5_genchi": tv.t5_genchi, "t5_pot": tv.t5_pot,
                   "t5_pot_boot_std": tv.t5_pot_boot_std, "t5_spread": tv.t5_spread,
                   "both_pass": tv.both_pass},
            "power": {"t5_genchi": t5, "t5_conservative": t5_hi,
                      "secrest_excess": SECREST_EXCESS, "verdict": verdict},
        }
        Path(args.json).write_text(json.dumps(out, indent=2, default=float))
        print(f"\nwrote {args.json}")


if __name__ == "__main__":
    main()
