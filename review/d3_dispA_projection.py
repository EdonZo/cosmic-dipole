#!/usr/bin/env python
"""REVIEWER A addendum: decompose Gate-D into the e_lock-parallel (1-dof) and perpendicular
(2-dof) tests, per weight treatment. This isolates how much of the Mahalanobis refutation is
carried by the axis where e_lock actually lives vs by the perpendicular (292,-18) feature.
Also: angles of the required (e_lock-true) systematic to each template ell=1; template
projections on e_hat_lock. Writes review/d3_dispA_projection.json."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
R = json.load(open(ROOT / "review/d3_dispA_rederive.json"))


def lb2vec(l, b):
    l, b = np.radians(l), np.radians(b)
    return np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])


def ang(u, v):
    u = np.asarray(u, float) / np.linalg.norm(u)
    v = np.asarray(v, float) / np.linalg.norm(v)
    return float(np.degrees(np.arccos(np.clip(u @ v, -1, 1))))


# rebuild C_DESI + E_lock exactly as in the main re-derivation
lines = (ROOT / "state/logs/desi_nulls/nulls_220001_10000.csv").read_text().splitlines()
V = np.array([[float(p) for p in ln.split(",")[2:5]] for ln in lines
              if ln and not ln.startswith("#") and not ln.startswith("key")])
C = np.cov(V.T)
E_LOCK_AMP = 0.010570300076160067
e_hat = lb2vec(224.75019056101777, 19.164941979431873)

# orthonormal basis {e_hat, u1, u2}
u1 = np.cross(e_hat, [0, 0, 1.0])
u1 /= np.linalg.norm(u1)
u2 = np.cross(e_hat, u1)
B = np.vstack([e_hat, u1, u2])          # rows = basis
Cb = B @ C @ B.T                        # covariance in the new basis
sig_par = float(np.sqrt(Cb[0, 0]))
C_perp = Cb[1:, 1:]
Cpi = np.linalg.inv(C_perp)

out = {"sigma_parallel_elock_axis": sig_par,
       "sqrt_eigs_C": [float(np.sqrt(x)) for x in np.linalg.eigvalsh(C)]}
rows = {}
for name, v in R["side_by_side_rederived"].items():
    y = np.array(v["y_vec"])
    yb = B @ y
    y_par = float(yb[0])
    y_perp = yb[1:]
    d_par = y_par - E_LOCK_AMP                       # parallel residual under e_lock-true
    z_par_deficit = d_par / sig_par                  # e_lock-true 1-dof test
    z_par_null = y_par / sig_par                     # no-e_lock 1-dof test
    chi2_perp = float(y_perp @ Cpi @ y_perp)         # perp consistency (e_lock has no perp part)
    p_perp = float(stats.chi2.sf(chi2_perp, 2))
    rows[name] = {
        "y_parallel": y_par, "y_perp_amp": float(np.linalg.norm(y_perp)),
        "z_parallel_vs_elock_true(deficit)": z_par_deficit,
        "p_parallel_vs_elock_true_2sided": float(2 * stats.norm.sf(abs(z_par_deficit))),
        "z_parallel_vs_zero": z_par_null,
        "chi2_perp_2dof": chi2_perp, "p_perp": p_perp,
    }
out["per_treatment"] = rows

# template projections on e_hat + angles of required systematic to template dirs
tmpl = R["template_ell1"]
tp = {}
for c, t in tmpl.items():
    tvec = t["amp"] * lb2vec(*t["apex_lb"])
    tp[c] = {"proj_on_ehat": float(tvec @ e_hat / t["amp"]),  # cosine
             "ang_to_elock_deg": ang(tvec, e_hat)}
out["template_geometry_vs_elock"] = tp

req = R["required_systematic_elock_true"]["PROTECTED_stripL1"]
S = req["S_amp"] * lb2vec(*req["S_apex_lb"])
out["S_req_protected"] = {
    "amp": req["S_amp"], "apex_lb": req["S_apex_lb"],
    "parallel_component": float(S @ e_hat),
    "ang_to_templates": {c: ang(S, lb2vec(*tmpl[c]["apex_lb"])) for c in tmpl},
}
S0amp = R["required_systematic_no_elock"]["PROTECTED_stripL1"]["S_amp"]
S0lb = R["required_systematic_no_elock"]["PROTECTED_stripL1"]["S_apex_lb"]
S0 = S0amp * lb2vec(*S0lb)
out["S_no_elock_protected"] = {
    "amp": S0amp, "apex_lb": S0lb, "parallel_component": float(S0 @ e_hat),
    "ang_to_templates": {c: ang(S0, lb2vec(*tmpl[c]["apex_lb"])) for c in tmpl},
}

(ROOT / "review/d3_dispA_projection.json").write_text(json.dumps(out, indent=2))
print(f"sigma_parallel(e_lock axis) = {sig_par:.6f}   sqrt-eigs C = {out['sqrt_eigs_C']}")
print(f"{'treatment':>34} {'y_par':>9} {'z_par(true)':>11} {'z_par(0)':>9} {'chi2_perp':>10} {'p_perp':>10}")
for k, v in rows.items():
    print(f"{k:>34} {v['y_parallel']:+9.5f} {v['z_parallel_vs_elock_true(deficit)']:+11.2f} "
          f"{v['z_parallel_vs_zero']:+9.2f} {v['chi2_perp_2dof']:10.1f} {v['p_perp']:10.2e}")
print("\ntemplate geometry vs e_lock:", json.dumps(tp, indent=1))
print("\nS_req(protected, e_lock-true):", json.dumps(out["S_req_protected"], indent=1))
print("S_no_elock(protected):", json.dumps(out["S_no_elock_protected"], indent=1))
