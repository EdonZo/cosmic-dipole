#!/usr/bin/env python
"""D3 POST-UNBLINDING DIAGNOSTIC (forensic; NOT a verdict computation -- the blind is spent).

The headline (weights-ON, templated) DESI dipole = 0.00368 @ (289,-30) REFUTES E_lock; the
weights-OFF dipole = 0.0105 @ ~(217,5) CONFIRMS it (~= E_lock). This script decomposes WHY:
- plain vs templated estimator, on raw vs WEIGHT-weighted counts
- WEIGHT_SYS (imaging) vs WEIGHT_COMP (completeness) -- which weight removes the dipole
- Poisson-ML with robust convergence (L-BFGS + Nelder-Mead) -- is the 77deg D1 split real
- each dipole's angle to E_lock and to the CMB apex
Writes state/desi_d3_diagnostic.json. Pure characterization; changes no frozen number.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cosmic_dipole.surveys import CMB_APEX_VEC, SurveyNull  # noqa: E402
from cosmic_dipole.estimator import fit_dipole  # noqa: E402
from cosmic_dipole.sky import unitvec_to_lb, angsep_deg  # noqa: E402
from cosmic_dipole.templates import orthogonalize_against_dipole, fit_dipole_templated  # noqa: E402
from cosmic_dipole.finalize import fixed_projector  # noqa: E402
from cosmic_dipole import desi  # noqa: E402

SYS_TEMPLATE_COLS = ["EBV", "PSFDEPTH_W1", "STARDENS", "PSFDEPTH_R", "GALDEPTH_G"]

# E_lock (frozen 2-arm IR+NVSS excess vector) from the D3 run
E_LOCK_VEC = np.array([-0.007090798905596995, -0.007029235206124827, 0.003470110516601634])
E_LOCK_DIR = E_LOCK_VEC / np.linalg.norm(E_LOCK_VEC)


def ang_report(vec):
    v = np.asarray(vec, float)
    amp = float(np.linalg.norm(v))
    return {"amp": amp, "apex_lb": list(unitvec_to_lb(v / amp)),
            "ang_to_Elock_deg": float(angsep_deg(v, E_LOCK_DIR)),
            "ang_to_CMB_deg": float(angsep_deg(v, CMB_APEX_VEC))}


def main():
    out = {}
    d = desi.parse_desi()
    dg = desi.build_desi_geometry()
    geom = dg.geom
    pv = geom.pix_vecs
    comp = dg.completeness
    keep = dg.keep
    npix = hp.nside2npix(geom.nside)
    dpix = hp.ang2pix(geom.nside, np.asarray(d["l"], float), np.asarray(d["b"], float), lonlat=True)
    in_foot = keep[dpix]

    # per-pixel weighted maps for each weight choice
    def binmap(weights):
        return np.bincount(dpix, weights=weights, minlength=npix)[keep]

    counts_raw = np.bincount(dpix, minlength=npix).astype(float)[keep]
    w_full = np.asarray(d["w"], float)
    w_sys = np.asarray(d["w_sys"], float)
    w_comp = np.asarray(d["w_comp"], float)
    counts_w = binmap(w_full)
    counts_wsys = binmap(w_sys)             # imaging-systematics weight only
    counts_wcomp = binmap(w_comp)           # completeness weight only

    # templated projector (A6/A7) -- same as headline
    T = np.column_stack([orthogonalize_against_dipole(
        desi.load_hpmap_template(c, keep, comp), pv) for c in SYS_TEMPLATE_COLS])
    P = fixed_projector(geom, comp, T)

    def templated(counts):
        th = P @ counts
        return th[1:4] / th[0]

    def plain(counts):
        return fit_dipole(counts, geom).vec

    out["weight_stats"] = {
        "WEIGHT_median": float(np.median(w_full)), "WEIGHT_mean": float(np.mean(w_full)),
        "WEIGHT_SYS_median": float(np.median(w_sys)), "WEIGHT_SYS_mean": float(np.mean(w_sys)),
        "WEIGHT_SYS_min": float(w_sys.min()), "WEIGHT_SYS_max": float(w_sys.max()),
        "WEIGHT_COMP_median": float(np.median(w_comp)), "WEIGHT_COMP_mean": float(np.mean(w_comp)),
    }

    out["dipole_matrix"] = {
        "raw_plain": ang_report(plain(counts_raw)),
        "raw_templated": ang_report(templated(counts_raw)),
        "WEIGHTfull_plain": ang_report(plain(counts_w)),
        "WEIGHTfull_templated_HEADLINE": ang_report(templated(counts_w)),
        "WEIGHT_SYS_only_plain": ang_report(plain(counts_wsys)),
        "WEIGHT_SYS_only_templated": ang_report(templated(counts_wsys)),
        "WEIGHT_COMP_only_plain": ang_report(plain(counts_wcomp)),
        "WEIGHT_COMP_only_templated": ang_report(templated(counts_wcomp)),
    }

    # Poisson-ML with robust convergence (the 77deg D1 split -- is it real?)
    sn = SurveyNull("desi", geom, comp, dg.n_sources, desi.parse_desi() and
                    0.0029065033373535873 * CMB_APEX_VEC)
    c = comp

    def negll_plain(th):
        lnA, D = th[0], th[1:]
        lam = np.clip(np.exp(lnA) * c * (1.0 + pv @ D), 1e-12, None)
        return np.sum(lam - counts_w * np.log(lam))

    def negll_templated(th):
        lnA, rest = th[0], th[1:]
        X = np.column_stack([pv, T])
        lam = np.clip(np.exp(lnA) * c * (1 + X @ rest), 1e-9, None)
        return np.sum(lam - counts_w * np.log(lam))

    th0p = np.array([np.log(sn.nbar), *(0.0029065 * CMB_APEX_VEC)])
    ml_plain_lbfgs = minimize(negll_plain, th0p, method="L-BFGS-B").x[1:4]
    ml_plain_nm = minimize(negll_plain, th0p, method="Nelder-Mead",
                           options={"maxiter": 40000, "xatol": 1e-10, "fatol": 1e-8}).x[1:4]
    th0t = np.concatenate([[np.log(sn.nbar)], 0.0029065 * CMB_APEX_VEC, np.zeros(T.shape[1])])
    ml_templated_nm = minimize(negll_templated, th0t, method="Nelder-Mead",
                               options={"maxiter": 60000, "xatol": 1e-10, "fatol": 1e-8}).x[1:4]

    quad_templated = templated(counts_w)
    quad_plain = plain(counts_w)
    out["poisson_ml_convergence"] = {
        "quad_plain": ang_report(quad_plain),
        "quad_templated_HEADLINE": ang_report(quad_templated),
        "ML_plain_LBFGS": ang_report(ml_plain_lbfgs),
        "ML_plain_NelderMead": ang_report(ml_plain_nm),
        "ML_templated_NelderMead": ang_report(ml_templated_nm),
        "apex_quad_vs_ML_plain_lbfgs": float(angsep_deg(quad_plain, ml_plain_lbfgs)),
        "apex_quadT_vs_MLT_nm": float(angsep_deg(quad_templated, ml_templated_nm)),
    }

    # how much dipole does WEIGHT_SYS remove, in the E_lock direction?
    d_raw_T = templated(counts_raw)
    d_w_T = templated(counts_w)
    removed = d_raw_T - d_w_T
    out["weight_sys_removal"] = {
        "raw_templated_proj_on_Elock": float(d_raw_T @ E_LOCK_DIR),
        "weighted_templated_proj_on_Elock": float(d_w_T @ E_LOCK_DIR),
        "removed_vec": list(removed), "removed_amp": float(np.linalg.norm(removed)),
        "removed_proj_on_Elock": float(removed @ E_LOCK_DIR),
        "removed_apex_lb": list(unitvec_to_lb(removed / np.linalg.norm(removed))),
        "removed_ang_to_Elock_deg": float(angsep_deg(removed, E_LOCK_DIR)),
        "note": ("WEIGHT (incl WEIGHT_SYS imaging) removes a dipole of this amplitude/direction; "
                 "if it aligns with E_lock the imaging weights are EATING the candidate signal."),
    }

    (ROOT / "state" / "desi_d3_diagnostic.json").write_text(json.dumps(out, indent=2, default=float))
    # console
    print("=== DESI dipole stability matrix (amp @ apex; ang-to-Elock / ang-to-CMB) ===")
    for k, v in out["dipole_matrix"].items():
        print(f"  {k:>32}: {v['amp']:.5f} @ ({v['apex_lb'][0]:6.1f},{v['apex_lb'][1]:6.1f})  "
              f"Elock={v['ang_to_Elock_deg']:5.1f}  CMB={v['ang_to_CMB_deg']:5.1f}")
    print("\n=== Poisson-ML convergence (D1 cross-estimator) ===")
    pm = out["poisson_ml_convergence"]
    for k in ["quad_plain", "quad_templated_HEADLINE", "ML_plain_LBFGS", "ML_plain_NelderMead",
              "ML_templated_NelderMead"]:
        v = pm[k]
        print(f"  {k:>26}: {v['amp']:.5f} @ ({v['apex_lb'][0]:6.1f},{v['apex_lb'][1]:6.1f})  "
              f"Elock={v['ang_to_Elock_deg']:5.1f}")
    print(f"  apex quad-vs-ML (plain,LBFGS) = {pm['apex_quad_vs_ML_plain_lbfgs']:.1f}deg ; "
          f"quadT-vs-MLT (NM) = {pm['apex_quadT_vs_MLT_nm']:.1f}deg")
    print("\n=== WEIGHT_SYS removal ===")
    wr = out["weight_sys_removal"]
    print(f"  raw->weighted proj on E_lock: {wr['raw_templated_proj_on_Elock']:.5f} -> "
          f"{wr['weighted_templated_proj_on_Elock']:.5f}")
    print(f"  removed dipole = {wr['removed_amp']:.5f} @ {[round(x,1) for x in wr['removed_apex_lb']]} "
          f"(ang to E_lock {wr['removed_ang_to_Elock_deg']:.1f}deg)")
    print(f"  WEIGHT_SYS: median {out['weight_stats']['WEIGHT_SYS_median']:.3f} "
          f"[{out['weight_stats']['WEIGHT_SYS_min']:.3f},{out['weight_stats']['WEIGHT_SYS_max']:.3f}]")


if __name__ == "__main__":
    main()
