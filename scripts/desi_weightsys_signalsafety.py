#!/usr/bin/env python
"""WEIGHT_SYS SIGNAL-SAFETY TEST (VALIDATE; mocks only -- computes NOTHING new on real data).

THE QUESTION (D3 finding 76062485 caveat-1 / caveat-8): D3's refutation rests on DESI's
WEIGHT_SYS imaging weights, which are regression-derived, applied PRE-estimator, and NEVER
injection-validated by us. The A6/A7 dipole-protection guards only the ESTIMATOR templates, not
the catalog-level WEIGHT_SYS. The S9-S11 lesson (6227378d/a0c26117): a correction validated by
fitness/consistency ALONE can pass BY eating the signal; only injection-recovery WITH the
correction in the loop detects it.

METHOD: faithfully reconstruct the DESI linear imaging-weight procedure (regress pixel density
contrast on the 5 imaging templates EBV/PSFDEPTH_W1/STARDENS/PSFDEPTH_R/GALDEPTH_G; w = 1/model),
then run injection-recovery WITH that procedure in the loop: inject a known dipole into a
DESI-footprint clustering+Poisson mock, DERIVE WEIGHT_SYS on the injected mock (un-protected, as
DESI does), apply it, fit the D3 A6/A7 templated estimator, and measure how much of the injected
dipole survives. Compare to a DIPOLE-PROTECTED (ell>=2-only orthogonalized) version of the SAME
regression, and to a no-WEIGHT_SYS baseline.

Frozen D7-style grid: amps {0, D_kin, 2 D_kin, excess 0.0106, 0.015} x dirs {CMB, e_lock, NGP,
off-axis}. Verdict: <=5% amplitude bias & <=5deg apex at the science amplitude -> SIGNAL-SAFE,
D3 refutation stands. Material absorption -> quantify + project the D3 impact under a
dipole-protected weight, route to review.

Writes state/desi_weightsys_signalsafety.json (incremental). Blind-safe: mocks only.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import healpy as hp
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cosmic_dipole.surveys import CMB_APEX_VEC  # noqa: E402
from cosmic_dipole.sky import lb_to_unitvec, unitvec_to_lb, angsep_deg  # noqa: E402
from cosmic_dipole.templates import orthogonalize_against_dipole, fit_dipole_templated  # noqa: E402
from cosmic_dipole import desi  # noqa: E402

SYS_TEMPLATE_COLS = ["EBV", "PSFDEPTH_W1", "STARDENS", "PSFDEPTH_R", "GALDEPTH_G"]
SYNFAST_LMAX = 191
SEED = 230601
N_MOCK = int(sys.argv[1]) if len(sys.argv) > 1 else 200
WSYS_CLIP = (0.5, 2.0)              # realistic WEIGHT_SYS range (real DESI: [0.624,1.594])

# frozen amplitudes + directions (D7-style; includes e_lock + the locked excess 0.0106)
D_KIN_DESI = 0.0029065033373535873
E_LOCK_AMP = 0.010570300076160067
AMPS = [0.0, D_KIN_DESI, 2 * D_KIN_DESI, E_LOCK_AMP, 0.015]
E_LOCK_LB = (224.75019056101777, 19.164941979431873)
DIRS = {"CMB": (264.021, 48.253), "e_lock": E_LOCK_LB, "NGP": (0.0, 90.0),
        "off-axis": (330.0, -60.0)}

OUT = ROOT / "state" / "desi_weightsys_signalsafety.json"
t0 = time.time()


def derive_weight_sys(counts, comp, Tmat, pv, protect: bool):
    """Reconstruct the DESI linear imaging-weight: regress pixel density contrast on the imaging
    templates (randoms/comp-weighted), w = 1/(1+model). protect=True orthogonalizes the templates
    against [1,x,y,z] first (the dipole-protected ell>=2-only version)."""
    nbar = counts.sum() / comp.sum()
    delta = counts / (nbar * comp) - 1.0
    delta[~np.isfinite(delta)] = 0.0
    T = (np.column_stack([orthogonalize_against_dipole(Tmat[:, j], pv) for j in range(Tmat.shape[1])])
         if protect else Tmat)
    X = np.column_stack([np.ones(len(comp)), T])
    # comp-weighted least squares (randoms weight the regression, as DESI does)
    sw = np.sqrt(comp)
    coef, *_ = np.linalg.lstsq(X * sw[:, None], delta * sw, rcond=None)
    F = X @ coef                                    # predicted systematic contrast
    w = 1.0 / (1.0 + F)
    w = np.clip(w, *WSYS_CLIP)
    return w


def main():
    dg = desi.build_desi_geometry()
    geom = dg.geom
    pv = geom.pix_vecs
    comp = dg.completeness
    keep = dg.keep
    # standardized imaging templates (un-orthogonalized -- the real WEIGHT_SYS regressors)
    Tmat = np.column_stack([desi.load_hpmap_template(c, keep, comp) for c in SYS_TEMPLATE_COLS])
    # the D3 A6/A7 estimator's orthogonalized templates (dipole-protected, ell>=2)
    T_est = np.column_stack([orthogonalize_against_dipole(Tmat[:, j], pv)
                             for j in range(Tmat.shape[1])])
    nbar = dg.n_eff / comp.sum()
    base = nbar * comp
    cl = desi.fiducial_desi_clustering_cl(SYNFAST_LMAX)

    def fit_est(counts):
        return fit_dipole_templated(counts, pv, comp, T_est)["vec"]

    results = {}
    rng = np.random.default_rng(SEED)
    for dname, dlb in DIRS.items():
        u = lb_to_unitvec(*dlb)
        for amp in AMPS:
            dvec = amp * u
            rec_unprot, rec_prot, rec_none = [], [], []
            for _ in range(N_MOCK):
                np.random.seed(int(rng.integers(0, 2**31 - 1)))
                dgr = hp.synfast(cl, geom.nside, lmax=SYNFAST_LMAX)[keep]
                mean = base * (1.0 + dgr) * (1.0 + pv @ dvec)
                counts = rng.poisson(np.clip(mean, 0.0, None)).astype(float)
                # no-WEIGHT_SYS baseline (A6/A7 estimator only)
                rec_none.append(fit_est(counts))
                # un-protected WEIGHT_SYS (as DESI) -> A6/A7 estimator
                w_un = derive_weight_sys(counts, comp, Tmat, pv, protect=False)
                rec_unprot.append(fit_est(counts * w_un))
                # dipole-protected WEIGHT_SYS -> A6/A7 estimator
                w_pr = derive_weight_sys(counts, comp, Tmat, pv, protect=True)
                rec_prot.append(fit_est(counts * w_pr))
            key = f"{dname}|amp={amp:.5f}"
            results[key] = summarize(dvec, np.array(rec_none), np.array(rec_unprot),
                                     np.array(rec_prot), amp)
            r = results[key]
            print(f"  {key:>24}: unprot |D|frac={r['unprot_amp_frac']:.2f} "
                  f"apexbias={r['unprot_apex_deg']:.1f}  | prot frac={r['prot_amp_frac']:.2f} "
                  f"apex={r['prot_apex_deg']:.1f}  | none frac={r['none_amp_frac']:.2f}")
            OUT.write_text(json.dumps({"meta": meta(), "grid": results}, indent=2, default=float))
    # verdict at the science amplitudes (D_kin and the excess), averaged over dirs
    verdict(results)
    OUT.write_text(json.dumps({"meta": meta(), "grid": results, "VERDICT": VERDICT},
                              indent=2, default=float))
    print(f"\n[done] {time.time()-t0:.0f}s -> {OUT}")
    print(f"VERDICT: {VERDICT['signal_safe']}  -- {VERDICT['summary']}")


def summarize(dvec, none, unprot, prot, amp):
    a = float(np.linalg.norm(dvec))
    def stat(arr):
        med = np.median(arr, axis=0)
        amp_med = float(np.linalg.norm(med))
        frac = float(amp_med / a) if a > 0 else amp_med  # absolute resid if amp=0
        apex = float(angsep_deg(med, dvec)) if a > 0 else float("nan")
        # per-mock projection onto the injected axis (signed retention)
        if a > 0:
            proj = float(np.median(arr @ (dvec / a)) / a)
        else:
            proj = float(np.median(np.linalg.norm(arr, axis=1)))
        return amp_med, frac, apex, proj
    n_amp, n_frac, n_apex, n_proj = stat(none)
    u_amp, u_frac, u_apex, u_proj = stat(unprot)
    p_amp, p_frac, p_apex, p_proj = stat(prot)
    return {"inj_amp": a, "inj_lb": list(unitvec_to_lb(dvec / a)) if a > 0 else None,
            "none_amp": n_amp, "none_amp_frac": n_frac, "none_apex_deg": n_apex, "none_proj_frac": n_proj,
            "unprot_amp": u_amp, "unprot_amp_frac": u_frac, "unprot_apex_deg": u_apex, "unprot_proj_frac": u_proj,
            "prot_amp": p_amp, "prot_amp_frac": p_frac, "prot_apex_deg": p_apex, "prot_proj_frac": p_proj,
            "n_mock": N_MOCK}


VERDICT = {}


def verdict(results):
    # science amplitudes = D_kin and the excess 0.0106; average projection-retention over dirs
    for tag, amp in [("at_D_kin", D_KIN_DESI), ("at_excess", E_LOCK_AMP)]:
        rows = [v for k, v in results.items() if abs(v["inj_amp"] - amp) < 1e-9]
        VERDICT[tag] = {
            "unprot_proj_frac_mean": float(np.mean([r["unprot_proj_frac"] for r in rows])),
            "unprot_absorption_pct_mean": float(100 * (1 - np.mean([r["unprot_proj_frac"] for r in rows]))),
            "prot_proj_frac_mean": float(np.mean([r["prot_proj_frac"] for r in rows])),
            "none_proj_frac_mean": float(np.mean([r["none_proj_frac"] for r in rows])),
            "unprot_apex_deg_mean": float(np.mean([r["unprot_apex_deg"] for r in rows])),
        }
    # e_lock-direction excess (the decisive number for the D3 refutation)
    el = results[f"e_lock|amp={E_LOCK_AMP:.5f}"]
    VERDICT["e_lock_excess_decisive"] = {
        "unprot_proj_frac": el["unprot_proj_frac"],
        "unprot_absorption_pct": float(100 * (1 - el["unprot_proj_frac"])),
        "unprot_apex_deg": el["unprot_apex_deg"],
        "prot_proj_frac": el["prot_proj_frac"],
        "interpretation": ("if a real e_lock-aligned excess dipole had been present in DESI, the "
                           "un-protected WEIGHT_SYS would retain only this fraction -- the rest is "
                           "eaten, leaving a residual that mimics a refutation."),
    }
    absorp = VERDICT["at_excess"]["unprot_absorption_pct_mean"]
    el_absorp = VERDICT["e_lock_excess_decisive"]["unprot_absorption_pct"]
    safe = bool(abs(absorp) <= 5.0 and VERDICT["at_excess"]["unprot_apex_deg_mean"] <= 5.0)
    VERDICT["signal_safe"] = "SIGNAL-SAFE" if safe else "NOT-SIGNAL-SAFE (WEIGHT_SYS absorbs ell=1)"
    VERDICT["summary"] = (
        f"un-protected WEIGHT_SYS absorbs {absorp:.0f}% of an excess-amplitude dipole on average "
        f"({el_absorp:.0f}% toward e_lock); dipole-protected version retains "
        f"{VERDICT['at_excess']['prot_proj_frac_mean']*100:.0f}%. "
        + ("Signal-safe: D3 refutation stands at full strength." if safe else
           "WEIGHT_SYS is NOT dipole-protected and demonstrably eats ell=1 -> the D3 refutation is "
           "confounded; route the NOT-CONFIRMED-vs-UNCLASSIFIED disposition to independent review."))


def meta():
    return {"test": "WEIGHT_SYS signal-safety injection-recovery (mocks only)", "n_mock": N_MOCK,
            "seed": SEED, "amps": AMPS, "dirs": {k: list(v) for k, v in DIRS.items()},
            "wsys_clip": list(WSYS_CLIP), "templates": SYS_TEMPLATE_COLS,
            "method": ("faithful linear DESI imaging-weight: comp-weighted regression of pixel "
                       "density contrast on the 5 standardized imaging templates, w=1/(1+model), "
                       "clipped; un-protected (real DESI) vs dipole-protected (ell>=2-only) vs none. "
                       "Recovery via the D3 A6/A7 templated estimator. FIDELITY CAVEAT: real DESI "
                       "DR1 QSO used SYSNet/regressis (nonlinear, more templates); a nonlinear "
                       "method on un-protected templates absorbs AT LEAST as much ell=1 -> this "
                       "linear reconstruction is a LOWER BOUND on the absorption."),
            "cites": ["D3 finding 76062485 caveat-1/8", "A11 0d7db6a7", "A12 bf1c0c10",
                      "D2 a95dfc80", "S10 signal-safety 6227378d", "S12 A6/A7-safe a0c26117"]}


if __name__ == "__main__":
    main()
