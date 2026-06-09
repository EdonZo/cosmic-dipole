#!/usr/bin/env python
"""Session 7b unblinding. Mode `fitness` = STEP 1 (A4 fitness, recorded before any dipole);
mode `dipole` = STEP 2-4 for arms that PASSED fitness only.

STEP ordering is enforced at the tool-call level: run `fitness`, brain_remember it, THEN run
`dipole` (which reads state/fitness_a4.json and refuses arms that did not pass).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.constants import CMB_APEX_L_DEG, CMB_APEX_B_DEG  # noqa: E402
from cosmic_dipole.estimator import fit_dipole  # noqa: E402
from cosmic_dipole.fitness import FITNESS_NSIGMA, fitness_check_p2  # noqa: E402
from cosmic_dipole.sky import angsep_deg, lb_to_unitvec, unitvec_to_lb  # noqa: E402
from cosmic_dipole.surveys import (  # noqa: E402
    CMB_APEX_VEC, SurveyNull, analytic_cov, d_kin_scalar, load_quaia_completeness,
    make_geometry, real_counts, reconstruct_catwise_mask,
)
from cosmic_dipole.tail import fit_pot, genchi_sf, t5_genchi  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
ECL_POLE_VEC = lb_to_unitvec(96.38, 29.81)  # north ecliptic pole in Galactic coords (scan-depth axis)
NGP_VEC = lb_to_unitvec(0.0, 90.0)


def build_sn(name, meta):
    if name == "catwise":
        geom, comp = make_geometry(reconstruct_catwise_mask(), None)
    else:
        sf, keep = load_quaia_completeness(); geom, comp = make_geometry(keep, sf)
    m = meta[name]
    return SurveyNull(name, geom, comp, m["n_sources"], np.array(m["dkin_central"]))


def poisson_mle(counts, sn):
    """D1 cross-check: Poisson-ML dipole. lambda_i = exp(lnA) c_i (1 + D.r_hat_i)."""
    c, P = sn.completeness, sn.geom.pix_vecs
    n = counts

    def negll_grad(th):
        lnA, D = th[0], th[1:]
        rd = P @ D
        lam = np.exp(lnA) * c * (1.0 + rd)
        lam = np.clip(lam, 1e-12, None)
        f = np.sum(lam - n * np.log(lam))
        common = (1.0 - n / lam)
        g = np.empty(4)
        g[0] = np.sum(common * lam)
        for k in range(3):
            g[k + 1] = np.sum(common * np.exp(lnA) * c * P[:, k])
        return f, g

    th0 = np.array([np.log(sn.nbar), *(sn.dkin_central)])
    res = minimize(negll_grad, th0, jac=True, method="L-BFGS-B")
    D = res.x[1:]
    return D, float(np.linalg.norm(D))


def run_fitness(meta):
    out = {}
    for name in ["catwise", "quaia"]:
        sn = build_sn(name, meta)
        fr = fitness_check_p2(sn, real_counts(name, sn.geom))
        out[name] = {"slope_ecl_P2": fr.slope_ecl, "slope_gal_P2": fr.slope_gal,
                     "sigma_ecl_null": fr.sigma_ecl_null, "sigma_gal_null": fr.sigma_gal_null,
                     "z_ecl": fr.z_ecl, "z_gal": fr.z_gal, "threshold": FITNESS_NSIGMA,
                     "PASS": fr.passes}
        print(f"=== {name.upper()} A4 fitness (P2 Legendre) ===")
        print(f"  ecliptic P2: z={fr.z_ecl:.2f} ({'ok' if fr.z_ecl<=FITNESS_NSIGMA else 'EXCEEDS 3sigma'})")
        print(f"  galactic P2: z={fr.z_gal:.2f} ({'ok' if fr.z_gal<=FITNESS_NSIGMA else 'EXCEEDS 3sigma'})")
        print(f"  -> {'PASS' if fr.passes else 'FAIL -> UNCLASSIFIED-by-unfitness'}")
    (ROOT / "state/fitness_a4.json").write_text(json.dumps(out, indent=2))
    print("\nwrote state/fitness_a4.json")


def run_dipole(meta):
    fit = json.load(open(ROOT / "state/fitness_a4.json"))
    a3 = json.load(open(ROOT / "state/x_alpha_dkin_a3.json"))
    out = {}
    apex_vecs = {}
    for name in ["catwise", "quaia"]:
        if not fit[name]["PASS"]:
            out[name] = {"status": "UNCLASSIFIED-by-unfitness (did not pass A4 fitness)"}
            print(f"{name}: SKIP (failed fitness)"); continue
        sn = build_sn(name, meta)
        counts = real_counts(name, sn.geom)
        f = fit_dipole(counts, sn.geom)
        lam = np.linalg.eigvalsh(analytic_cov(sn))
        sigma_mc = float(np.sqrt(np.sum(lam)))
        dkv = sn.dkin_central
        T = float(np.linalg.norm(f.vec - dkv))
        p = max(genchi_sf(T**2, lam), 1e-300)
        sigma = float(stats.norm.isf(p))
        # marginalized headline: real T vs the wider marginalized null tail (POT)
        Tmarg = np.genfromtxt(ROOT / f"state/logs/nulls_{name}_marg.log", delimiter=",",
                              names=True, comments="#", encoding="utf-8")["T"].astype(float)
        frac = float((Tmarg >= T).mean())
        if frac > 0:
            sig_marg = float(stats.norm.isf(frac))
        else:
            pm = fit_pot(Tmarg, 97)
            sig_marg = float(stats.norm.isf(max(stats.genpareto.sf(T - pm["u"], pm["c"],
                             scale=pm["scale"]) * pm["frac"], 1e-300)))
        # D1 Poisson-ML cross-check
        Dml, Dml_amp = poisson_mle(counts, sn)
        dD = float(np.linalg.norm(f.vec - Dml))
        tol = max(0.15 * f.amp_raw, sigma_mc)
        apex_sep_ml = angsep_deg(f.vec, Dml)
        d1_pass = bool(dD <= tol and apex_sep_ml <= 10.0)
        # significance-vs-x curve with the REAL dipole
        amed = a3[name]["alpha"]["median"]
        curve = [{"x": float(x), "sigma": float(stats.norm.isf(max(genchi_sf(
                  float(np.linalg.norm(f.vec - d_kin_scalar(float(x), amed) * CMB_APEX_VEC))**2, lam), 1e-300)))}
                 for x in np.round(np.arange(1.50, 2.001, 0.1), 2)]
        out[name] = {
            "status": "fitness PASS -> dipole computed",
            "D_amp_raw": f.amp_raw, "D_amp_debiased": f.amp_debiased,
            "apex_l": f.l_deg, "apex_b": f.b_deg, "D_kin": float(np.linalg.norm(dkv)),
            "excess_T": T, "sigma_genchi": sigma, "sigma_marginalized": sig_marg,
            "x_pin": a3[name]["x_central"],
            "D1_poisson_ml_amp": Dml_amp, "D1_vec_diff": dD, "D1_tol": tol,
            "D1_apex_sep_deg": apex_sep_ml, "D1_PASS": d1_pass,
            "apex_sep_CMB_deg": angsep_deg(f.vec, CMB_APEX_VEC),
            "apex_sep_ecliptic_pole_deg": angsep_deg(f.vec, ECL_POLE_VEC),
            "apex_sep_NGP_deg": angsep_deg(f.vec, NGP_VEC),
            "sigma_vs_x_curve": curve,
        }
        apex_vecs[name] = f.vec
        print(f"\n=== {name.upper()} UNBLINDED ===")
        print(f"  D(raw)={f.amp_raw:.5f} D(debiased)={f.amp_debiased:.5f} apex=({f.l_deg:.1f},{f.b_deg:.1f})")
        print(f"  D_kin={np.linalg.norm(dkv):.5f}  excess|D-Dkin|={T:.5f}")
        print(f"  sigma(gen-chi)={sigma:.2f}  sigma(marginalized)={sig_marg:.2f}")
        print(f"  D1 Poisson-ML: |D_ml|={Dml_amp:.5f} vec-diff={dD:.5f} (tol {tol:.5f}) "
              f"apexsep={apex_sep_ml:.2f}deg -> {'AGREE' if d1_pass else 'DISAGREE'}")
        print(f"  apex sep: CMB={angsep_deg(f.vec,CMB_APEX_VEC):.1f}deg  "
              f"ecl-pole={angsep_deg(f.vec,ECL_POLE_VEC):.1f}deg  NGP={angsep_deg(f.vec,NGP_VEC):.1f}deg")

    # D6 cross-survey apex
    if "catwise" in apex_vecs and "quaia" in apex_vecs:
        d6 = angsep_deg(apex_vecs["catwise"], apex_vecs["quaia"])
        out["D6_cross_survey_apex_sep_deg"] = float(d6)
        out["D6_PASS"] = bool(d6 <= 15.0)
        print(f"\nD6 cross-survey apex sep (CW vs Quaia) = {d6:.1f}deg (tol 15) -> "
              f"{'PASS' if d6<=15 else 'FAIL'}")

    (ROOT / "state/unblind_results.json").write_text(json.dumps(out, indent=2, default=float))
    print("\nwrote state/unblind_results.json")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=["fitness", "dipole"])
    args = ap.parse_args()
    meta = json.load(open(ROOT / "state/survey_meta.json"))
    (run_fitness if args.mode == "fitness" else run_dipole)(meta)


if __name__ == "__main__":
    main()
