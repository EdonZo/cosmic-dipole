#!/usr/bin/env python
"""Session 6 TASK 3+4 RECOVER: tail validation (gen-chi + A2' POT stability), T5, forecast.

Reads the real-mask null logs + survey_meta, validates the A2 tail models on the real-mask
nulls (gen-chi PRIMARY; GP-POT via the A2' threshold-stability diagnostic confirmed on a
FRESH independently-seeded draw), reports the real-mask T5 (fixed + marginalized), and the
significance-vs-x forecast curve using the literature reference dipole (blind-safe -- public
number, not the real catalog dipole).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.surveys import (  # noqa: E402
    CMB_APEX_VEC, SurveyNull, analytic_cov, d_kin_scalar, load_quaia_completeness,
    make_geometry, reconstruct_catwise_mask,
)
from cosmic_dipole.sky import lb_to_unitvec  # noqa: E402
from cosmic_dipole.tail import GOF_P_MIN, fit_pot, genchi_sf, t5_genchi, t5_pot  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
LOG_DIR = ROOT / "state/logs"
P5 = float(stats.norm.sf(5.0))
D_REF = 0.01554                       # Secrest 2021 CatWISE dipole amplitude (literature)
REF_APEX_VEC = lb_to_unitvec(238.2, 28.8)   # Secrest 2021 apex (literature)
X_CURVE = np.round(np.arange(1.50, 2.001, 0.05), 2)
X_REF_POINTS = {"A3-integral (pinned)": None, "Secrest-1.7": 1.70, "differential-at-limit": 2.00}


def load_T(name, tag):
    return np.genfromtxt(LOG_DIR / f"nulls_{name}_{tag}.log", delimiter=",", names=True,
                         comments="#", encoding="utf-8")["T"].astype(float)


def build_sn(name, meta):
    if name == "catwise":
        geom, comp = make_geometry(reconstruct_catwise_mask(), None)
    else:
        sf, keep = load_quaia_completeness(); geom, comp = make_geometry(keep, sf)
    m = meta[name]
    return SurveyNull(name, geom, comp, m["n_sources"], np.array(m["dkin_central"]))


def pot_stability(T_fit, T_fresh):
    """A2' EVT threshold-stability: shape c + return-level T5 across thresholds, on BOTH draws."""
    pcts = [90, 92.5, 95, 97, 98, 99]
    rows = {}
    for tag, T in [("fit", T_fit), ("fresh", T_fresh)]:
        r = []
        for p in pcts:
            pot = fit_pot(T, pctile=p)
            ks = stats.kstest(pot["exc"], "genpareto", args=(pot["c"], 0.0, pot["scale"]))
            r.append({"pct": p, "c": pot["c"], "t5": t5_pot(pot), "ks_p": ks.pvalue})
        rows[tag] = r
    c_hi = [x["c"] for x in rows["fresh"] if x["pct"] >= 95]
    t5_hi_fit = [x["t5"] for x in rows["fit"] if x["pct"] >= 97]
    t5_hi_fresh = [x["t5"] for x in rows["fresh"] if x["pct"] >= 97]
    n_pass_fresh = sum(x["ks_p"] >= GOF_P_MIN for x in rows["fresh"])
    shape_stable = bool(float(np.std(c_hi)) < 0.10)
    return_converged = bool(abs(np.mean(t5_hi_fit) - np.mean(t5_hi_fresh)) / np.mean(t5_hi_fresh) < 0.20)
    a2prime_pass = bool(shape_stable and return_converged and n_pass_fresh >= 4)
    return {"rows": rows, "shape_c_std_hi": float(np.std(c_hi)), "shape_stable": shape_stable,
            "t5_fit_hi": float(np.mean(t5_hi_fit)), "t5_fresh_hi": float(np.mean(t5_hi_fresh)),
            "return_converged": return_converged, "n_ks_pass_fresh": int(n_pass_fresh),
            "A2prime_PASS": a2prime_pass}


def main():
    meta = json.load(open(ROOT / "state/survey_meta.json"))
    out = {}
    for name in ["catwise", "quaia"]:
        sn = build_sn(name, meta)
        lam = np.linalg.eigvalsh(analytic_cov(sn))
        T_fix, T_marg, T_fresh = load_T(name, "fixed"), load_T(name, "marg"), load_T(name, "fresh")

        # gen-chi PRIMARY GoF (2-sample vs geometry-seeded |N(0,Cov)|)
        rng = np.random.default_rng(7)
        ref = np.linalg.norm(rng.multivariate_normal(np.zeros(3), analytic_cov(sn), size=300000), axis=1)
        ks_gc = stats.ks_2samp(T_fix, ref)
        t5_fix = t5_genchi(lam)
        # marginalized T5 via POT on the wider marginalized null
        t5_marg = t5_pot(fit_pot(T_marg, 97))
        a2p = pot_stability(T_fix, T_fresh)

        out[name] = {
            "f_sky": sn.geom.f_sky, "n_sources": sn.n_sources, "x_pin": meta[name]["x_pin"],
            "eigen_sigmas": [float(np.sqrt(x)) for x in lam],
            "genchi_ks_p": float(ks_gc.pvalue), "genchi_PASS": bool(ks_gc.pvalue >= GOF_P_MIN),
            "t5_genchi_fixed": float(t5_fix), "t5_marginalized": float(t5_marg),
            "T_fixed_max": float(T_fix.max()), "T_marg_max": float(T_marg.max()),
            "a2prime": a2p,
        }

        if name == "catwise":     # significance-vs-x forecast (literature reference dipole)
            amed = meta[name]["alpha_median"]
            curve = []
            for x in X_CURVE:
                dkv = d_kin_scalar(float(x), amed) * CMB_APEX_VEC
                e = float(np.linalg.norm(D_REF * REF_APEX_VEC - dkv))
                p = max(genchi_sf(e**2, lam), 1e-300)
                curve.append({"x": float(x), "D_kin": d_kin_scalar(float(x), amed),
                              "excess": e, "sigma_fixed": float(stats.norm.isf(p))})
            # marginalized headline at the pinned x (uses the wider marg tail)
            x0 = meta[name]["x_pin"]
            e0 = float(np.linalg.norm(D_REF * REF_APEX_VEC - d_kin_scalar(x0, amed) * CMB_APEX_VEC))
            # marg sigma: empirical tail of the marg null + POT extrapolation
            frac = float((T_marg >= e0).mean())
            if frac > 0:
                sig_marg = float(stats.norm.isf(frac))
            else:
                potm = fit_pot(T_marg, 97)
                sig_marg = float(stats.norm.isf(max(stats.genpareto.sf(e0 - potm["u"], potm["c"],
                                 scale=potm["scale"]) * potm["frac"], 1e-300)))
            out[name]["forecast_curve"] = curve
            out[name]["forecast_excess_at_xpin"] = e0
            out[name]["forecast_sigma_marginalized"] = sig_marg
            out[name]["forecast_ref"] = {"D_ref": D_REF, "apex": [238.2, 28.8]}

    (ROOT / "state/survey_nulls_results.json").write_text(json.dumps(out, indent=2))

    # ---- report ----
    for name in ["catwise", "quaia"]:
        o = out[name]
        print(f"\n=== {name.upper()} real-mask nulls (f_sky={o['f_sky']:.3f}, N={o['n_sources']}) ===")
        print(f"  eigen-sigmas {[round(s,5) for s in o['eigen_sigmas']]}")
        print(f"  gen-chi PRIMARY: KS p={o['genchi_ks_p']:.3f} -> {'PASS' if o['genchi_PASS'] else 'FAIL'}")
        print(f"  T5(gen-chi, fixed) = {o['t5_genchi_fixed']:.4e}   T5(marginalized) = {o['t5_marginalized']:.4e}")
        a = o["a2prime"]
        print(f"  A2' POT stability: shape_c_std(hi)={a['shape_c_std_hi']:.3f} stable={a['shape_stable']}; "
              f"T5 fit={a['t5_fit_hi']:.3e}/fresh={a['t5_fresh_hi']:.3e} converged={a['return_converged']}; "
              f"KS-pass(fresh)={a['n_ks_pass_fresh']}/6 -> A2' {'PASS' if a['A2prime_PASS'] else 'FAIL'}")
    c = out["catwise"]
    print("\n=== CatWISE significance-vs-x FORECAST (literature D_ref=0.01554, NOT the real dipole) ===")
    print(f"  {'x':>5} {'D_kin':>8} {'excess':>9} {'sigma':>7}")
    for r in c["forecast_curve"]:
        print(f"  {r['x']:>5.2f} {r['D_kin']:>8.5f} {r['excess']:>9.5f} {r['sigma_fixed']:>7.2f}")
    print(f"  marginalized headline (x~N({c['x_pin']:.2f},0.15)): sigma = {c['forecast_sigma_marginalized']:.2f}")
    print("\nwrote", ROOT / "state/survey_nulls_results.json")


if __name__ == "__main__":
    main()
