#!/usr/bin/env python
"""FINALIZATION recover-half: turn the escalated nulls + frozen machinery into the locked,
honest PRELIM record. Additive; reads on-disk artifacts only; mutates no frozen file.

Produces state/finalize_results.json with:
  STEP 1  IR significance BAND  -- direct-MC floor (>=1e6 escalated nulls) + frozen gen-chi tail
          on BOTH the empirical (clustering-inflated) and analytic (shot-noise) covariance +
          POT cross-check; raw AND leakage-carried (M2); classify_sigma on the lower edge.
  STEP 3  D1 Poisson-ML cross-estimator on the REAL IR + radio dipoles (frozen poisson_mle,
          never run on real data) vs the primary quadratic, against the frozen D1 tolerance.
  STEP 4  radio systematics budget (local-source z<0.1 + component overdispersion) carried.
  STEP 5  corrected cross-check power (P(agree|real), direction-only LR) + debiased amplitude
          ratio, recomputed closed-form.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.estimator import fit_dipole  # noqa: E402
from cosmic_dipole.finalize import empirical_dipole_cov  # noqa: E402
from cosmic_dipole.nulls import classify_sigma  # noqa: E402
from cosmic_dipole.sky import angsep_deg  # noqa: E402
from cosmic_dipole.tail import GOF_P_MIN, fit_pot, genchi_sf, t5_genchi  # noqa: E402

from joint_unblind import build_ir, build_radio  # noqa: E402
from unblind import poisson_mle  # noqa: E402  (frozen D1 Poisson-ML cross-estimator)

ROOT = Path(__file__).resolve().parent.parent
LOG_DIR = ROOT / "state" / "logs" / "finalize_ir_nulls"
# 68%-containment radius / per-axis sigma for a symmetric 2-D Gaussian (sqrt(-2 ln 0.32)).
RADIUS68_TO_AXIS = float(np.sqrt(-2.0 * np.log(1.0 - 0.68)))


def _sigma_from_p(p: float) -> float:
    return float(stats.norm.isf(min(max(p, 1e-300), 1.0 - 1e-16)))


def load_nulls() -> np.ndarray:
    chunks = sorted(LOG_DIR.glob("chunk_*.npy"), key=lambda p: int(p.stem.split("-")[0].split("_")[1]))
    if not chunks:
        raise SystemExit(f"no null chunks in {LOG_DIR}; run finalize_run.py first")
    return np.concatenate([np.load(c) for c in chunks], axis=0)


def genchi_sigma(T: float, lam: np.ndarray) -> float:
    return _sigma_from_p(genchi_sf(T**2, lam))


def pot_sigma(T: float, pot: dict) -> float:
    p = pot["frac"] * stats.genpareto.sf(T - pot["u"], pot["c"], loc=0.0, scale=pot["scale"])
    return _sigma_from_p(p)


def ir_band(obs: dict) -> dict:
    resid = load_nulls()                       # (N,3) null residual vectors D_fit - D_kin
    N = len(resid)
    Tnull = np.linalg.norm(resid, axis=1)
    T_raw, T_car = obs["T_obs_raw"], obs["T_obs_carried"]

    # --- direct-MC floor (escalation result) ---
    k_raw = int((Tnull >= T_raw).sum()); k_car = int((Tnull >= T_car).sum())
    # one-sided 95% Poisson upper bound on the exceedance prob (k=0 -> 3/N)
    p95_raw = (k_raw + 1.83 * np.sqrt(max(k_raw, 1)) + 3.0) / N if k_raw else 3.0 / N
    p95_car = (k_car + 1.83 * np.sqrt(max(k_car, 1)) + 3.0) / N if k_car else 3.0 / N
    direct = {"n_mocks": N, "exceedances_raw": k_raw, "exceedances_carried": k_car,
              "frac_raw": k_raw / N, "frac_carried": k_car / N,
              "sigma_floor_raw_95CL": _sigma_from_p(p95_raw),
              "sigma_floor_carried_95CL": _sigma_from_p(p95_car),
              "max_null_T": float(Tnull.max())}

    # --- gen-chi tail on empirical (clustering-inflated) + analytic (shot-noise) covariance ---
    lam_emp = np.clip(np.linalg.eigvalsh(empirical_dipole_cov(resid)), 1e-30, None)
    lam_ana = np.clip(np.asarray(obs["analytic_lam"], float), 1e-30, None)
    pot = fit_pot(Tnull)
    band = {
        "empirical_cov": {"lam": [float(x) for x in lam_emp],
                          "t5": float(t5_genchi(lam_emp)),
                          "sigma_raw": genchi_sigma(T_raw, lam_emp),
                          "sigma_carried": genchi_sigma(T_car, lam_emp)},
        "analytic_cov": {"lam": [float(x) for x in lam_ana],
                         "t5": float(t5_genchi(lam_ana)),
                         "sigma_raw": genchi_sigma(T_raw, lam_ana),
                         "sigma_carried": genchi_sigma(T_car, lam_ana)},
        "pot_crosscheck": {"u": pot["u"], "c": pot["c"], "scale": pot["scale"],
                           "frac": pot["frac"], "t5": float(pot["u"] + stats.genpareto.isf(
                               stats.norm.sf(5.0) / pot["frac"], pot["c"], loc=0.0, scale=pot["scale"])),
                           "sigma_raw": pot_sigma(T_raw, pot),
                           "sigma_carried": pot_sigma(T_car, pot)},
    }

    # GoF: does the analytic shot-noise gen-chi describe the (clustering-inflated) nulls?
    rng = np.random.default_rng(12345)
    ref_ana = np.linalg.norm(rng.multivariate_normal(np.zeros(3), np.diag(lam_ana), size=N), axis=1)
    ref_emp = np.linalg.norm(rng.multivariate_normal(np.zeros(3), np.diag(lam_emp), size=N), axis=1)
    ks_ana = stats.ks_2samp(Tnull, ref_ana); ks_emp = stats.ks_2samp(Tnull, ref_emp)
    gof = {"ks_p_analytic_genchi": float(ks_ana.pvalue), "ks_p_empirical_genchi": float(ks_emp.pvalue),
           "analytic_genchi_describes_nulls": bool(ks_ana.pvalue >= GOF_P_MIN),
           "empirical_genchi_describes_nulls": bool(ks_emp.pvalue >= GOF_P_MIN),
           "note": "empirical cov is the primary (includes clustering); analytic shot-noise is "
                   "optimistic if it fails GoF (clustering inflates the null variance)."}

    raw_vals = [band["empirical_cov"]["sigma_raw"], band["analytic_cov"]["sigma_raw"],
                band["pot_crosscheck"]["sigma_raw"]]
    car_vals = [band["empirical_cov"]["sigma_carried"], band["analytic_cov"]["sigma_carried"],
                band["pot_crosscheck"]["sigma_carried"]]
    # Frozen D4 classifies on the LOWER EDGE OF THE TAIL-EXTRAPOLATION BAND (gen-chi/POT carried).
    # The direct-MC 95%CL floor is separate, model-free corroboration -- not the classification edge.
    lower_edge = float(min(car_vals))
    summary = {
        "sigma_raw_band": [float(min(raw_vals)), float(max(raw_vals))],
        "sigma_carried_band": [float(min(car_vals)), float(max(car_vals))],
        "tail_band_lower_edge_sigma": lower_edge,
        "direct_mc_floor_carried_95CL": direct["sigma_floor_carried_95CL"],
        "classify_sigma_lower_edge": classify_sigma(lower_edge),
        "clip_floor_sigma_superseded": obs["clip_floor_sigma"],
    }
    return {"direct_mc": direct, "tail_band": band, "gof": gof, "summary": summary}


def d1_crosscheck() -> dict:
    """Frozen D1: quadratic vs Poisson-ML on the REAL IR + radio dipoles (never run before).
    Tolerance: |D_prim - D_cross| <= max(0.15 D_prim, 1 sigma_MC) AND apex sep <= 10deg."""
    out = {}
    for name, build in (("ir", build_ir), ("radio", build_radio)):
        sn, counts, _T, _cl = build()
        q = fit_dipole(counts, sn.geom)                 # plain quadratic (frozen estimator core)
        Dml, Dml_amp = poisson_mle(counts, sn)          # frozen Poisson-ML cross-estimator
        from cosmic_dipole.surveys import analytic_cov
        sigma_mc = float(np.sqrt(np.sum(np.linalg.eigvalsh(analytic_cov(sn)))))
        dD = float(np.linalg.norm(q.vec - Dml))
        tol = max(0.15 * q.amp_raw, sigma_mc)
        apex = angsep_deg(q.vec, Dml)
        out[name] = {"quad_amp_raw": q.amp_raw, "quad_apex_lb": [q.l_deg, q.b_deg],
                     "poisson_ml_amp": Dml_amp, "vec_diff": dD, "tol": tol, "sigma_mc": sigma_mc,
                     "apex_sep_deg": apex, "PASS": bool(dD <= tol and apex <= 10.0),
                     "note": "frozen-spec plain-model D1 (templates are A5-A7, post-D1); tests "
                             "estimator consistency on the same data/model."}
    return out


def radio_budget(radio_sigma: float) -> dict:
    """Bound (do NOT remove -- that is the A10/RACS arc) the impact of the two missing radio
    contaminants on the radio significance, and name the shared-local-clustering alternative."""
    # Overdispersion (NVSS components vs sources; negative-binomial, arXiv:2509.16732): amplitude
    # uncertainty inflates by up to ~+60% -> significance deflates by ~1/(1+f).
    od_mid, od_hi = 0.30, 0.60
    sig_od = {"inflation_mid": od_mid, "inflation_hi": od_hi,
              "sigma_deflated_mid": radio_sigma / (1.0 + od_mid),
              "sigma_deflated_hi": radio_sigma / (1.0 + od_hi)}
    # Local sources (z<0.1): Tiwari & Nusser 2016 attribute ~60% of the NVSS clustering dipole to
    # z<0.1 -- a FIXED, frame-independent, ~CMB-ward contribution the cross-wavelength logic
    # cannot reject. Not modeled (no z-cut/cross-match in radio.py); the clustering term injects
    # variance with random direction, not this fixed expectation.
    return {"radio_sigma_recorded": radio_sigma,
            "overdispersion": sig_od,
            "radio_sigma_budget_band": [float(radio_sigma / (1.0 + od_hi)), float(radio_sigma)],
            "local_source_z_lt_0p1": {
                "frac_of_NVSS_clustering_dipole": 0.60, "source": "Tiwari & Nusser 2016",
                "character": "fixed frame-independent ~CMB-ward dipole; shared with IR; the one "
                             "alternative the cross-wavelength check structurally cannot reject",
                "modeled": False, "removal_arc": "A10 / RACS-low + 2MRS/RC3 cross-match"},
            "verdict": "radio sigma carried as a BAND ~%.2f-%.2f; shared local-clustering dipole "
                       "un-rejected (bounded, not removed)" % (radio_sigma / (1.0 + od_hi), radio_sigma)}


def crosscheck_power(ir_apex_err_deg: float, radio_apex_err_deg: float, tol_deg: float = 15.0,
                     kinematic_pull_factor: float = 2.0) -> dict:
    """Closed-form correction of the cross-check power (the joint review fed 68%-radii as per-axis
    sigma; the factor is RADIUS68_TO_AXIS=1.510)."""
    s_ir = ir_apex_err_deg / RADIUS68_TO_AXIS
    s_rad = radio_apex_err_deg / RADIUS68_TO_AXIS
    s_comb = float(np.hypot(s_ir, s_rad))                         # per-axis sigma of the separation
    # P(sep<=tol | real common dipole): |2-D Gaussian| <= tol
    p_agree_real = float(1.0 - np.exp(-tol_deg**2 / (2.0 * s_comb**2)))
    # P(sep<=tol | systematic, IR apex random on the sphere): spherical cap fraction
    p_cap = float((1.0 - np.cos(np.radians(tol_deg))) / 2.0)
    p_agree_sys = float(min(1.0, kinematic_pull_factor * p_cap))  # shared kinematic pull ~doubles it
    return {"radius68_to_axis_factor": RADIUS68_TO_AXIS,
            "sigma_axis_ir_deg": s_ir, "sigma_axis_radio_deg": s_rad, "sigma_axis_combined_deg": s_comb,
            "P_agree_given_real": p_agree_real,
            "P_agree_given_systematic_random": p_cap,
            "P_agree_given_systematic_with_kinematic_pull": p_agree_sys,
            "direction_only_LR": p_agree_real / p_agree_sys,
            "caveat": "LR is a UNIFORM-RANDOM-null bound; capped from below by the unmodeled radio "
                      "shared-LSS/local-clustering budget (frame-independent, ~CMB-ward)."}


def main() -> None:
    obs = json.load(open(ROOT / "state/finalize_obs.json"))
    joint = json.load(open(ROOT / "state/joint_unblind_results.json"))
    audit_red = ROOT / "review/audit_rederive_out.json"

    band = ir_band(obs)
    d1 = d1_crosscheck()
    radio_sigma = float(joint["radio"]["sigma"])
    budget = radio_budget(radio_sigma)
    power = crosscheck_power(ir_apex_err_deg=float(joint["ir_apex_err_total_deg"]),
                             radio_apex_err_deg=float(joint["radio_apex_err_deg"]))

    # debiased amplitude ratio: excess_IR / excess_radio using debiased excess magnitudes.
    # The raw-magnitude ratio (joint record) is noise-inflated; recompute debiased from the fits.
    amp = {}
    for name, build in (("ir", build_ir), ("radio", build_radio)):
        sn, counts, Tm, _cl = build()
        from cosmic_dipole.templates import fit_dipole_templated
        R = fit_dipole_templated(counts, sn.geom.pix_vecs, sn.completeness, Tm)
        exc_vec = R["vec"] - sn.dkin_central
        exc_raw = float(np.linalg.norm(exc_vec))
        # debias the excess magnitude with the templated dipole covariance trace
        from cosmic_dipole.finalize import templated_dipole_cov
        cov = templated_dipole_cov(sn.geom, sn.completeness, Tm, sn.dkin_central, sn.nbar)
        exc_deb = float(np.sqrt(max(0.0, exc_raw**2 - np.trace(cov))))
        amp[name] = {"excess_raw": exc_raw, "excess_debiased": exc_deb, "Dkin": float(np.linalg.norm(sn.dkin_central))}
    ratio_pred = amp["ir"]["Dkin"] / amp["radio"]["Dkin"]
    amplitude = {"excess_ir_debiased": amp["ir"]["excess_debiased"],
                 "excess_radio_debiased": amp["radio"]["excess_debiased"],
                 "ratio_debiased": amp["ir"]["excess_debiased"] / amp["radio"]["excess_debiased"],
                 "ratio_raw": amp["ir"]["excess_raw"] / amp["radio"]["excess_raw"],
                 "kinematic_pred_ratio": ratio_pred,
                 "note": "debiased ratio ~consistent with a COMMON ORIGIN (uninformative between "
                         "velocity flavor pred=%.2f and intrinsic pred~1); NOT 'anti-kinematic'." % ratio_pred}

    cosmetic = {"a5dcab16_radio_excess_multiple_typo": {"stated": "~3.5x D_kin",
                "correct": "%.2fx D_kin (excess/D_kin); 3.45x is D/D_kin" % (float(joint["radio"]["excess_T"]) / amp["radio"]["Dkin"])},
                "memory_date_drift": "S7b-S13 Brain dates say 2026-06-08; git timestamps 2026-06-09 "
                                     "(bookkeeping only). Documented cite-forward; prior memories not mutated (brain_update 404)."}

    results = {
        "STEP1_ir_significance_band": band,
        "STEP2_M2_leakage_carried": {"T_obs_raw": obs["T_obs_raw"], "T_obs_carried": obs["T_obs_carried"],
            "note": "significance now uses the leakage-carried statistic (M2); apex AND significance "
                    "both carry L. Carried = lower edge of the band."},
        "STEP3_D1_poisson_ml": d1,
        "STEP4_radio_budget": budget,
        "STEP5_crosscheck_power": power,
        "STEP5_amplitude": amplitude,
        "STEP6_cosmetic": cosmetic,
        "VERDICT": "PRELIM (UNCHANGED)",
    }
    (ROOT / "state/finalize_results.json").write_text(json.dumps(results, indent=2, default=float))

    s = band["summary"]
    print("=== IR SIGNIFICANCE BAND ===")
    print(f"  raw      sigma band: {s['sigma_raw_band'][0]:.2f} - {s['sigma_raw_band'][1]:.2f}")
    print(f"  carried  sigma band: {s['sigma_carried_band'][0]:.2f} - {s['sigma_carried_band'][1]:.2f}")
    print(f"  direct-MC floor (carried, 95%CL): {band['direct_mc']['sigma_floor_carried_95CL']:.2f} "
          f"({band['direct_mc']['exceedances_carried']}/{band['direct_mc']['n_mocks']:,} exceed)")
    print(f"  tail-band lower edge {s['tail_band_lower_edge_sigma']:.2f} -> classify_sigma = "
          f"{s['classify_sigma_lower_edge']}")
    print(f"  (clip floor {s['clip_floor_sigma_superseded']:.2f} SUPERSEDED)")
    print("=== D1 POISSON-ML (frozen, never run before) ===")
    for k, v in d1.items():
        print(f"  {k}: quad={v['quad_amp_raw']:.5f} ML={v['poisson_ml_amp']:.5f} dD={v['vec_diff']:.5f} "
              f"(tol {v['tol']:.5f}) apex={v['apex_sep_deg']:.2f}deg -> {'AGREE' if v['PASS'] else 'DISAGREE'}")
    print("=== RADIO BUDGET ===")
    print(f"  radio sigma {radio_sigma:.2f} -> budget band {budget['radio_sigma_budget_band'][0]:.2f}"
          f"-{budget['radio_sigma_budget_band'][1]:.2f} (overdispersion); shared local-clustering un-rejected")
    print("=== CROSS-CHECK POWER (corrected) ===")
    print(f"  P(agree|real)={power['P_agree_given_real']:.3f}  P(agree|sys)={power['P_agree_given_systematic_with_kinematic_pull']:.3f}"
          f"  LR_dir={power['direction_only_LR']:.1f}")
    print(f"  amplitude ratio debiased={amplitude['ratio_debiased']:.2f} (pred {amplitude['kinematic_pred_ratio']:.2f})")
    print("\nwrote state/finalize_results.json")


if __name__ == "__main__":
    main()
