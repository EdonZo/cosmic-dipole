#!/usr/bin/env python
"""FABLE-5 REVIEW (read-only, throwaway): exact re-run of the joint unblinding with the
recorded seeds, COLLECTING the null dipole vectors so the frozen A2 tail machinery can be
applied to the unblinded statistic (the recorded sigma=4.26 is the norm.isf(1e-5) clip floor,
not a measured significance). Also: leakage-corrected excess significance, significance-vs-x,
POT alternative tail, and a paired joint IR+radio statistic calibrated on the same nulls.

Writes ONLY review/fable5_nulls.npz + review/fable5_main_out.json. No pipeline edits.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import healpy as hp
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cosmic_dipole.constants import N_MOCKS_FLOOR  # noqa: E402
from cosmic_dipole.radio import (  # noqa: E402
    build_radio_geometry, declination_template, fiducial_radio_clustering_cl,
)
from cosmic_dipole.sky import angsep_deg, lb_to_unitvec, unitvec_to_lb  # noqa: E402
from cosmic_dipole.surveys import (  # noqa: E402
    CMB_APEX_VEC, SurveyNull, d_kin_scalar, fiducial_clustering_cl,
    make_geometry, real_counts, reconstruct_catwise_mask,
)
from cosmic_dipole.tail import fit_pot, genchi_sf  # noqa: E402
from cosmic_dipole.templates import (  # noqa: E402
    catwise_ebv_template, catwise_w1cov_template, fit_dipole_templated,
    orthogonalize_against_dipole,
)

LMAX = 3 * 64 - 1
RADIO_ALPHA = 0.75


def build_ir():
    a3 = json.load(open(ROOT / "state/x_alpha_dkin_a3.json"))["catwise"]
    geom, comp = make_geometry(reconstruct_catwise_mask(), None)
    counts = real_counts("catwise", geom)
    pv = geom.pix_vecs
    T = np.column_stack([orthogonalize_against_dipole(catwise_ebv_template(geom), pv),
                         orthogonalize_against_dipole(catwise_w1cov_template(geom), pv)])
    dkv = d_kin_scalar(a3["x_central"], a3["alpha"]["median"]) * CMB_APEX_VEC
    sn = SurveyNull("catwise", geom, comp, int(counts.sum()), dkv)
    return sn, counts, T, fiducial_clustering_cl(LMAX), a3


def build_radio():
    keep, counts, pdec = build_radio_geometry()
    geom, comp = make_geometry(keep, None)
    T = orthogonalize_against_dipole(declination_template(counts, pdec), geom.pix_vecs).reshape(-1, 1)
    dkv = d_kin_scalar(0.9098, RADIO_ALPHA) * CMB_APEX_VEC
    sn = SurveyNull("nvss", geom, comp, int(counts.sum()), dkv)
    return sn, counts, T, fiducial_radio_clustering_cl(LMAX)


def _mock(sn, dvec, cl, rng):
    # verbatim replica of scripts/joint_unblind.py::_mock (identical RNG call order)
    np.random.seed(int(rng.integers(0, 2**31 - 1)))
    dg = hp.synfast(cl, sn.geom.nside, lmax=len(cl) - 1)[sn.geom.keep]
    return rng.poisson(np.clip(sn.nbar * sn.completeness * (1 + dg) * (1 + sn.geom.pix_vecs @ dvec), 0, None))


def measure_with_vecs(sn, counts, T, cl, seed, label):
    t0 = time.time()
    R = fit_dipole_templated(counts, sn.geom.pix_vecs, sn.completeness, T)
    vec = R["vec"]
    Tobs = float(np.linalg.norm(vec - sn.dkin_central))
    rng = np.random.default_rng(seed)
    null_vecs = np.empty((N_MOCKS_FLOOR, 3))
    for i in range(N_MOCKS_FLOOR):
        null_vecs[i] = fit_dipole_templated(_mock(sn, sn.dkin_central, cl, rng),
                                            sn.geom.pix_vecs, sn.completeness, T)["vec"]
        if i % 2000 == 0:
            print(f"  [{label}] mock {i}/{N_MOCKS_FLOOR} ({time.time()-t0:.0f}s)", flush=True)
    Tn = np.linalg.norm(null_vecs - sn.dkin_central, axis=1)
    frac = float((Tn >= Tobs).mean())
    # apex error replica (verification of recorded 20.5 / 8.68)
    rng2 = np.random.default_rng(seed + 1)
    seps = np.array([angsep_deg(fit_dipole_templated(_mock(sn, vec, cl, rng2),
                    sn.geom.pix_vecs, sn.completeness, T)["vec"], vec) for _ in range(400)])
    apex_err = float(np.percentile(seps, 68))
    return {"vec": vec, "amp_raw": R["amp_raw"], "amp_debiased": R["amp_debiased"],
            "lb": unitvec_to_lb(vec), "Tobs": Tobs, "frac": frac, "apex_err": apex_err,
            "null_vecs": null_vecs, "Tn": Tn}


def sigma_genchi_at(Tval, lam):
    p = genchi_sf(Tval**2, np.asarray(lam))
    return float(stats.norm.isf(min(max(p, 1e-300), 1 - 1e-16))), float(p)


def pot_pvalue(Tn, Tobs, pctile=95.0):
    pot = fit_pot(Tn, pctile)
    if Tobs <= pot["u"]:
        return float((Tn >= Tobs).mean())
    return float(pot["frac"] * stats.genpareto.sf(Tobs - pot["u"], pot["c"], loc=0.0, scale=pot["scale"]))


def main():
    out = {}
    print("=== RADIO re-run (seed 700001) ===", flush=True)
    rs, rc, rT, rcl = build_radio()
    R = measure_with_vecs(rs, rc, rT, rcl, 700001, "radio")
    print(f"  D={R['amp_raw']:.6f} lb=({R['lb'][0]:.2f},{R['lb'][1]:.2f}) T={R['Tobs']:.6f} "
          f"frac={R['frac']:.4f} apex_err={R['apex_err']:.2f}", flush=True)

    print("=== IR re-run (seed 800001) ===", flush=True)
    isn, ic, iT, icl, a3 = build_ir()
    I = measure_with_vecs(isn, ic, iT, icl, 800001, "ir")
    print(f"  D={I['amp_raw']:.6f} lb=({I['lb'][0]:.2f},{I['lb'][1]:.2f}) T={I['Tobs']:.6f} "
          f"frac={I['frac']:.4f} apex_err={I['apex_err']:.2f}", flush=True)

    leak = json.load(open(ROOT / "state/s13_leakage.json"))
    Lvec = leak["leakage_L"] * lb_to_unitvec(*leak["leakage_dir_lb"])

    np.savez(ROOT / "review/fable5_nulls.npz",
             ir_null_vecs=I["null_vecs"], radio_null_vecs=R["null_vecs"],
             ir_vec=I["vec"], radio_vec=R["vec"],
             ir_dkin=isn.dkin_central, radio_dkin=rs.dkin_central, Lvec=Lvec)

    # ---------- honest IR significance via the frozen A2 tail machinery ----------
    res_ir = I["null_vecs"] - isn.dkin_central
    cov_ir = np.cov(res_ir.T)
    lam_ir = np.clip(np.linalg.eigvalsh(cov_ir), 1e-30, None)
    res_rad = R["null_vecs"] - rs.dkin_central
    cov_rad = np.cov(res_rad.T)
    lam_rad = np.clip(np.linalg.eigvalsh(cov_rad), 1e-30, None)

    # GoF of gen-chi on the null sample (KS 2-sample vs Normal(0, cov_emp) reference)
    rng0 = np.random.default_rng(424242)
    ref = np.linalg.norm(rng0.multivariate_normal(np.zeros(3), cov_ir, size=300_000), axis=1)
    ks = stats.ks_2samp(I["Tn"], ref)
    out["ir_genchi_gof_ks_p"] = float(ks.pvalue)

    sig_ir, p_ir = sigma_genchi_at(I["Tobs"], lam_ir)
    sig_rad, p_rad = sigma_genchi_at(R["Tobs"], lam_rad)
    out["ir"] = {"Tobs": I["Tobs"], "frac": I["frac"], "sigma_genchi": sig_ir, "p_genchi": p_ir,
                 "sigma_clipfloor_recorded": 4.2649, "amp_raw": I["amp_raw"],
                 "amp_debiased": I["amp_debiased"], "lb": I["lb"], "apex_err": I["apex_err"],
                 "sigma_D_emp": float(np.sqrt(np.trace(cov_ir))), "lam": [float(x) for x in lam_ir]}
    out["radio"] = {"Tobs": R["Tobs"], "frac": R["frac"], "sigma_genchi": sig_rad, "p_genchi": p_rad,
                    "sigma_mc_recorded": 2.2603, "amp_raw": R["amp_raw"],
                    "amp_debiased": R["amp_debiased"], "lb": R["lb"], "apex_err": R["apex_err"],
                    "sigma_D_emp": float(np.sqrt(np.trace(cov_rad))), "lam": [float(x) for x in lam_rad]}

    # bootstrap band on the IR gen-chi sigma (eigenvalue uncertainty from the finite null sample)
    rngb = np.random.default_rng(777)
    boots = []
    for _ in range(200):
        idx = rngb.integers(0, len(res_ir), len(res_ir))
        lam_b = np.clip(np.linalg.eigvalsh(np.cov(res_ir[idx].T)), 1e-30, None)
        boots.append(sigma_genchi_at(I["Tobs"], lam_b)[0])
    out["ir"]["sigma_genchi_boot_16_84"] = [float(np.percentile(boots, 16)), float(np.percentile(boots, 84))]

    # POT alternative tail (A2' style, threshold stability)
    out["ir"]["p_pot_by_pctile"] = {str(p): pot_pvalue(I["Tn"], I["Tobs"], p) for p in (90, 92.5, 95, 97, 98, 99)}
    out["ir"]["sigma_pot_by_pctile"] = {k: float(stats.norm.isf(max(v, 1e-300)))
                                        for k, v in out["ir"]["p_pot_by_pctile"].items()}

    # ---------- leakage-corrected / leakage-inflated IR significance ----------
    Tcorr = float(np.linalg.norm(I["vec"] - Lvec - isn.dkin_central))
    sig_corr, p_corr = sigma_genchi_at(Tcorr, lam_ir)
    Tn_inflated = np.linalg.norm(res_ir + Lvec, axis=1)            # null carries the coherent leakage
    frac_infl = float((Tn_inflated >= I["Tobs"]).mean())
    pot_infl = pot_pvalue(Tn_inflated, I["Tobs"])
    out["ir_leakage"] = {"T_corrected": Tcorr, "sigma_genchi_corrected": sig_corr, "p_corrected": p_corr,
                         "frac_null_inflated": frac_infl, "p_pot_null_inflated": pot_infl,
                         "sigma_pot_null_inflated": float(stats.norm.isf(max(pot_infl, 1e-300)))}

    # ---------- significance vs x (Tobs(x) against the x-invariant null) ----------
    alpha_med = a3["alpha"]["median"]
    scan = {}
    for x in (1.45, 1.50, 1.529, 1.60, 1.70, 1.85, 2.00):
        dk = d_kin_scalar(x, alpha_med) * CMB_APEX_VEC
        Tx = float(np.linalg.norm(I["vec"] - dk))
        Txc = float(np.linalg.norm(I["vec"] - Lvec - dk))
        scan[str(x)] = {"D_kin": float(np.linalg.norm(dk)), "T": Tx,
                        "sigma_genchi": sigma_genchi_at(Tx, lam_ir)[0],
                        "T_leakcorr": Txc, "sigma_genchi_leakcorr": sigma_genchi_at(Txc, lam_ir)[0]}
    out["sigma_vs_x"] = scan

    # ---------- paired joint statistic (GLS common-excess vector), calibrated on nulls ----------
    E_ir = I["vec"] - isn.dkin_central
    E_rad = R["vec"] - rs.dkin_central
    Ci = np.linalg.inv(cov_ir)
    Cr = np.linalg.inv(cov_rad)

    def gls(EI, ER, CIi, CRi):
        A = CIi + CRi
        return np.linalg.solve(A, CIi @ EI + CRi @ ER), np.linalg.inv(A)

    # (a) intrinsic-dipole flavor: common excess vector E in both arms
    Ehat, covE = gls(E_ir, E_rad, Ci, Cr)
    lamE = np.clip(np.linalg.eigvalsh(covE), 1e-30, None)
    Tjoint = float(np.linalg.norm(Ehat))
    nullj = np.empty(N_MOCKS_FLOOR)
    for i in range(N_MOCKS_FLOOR):
        Eh, _ = gls(res_ir[i], res_rad[i], Ci, Cr)
        nullj[i] = np.linalg.norm(Eh)
    fracj = float((nullj >= Tjoint).mean())
    sigj, pj = sigma_genchi_at(Tjoint, lamE)
    out["joint_intrinsic"] = {"T_joint": Tjoint, "frac_null": fracj, "sigma_genchi": sigj,
                              "p_genchi": pj, "Ehat_lb": list(unitvec_to_lb(Ehat / np.linalg.norm(Ehat))),
                              "p_pot": pot_pvalue(nullj, Tjoint),
                              "sigma_pot": float(stats.norm.isf(max(pot_pvalue(nullj, Tjoint), 1e-300)))}

    # (b) velocity flavor: common beta_excess; per-arm response scales with D_kin_arm
    s_ir = float(np.linalg.norm(isn.dkin_central))
    s_rad = float(np.linalg.norm(rs.dkin_central))
    CIb = Ci * s_ir**2
    CRb = Cr * s_rad**2
    Bhat, covB = gls(E_ir / s_ir, E_rad / s_rad, CIb, CRb)
    lamB = np.clip(np.linalg.eigvalsh(covB), 1e-30, None)
    TB = float(np.linalg.norm(Bhat))
    nullb = np.empty(N_MOCKS_FLOOR)
    for i in range(N_MOCKS_FLOOR):
        Bh, _ = gls(res_ir[i] / s_ir, res_rad[i] / s_rad, CIb, CRb)
        nullb[i] = np.linalg.norm(Bh)
    fracb = float((nullb >= TB).mean())
    sigb, pb = sigma_genchi_at(TB, lamB)
    out["joint_velocity"] = {"beta_excess_over_betaCMB": TB, "frac_null": fracb,
                             "sigma_genchi": sigb, "p_genchi": pb}

    # Stouffer / Fisher reference combinations of the per-arm MC tails
    p1 = max(p_ir, 1e-300)
    p2 = float((R["Tn"] >= R["Tobs"]).mean())
    z = (stats.norm.isf(p1) + stats.norm.isf(p2)) / np.sqrt(2)
    fisher = -2 * (np.log(p1) + np.log(p2))
    out["stouffer_sigma"] = float(z)
    out["fisher_sigma"] = float(stats.norm.isf(stats.chi2.sf(fisher, 4)))

    # ---------- amplitude comparison, noise-debiased ----------
    exc_ir_deb = float(np.sqrt(max(I["Tobs"]**2 - np.trace(cov_ir), 0)))
    exc_rad_deb = float(np.sqrt(max(R["Tobs"]**2 - np.trace(cov_rad), 0)))
    out["excess_debiased"] = {"ir": exc_ir_deb, "radio": exc_rad_deb,
                              "ratio": exc_ir_deb / exc_rad_deb,
                              "ratio_raw": I["Tobs"] / R["Tobs"],
                              "kinematic_pred_ratio": s_ir / s_rad}

    (ROOT / "review/fable5_main_out.json").write_text(json.dumps(out, indent=2, default=float))
    print(json.dumps(out, indent=2, default=float), flush=True)
    print("\nwrote review/fable5_main_out.json + review/fable5_nulls.npz", flush=True)


if __name__ == "__main__":
    main()
