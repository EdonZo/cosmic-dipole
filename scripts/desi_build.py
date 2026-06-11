#!/usr/bin/env python
"""D2 STEP 2: build the DESI arm (ADDITIVE; touches NO frozen file). Frozen A11 (0d7db6a7).

BLIND-SAFE / NON-DIRECTIONAL: number-count slope x (A3 integral rule + boosted-catalog
cross-check), the optical spectral-index alpha_opt distribution, D_kin with uncertainties, the
real-footprint geometry diagnostics (f_sky, sigma_D), the imaging-systematics template norms,
and the NGC/SGC cap structure. NO DESI dipole / ell=1 moment / Gate-D / joint is computed.

Writes state/desi_xalpha_dkin.json, state/desi_build.json, state/alpha_pool_desi.npy.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.constants import BETA, CMB_APEX_L_DEG, CMB_APEX_B_DEG  # noqa: E402
from cosmic_dipole.numbercounts import measure_x_integral, MAG_TO_X  # noqa: E402
from cosmic_dipole.surveys import SurveyNull, analytic_cov, CMB_APEX_VEC, d_kin_scalar  # noqa: E402
from cosmic_dipole.sky import unitvec_to_lb  # noqa: E402
from cosmic_dipole import desi  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
ALPHA_CLIP = (-1.0, 3.0)   # optical spectral-index sane range
N_MC = 200_000
RMAG_LIMIT = desi.R_FAINT_LIMIT          # 23.0  (QSO selection faint limit)
BOOST_EPS = 0.02                          # fractional flux boost for the boosted-catalog x


def alpha_summary(a):
    a = a[np.isfinite(a)]
    a = a[(a >= ALPHA_CLIP[0]) & (a <= ALPHA_CLIP[1])]
    return a, {"median": float(np.median(a)), "mean": float(np.mean(a)), "std": float(np.std(a)),
               "p16": float(np.percentile(a, 16)), "p84": float(np.percentile(a, 84)), "n": int(a.size)}


def boosted_catalog_x(rmag, lim, eps=BOOST_EPS):
    """Boosted-catalog cross-check of x: under a fractional flux boost f->f(1+eps) the magnitudes
    shift by dm=-2.5 log10(1+eps); x = dlnN(<lim)/dlnf at the limit = [N(boosted<lim)/N(<lim)-1]/eps.
    Measures the count response THROUGH the real selection (the targ-slope), independent of the
    log-counts fit. Symmetric (±eps) finite difference."""
    rmag = rmag[np.isfinite(rmag)]
    dm = -2.5 * np.log10(1.0 + eps)
    n0 = np.count_nonzero(rmag < lim)
    n_up = np.count_nonzero(rmag + dm < lim)      # brighter -> more pass
    n_dn = np.count_nonzero(rmag - dm < lim)
    x_up = (n_up / n0 - 1.0) / eps
    x_dn = (1.0 - n_dn / n0) / eps
    return float(0.5 * (x_up + x_dn)), {"n0": int(n0), "n_up": int(n_up), "n_dn": int(n_dn),
                                        "x_up": float(x_up), "x_dn": float(x_dn)}


def dkin_mc(x_c, x_sig, apool, seed):
    rng = np.random.default_rng(seed)
    xv = rng.normal(x_c, x_sig, N_MC)
    av = rng.choice(apool, N_MC)
    dk = (2.0 + xv * (1.0 + av)) * BETA
    return {"D_kin": float(np.median(dk)), "D_kin_std": float(np.std(dk)),
            "D_kin_16_84": [float(np.percentile(dk, 16)), float(np.percentile(dk, 84))]}


def measure_xalpha_dkin():
    d = desi.parse_desi()
    rmag = np.asarray(d["rmag"], float)
    # A3 integral-count-slope rule at the selection limit r<23
    cs = measure_x_integral(rmag, RMAG_LIMIT, pinned_width=1.0,
                            widths=(0.5, 0.75, 1.0, 1.25, 1.5))
    xb, xb_info = boosted_catalog_x(rmag, RMAG_LIMIT)
    apool, a_s = alpha_summary(np.asarray(d["alpha_opt"], float))
    # The DOMINANT x systematic is the method disagreement (integral-count slope vs boosted-catalog
    # count-response through the real selection): DESI QSO is selected by a soft RF (not a sharp
    # flux cut), so the faint boundary is fuzzy and x is genuinely ill-determined (the §9.3 crux).
    x_method_syst = abs(cs.x_central - xb)
    x_total_honest = float(np.hypot(cs.x_total, x_method_syst))
    x_mid = 0.5 * (cs.x_central + xb)
    dk = dkin_mc(x_mid, x_total_honest, apool, seed=63)
    dk_boost = dkin_mc(xb, cs.x_syst, apool, seed=64)
    env = {f"x={xx}": (2.0 + xx * (1.0 + a_s["median"])) * BETA for xx in (0.4, 0.65, 0.9)}
    out = {
        "x_integral_A3": {"x_central": cs.x_central, "x_stat": cs.x_stat, "x_syst": cs.x_syst,
                          "x_total": cs.x_total, "central_window": list(cs.central_window),
                          "per_window": [[round(p[0], 2), round(p[1], 2), round(p[2], 4), round(p[3], 4)]
                                         for p in cs.per_window]},
        "x_boosted_catalog": {"x": xb, **xb_info},
        "x_method_disagreement": x_method_syst,
        "x_adopted_midpoint": x_mid, "x_total_honest_unc": x_total_honest,
        "alpha_opt": a_s,
        "D_kin_central": dk, "D_kin_at_boosted_x": dk_boost,
        "D_kin_x_envelope_at_median_alpha": {k: float(v) for k, v in env.items()},
        "rmag_limit": RMAG_LIMIT, "n_sources": int(np.isfinite(rmag).sum()),
        "x_caveat": ("DESI QSO is NOT a sharp flux-limited sample (Chaussidon+2023 RF on grz+W1W2). "
                     "The integral-count slope at r<23 (%.3f) and the boosted-catalog count-response "
                     "(%.3f) disagree by %.3f because the faint boundary is soft -> x is the §9.3 crux "
                     "for DESI. Adopted x = midpoint %.3f +/- %.3f; the measured range sits at/below the "
                     "frozen robustness-floor envelope {0.4,0.65,0.9}. D3 should carry the measured x range."
                     ) % (cs.x_central, xb, x_method_syst, x_mid, x_total_honest),
        "note": "x at the QSO selection faint limit r<23; optical alpha from dereddened g,r,z; D_kin=[2+x(1+alpha)]*beta",
    }
    np.save(ROOT / "state" / "alpha_pool_desi.npy",
            np.random.default_rng(3).choice(apool, 100000))
    (ROOT / "state" / "desi_xalpha_dkin.json").write_text(json.dumps(out, indent=2))
    return out


def geometry_diagnostics(xa):
    dg = desi.build_desi_geometry()
    pixarea = hp.nside2pixarea(64, degrees=True)
    # central D_kin vector for the shot-noise level of the analytic cov
    dkc = xa["D_kin_central"]["D_kin"]
    dk_vec = dkc * CMB_APEX_VEC
    sn = SurveyNull("desi", dg.geom, dg.completeness, dg.n_sources, dk_vec)
    C = analytic_cov(sn)
    lam = np.linalg.eigvalsh(C)
    sigma_D_vec = float(np.sqrt(np.trace(C)))
    e_apex = CMB_APEX_VEC
    sigma_apex_axis = float(np.sqrt(e_apex @ C @ e_apex))
    # systematics templates (non-directional norms + their ell=1 geometry magnitude on footprint)
    from cosmic_dipole.templates import dipole_of_template
    tmpl = {}
    for col in ["PSFDEPTH_W1", "EBV", "STARDENS", "PSFDEPTH_R", "GALDEPTH_G"]:
        try:
            t = desi.load_hpmap_template(col, dg.keep, dg.completeness)
            d1 = dipole_of_template(t, dg.geom.pix_vecs)
            tmpl[col] = {"std": float(t.std()), "ell1_amp": float(np.linalg.norm(d1)),
                         "ell1_lb": list(unitvec_to_lb(d1)) if np.linalg.norm(d1) > 0 else None}
        except Exception as e:
            tmpl[col] = {"error": str(e)}
    # WEIGHT_SYS distribution (the imaging-systematics weights)
    dd = desi.parse_desi()
    ws = np.asarray(dd["w_sys"], float)
    cap = desi.cap_axis_vec(dg)
    out = {
        "n_pix_kept": int(dg.keep.sum()), "f_sky_kept": float(dg.keep.mean()),
        "eff_area_kept_deg2": float(dg.keep.sum() * pixarea),
        "abs_area_deg2_from_randoms_STEP1": 7249.1,
        "n_sources_footprint": dg.n_sources, "n_eff_shotnoise": dg.n_eff,
        "nbar_per_pix": float(sn.nbar),
        "sigma_D_vec": sigma_D_vec, "sigma_apex_axis": sigma_apex_axis,
        "sqrt_eigs": [float(np.sqrt(x)) for x in lam],
        "powercalc_geomA_forecast_sigma_D_vec": 0.004528205815345585,
        "imaging_systematics_weight_WEIGHT_SYS": {
            "median": float(np.median(ws)), "mean": float(np.mean(ws)),
            "p16": float(np.percentile(ws, 16)), "p84": float(np.percentile(ws, 84)),
            "min": float(ws.min()), "max": float(ws.max())},
        "templates": tmpl,
        "cap_axis_lb_realPHOTSYS": list(unitvec_to_lb(cap)),
        "completeness_median": float(np.median(dg.completeness)),
    }
    return out


def main():
    xa = measure_xalpha_dkin()
    gd = geometry_diagnostics(xa)
    build = {"step": "D2-STEP2-build", "blind": True, "xalpha_dkin": xa, "geometry": gd,
             "clustering_null": "see scripts/desi_nulls_run.py + desi_nulls_recover.py"}
    (ROOT / "state" / "desi_build.json").write_text(json.dumps(build, indent=2))
    # concise summary
    xi = xa["x_integral_A3"]
    print(f"x (A3 integral, r<23) = {xi['x_central']:.3f} (stat {xi['x_stat']:.3f}, window-syst {xi['x_syst']:.3f})")
    print(f"x (boosted-catalog)   = {xa['x_boosted_catalog']['x']:.3f}  -> method disagreement {xa['x_method_disagreement']:.3f} (DESI x is the §9.3 crux)")
    print(f"x adopted = {xa['x_adopted_midpoint']:.3f} +/- {xa['x_total_honest_unc']:.3f}(honest)")
    print(f"alpha_opt: median {xa['alpha_opt']['median']:.3f} [16,84]=[{xa['alpha_opt']['p16']:.2f},{xa['alpha_opt']['p84']:.2f}]")
    print(f"D_kin(DESI) = {xa['D_kin_central']['D_kin']:.5f} +/- {xa['D_kin_central']['D_kin_std']:.5f}  (boosted-x {xa['D_kin_at_boosted_x']['D_kin']:.5f}; envelope {list(xa['D_kin_x_envelope_at_median_alpha'].values())})")
    print(f"geometry: n_pix={gd['n_pix_kept']} f_sky={gd['f_sky_kept']:.4f}  sigma_D_vec={gd['sigma_D_vec']:.6f} (forecast {gd['powercalc_geomA_forecast_sigma_D_vec']:.6f})")
    print(f"WEIGHT_SYS median {gd['imaging_systematics_weight_WEIGHT_SYS']['median']:.3f} [16,84]=[{gd['imaging_systematics_weight_WEIGHT_SYS']['p16']:.3f},{gd['imaging_systematics_weight_WEIGHT_SYS']['p84']:.3f}]")
    print("template ell=1 amps:", {k: round(v.get('ell1_amp', float('nan')), 5) for k, v in gd['templates'].items()})


if __name__ == "__main__":
    main()
