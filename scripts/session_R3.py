#!/usr/bin/env python
"""RACS Session R3: build + validate the RACS-low DR1 radio arm under the FROZEN A10 discipline
(df1e02eb). BLIND -- NO RACS dipole, NO joint statistic.

STEP 1  RACS x (A3 integral-slope rule at the adopted 15 mJy cut, +/- window systematic);
        adopt alpha ~ N(0.75,0.20); D_kin_RACS; PLUS the NVSS x RACS overlap per-source
        two-frequency spectral index (empirical alpha, an improvement/cross-check).
STEP 2  geometry (southern footprint, |b|>10) + 2MRS local-source excision + the per-tile and
        dec-rms templates, each orthogonalized vs [1,x,y,z] (A6/A7: deproject ell>=2 only).
STEP 3  injection-recovery WITH the full corrected pipeline (A1-amended D7 signal-safety gate):
        vector |z| <= 4 AND apex <= 5 deg; magnitude bias reported with the S/N-floor context.
STEP 4  neg-binomial overdispersion factor (blind, for the unblinding covariance inflation).
STEP 5  A4 P2 fitness in the DECLINATION and GALACTIC frames vs clustering-aware nulls.

Reuses the frozen estimator + A6/A7 deprojection + radio clustering null. Additive; estimator
core byte-identical. Usage: PYTHONPATH=. .venv/bin/python scripts/session_R3.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.constants import (  # noqa: E402
    BETA, INJECTION_AMP_FACTORS, INJECTION_DIRECTIONS_LB,
    RECOVERY_APEX_ERR_MAX_DEG,
)
from cosmic_dipole.numbercounts import measure_x_integral  # noqa: E402
from cosmic_dipole.racs import (  # noqa: E402
    FLUX_MIN_MJY, build_racs_geometry, declination_template, parse_racs, rms_template,
    tile_template,
)
from cosmic_dipole.radio import RADIO_CLUST_SOURCE, fiducial_radio_clustering_cl, parse_nvss  # noqa: E402
from cosmic_dipole.sky import angsep_deg, lb_to_unitvec  # noqa: E402
from cosmic_dipole.surveys import CMB_APEX_VEC, SurveyNull, d_kin_scalar, make_geometry  # noqa: E402
from cosmic_dipole.templates import (  # noqa: E402
    fit_dipole_templated, orthogonalize_against_dipole,
)

ROOT = Path(__file__).resolve().parent.parent
LMAX = 3 * 64 - 1
ALPHA_MED, ALPHA_STD = 0.75, 0.20          # pre-registered radio synchrotron alpha (adopted)
NU_RACS, NU_NVSS = 887.5, 1400.0           # MHz
SEED = 700003                              # next in the 700001(NVSS)/800001(IR)/900001(IR-MC) seq
N_INJ_MOCKS = 800
N_FIT_NULLS = 3000


def measure_racs_x():
    _, _, ftot, _, _, _, _, _ = parse_racs()
    m = -2.5 * np.log10(ftot[ftot > 0])
    m_lim = -2.5 * np.log10(FLUX_MIN_MJY)
    return measure_x_integral(m, m_lim, pinned_width=1.0)


def d_kin_mc(x_c, x_sig, alpha_med, alpha_std, seed):
    rng = np.random.default_rng(seed)
    xv = rng.normal(x_c, x_sig, 200000)
    av = rng.normal(alpha_med, alpha_std, 200000)
    dk = (2.0 + xv * (1.0 + av)) * BETA
    return float(np.median(dk)), float(np.std(dk))


def overlap_alpha():
    """NVSS x RACS per-source two-frequency spectral index in the shared sky (blind, no dipole).
    S ~ nu^-alpha -> alpha = ln(S_RACS/S_NVSS)/ln(nu_NVSS/nu_RACS)."""
    nra, ndec, nflux, nl, nb = parse_nvss()
    rra, rdec, rftot, _, _, rl, rb, _ = parse_racs()
    # overlap region: NVSS southern reach meets RACS northern reach, |b|>10
    nm = (ndec > -40.0) & (ndec < 30.0) & (np.abs(nb) > 10.0) & (nflux > FLUX_MIN_MJY)
    rm = (rdec > -40.0) & (rdec < 30.0) & (np.abs(rb) > 10.0) & (rftot > FLUX_MIN_MJY)
    nvss = SkyCoord(nra[nm] * u.deg, ndec[nm] * u.deg)
    racs = SkyCoord(rra[rm] * u.deg, rdec[rm] * u.deg)
    idx, sep, _ = nvss.match_to_catalog_sky(racs)
    good = sep.arcsec < 15.0
    s_nvss = nflux[nm][good]
    s_racs = rftot[rm][idx[good]]              # matched RACS flux per NVSS source
    alpha = np.log(s_racs / s_nvss) / np.log(NU_NVSS / NU_RACS)
    alpha = alpha[np.isfinite(alpha)]
    return {
        "n_overlap_matched": int(good.sum()),
        "match_radius_arcsec": 15.0,
        "alpha_median": float(np.median(alpha)),
        "alpha_mean": float(np.mean(alpha)),
        "alpha_std": float(np.std(alpha)),
        "alpha_p16": float(np.percentile(alpha, 16)),
        "alpha_p84": float(np.percentile(alpha, 84)),
        "note": "flux-limited both bands -> mild selection bias on alpha; reported as a "
                "cross-check/improvement, NOT swapped for the pre-registered N(0.75,0.20) at D_kin",
    }


def mock(sn, dvec, cl, rng):
    np.random.seed(int(rng.integers(0, 2**31 - 1)))
    dg = hp.synfast(cl, sn.geom.nside, lmax=len(cl) - 1)[sn.geom.keep]
    return rng.poisson(np.clip(sn.nbar * (1 + dg) * (1 + sn.geom.pix_vecs @ dvec), 0, None))


def main():
    out = {}

    # --- STEP 1: x / alpha / D_kin ---
    cs = measure_racs_x()
    dk, dk_sig = d_kin_mc(cs.x_central, cs.x_total, ALPHA_MED, ALPHA_STD, 1)
    oa = overlap_alpha()
    out["step1_x"] = {
        "x_central": cs.x_central, "x_stat": cs.x_stat, "x_syst": cs.x_syst, "x_total": cs.x_total,
        "per_window_x": [round(p[2], 4) for p in cs.per_window],
        "alpha_adopted_median": ALPHA_MED, "alpha_adopted_std": ALPHA_STD,
        "D_kin": dk, "D_kin_std": dk_sig, "overlap_alpha": oa,
    }
    print(f"STEP1 RACS x = {cs.x_central:.4f} (stat {cs.x_stat:.4f}, syst {cs.x_syst:.4f}); "
          f"adopt alpha~N({ALPHA_MED},{ALPHA_STD}); D_kin = {dk:.5f} +/- {dk_sig:.5f}")
    print(f"  per-window x: {[round(p[2],3) for p in cs.per_window]}")
    print(f"  overlap alpha: median={oa['alpha_median']:.3f} std={oa['alpha_std']:.3f} "
          f"(N={oa['n_overlap_matched']} matched)")

    # --- STEP 2: geometry + excision + templates ---
    g = build_racs_geometry()
    keep, counts, pdec, prms, ptile = g["keep"], g["counts"], g["pdec"], g["prms"], g["ptile"]
    geom, comp = make_geometry(keep, None)
    dkv = d_kin_scalar(cs.x_central, ALPHA_MED) * CMB_APEX_VEC
    sn = SurveyNull("racs", geom, comp, int(counts.sum()), dkv)
    t_dec = orthogonalize_against_dipole(declination_template(counts, pdec), geom.pix_vecs)
    t_tile = orthogonalize_against_dipole(tile_template(counts, ptile), geom.pix_vecs)
    t_rms = orthogonalize_against_dipole(rms_template(counts, prms), geom.pix_vecs)
    T = np.column_stack([t_dec, t_tile, t_rms])   # A6/A7: ell>=2 only, declination/tile/rms family
    out["step2_geometry"] = {
        "f_sky": geom.f_sky, "n_unmasked": geom.n_unmasked, "N_sources": int(counts.sum()),
        "n_tiles": g["n_tiles"], "flux_cut_mJy": FLUX_MIN_MJY, "excision": g["excision"],
        "n_templates": 3, "templates": ["declination", "per_tile", "dec_rms"],
    }
    print(f"STEP2 geometry: f_sky={geom.f_sky:.3f} n_unmasked={geom.n_unmasked} "
          f"N={int(counts.sum())} (excised {g['excision']['frac_excised']*100:.2f}%); "
          f"3 templates (dec+tile+rms), ell>=2 deprojected")

    cl = fiducial_radio_clustering_cl(LMAX)
    dkin = float(np.linalg.norm(dkv))

    # empirical sigma_D from null mocks (for honest S/N context)
    rng = np.random.default_rng(SEED)
    null_vecs = np.array([fit_dipole_templated(mock(sn, np.zeros(3), cl, rng),
                          geom.pix_vecs, comp, T)["vec"] for _ in range(400)])
    sigma_D = float(np.mean(null_vecs.std(0)))
    snr_dkin = dkin / sigma_D
    print(f"  empirical sigma_D={sigma_D:.5f}; S/N at amp=D_kin = {snr_dkin:.2f}")

    # --- STEP 3: injection-recovery WITH corrections (A1-amended D7) ---
    rng = np.random.default_rng(SEED + 11)
    worst_z = wb = wa = 0.0
    for (l, b) in INJECTION_DIRECTIONS_LB:
        uvec = lb_to_unitvec(l, b)
        for af in INJECTION_AMP_FACTORS:
            dt = af * dkin; vecs = []; amps = []
            for _ in range(N_INJ_MOCKS):
                r = fit_dipole_templated(mock(sn, dt * uvec, cl, rng), geom.pix_vecs, comp, T)
                vecs.append(r["vec"]); amps.append(r["amp_debiased"])
            vecs = np.array(vecs); sem = vecs.std(0, ddof=1) / np.sqrt(N_INJ_MOCKS)
            worst_z = max(worst_z, float(np.max(np.abs((vecs.mean(0) - dt * uvec) / sem))))
            if af >= 1.0:
                wb = max(wb, abs((np.median(amps) - dt) / dt))
                wa = max(wa, angsep_deg(vecs.mean(0), uvec))
    injrec_pass = bool(worst_z <= 4.0 and wa <= RECOVERY_APEX_ERR_MAX_DEG)
    out["step3_injrec"] = {
        "worst_vector_z": worst_z, "worst_mag_bias_at_Dkin": wb, "worst_apex_deg": wa,
        "sigma_D": sigma_D, "snr_at_Dkin": snr_dkin,
        "PASS_vector_apex": injrec_pass,
        "thresholds": {"vector_z_max": 4.0, "apex_max_deg": RECOVERY_APEX_ERR_MAX_DEG,
                       "mag_bias_max_ref": 0.05},
        "note": "A1 (44c663e2): vector gate + apex is the signal-safety test; the magnitude gate "
                "is S/N-floor-limited at amp=D_kin (S/N<1, like NVSS R2). Two tile+rms templates "
                "orthogonalized vs [1,x,y,z] -> deproject ell>=2 only, cannot bias the ell=1 "
                "subspace by construction (A6/A7).",
    }
    print(f"STEP3 injection-recovery: vec|z|={worst_z:.2f} (thr 4) apex={wa:.2f} (thr "
          f"{RECOVERY_APEX_ERR_MAX_DEG}) -> {'PASS' if injrec_pass else 'FAIL'} "
          f"[mag bias {wb:.3f} at S/N(Dkin)={snr_dkin:.2f}, floor-limited]")
    if not injrec_pass:
        out["NOTE"] = "tile/rms correction not signal-safe; STOP per STEP 3; A8 impact analysis applies."
        (ROOT / "state/sR3_results.json").write_text(json.dumps(out, indent=2, default=float))
        print("STOP: correction failed signal-safety."); return

    # --- STEP 4: neg-binomial overdispersion (blind; for unblinding covariance inflation) ---
    X = np.column_stack([np.ones(len(counts)), geom.pix_vecs, T])
    th, *_ = np.linalg.lstsq(X, counts, rcond=None)
    resid = counts - X @ th
    mu = counts.mean()
    f_od = float(resid.var(ddof=X.shape[1]) / mu)         # var/mean (Poisson=1); upper bound (incl clustering)
    r_nb = float(mu / max(f_od - 1.0, 1e-6))               # NB r: var = mu(1 + mu/r) -> f_od=1+mu/r
    out["step4_overdispersion"] = {
        "mean_count": float(mu), "f_od_var_over_mean": f_od, "neg_binom_r": r_nb,
        "power_calc_od_band": [1.0, 2.56],
        "note": "var/mean of the post-template residual; UPPER bound on overdispersion (includes "
                "residual radio clustering). Feeds the A10 covariance inflation at unblinding.",
    }
    print(f"STEP4 overdispersion: var/mean={f_od:.3f} (NB r={r_nb:.1f}); power-calc band [1,2.56]")

    # --- STEP 5: A4 P2 fitness (declination + galactic frames) ---
    pb = g["pb"]
    sin_dec = np.sin(np.radians(pdec)); sin_gal = np.sin(np.radians(pb))
    p2_dec = 0.5 * (3 * sin_dec**2 - 1); p2_gal = 0.5 * (3 * sin_gal**2 - 1)

    def resid_slopes(cmap):
        delta = cmap / sn.nbar - 1.0
        Xf = np.column_stack([np.ones(len(delta)), geom.pix_vecs, T])
        thf, *_ = np.linalg.lstsq(Xf, delta, rcond=None)
        rr = delta - Xf @ thf
        return float(np.polyfit(p2_dec, rr, 1)[0]), float(np.polyfit(p2_gal, rr, 1)[0])

    sd, sg = resid_slopes(counts)
    rng = np.random.default_rng(SEED + 7)
    nd = np.empty(N_FIT_NULLS); ng = np.empty(N_FIT_NULLS)
    for i in range(N_FIT_NULLS):
        np.random.seed(int(rng.integers(0, 2**31 - 1)))
        dg = hp.synfast(cl, geom.nside, lmax=LMAX)[keep]
        c = rng.poisson(np.clip(sn.nbar * (1 + dg) * (1 + geom.pix_vecs @ dkv), 0, None))
        nd[i], ng[i] = resid_slopes(c)
    z_dec, z_gal = abs(sd) / nd.std(), abs(sg) / ng.std()
    passed = bool(z_dec <= 3.0 and z_gal <= 3.0)
    out["step5_fitness"] = {
        "z_dec_P2": float(z_dec), "z_gal_P2": float(z_gal), "PASS": passed,
        "clustering_source": RADIO_CLUST_SOURCE,
        "note_dec_circularity": "dec-frame P2 partly circular (tile/rms templates correlate with "
                                "dec); the GALACTIC-frame P2 is the independent fitness test",
    }
    print(f"STEP5 fitness: declination P2 z={z_dec:.2f} (circular caveat); GALACTIC P2 z={z_gal:.2f}")
    print(f"  RACS fitness -> {'PASS' if passed else 'FAIL -> A8 leakage budget needed'}")

    out["dipole_computed"] = False
    (ROOT / "state/sR3_results.json").write_text(json.dumps(out, indent=2, default=float))
    print("\nwrote state/sR3_results.json -- NO RACS dipole, NO joint statistic (blind).")


if __name__ == "__main__":
    main()
