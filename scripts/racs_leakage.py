#!/usr/bin/env python
"""RACS A8-style BLIND ell>=2 -> ell=1 leakage budget for the failed DECLINATION-frame P2
systematic, mirroring the S13/A8 CatWISE method (scripts/session13_leakage.py, memory afc0a426).

Per the frozen A10 rule (df1e02eb): an arm that fails A4 fitness must have its ell>=2->ell=1
leakage bounded under impact analysis + adversarial review before it can contribute to a verdict.

HARD BLINDING: the RACS (and NVSS) dipole is fit internally ONLY to form the ell>=2 residual,
then discarded -- never stored, printed, or used. NO joint statistic. Leakage budget ONLY.

STEP 1: L_RACS = the spurious ell=1 dipole produced when the coherent residual declination-P2
        structure is propagated through the masked estimator's mode-coupling. Report magnitude,
        direction, and L/sigma_D + L/D_kin vs the frozen A8 thresholds (PRIMARY L<sigma_D;
        SECONDARY L vs 0.1 D_kin).
STEP 2: shared-with-NVSS assessment. The declination systematic lives in the EQUATORIAL frame
        (axis = celestial poles), SHARED between NVSS and RACS. Compute NVSS's declination
        leakage L_NVSS the same way; decompose L_RACS onto (a) the celestial-polar axis (the
        maximally-shared declination-systematic direction) and (b) the perpendicular; report the
        angle between L_RACS and L_NVSS (direct vector sharing) -- the load-bearing quantity for
        whether RACS is an INDEPENDENT cross-check or just re-expresses the NVSS dec frame.

Usage: PYTHONPATH=. .venv/bin/python scripts/racs_leakage.py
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

from cosmic_dipole.racs import (  # noqa: E402
    build_racs_geometry, declination_template, rms_template, tile_template,
)
from cosmic_dipole.radio import (  # noqa: E402
    build_radio_geometry, declination_template as nvss_dec_template,
    fiducial_radio_clustering_cl,
)
from cosmic_dipole.sky import angsep_deg, lb_to_unitvec, unitvec_to_lb  # noqa: E402
from cosmic_dipole.surveys import CMB_APEX_VEC, SurveyNull, d_kin_scalar, make_geometry  # noqa: E402
from cosmic_dipole.templates import fit_dipole_templated, orthogonalize_against_dipole  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
LMAX = 3 * 64 - 1


def _p2(x):
    return 0.5 * (3 * x**2 - 1)


def ncp_vec():
    """North celestial pole (Dec=+90) unit vector in the galactic pixelization frame."""
    g = SkyCoord(ra=0 * u.deg, dec=90 * u.deg).galactic
    return lb_to_unitvec(g.l.deg, g.b.deg)


def leakage_for(name, geom, comp, counts, T, pdec, pb, x, alpha, clfun, seed):
    """Mirror of S13: form the coherent residual ell=2 (dec[+gal]) systematic, propagate through
    the masked augmented design -> spurious ell=1 leakage vector. Dipole fit is internal-only."""
    pv = geom.pix_vecs
    X_aug = np.column_stack([np.ones(len(pv)), pv, T])
    dkin = d_kin_scalar(x, alpha)
    nbar = counts.sum() / comp.sum()

    delta = counts / (nbar * comp) - 1.0
    theta_full, *_ = np.linalg.lstsq(X_aug, delta, rcond=None)   # internal dipole fit
    resid = delta - X_aug @ theta_full
    del theta_full                                               # discard the dipole, never surface

    sin_dec = np.sin(np.radians(pdec)); sin_gal = np.sin(np.radians(pb))
    p2d, p2g = _p2(sin_dec), _p2(sin_gal)
    P = np.column_stack([np.ones(len(resid)), p2d, p2g])
    c2, *_ = np.linalg.lstsq(P, resid, rcond=None)
    beta_dec, beta_gal = float(c2[1]), float(c2[2])
    S = beta_dec * p2d + beta_gal * p2g                          # coherent residual ell=2 systematic

    leak_theta, *_ = np.linalg.lstsq(X_aug, S, rcond=None)
    D_leak = leak_theta[1:4]
    L = float(np.linalg.norm(D_leak))
    leak_lb = unitvec_to_lb(D_leak / L)

    # sigma_D from clustering-aware nulls (same templates)
    cl = clfun(LMAX)
    rng = np.random.default_rng(seed)
    dkv = dkin * CMB_APEX_VEC
    vecs = np.empty((400, 3))
    for i in range(400):
        np.random.seed(int(rng.integers(0, 2**31 - 1)))
        dg = hp.synfast(cl, geom.nside, lmax=LMAX)[geom.keep]
        cc = rng.poisson(np.clip(nbar * comp * (1 + dg) * (1 + pv @ dkv), 0, None))
        vecs[i] = fit_dipole_templated(cc, pv, comp, T)["vec"]
    sigma_D = float(np.sqrt(np.trace(np.cov(vecs.T))))
    return {"name": name, "beta_dec_residual": beta_dec, "beta_gal_residual": beta_gal,
            "L": L, "D_leak_vec": D_leak.tolist(), "dir_lb": list(leak_lb),
            "sigma_D": sigma_D, "D_kin": dkin,
            "L_over_sigmaD": L / sigma_D, "L_over_Dkin": L / dkin,
            "L_over_0p1Dkin": L / (0.1 * dkin)}


def main():
    sR3 = json.load(open(ROOT / "state/sR3_results.json"))
    x_racs = sR3["step1_x"]["x_central"]
    sR2 = json.load(open(ROOT / "state/sR2_results.json"))
    x_nvss = sR2["step1_x"]["x_central"]

    # --- RACS leakage (3-template dec/tile/rms pipeline, identical to session_R3) ---
    g = build_racs_geometry()
    keep, counts, pdec, prms, ptile, pb = (g["keep"], g["counts"], g["pdec"], g["prms"],
                                           g["ptile"], g["pb"])
    geom, comp = make_geometry(keep, None)
    T = np.column_stack([
        orthogonalize_against_dipole(declination_template(counts, pdec), geom.pix_vecs),
        orthogonalize_against_dipole(tile_template(counts, ptile), geom.pix_vecs),
        orthogonalize_against_dipole(rms_template(counts, prms), geom.pix_vecs)])
    racs = leakage_for("racs", geom, comp, counts, T, pdec, pb, x_racs, 0.75,
                       fiducial_radio_clustering_cl, 700013)

    # --- NVSS leakage (single declination template, identical to session_R2) ---
    nkeep, ncounts, npdec = build_radio_geometry()
    ngeom, ncomp = make_geometry(nkeep, None)
    nT = orthogonalize_against_dipole(nvss_dec_template(ncounts, npdec), ngeom.pix_vecs).reshape(-1, 1)
    npb = hp.pix2ang(ngeom.nside, np.nonzero(nkeep)[0], lonlat=True)[1]
    nvss = leakage_for("nvss", ngeom, ncomp, ncounts, nT, npdec, npb, x_nvss, 0.75,
                       fiducial_radio_clustering_cl, 700014)

    # --- STEP 2: shared (equatorial-frame) decomposition ---
    ncp = ncp_vec()
    Dr = np.array(racs["D_leak_vec"]); Dn = np.array(nvss["D_leak_vec"])
    racs_polar_frac = float(abs(Dr @ ncp) / racs["L"])            # |proj on celestial polar axis|/L
    nvss_polar_frac = float(abs(Dn @ ncp) / nvss["L"])
    ang_racs_ncp = float(angsep_deg(Dr / racs["L"], ncp))
    ang_racs_cmb = float(angsep_deg(Dr / racs["L"], CMB_APEX_VEC))
    cos_racs_nvss = float((Dr @ Dn) / (racs["L"] * nvss["L"]))
    ang_racs_nvss = float(np.degrees(np.arccos(np.clip(cos_racs_nvss, -1, 1))))
    # shared component of L_RACS along the NVSS-leakage direction (the direct vector sharing)
    shared_on_nvss = float((Dr @ Dn) / nvss["L"])                 # signed projection magnitude
    indep_perp = float(np.linalg.norm(Dr - (Dr @ Dn) / (nvss["L"]**2) * Dn))

    out = {
        "RACS_leakage": racs,
        "NVSS_leakage": nvss,
        "frozen_A8_thresholds": {"primary": "L < sigma_D", "secondary": "L vs 0.1*D_kin",
                                 "IR_reference_afc0a426": {"L": 2.3079e-3, "L_over_sigmaD": 0.75,
                                                           "L_over_0p1Dkin": 3.57, "verdict": "A8 REJECTED"}},
        "RACS_verdict_blind": {
            "primary_L_lt_sigmaD": bool(racs["L"] < racs["sigma_D"]),
            "secondary_L_over_0p1Dkin": racs["L_over_0p1Dkin"]},
        "shared_with_NVSS": {
            "celestial_NCP_dir_lb": list(unitvec_to_lb(ncp)),
            "RACS_polar_axis_fraction": racs_polar_frac,
            "NVSS_polar_axis_fraction": nvss_polar_frac,
            "angle_RACS_leak_to_NCP_deg": ang_racs_ncp,
            "angle_RACS_leak_to_CMB_apex_deg": ang_racs_cmb,
            "angle_RACS_leak_to_NVSS_leak_deg": ang_racs_nvss,
            "cos_RACS_NVSS": cos_racs_nvss,
            "RACS_L_shared_on_NVSSdir": shared_on_nvss,
            "RACS_L_independent_perp": indep_perp,
            "note": "declination systematic axis = celestial poles (shared NVSS+RACS equatorial "
                    "frame). polar_fraction~1 => pure dec systematic, maximally frame-shared. "
                    "angle to NVSS leak small => RACS re-expresses the NVSS dec frame (low "
                    "independence); large => independent."},
        "dipole_computed": False,
        "joint_statistic_computed": False,
    }
    (ROOT / "state/racs_leakage.json").write_text(json.dumps(out, indent=2, default=float))

    print("=== RACS A8-style BLIND leakage budget (declination ell>=2 -> ell=1) ===")
    print(f"  RACS: beta_dec={racs['beta_dec_residual']:+.4e} beta_gal={racs['beta_gal_residual']:+.4e}")
    print(f"  L_RACS = {racs['L']:.5e} toward (l,b)=({racs['dir_lb'][0]:.1f},{racs['dir_lb'][1]:.1f})")
    print(f"  sigma_D={racs['sigma_D']:.5e}  L/sigma_D={racs['L_over_sigmaD']:.3f}  "
          f"L/D_kin={racs['L_over_Dkin']:.3f}  L/(0.1 D_kin)={racs['L_over_0p1Dkin']:.2f}")
    print(f"  PRIMARY L<sigma_D: {'PASS' if racs['L']<racs['sigma_D'] else 'FAIL'}; "
          f"SECONDARY L<0.1 D_kin: {'PASS' if racs['L_over_0p1Dkin']<1 else 'FAIL'}")
    print(f"  NVSS (compare): L_NVSS={nvss['L']:.5e} L/sigma_D={nvss['L_over_sigmaD']:.3f} "
          f"L/(0.1 D_kin)={nvss['L_over_0p1Dkin']:.2f} toward "
          f"({nvss['dir_lb'][0]:.1f},{nvss['dir_lb'][1]:.1f})")
    print("=== shared (equatorial frame) ===")
    print(f"  RACS leak polar-axis fraction={racs_polar_frac:.2f}; angle(L_RACS,NCP)={ang_racs_ncp:.1f}deg; "
          f"angle(L_RACS,CMB apex)={ang_racs_cmb:.1f}deg")
    print(f"  angle(L_RACS, L_NVSS)={ang_racs_nvss:.1f}deg; shared_on_NVSSdir={shared_on_nvss:.5e}; "
          f"indep_perp={indep_perp:.5e}")
    print("  *** Dipole/joint NOT computed. Hand off to adversarial review. ***")


if __name__ == "__main__":
    main()
