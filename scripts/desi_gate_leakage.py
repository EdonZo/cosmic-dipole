#!/usr/bin/env python
"""D2 STEP 3 GATE (d): ell>=2 -> ell=1 leakage budget (FROZEN A11 decision 8; S13/A8 method).

Mirrors scripts/racs_leakage.py (memory afc0a426): form the coherent residual ell=2 systematic
from the three-frame P2 structure (ecliptic + equatorial/cap + galactic), propagate it through
the masked augmented estimator design -> the spurious ell=1 leakage vector L. Compare to the
frozen thresholds: PRIMARY L < sigma_D (disqualifying); SECONDARY L < 0.1*D_kin(DESI) (exceeded
-> carried-leakage M2 treatment + review, NOT auto-disqualification).

HARD BLINDING: the DESI dipole is fit internally ONLY to form the ell>=2 residual, then DISCARDED
(never stored/printed/used). NO joint statistic. Leakage budget ONLY. Writes
state/desi_gate_leakage.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.surveys import CMB_APEX_VEC  # noqa: E402
from cosmic_dipole.templates import fit_dipole_templated, orthogonalize_against_dipole  # noqa: E402
from cosmic_dipole.sky import unitvec_to_lb  # noqa: E402
from cosmic_dipole import desi  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SYNFAST_LMAX = 191
SYS_TEMPLATE_COLS = ["EBV", "PSFDEPTH_W1", "STARDENS", "PSFDEPTH_R", "GALDEPTH_G"]
N_SIGMA_NULL = 400
SEED = 220501


def _p2(x):
    return 0.5 * (3 * x**2 - 1)


def main():
    dg = desi.build_desi_geometry()
    geom = dg.geom
    pv = geom.pix_vecs
    comp = dg.completeness
    xa = json.loads((ROOT / "state" / "desi_xalpha_dkin.json").read_text())
    d_kin = xa["D_kin_central"]["D_kin"]

    # orthogonalized DESI imaging-systematics templates (ell>=2 only)
    T = np.column_stack([orthogonalize_against_dipole(
        desi.load_hpmap_template(c, dg.keep, comp), pv) for c in SYS_TEMPLATE_COLS])
    X_aug = np.column_stack([np.ones(len(pv)), pv, T])

    nbar = dg.counts_w.sum() / comp.sum()
    delta = dg.counts_w / (nbar * comp) - 1.0
    delta[~np.isfinite(delta)] = 0.0

    # internal dipole fit -> residual (dipole DISCARDED)
    theta_full, *_ = np.linalg.lstsq(X_aug, delta, rcond=None)
    resid = delta - X_aug @ theta_full
    del theta_full

    # three-frame coherent residual ell=2 systematic
    ipix = np.nonzero(dg.keep)[0]
    l, b = hp.pix2ang(geom.nside, ipix, lonlat=True)
    sc = SkyCoord(l, b, frame="galactic", unit="deg")
    p2e = _p2(np.sin(np.radians(sc.barycentricmeanecliptic.lat.deg)))
    p2d = _p2(np.sin(np.radians(sc.icrs.dec.deg)))
    p2g = _p2(np.sin(np.radians(b)))
    Pm = np.column_stack([np.ones(len(resid)), p2e, p2d, p2g])
    c2, *_ = np.linalg.lstsq(Pm, resid, rcond=None)
    beta_ecl, beta_dec, beta_gal = float(c2[1]), float(c2[2]), float(c2[3])
    S = beta_ecl * p2e + beta_dec * p2d + beta_gal * p2g

    # spurious ell=1 the masked augmented estimator extracts from the ell>=2 systematic S
    leak_theta, *_ = np.linalg.lstsq(X_aug, S, rcond=None)
    D_leak = leak_theta[1:4]
    L = float(np.linalg.norm(D_leak))
    leak_lb = list(unitvec_to_lb(D_leak / L)) if L > 0 else None

    # sigma_D from clustering-aware templated nulls (same corrected pipeline)
    cl = desi.fiducial_desi_clustering_cl(SYNFAST_LMAX)
    dkv = d_kin * CMB_APEX_VEC
    rng = np.random.default_rng(SEED)
    vecs = np.empty((N_SIGMA_NULL, 3))
    for i in range(N_SIGMA_NULL):
        np.random.seed(int(rng.integers(0, 2**31 - 1)))
        dgr = hp.synfast(cl, geom.nside, lmax=SYNFAST_LMAX)[dg.keep]
        cc = rng.poisson(np.clip(nbar * comp * (1 + dgr) * (1 + pv @ dkv), 0, None)).astype(float)
        vecs[i] = fit_dipole_templated(cc, pv, comp, T)["vec"]
    sigma_D = float(np.sqrt(np.trace(np.cov(vecs.T))))

    primary_pass = bool(L < sigma_D)
    secondary_pass = bool(L < 0.1 * d_kin)
    if not primary_pass:
        verdict = "PRIMARY FAIL (L>=sigma_D) -> DESI-DISQUALIFIED"
    elif not secondary_pass:
        verdict = "PRIMARY PASS, SECONDARY FAIL (L>=0.1 D_kin) -> carried-leakage M2 treatment + review (NOT auto-disqualification)"
    else:
        verdict = "PASS (L < 0.1 D_kin < sigma_D)"

    out = {
        "gate": "d-leakage_budget", "blind": True,
        "sys_templates": SYS_TEMPLATE_COLS,
        "beta_ecl_residual": beta_ecl, "beta_dec_residual": beta_dec, "beta_gal_residual": beta_gal,
        "L": L, "L_dir_lb": leak_lb,
        "sigma_D": sigma_D, "sigma_D_clustering_null_empirical": 0.004707, "D_kin_DESI": d_kin,
        "L_over_sigmaD": L / sigma_D, "L_over_Dkin": L / d_kin, "L_over_0p1Dkin": L / (0.1 * d_kin),
        "primary_L_lt_sigmaD": primary_pass, "secondary_L_lt_0p1Dkin": secondary_pass,
        "verdict": verdict,
        "IR_A8_reference_afc0a426": {"L_over_sigmaD": 0.75, "L_over_0p1Dkin": 3.57, "outcome": "A8 REJECTED (single-survey)"},
        "RACS_reference_97546feb": {"L_over_sigmaD": 1.25, "L_over_0p1Dkin": 16.87, "outcome": "DISQUALIFIED"},
        "dipole_computed": False, "joint_statistic_computed": False,
    }
    (ROOT / "state" / "desi_gate_leakage.json").write_text(json.dumps(out, indent=2, default=float))
    print(f"[GATE d leakage] L = {L:.5e} toward {leak_lb}")
    print(f"  sigma_D(templated)={sigma_D:.5e}  D_kin={d_kin:.5e}")
    print(f"  L/sigma_D = {L/sigma_D:.3f} (PRIMARY <1: {'PASS' if primary_pass else 'FAIL'})")
    print(f"  L/(0.1 D_kin) = {L/(0.1*d_kin):.3f} (SECONDARY <1: {'PASS' if secondary_pass else 'FAIL'})")
    print(f"  VERDICT: {verdict}")
    print(f"  (reference: IR A8 L/sigma_D=0.75 REJECTED; RACS L/sigma_D=1.25 DISQUALIFIED)")


if __name__ == "__main__":
    main()
