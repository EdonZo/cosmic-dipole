#!/usr/bin/env python
"""Session 13 STEP 2: BLIND ell>=2 -> ell=1 leakage budget (amendment A8). CatWISE.

Builds the coherent residual ell=2 systematic map from the post-A6/A7 fitness residual,
propagates it through the masked estimator's mode-coupling into a spurious ell=1 dipole
(D_leak), and compares |D_leak| to the dipole's statistical error. The real cosmic dipole is
fit internally ONLY to form the residual and is NEVER stored or printed -- blinding preserved.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.fitness import _overdensity, _p2, pixel_lat_regressors  # noqa: E402
from cosmic_dipole.sky import unitvec_to_lb  # noqa: E402
from cosmic_dipole.surveys import (  # noqa: E402
    SurveyNull, d_kin_scalar, fiducial_clustering_cl, make_geometry, real_counts,
    reconstruct_catwise_mask,
)
from cosmic_dipole.templates import (  # noqa: E402
    catwise_ebv_template, catwise_w1cov_template, fit_dipole_templated,
    orthogonalize_against_dipole,
)

ROOT = Path(__file__).resolve().parent.parent
LMAX = 3 * 64 - 1


def main():
    a3 = json.load(open(ROOT / "state/x_alpha_dkin_a3.json"))["catwise"]
    geom, comp = make_geometry(reconstruct_catwise_mask(), None)
    counts = real_counts("catwise", geom)
    pv = geom.pix_vecs
    ebv_o = orthogonalize_against_dipole(catwise_ebv_template(geom), pv)
    w1c_o = orthogonalize_against_dipole(catwise_w1cov_template(geom), pv)
    X_aug = np.column_stack([np.ones(len(pv)), pv, ebv_o, w1c_o])  # [1,x,y,z,ebv_orth,w1cov_orth]
    dkin = d_kin_scalar(a3["x_central"], a3["alpha"]["median"])

    # --- coherent residual ell=2 map (BLIND: orthogonal to the dipole) ---
    delta = _overdensity(SurveyNull("catwise", geom, comp, int(counts.sum()),
                                    np.zeros(3)), counts)
    theta_full, *_ = np.linalg.lstsq(X_aug, delta, rcond=None)   # dipole fit -- internal only
    resid = delta - X_aug @ theta_full                           # remove [1,x,y,z,templates]
    del theta_full                                               # discard the dipole, never surface it

    sin_ecl, sin_gal = pixel_lat_regressors(
        SurveyNull("catwise", geom, comp, int(counts.sum()), np.zeros(3)))
    p2e, p2g = _p2(sin_ecl), _p2(sin_gal)
    P = np.column_stack([np.ones(len(resid)), p2e, p2g])
    c2, *_ = np.linalg.lstsq(P, resid, rcond=None)
    beta_ecl, beta_gal = float(c2[1]), float(c2[2])
    S = beta_ecl * p2e + beta_gal * p2g                          # coherent residual ell=2 systematic

    # --- propagate S through the masked estimator -> spurious ell=1 dipole (leakage) ---
    leak_theta, *_ = np.linalg.lstsq(X_aug, S, rcond=None)
    D_leak = leak_theta[1:4]
    L = float(np.linalg.norm(D_leak))
    leak_l, leak_b = unitvec_to_lb(D_leak / L)

    # --- sigma_D: 1-sigma statistical error on the dipole vector from clustering-aware nulls ---
    cl = fiducial_clustering_cl(LMAX)
    nbar = counts.sum() / comp.sum()
    rng = np.random.default_rng(130001)
    T_orth = np.column_stack([ebv_o, w1c_o])
    vecs = np.empty((500, 3))
    dkv = dkin * __import__("cosmic_dipole.surveys", fromlist=["CMB_APEX_VEC"]).CMB_APEX_VEC
    sn = SurveyNull("catwise", geom, comp, int(counts.sum()), dkv)
    for i in range(500):
        np.random.seed(int(rng.integers(0, 2**31 - 1)))
        dg = hp.synfast(cl, geom.nside, lmax=LMAX)[geom.keep]
        cc = rng.poisson(np.clip(nbar * comp * (1 + dg) * (1 + pv @ dkv), 0, None))
        vecs[i] = fit_dipole_templated(cc, pv, comp, T_orth)["vec"]
    cov_d = np.cov(vecs.T)
    sigma_D = float(np.sqrt(np.trace(cov_d)))

    out = {
        "beta_ecl_residual": beta_ecl, "beta_gal_residual": beta_gal,
        "leakage_L": L, "leakage_dir_lb": [leak_l, leak_b],
        "sigma_D_stat": sigma_D, "L_over_sigmaD": L / sigma_D,
        "D_kin": dkin, "L_over_Dkin": L / dkin, "L_over_0p1Dkin": L / (0.1 * dkin),
        "threshold_primary": "L < sigma_D", "primary_pass_BLIND_pending_review": bool(L < sigma_D),
        "NOTE": "BLIND leakage budget only. Dipole/excess/verdict NOT computed. A8 verdict gated on adversarial review.",
    }
    (ROOT / "state/s13_leakage.json").write_text(json.dumps(out, indent=2, default=float))
    print("=== A8 BLIND leakage budget (CatWISE; ell>=2 -> ell=1 via mask coupling) ===")
    print(f"  residual ell=2 amplitudes: beta_ecl={beta_ecl:+.4e}  beta_gal={beta_gal:+.4e}")
    print(f"  LEAKAGE L = |D_leak| = {L:.5e}  toward (l,b)=({leak_l:.1f},{leak_b:.1f})")
    print(f"  sigma_D (1-sigma stat error on dipole, nulls) = {sigma_D:.5e}")
    print(f"  L / sigma_D = {L/sigma_D:.3f}   (primary threshold: L < sigma_D)")
    print(f"  L / D_kin   = {L/dkin:.3f}   L / (0.1 D_kin) = {L/(0.1*dkin):.2f}")
    print(f"  PRIMARY (BLIND, pending adversarial review): {'L < sigma_D' if L<sigma_D else 'L >= sigma_D'}")
    print("  *** Dipole/excess/verdict NOT computed. Hand off to adversarial review. ***")


if __name__ == "__main__":
    main()
