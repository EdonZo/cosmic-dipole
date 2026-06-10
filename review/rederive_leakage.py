#!/usr/bin/env python
"""ADVERSARIAL REVIEW throwaway re-derivation of the A8 leakage budget (read-only).

Independently recomputes:
  1. beta_ecl, beta_gal (residual ell=2 amplitudes)
  2. L = |D_leak| and its direction, via the A8 path AND a pure dipole-subspace path
  3. decomposition of D_leak into CMB-parallel / CMB-perpendicular components
  4. angular separations of D_leak from CMB apex / ecliptic pole / galactic pole
  5. apex tilt + CMB-ward inflation induced on a LITERATURE-fiducial observed dipole
     (multiplier from Secrest-2021 ~2x D_kin; never touches our blind dipole)
  6. sigma_D recomputed (independent seed) + analytic shot-noise floor
  7. under-count check: variance of the residual captured by the 2-mode P2 model

NO real dipole / excess is ever printed. Blinding preserved.
"""
import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np

ROOT = Path("/Users/edo/Projects/cosmic-dipole")
sys.path.insert(0, str(ROOT))

from cosmic_dipole.fitness import _overdensity, _p2, pixel_lat_regressors
from cosmic_dipole.sky import unitvec_to_lb, lb_to_unitvec, angsep_deg
from cosmic_dipole.surveys import (
    SurveyNull, d_kin_scalar, fiducial_clustering_cl, make_geometry, real_counts,
    reconstruct_catwise_mask, analytic_cov, CMB_APEX_VEC,
)
from cosmic_dipole.templates import (
    catwise_ebv_template, catwise_w1cov_template, fit_dipole_templated,
    orthogonalize_against_dipole,
)

LMAX = 3 * 64 - 1
a3 = json.load(open(ROOT / "state/x_alpha_dkin_a3.json"))["catwise"]

geom, comp = make_geometry(reconstruct_catwise_mask(), None)
counts = real_counts("catwise", geom)
pv = geom.pix_vecs
ebv_o = orthogonalize_against_dipole(catwise_ebv_template(geom), pv)
w1c_o = orthogonalize_against_dipole(catwise_w1cov_template(geom), pv)
X_aug = np.column_stack([np.ones(len(pv)), pv, ebv_o, w1c_o])
dkin = d_kin_scalar(a3["x_central"], a3["alpha"]["median"])

print(f"f_sky = {geom.f_sky:.4f}   n_pix_kept = {geom.n_unmasked}   N_src = {int(counts.sum())}")
print(f"D_kin = {dkin:.6e}")

# --- residual ell=2 amplitudes (A8 path) -------------------------------------
sn = SurveyNull("catwise", geom, comp, int(counts.sum()), np.zeros(3))
delta = _overdensity(sn, counts)
theta_full, *_ = np.linalg.lstsq(X_aug, delta, rcond=None)
resid = delta - X_aug @ theta_full
del theta_full  # never surface the dipole

sin_ecl, sin_gal = pixel_lat_regressors(sn)
p2e, p2g = _p2(sin_ecl), _p2(sin_gal)
P = np.column_stack([np.ones(len(resid)), p2e, p2g])
c2, *_ = np.linalg.lstsq(P, resid, rcond=None)
beta_ecl, beta_gal = float(c2[1]), float(c2[2])
S = beta_ecl * p2e + beta_gal * p2g
print(f"\nbeta_ecl = {beta_ecl:+.6e}   beta_gal = {beta_gal:+.6e}")
print("  (recorded: beta_ecl=-2.0972e-02  beta_gal=+3.7242e-02)")

# --- L via A8 path (augmented design) ----------------------------------------
leak_theta, *_ = np.linalg.lstsq(X_aug, S, rcond=None)
D_leak = leak_theta[1:4]
L = float(np.linalg.norm(D_leak))
ll, bb = unitvec_to_lb(D_leak / L)
print(f"\n[A8 path]  L = {L:.6e}  dir (l,b)=({ll:.2f},{bb:.2f})")
print("  (recorded:  L = 2.30786e-03  dir (l,b)=(284.51,-14.90))")

# --- L via pure dipole subspace (no templates): mask-coupling only -----------
Xd = np.column_stack([np.ones(len(pv)), pv])
leak_d, *_ = np.linalg.lstsq(Xd, S, rcond=None)
D_leak_d = leak_d[1:4]
Ld = float(np.linalg.norm(D_leak_d))
lld, bbd = unitvec_to_lb(D_leak_d / Ld)
print(f"[pure dipole subspace]  L = {Ld:.6e}  dir (l,b)=({lld:.2f},{bbd:.2f})")
print(f"  (templates change L by {100*(L-Ld)/Ld:+.3f}% ; dir sep {angsep_deg(D_leak,D_leak_d):.3f} deg)")

# --- decomposition along / perp to CMB apex ----------------------------------
cmb = CMB_APEX_VEC / np.linalg.norm(CMB_APEX_VEC)
par = float(D_leak @ cmb)               # signed component toward CMB apex
perp = float(np.linalg.norm(D_leak - par * cmb))
print(f"\nD_leak . CMB_hat (parallel)  = {par:+.6e}  = {par/dkin:+.3f} D_kin")
print(f"|D_leak perp to CMB|          = {perp:.6e}  = {perp/dkin:.3f} D_kin")
print(f"sep(D_leak, CMB apex)         = {angsep_deg(D_leak, CMB_APEX_VEC):.2f} deg")

ecl_pole = lb_to_unitvec(96.4, 29.8)    # ecliptic N pole in Galactic (approx, per A4 memo axis)
# A4 memo gives ecliptic-pole direction vector (-0.097,0.862,0.497):
ecl_pole = np.array([-0.097, 0.862, 0.497]); ecl_pole /= np.linalg.norm(ecl_pole)
gal_pole = np.array([0.0, 0.0, 1.0])
print(f"sep(D_leak, ecliptic N pole)  = {angsep_deg(D_leak, ecl_pole):.2f} deg")
print(f"sep(D_leak, galactic N pole)  = {angsep_deg(D_leak, gal_pole):.2f} deg")

# --- apex tilt + inflation on a LITERATURE-fiducial observed dipole ----------
# Secrest-2021: observed CatWISE dipole ~2x D_kin, ~toward CMB apex. PUBLIC literature
# multiplier only -- our blind dipole is NOT used.
print("\n--- apex contamination using LITERATURE fiducial (NOT our blind data) ---")
for f, label in [(2.0, "obs~2*D_kin (Secrest)"), (1.0, "excess~1*D_kin")]:
    D_obs = f * dkin * cmb
    D_meas = D_obs + D_leak
    tilt = angsep_deg(D_meas, D_obs)
    amp_shift = (np.linalg.norm(D_meas) - np.linalg.norm(D_obs)) / dkin
    print(f"  {label:24s}: apex tilt = {tilt:5.2f} deg ; |D| shift = {amp_shift:+.3f} D_kin")

# --- sigma_D: independent recompute (different seed, 300 mocks) ---------------
cl = fiducial_clustering_cl(LMAX)
nbar = counts.sum() / comp.sum()
rng = np.random.default_rng(987654321)          # independent seed (S13 used 130001)
T_orth = np.column_stack([ebv_o, w1c_o])
dkv = dkin * cmb
NM = 300
vecs = np.empty((NM, 3))
for i in range(NM):
    np.random.seed(int(rng.integers(0, 2**31 - 1)))
    dg = hp.synfast(cl, geom.nside, lmax=LMAX)[geom.keep]
    cc = rng.poisson(np.clip(nbar * comp * (1 + dg) * (1 + pv @ dkv), 0, None))
    vecs[i] = fit_dipole_templated(cc, pv, comp, T_orth)["vec"]
sigma_D = float(np.sqrt(np.trace(np.cov(vecs.T))))
sn_kin = SurveyNull("catwise", geom, comp, int(counts.sum()), dkv)
sigma_D_shot = float(np.sqrt(np.trace(analytic_cov(sn_kin))))
print(f"\nsigma_D (clustering-aware, {NM} mocks, indep seed) = {sigma_D:.6e}")
print(f"  (recorded sigma_D = 3.07078e-03)")
print(f"sigma_D (analytic shot-noise+geometry floor)       = {sigma_D_shot:.6e}")
print(f"L/sigma_D = {L/sigma_D:.3f}   L/D_kin = {L/dkin:.3f}   L/(0.1 D_kin) = {L/(0.1*dkin):.2f}")

# --- under-count check: residual variance captured by the 2-mode P2 model ----
fit_resid = P @ c2
ss_tot = float(np.sum((resid - resid.mean())**2))
ss_model = float(np.sum((fit_resid - resid.mean())**2))
print(f"\nR^2 of [1,P2e,P2g] model on the residual = {ss_model/ss_tot:.4f}")
print(f"  -> the 2-mode coherent model captures {100*ss_model/ss_tot:.2f}% of residual variance;")
print(f"     the remaining {100*(1-ss_model/ss_tot):.2f}% (other ell>=2 modes) is NOT propagated.")
