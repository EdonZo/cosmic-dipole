#!/usr/bin/env python
"""Is the A8 leakage budget complete? Test coherent ell>=2 structure BEYOND the 2 P2 modes.

A8 models the systematic as S = beta_ecl*P2(ecl) + beta_gal*P2(gal) and budgets only ITS
leakage. If the residual carries additional COHERENT even-multipole structure (P4 in either
frame) with its own dipole leakage, the A8 budget under-counts. We also separate shot noise
from coherent structure by comparing the data residual's modal amplitudes to the null
expectation (isotropic + clustering + shot noise).  Blind: no real dipole printed.
"""
import json, sys
from pathlib import Path
import healpy as hp
import numpy as np

ROOT = Path("/Users/edo/Projects/cosmic-dipole")
sys.path.insert(0, str(ROOT))
from cosmic_dipole.fitness import _overdensity, _p2, pixel_lat_regressors
from cosmic_dipole.sky import unitvec_to_lb
from cosmic_dipole.surveys import (SurveyNull, d_kin_scalar, fiducial_clustering_cl,
    make_geometry, real_counts, reconstruct_catwise_mask, CMB_APEX_VEC)
from cosmic_dipole.templates import (catwise_ebv_template, catwise_w1cov_template,
    orthogonalize_against_dipole)

LMAX = 3*64-1
a3 = json.load(open(ROOT/"state/x_alpha_dkin_a3.json"))["catwise"]
geom, comp = make_geometry(reconstruct_catwise_mask(), None)
counts = real_counts("catwise", geom); pv = geom.pix_vecs
ebv_o = orthogonalize_against_dipole(catwise_ebv_template(geom), pv)
w1c_o = orthogonalize_against_dipole(catwise_w1cov_template(geom), pv)
X_aug = np.column_stack([np.ones(len(pv)), pv, ebv_o, w1c_o])
dkin = d_kin_scalar(a3["x_central"], a3["alpha"]["median"])
sn = SurveyNull("catwise", geom, comp, int(counts.sum()), np.zeros(3))

def p4(s):
    s = np.asarray(s); return (35*s**4 - 30*s**2 + 3)/8.0

sin_ecl, sin_gal = pixel_lat_regressors(sn)
p2e, p2g = _p2(sin_ecl), _p2(sin_gal)
p4e, p4g = p4(sin_ecl), p4(sin_gal)

delta = _overdensity(sn, counts)
theta, *_ = np.linalg.lstsq(X_aug, delta, rcond=None)
resid = delta - X_aug @ theta; del theta

def leak_of(systematic):
    th, *_ = np.linalg.lstsq(X_aug, systematic, rcond=None)
    return th[1:4]

# coherent systematic with P2 only (A8) vs P2+P4
B2 = np.column_stack([np.ones(len(resid)), p2e, p2g])
c2,*_ = np.linalg.lstsq(B2, resid, rcond=None)
S2 = c2[1]*p2e + c2[2]*p2g
B4 = np.column_stack([np.ones(len(resid)), p2e, p2g, p4e, p4g])
c4,*_ = np.linalg.lstsq(B4, resid, rcond=None)
S4 = c4[1]*p2e + c4[2]*p2g + c4[3]*p4e + c4[4]*p4g

L2 = np.linalg.norm(leak_of(S2)); L4 = np.linalg.norm(leak_of(S4))
print(f"A8 (P2 only)      L = {L2:.4e}   = {L2/dkin:.3f} D_kin")
print(f"P2+P4 model       L = {L4:.4e}   = {L4/dkin:.3f} D_kin")
print(f"  extra P4 even-mode leakage adds {100*(L4-L2)/L2:+.1f}% to the budget")
print(f"  P4 coeffs: ecl={c4[3]:+.4e} gal={c4[4]:+.4e}  (vs P2 ecl={c4[1]:+.4e} gal={c4[2]:+.4e})")

# Is the P4 structure coherent (real) or shot-noise? Compare to null modal amplitudes.
cl = fiducial_clustering_cl(LMAX); nbar = counts.sum()/comp.sum()
rng = np.random.default_rng(20240607)
dkv = dkin * (CMB_APEX_VEC/np.linalg.norm(CMB_APEX_VEC))
NM = 200
amp_p2e = np.empty(NM); amp_p4e = np.empty(NM); amp_p4g = np.empty(NM)
B = B4
for i in range(NM):
    np.random.seed(int(rng.integers(0,2**31-1)))
    dg = hp.synfast(cl, geom.nside, lmax=LMAX)[geom.keep]
    cc = rng.poisson(np.clip(nbar*comp*(1+dg)*(1+pv@dkv),0,None))
    d = _overdensity(sn, cc)
    th,*_ = np.linalg.lstsq(X_aug, d, rcond=None); r = d - X_aug@th
    cc4,*_ = np.linalg.lstsq(B, r, rcond=None)
    amp_p2e[i]=cc4[1]; amp_p4e[i]=cc4[3]; amp_p4g[i]=cc4[4]
print("\nIs the structure coherent (data z-score vs null modal scatter)?")
print(f"  P2(ecl): data {c4[1]:+.4e}  null std {amp_p2e.std():.2e}  z = {abs(c4[1])/amp_p2e.std():.1f}")
print(f"  P4(ecl): data {c4[3]:+.4e}  null std {amp_p4e.std():.2e}  z = {abs(c4[3])/amp_p4e.std():.1f}")
print(f"  P4(gal): data {c4[4]:+.4e}  null std {amp_p4g.std():.2e}  z = {abs(c4[4])/amp_p4g.std():.1f}")
