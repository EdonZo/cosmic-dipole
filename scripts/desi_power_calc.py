#!/usr/bin/env python
"""DESI-QSO ARC DESIGN (Phase 0, PROPOSAL ONLY -- NOT FROZEN): power calculation for a
pre-registered joint IR+NVSS+DESI matter-dipole statistic (the gate for the whole arc).

BLINDING: no new real dipole is computed, no DESI data acquired. Inputs are (a) the LOCKED
terminal IR/NVSS vectors + null archives (finding f3ad0dc8; state/finalize_obs.json,
review/fable5_nulls.npz), (b) SYNTHETIC DESI DR1 footprint scenarios (no DESI file touched),
(c) literature-pinned DESI DR1 QSO forecast parameters (DESI 2024 II arXiv:2411.12020:
N=856,652 good-z 0.8<z<2.1 over 7,249 deg2, assignment completeness 87.6%; full LSS-weighted
catalog 1,223,170 to z=3.5; arXiv:2606.00551 used 1,176,570 in 0.8<z<3.0).

Proposed statistic P-D (A10 GLS structure, RACS arm replaced by DESI):
  per arm i in {IR, NVSS, DESI}:  y_i = D_i - D_kin,i*c_CMB - L_i
  model:  y = (B (x) I3) E + (w (x) I3) S + eps,   w = (kappa_IR, 1, kappa_DESI)
  THE REDSHIFT KILL: kappa_DESI ~ 0.05 (z>0.8 spectroscopic cut; residual = magnification +
  catastrophic-z interlopers) vs radio w=1 -- the DESI arm is nearly blind to the shared
  local-LSS nuisance S, so S and E become separable far better than radio-only could.
  WISE COUPLING (NOT independent-by-assumption): rho_IR-DESI shot/clustering correlation grid
  + an explicit WISE-artifact-propagation FPR scenario (c_WISE grid) -- the NVSSxRACS lesson.

Outputs: state/desi_power_calc.json + printed tables. Advisory design artifact (ANALYZE/blind).
"""
from __future__ import annotations

import json
import sys
import time
import zlib
from pathlib import Path

import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cosmic_dipole.sky import Geometry, lb_to_unitvec, unitvec_to_lb, angsep_deg  # noqa: E402
from cosmic_dipole.estimator import fit_dipole  # noqa: E402
from cosmic_dipole.tail import genchi_sf, t5_genchi  # noqa: E402
from cosmic_dipole.radio import fiducial_radio_clustering_cl  # noqa: E402

RNG_MASTER = 20260610

# ----------------------------------------------------------------------------------------------
# PINNED FORECAST INPUTS (every number sourced; values re-pinned exactly at DESI build)
# ----------------------------------------------------------------------------------------------
BETA_CMB = 0.0012336
CMB_APEX = lb_to_unitvec(264.021, 48.253)

# DESI DR1 QSO LSS sample (DESI 2024 II, arXiv:2411.12020): 856,652 good-z 0.8<z<2.1 over
# 7,249 deg2 (f_sky=0.1757), assignment completeness 87.6%; LSS catalog extends to z=3.5
# (1,223,170); arXiv:2606.00551 used 1,176,570 in 0.8<z<3.0 with full weights.
# N_eff grid: conservative = 0.876 x 856k ~ 750k (BAO-grade shells only, weighted);
# central = 0.876 x 1.176M ~ 1.03M (0.8<z<3.0 weighted); optimistic = 1.22M (full, unweighted).
DESI_F_SKY = 7249.0 / 41252.96
DESI_NEFF_GRID = [750_000, 1_030_000, 1_220_000]
DESI_NEFF_CENTRAL = 1_030_000
# DESI QSO selection (Chaussidon+2023 arXiv:2208.08511): RF on grz+W1W2, 16.5<r<23.0 (binding
# optical cut), W1/W2<22.3 (non-binding). x_eff at the r-band limit from the faint-end QLF
# cumulative slope ~0.24-0.36 dex/mag -> x ~ 2.5*slope; alpha_opt ~ 0.5 (f_nu ~ nu^-0.44,
# vanden Berk 2001). MEASURED in-arc via the boosted-catalog method (desitarget RF public) +
# the A3 slope rule as cross-check; scenario grid here.
DESI_X_GRID = [0.40, 0.65, 0.90]
DESI_ALPHA = 0.50
DKIN_DESI_GRID = {x: (2.0 + x * (1.0 + DESI_ALPHA)) * BETA_CMB for x in DESI_X_GRID}
DESI_X_CENTRAL = 0.65
D_KIN_DESI = DKIN_DESI_GRID[DESI_X_CENTRAL]            # ~3.67e-3
# High-z QSO clustering dipole power: CatWISE C1=0.91e-6 (Tiwari+2024 arXiv:2510.23769),
# Quaia-class similar; DESI z>0.8 spectro -> grid below, central 1.0e-6 (replaced in-arc by a
# Limber integral over the measured dN/dz + bias, prescription (a): fiducial, not data-fit).
DESI_C1_GRID = [0.5e-6, 1.0e-6, 2.0e-6]
DESI_C1_CENTRAL = 1.0e-6
# Template/weight machinery variance inflation (imaging-systematics weights, fiber-completeness
# randoms, dipole-protected deprojection penalty): IR's locked empirical-vs-shot ratio motivates
# the band; measured at build from DESI's own templated nulls.
F_TEMP_GRID = [1.0, 1.3, 1.69]
F_TEMP_CENTRAL = 1.3
# IR-DESI noise correlation: shared CatWISE objects inside DESI QSO (W1<16.4 AGN that are DESI
# targets; MEASURED by cross-match at build) + shared high-z clustering over the overlap sky.
# Shot bound: N_shared/sqrt(N_IR*N_DESI) ~ 0.13 if ~15% of DESI QSOs are CatWISE AGN.
RHO_IR_DESI_GRID = [0.0, 0.10, 0.20]
RHO_IR_DESI_CENTRAL = 0.10
RHO_NVSS_DESI = 0.0   # NVSS clustering is z<~0.5-dominated; object overlap negligible at 15mJy
# Shared-LSS response of DESI (the REDSHIFT KILL residual): magnification by local structure
# (|5s-2|*kappa_local ~ <=1e-4 equiv -> <=0.05 of radio response) + catastrophic-z interlopers
# (<2% of a small low-z parent). kappa_DESI grid; 0.05 central (conservative).
KAPPA_DESI_GRID = [0.0, 0.05, 0.10]
KAPPA_DESI_CENTRAL = 0.05
KAPPA_IR_CENTRAL = 0.35
KAPPA_IR_GRID = [0.2, 0.35, 0.5]
# Residual DESI imaging-systematic dipole leakage AFTER weights + dipole-protected deprojection
# (S13-style budget measured at build; the 2606.00551 3.45sigma y-component anomaly is the
# empirical warning). Carried SYMMETRICALLY (M2): added as (L^2/3) I3 to the DESI covariance.
L_DESI_GRID = [0.0, 0.5e-3, 1.0e-3]
L_DESI_CENTRAL = 0.5e-3
# Shared-LSS prior on |S| (unchanged from frozen A10): post-excision 1.0e-3 PRIMARY,
# 2.0e-3 mandatory robustness, 4.3e-3 unexcised fiducial (Cheng+ arXiv:2309.02490).
SIGMA_S_GRID = [0.0, 0.5e-3, 1.0e-3, 2.0e-3, 3.0e-3, 4.3e-3]
SIGMA_S_POST_EXCISION = 1.0e-3
# NVSS overdispersion band (locked f3ad0dc8): variance inflation on the NVSS block.
F_OD_NVSS_CENTRAL = 1.69
# IR x-method envelope (A3): D_kin_IR at x=2.0 (most conservative; locked scan).
D_KIN_IR_X2 = 0.007702515584965117

N_PIXMOCKS = 3000
N_POWER_DRAWS = 20_000
N_FPR_DRAWS = 4_000_000
SYNFAST_LMAX = 191

t_start = time.time()

# ----------------------------------------------------------------------------------------------
# STEP 0 -- locked artifacts (identical to a10_power_calc.py)
# ----------------------------------------------------------------------------------------------
fin = json.load(open(ROOT / "state/finalize_obs.json"))
jur = json.load(open(ROOT / "state/joint_unblind_results.json"))
npz = np.load(ROOT / "review/fable5_nulls.npz")

vec_ir = np.array(fin["vec"])
dkin_ir = np.array(fin["dkin_vec"])
Lvec = np.array(fin["leakage_vec"])
y_ir_raw = vec_ir - dkin_ir
y_ir_carried = vec_ir - Lvec - dkin_ir
y_ir_loweredge = vec_ir - Lvec - D_KIN_IR_X2 * CMB_APEX

vec_nvss = np.array(npz["radio_vec"])
dkin_nvss = np.array(npz["radio_dkin"])
y_nvss = vec_nvss - dkin_nvss
D_KIN_NVSS = float(jur["radio"]["Dkin"])
D_KIN_IR = float(jur["ir"]["Dkin"])

ir_nulls = npz["ir_null_vecs"]
nvss_nulls = npz["radio_null_vecs"]
C_IR = np.cov((ir_nulls - ir_nulls.mean(0)).T)
C_NVSS_EMP = np.cov((nvss_nulls - nvss_nulls.mean(0)).T)

lam_ir = np.linalg.eigvalsh(C_IR)
sig_ir_raw_check = float(stats.norm.isf(genchi_sf(float(y_ir_raw @ y_ir_raw), lam_ir)))
sig_ir_car_check = float(stats.norm.isf(genchi_sf(float(y_ir_carried @ y_ir_carried), lam_ir)))
lam_nvss = np.linalg.eigvalsh(C_NVSS_EMP)
sig_nvss_check = float(stats.norm.isf(genchi_sf(float(y_nvss @ y_nvss), lam_nvss)))
print(f"[anchor] IR sigma raw/carried = {sig_ir_raw_check:.2f}/{sig_ir_car_check:.2f} "
      f"(locked 5.30/4.71 @1e4-cov) | NVSS sigma = {sig_nvss_check:.2f} (locked 2.24-2.26)")

# ----------------------------------------------------------------------------------------------
# STEP 1 -- synthetic DESI DR1 footprint scenarios (NO DESI data touched)
# ----------------------------------------------------------------------------------------------
def build_geom_from_keep(nside: int, keep: np.ndarray) -> Geometry:
    ipix = np.nonzero(keep)[0]
    pv = np.asarray(hp.pix2vec(nside, ipix), dtype=float).T
    design = np.column_stack([np.ones(len(ipix)), pv])
    xtx_inv = np.linalg.inv(design.T @ design)
    return Geometry(nside, keep, pv, design, xtx_inv, xtx_inv @ design.T)

NSIDE = 64
npix = hp.nside2npix(NSIDE)
pl, pb = hp.pix2ang(NSIDE, np.arange(npix), lonlat=True)
icrs = SkyCoord(pl * u.deg, pb * u.deg, frame="galactic").icrs
pra, pdec = icrs.ra.deg, icrs.dec.deg

# DESI 5-yr envelope approx: NGC (b>18, -10<dec<79) + SGC (b<-18, -18.4<dec<35)
env_ngc = (pb > 18.0) & (pdec > -10.0) & (pdec < 79.0)
env_sgc = (pb < -18.0) & (pdec > -18.4) & (pdec < 35.0)
env = env_ngc | env_sgc
f_env = float(env.mean())

rng_fp = np.random.default_rng(RNG_MASTER)
# Scenario A "envelope-thinned": DR1 patchiness ~ random rosette removal across the envelope
keepA = env.copy()
sel = np.nonzero(env)[0]
keepA[:] = False
keepA[rng_fp.choice(sel, size=int(round(DESI_F_SKY * npix)), replace=False,
                    p=None)] = True
# Scenario B "contiguous-patchy" (geometry-pessimistic): NGC RA band (70%) + SGC RA band (30%)
target_pix = int(round(DESI_F_SKY * npix))
ngc_idx = np.nonzero(env_ngc)[0]
sgc_idx = np.nonzero(env_sgc)[0]
ngc_ra = pra[ngc_idx]
sgc_ra = (pra[sgc_idx] + 60.0) % 360.0     # unwrap SGC around RA 0
ngc_sorted = ngc_idx[np.argsort(ngc_ra)]
sgc_sorted = sgc_idx[np.argsort(sgc_ra)]
keepB = np.zeros(npix, bool)
keepB[ngc_sorted[: int(0.70 * target_pix)]] = True
keepB[sgc_sorted[: target_pix - int(0.70 * target_pix)]] = True

GEOMS = {"A-envelope-thinned": build_geom_from_keep(NSIDE, keepA),
         "B-contiguous-patchy": build_geom_from_keep(NSIDE, keepB)}
print(f"[geom] DESI envelope f_sky={f_env:.3f} ({f_env*41253:.0f} deg2); scenarios at "
      f"f_sky={DESI_F_SKY:.4f} ({DESI_F_SKY*41253:.0f} deg2): "
      + " | ".join(f"{k}: n={g.n_unmasked}" for k, g in GEOMS.items()))

# ----------------------------------------------------------------------------------------------
# STEP 2 -- DESI per-arm covariance from pixel mocks (clustering + Poisson; template inflation)
# ----------------------------------------------------------------------------------------------
cl_shape = fiducial_radio_clustering_cl(SYNFAST_LMAX)

def desi_cov(geom: Geometry, n_eff: int, c1: float, f_temp: float, l_desi: float,
             n_mocks: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    cl = cl_shape * (c1 / cl_shape[1])
    mu = n_eff / geom.n_unmasked
    out = np.empty((n_mocks, 3))
    for m in range(n_mocks):
        g = hp.synfast(cl, NSIDE, lmax=SYNFAST_LMAX)
        gm = np.clip(1.0 + g[geom.keep], 0.05, None)
        c = rng.poisson(mu * gm).astype(float)
        out[m] = fit_dipole(c, geom).vec
    C = np.cov((out - out.mean(0)).T) * f_temp
    C += (l_desi ** 2 / 3.0) * np.eye(3)            # M2-symmetric leakage budget
    return C

# central covariances per geometry scenario + sensitivity variants (central geometry = A)
def skey(s: str) -> int:
    return zlib.crc32(s.encode()) % 100_000

COVS = {}
for gname, geom in GEOMS.items():
    COVS[gname] = desi_cov(geom, DESI_NEFF_CENTRAL, DESI_C1_CENTRAL, F_TEMP_CENTRAL,
                           L_DESI_CENTRAL, N_PIXMOCKS, RNG_MASTER + skey(gname))
GEOM_CENTRAL = "A-envelope-thinned"
geomA = GEOMS[GEOM_CENTRAL]

def desi_sigma_report(C: np.ndarray, label: str) -> dict:
    lam = np.linalg.eigvalsh(C)
    sig_tot = float(np.sqrt(np.trace(C)))
    # locked excess direction (raw GLS anchor below refines; use CMB apex pre-anchor)
    e_apex = CMB_APEX
    sig_apex = float(np.sqrt(e_apex @ C @ e_apex))
    print(f"[desi-cov] {label}: sigma_D(vec)={sig_tot:.5f} apex-axis={sig_apex:.5f} "
          f"per-axis sqrt(eig)=({np.sqrt(lam[0]):.5f},{np.sqrt(lam[1]):.5f},{np.sqrt(lam[2]):.5f})")
    return {"sigma_D_vec": sig_tot, "sigma_apex_axis": sig_apex,
            "sqrt_eigs": list(np.sqrt(lam))}

cov_report = {g: desi_sigma_report(C, g) for g, C in COVS.items()}

# NGC/SGC per-cap monopole marginalization penalty (DESI N/S photometric-calibration offsets;
# the arXiv:2606.00551 y-component warning): analytic shot-noise Fisher, 4-col vs 5-col design.
def cap_penalty(geom: Geometry, keep: np.ndarray) -> dict:
    is_ngc = pb[np.nonzero(keep)[0]] > 0
    t4 = geom.design                                    # [1, x, y, z]
    t5 = np.column_stack([is_ngc.astype(float), (~is_ngc).astype(float), geom.pix_vecs])
    mu = DESI_NEFF_CENTRAL / geom.n_unmasked
    C4 = np.linalg.inv(mu * t4.T @ t4)[1:, 1:]
    C5 = np.linalg.inv(mu * t5.T @ t5)[2:, 2:]
    e = CMB_APEX
    return {"sigma_apex_1mono": float(np.sqrt(e @ C4 @ e)),
            "sigma_apex_2mono": float(np.sqrt(e @ C5 @ e)),
            "worst_axis_ratio": float(np.sqrt(np.linalg.eigvalsh(C5)[-1]
                                              / np.linalg.eigvalsh(C4)[-1]))}
for gname, geom in GEOMS.items():
    kp = cap_penalty(geom, GEOMS[gname].keep)
    cov_report[gname]["cap_penalty"] = kp
    print(f"[cap-penalty] {gname}: shot-only sigma_apex 1-mono={kp['sigma_apex_1mono']:.5f} "
          f"-> 2-mono={kp['sigma_apex_2mono']:.5f} (worst-axis x{kp['worst_axis_ratio']:.2f})")

# PRIOR-BOUNDED cap-offset alternative: dipole-bias response to a unit fractional NGC/SGC
# offset under the 4-col fit, b_cap; C_DESI += (sigma_cap |b_cap|)^2 along b_cap direction.
def cap_bias_vec(geom: Geometry) -> np.ndarray:
    ipix = np.nonzero(geom.keep)[0]
    is_ngc = (pb[ipix] > 0).astype(float)
    coef = np.linalg.inv(geom.design.T @ geom.design) @ geom.design.T @ (is_ngc - is_ngc.mean())
    return coef[1:]                       # dipole-block response per unit fractional offset

B_CAP = {g: cap_bias_vec(geom) for g, geom in GEOMS.items()}
for g, b in B_CAP.items():
    lb_, bb_ = unitvec_to_lb(b / np.linalg.norm(b))
    cov_report[g]["cap_bias_per_unit_offset"] = {"amp": float(np.linalg.norm(b)),
                                                 "dir_lb": [float(lb_), float(bb_)]}
    print(f"[cap-bias] {g}: |b_cap|={np.linalg.norm(b):.3f} per unit offset, "
          f"toward (l,b)=({lb_:.1f},{bb_:.1f})")
# scenario variants on geometry A
VARIANTS = {}
for n_eff in DESI_NEFF_GRID:
    VARIANTS[f"Neff={n_eff}"] = desi_cov(geomA, n_eff, DESI_C1_CENTRAL, F_TEMP_CENTRAL,
                                         L_DESI_CENTRAL, 1500, RNG_MASTER + n_eff)
for c1 in DESI_C1_GRID:
    VARIANTS[f"C1={c1:.1e}"] = desi_cov(geomA, DESI_NEFF_CENTRAL, c1, F_TEMP_CENTRAL,
                                        L_DESI_CENTRAL, 1500, RNG_MASTER + int(c1 * 1e9))
for ft in F_TEMP_GRID:
    VARIANTS[f"f_temp={ft}"] = desi_cov(geomA, DESI_NEFF_CENTRAL, DESI_C1_CENTRAL, ft,
                                        L_DESI_CENTRAL, 1500, RNG_MASTER + int(ft * 100))
for ld in L_DESI_GRID:
    VARIANTS[f"L_DESI={ld:.1e}"] = desi_cov(geomA, DESI_NEFF_CENTRAL, DESI_C1_CENTRAL,
                                            F_TEMP_CENTRAL, ld, 1500, RNG_MASTER + int(ld * 1e7))

# ----------------------------------------------------------------------------------------------
# STEP 3 -- joint GLS statistic over {IR, NVSS, DESI}
# ----------------------------------------------------------------------------------------------
def assemble(C_DESI, flavor, kappa_ir, kappa_desi, sigma_s_ax, f_od_nvss, rho_ir_desi,
             dkin_desi=D_KIN_DESI):
    Bs = {"intrinsic": [1.0, 1.0, 1.0],
          "velocity": [1.0, D_KIN_NVSS / D_KIN_IR, dkin_desi / D_KIN_IR]}[flavor]
    w = np.array([kappa_ir, 1.0, kappa_desi])
    Sig = np.zeros((9, 9))
    Sig[0:3, 0:3] = C_IR
    Sig[3:6, 3:6] = C_NVSS_EMP * f_od_nvss
    Sig[6:9, 6:9] = C_DESI
    # IR-DESI cross (shared objects + shared high-z clustering): isotropic-rho model at design
    cross = rho_ir_desi * np.sqrt(np.diag(C_IR)[:, None] * np.diag(C_DESI)[None, :]) * np.eye(3)
    Sig[0:3, 6:9] = cross
    Sig[6:9, 0:3] = cross.T
    B = np.array(Bs)
    X = np.kron(B[:, None], np.eye(3))
    W = np.kron(w[:, None], np.eye(3))
    Sig_m = Sig + sigma_s_ax ** 2 * (W @ W.T)
    return X, W, Sig, Sig_m

def gls(y, X, Sig_m):
    Si = np.linalg.inv(Sig_m)
    A = np.linalg.inv(X.T @ Si @ X)
    return A @ X.T @ Si @ y, A

def sigma_of(y, X, Sig_m):
    Ehat, A = gls(y, X, Sig_m)
    lam = np.linalg.eigvalsh(A)
    p = genchi_sf(float(Ehat @ Ehat), lam)
    return float(stats.norm.isf(max(p, 1e-300))), Ehat, A

def assemble2(flavor, kappa_ir, sigma_s_ax, f_od_nvss):
    Bs = {"intrinsic": [1.0, 1.0], "velocity": [1.0, D_KIN_NVSS / D_KIN_IR]}[flavor]
    w = np.array([kappa_ir, 1.0])
    Sig = np.zeros((6, 6))
    Sig[0:3, 0:3] = C_IR
    Sig[3:6, 3:6] = C_NVSS_EMP * f_od_nvss
    B = np.array(Bs)
    X = np.kron(B[:, None], np.eye(3))
    W = np.kron(w[:, None], np.eye(3))
    return X, W, Sig, Sig + sigma_s_ax ** 2 * (W @ W.T)

# anchor: IR+NVSS GLS (must reproduce a10_power_calc anchors)
X2, _, _, Sm2 = assemble2("intrinsic", KAPPA_IR_CENTRAL, 0.0, 1.0)
sig_anchor, E_anchor, _ = sigma_of(np.concatenate([y_ir_raw, y_nvss]), X2, Sm2)
l_anc, b_anc = unitvec_to_lb(E_anchor / np.linalg.norm(E_anchor))
print(f"[anchor] joint GLS IR+NVSS raw, sigma_S=0: {sig_anchor:.2f} (a10 recorded 6.03) | "
      f"E_hat apex ({l_anc:.1f},{b_anc:.1f}) |E|={np.linalg.norm(E_anchor):.5f}")

# ----------------------------------------------------------------------------------------------
# STEP 4 -- POWER: P(T >= 5sigma | dipole real at locked level), conditional on locked arms
# ----------------------------------------------------------------------------------------------
def power_config(label, ir_variant, flavor, sigma_s, f_od_nvss, C_DESI, kappa_ir, kappa_desi,
                 rho_ir_desi, dkin_desi, seed, n_draws=N_POWER_DRAWS, sig_bars=(2.0, 2.5, 3.0)):
    y_ir = {"raw": y_ir_raw, "carried": y_ir_carried, "loweredge": y_ir_loweredge}[ir_variant]
    ss_ax = sigma_s / np.sqrt(3.0)
    X, W, Sig, Sig_m = assemble(C_DESI, flavor, kappa_ir, kappa_desi, ss_ax, f_od_nvss,
                                rho_ir_desi, dkin_desi)
    X2, W2, _, Sm2 = assemble2(flavor if flavor == "intrinsic" else "velocity",
                               kappa_ir, ss_ax, f_od_nvss)
    E_true, _ = gls(np.concatenate([y_ir, y_nvss]), X2, Sm2)
    B_D = 1.0 if flavor == "intrinsic" else dkin_desi / D_KIN_IR
    _, A = gls(np.zeros(9), X, Sig_m)
    lam = np.linalg.eigvalsh(A)
    T5 = t5_genchi(lam)
    Si = np.linalg.inv(Sig_m)
    Amat = np.linalg.inv(X.T @ Si @ X)
    P = Amat @ X.T @ Si
    # conditional DESI noise given the IR noise implied by (y_ir, E_true, S)
    cross = rho_ir_desi * np.sqrt(np.diag(C_IR)[:, None] * np.diag(C_DESI)[None, :]) * np.eye(3)
    G = cross.T @ np.linalg.inv(C_IR)
    C_cond = C_DESI - G @ cross
    Lc = np.linalg.cholesky(C_cond + 1e-18 * np.eye(3))
    rng = np.random.default_rng(seed)
    S_draws = rng.normal(0.0, ss_ax if ss_ax > 0 else 0.0, size=(n_draws, 3))
    eps = rng.normal(size=(n_draws, 3)) @ Lc.T
    lam_D = np.linalg.eigvalsh(C_DESI)
    eps_ir_implied = (y_ir - E_true[None, :] * (X2[0:3, :] @ np.eye(3))[0, 0]
                      - kappa_ir * S_draws)              # B_IR = 1 in both flavors
    y_D = B_D * E_true[None, :] + kappa_desi * S_draws + eps_ir_implied @ G.T + eps
    Y = np.hstack([np.tile(y_ir, (n_draws, 1)), np.tile(y_nvss, (n_draws, 1)), y_D])
    Eh = Y @ P.T
    Ts = np.einsum("ij,ij->i", Eh, Eh)
    power5 = float(np.mean(np.sqrt(Ts) >= T5))
    sig_central, _, _ = sigma_of(np.concatenate([y_ir, y_nvss, B_D * E_true]), X, Sig_m)
    med_sig = float(stats.norm.isf(np.clip(genchi_sf(float(np.median(Ts)), lam), 1e-300, 1)))
    # Gate D (FULL-VECTOR variant): DESI standalone 3-dof significance + Mahalanobis consistency
    T2_D = np.einsum("ij,ij->i", y_D, y_D)
    sub = slice(0, min(4000, n_draws))
    sig_D = stats.norm.isf(np.clip([genchi_sf(t, lam_D) for t in T2_D[sub]], 1e-300, 1))
    d = y_D[sub] - B_D * E_true[None, :]
    m2 = np.einsum("ij,jk,ik->i", d, np.linalg.inv(C_DESI), d)
    ok_maha = stats.chi2.sf(m2, 3) >= 0.05
    gateD = {str(b): float(np.mean((sig_D >= b) & ok_maha)) for b in sig_bars}
    p_sig = {str(b): float(np.mean(sig_D >= b)) for b in sig_bars}
    full = {str(b): float(np.mean((np.sqrt(Ts[sub]) >= T5) & (sig_D >= b) & ok_maha))
            for b in sig_bars}
    # Gate D (PROJECTED variant): the out-of-sample prediction is SPECIFIC (the locked IR+NVSS
    # excess direction), so score it 1-dof along e_lock, with 2-dof perpendicular consistency.
    e_lock = E_true / np.linalg.norm(E_true)
    sig_proj_ax = float(np.sqrt(e_lock @ C_DESI @ e_lock))
    z_proj = (y_D[sub] @ e_lock) / sig_proj_ax
    Perp = np.eye(3) - np.outer(e_lock, e_lock)
    Cp = Perp @ C_DESI @ Perp + 1e-18 * np.eye(3)
    dperp = (y_D[sub] - B_D * E_true[None, :]) @ Perp.T
    m2p = np.einsum("ij,jk,ik->i", dperp, np.linalg.pinv(Cp, rcond=1e-10), dperp)
    ok_perp = stats.chi2.sf(m2p, 2) >= 0.05
    gateDproj = {str(b): float(np.mean((z_proj >= b) & ok_perp)) for b in sig_bars}
    fullproj = {str(b): float(np.mean((np.sqrt(Ts[sub]) >= T5) & (z_proj >= b) & ok_perp))
                for b in sig_bars}
    return {"label": label, "power_5sigma": power5, "sigma_at_expectation": sig_central,
            "sigma_median_over_draws": med_sig, "T5": float(T5),
            "E_true_amp": float(np.linalg.norm(E_true)),
            "DESI_sigma_at_expectation": float(stats.norm.isf(max(genchi_sf(
                float((B_D * E_true) @ (B_D * E_true)), lam_D), 1e-300))),
            "DESI_proj_sigma_at_expectation": float(B_D * np.linalg.norm(E_true) / sig_proj_ax),
            "sigma_proj_axis": sig_proj_ax,
            "P_DESI_standalone_ge_bar": p_sig, "P_maha": float(np.mean(ok_maha)),
            "P_gateD": gateD, "P_full_verdict": full,
            "P_gateD_proj": gateDproj, "P_full_verdict_proj": fullproj}

print("\n=== POWER (IR+NVSS+DESI): P(T >= 5sigma | dipole real at locked level) ===")
CC = COVS[GEOM_CENTRAL]
HEADLINE = [
    ("raw-central",      "raw",       "intrinsic", SIGMA_S_POST_EXCISION, 1.0,
     CC, KAPPA_IR_CENTRAL, KAPPA_DESI_CENTRAL, RHO_IR_DESI_CENTRAL, D_KIN_DESI),
    ("carried-central",  "carried",   "intrinsic", SIGMA_S_POST_EXCISION, F_OD_NVSS_CENTRAL,
     CC, KAPPA_IR_CENTRAL, KAPPA_DESI_CENTRAL, RHO_IR_DESI_CENTRAL, D_KIN_DESI),
    ("carried-velocity", "carried",   "velocity",  SIGMA_S_POST_EXCISION, F_OD_NVSS_CENTRAL,
     CC, KAPPA_IR_CENTRAL, KAPPA_DESI_CENTRAL, RHO_IR_DESI_CENTRAL, D_KIN_DESI),
    ("geomB-carried",    "carried",   "intrinsic", SIGMA_S_POST_EXCISION, F_OD_NVSS_CENTRAL,
     COVS["B-contiguous-patchy"], KAPPA_IR_CENTRAL, KAPPA_DESI_CENTRAL,
     RHO_IR_DESI_CENTRAL, D_KIN_DESI),
    ("lower-edge",       "loweredge", "intrinsic", 2.0e-3, 2.56,
     desi_cov(geomA, 750_000, 2.0e-6, 1.69, 1.0e-3, 1500, RNG_MASTER + 777),
     KAPPA_IR_CENTRAL, 0.10, 0.20, DKIN_DESI_GRID[0.90]),
    ("optimistic",       "raw",       "intrinsic", 0.5e-3, 1.0,
     desi_cov(geomA, 1_220_000, 0.5e-6, 1.0, 0.0, 1500, RNG_MASTER + 888),
     KAPPA_IR_CENTRAL, 0.05, 0.0, D_KIN_DESI),
]
power_out = {}
for i, (label, irv, fl, ss, fod, CD, kir, kd, rho, dk) in enumerate(HEADLINE):
    r = power_config(label, irv, fl, ss, fod, CD, kir, kd, rho, dk, RNG_MASTER + 31 * i)
    power_out[label] = r
    print(f"{label:>18}: P(joint>=5sig)={r['power_5sigma']:.3f} "
          f"sigma@exp={r['sigma_at_expectation']:.2f} (median {r['sigma_median_over_draws']:.2f}) "
          f"| DESI standalone@exp={r['DESI_sigma_at_expectation']:.2f} "
          f"proj@exp={r['DESI_proj_sigma_at_expectation']:.2f} "
          f"P(gateD,2.5)={r['P_gateD']['2.5']:.3f}/proj {r['P_gateD_proj']['2.5']:.3f} "
          f"P(full,2.5)={r['P_full_verdict']['2.5']:.3f}/proj {r['P_full_verdict_proj']['2.5']:.3f}")

# power strips: one-knob variations around carried-central
print("\n--- power strips (carried-central, one knob at a time) ---")
strips = {}
for key, CD in VARIANTS.items():
    r = power_config(f"strip:{key}", "carried", "intrinsic", SIGMA_S_POST_EXCISION,
                     F_OD_NVSS_CENTRAL, CD, KAPPA_IR_CENTRAL, KAPPA_DESI_CENTRAL,
                     RHO_IR_DESI_CENTRAL, D_KIN_DESI, RNG_MASTER + skey(key),
                     n_draws=8000)
    strips[key] = {"P5": r["power_5sigma"], "sigma_exp": r["sigma_at_expectation"],
                   "gateD2.5": r["P_gateD"]["2.5"]}
    print(f"  {key:>16}: P5={r['power_5sigma']:.3f} sigma@exp={r['sigma_at_expectation']:.2f}")
for kd in KAPPA_DESI_GRID:
    r = power_config(f"strip:kappaD={kd}", "carried", "intrinsic", SIGMA_S_POST_EXCISION,
                     F_OD_NVSS_CENTRAL, CC, KAPPA_IR_CENTRAL, kd, RHO_IR_DESI_CENTRAL,
                     D_KIN_DESI, RNG_MASTER + int(kd * 1e4), n_draws=8000)
    strips[f"kappa_DESI={kd}"] = {"P5": r["power_5sigma"], "sigma_exp": r["sigma_at_expectation"]}
    print(f"  kappa_DESI={kd:>4}: P5={r['power_5sigma']:.3f} sigma@exp={r['sigma_at_expectation']:.2f}")
for rho in RHO_IR_DESI_GRID:
    r = power_config(f"strip:rho={rho}", "carried", "intrinsic", SIGMA_S_POST_EXCISION,
                     F_OD_NVSS_CENTRAL, CC, KAPPA_IR_CENTRAL, KAPPA_DESI_CENTRAL, rho,
                     D_KIN_DESI, RNG_MASTER + int(rho * 1e4) + 7, n_draws=8000)
    strips[f"rho_IR_DESI={rho}"] = {"P5": r["power_5sigma"], "sigma_exp": r["sigma_at_expectation"]}
    print(f"  rho_IR_DESI={rho:>4}: P5={r['power_5sigma']:.3f} sigma@exp={r['sigma_at_expectation']:.2f}")
for xk in DESI_X_GRID:
    r = power_config(f"strip:x={xk}", "carried", "intrinsic", SIGMA_S_POST_EXCISION,
                     F_OD_NVSS_CENTRAL, CC, KAPPA_IR_CENTRAL, KAPPA_DESI_CENTRAL,
                     RHO_IR_DESI_CENTRAL, DKIN_DESI_GRID[xk], RNG_MASTER + int(xk * 1e3),
                     n_draws=8000)
    strips[f"x_DESI={xk}"] = {"P5": r["power_5sigma"], "sigma_exp": r["sigma_at_expectation"]}
    print(f"  x_DESI={xk:>4}: P5={r['power_5sigma']:.3f} sigma@exp={r['sigma_at_expectation']:.2f}")
# prior-bounded NGC/SGC cap-offset nuisance: sigma_cap = residual fractional N/S density offset
b_cap = B_CAP[GEOM_CENTRAL]
for s_cap in [1.0e-3, 3.0e-3, 5.0e-3, 1.0e-2]:
    C_capped = CC + np.outer(b_cap, b_cap) * s_cap ** 2
    r = power_config(f"strip:cap={s_cap}", "carried", "intrinsic", SIGMA_S_POST_EXCISION,
                     F_OD_NVSS_CENTRAL, C_capped, KAPPA_IR_CENTRAL, KAPPA_DESI_CENTRAL,
                     RHO_IR_DESI_CENTRAL, D_KIN_DESI, RNG_MASTER + int(s_cap * 1e6),
                     n_draws=8000)
    strips[f"sigma_cap={s_cap:.0e}"] = {"P5": r["power_5sigma"],
                                        "sigma_exp": r["sigma_at_expectation"],
                                        "gateD_proj2.5": r["P_gateD_proj"]["2.5"],
                                        "DESI_proj_exp": r["DESI_proj_sigma_at_expectation"]}
    print(f"  sigma_cap={s_cap:.0e}: P5={r['power_5sigma']:.3f} "
          f"sigma@exp={r['sigma_at_expectation']:.2f} "
          f"DESIproj@exp={r['DESI_proj_sigma_at_expectation']:.2f} "
          f"gateDproj2.5={r['P_gateD_proj']['2.5']:.3f}")

# ----------------------------------------------------------------------------------------------
# STEP 5 -- FPR under the SHARED-LSS null (E=0; S fixed CMB-ward, worst case) after the z-kill
# ----------------------------------------------------------------------------------------------
print("\n=== FPR (shared-LSS null, E=0, S = A x CMB-apex fixed): vector-level draws ===")
def fpr_shared_lss(A_lss, C_DESI, kappa_desi, sigma_s_marg, e_lock, seed, n=N_FPR_DRAWS,
                   sig_bar=2.5):
    ss_ax = sigma_s_marg / np.sqrt(3.0)
    X, W, Sig, Sig_m = assemble(C_DESI, "intrinsic", KAPPA_IR_CENTRAL, kappa_desi, ss_ax,
                                F_OD_NVSS_CENTRAL, RHO_IR_DESI_CENTRAL)
    _, Acov = gls(np.zeros(9), X, Sig_m)
    lam = np.linalg.eigvalsh(Acov)
    T5 = t5_genchi(lam)
    Si = np.linalg.inv(Sig_m)
    P = np.linalg.inv(X.T @ Si @ X) @ X.T @ Si
    mean9 = np.concatenate([KAPPA_IR_CENTRAL * A_lss * CMB_APEX, A_lss * CMB_APEX,
                            kappa_desi * A_lss * CMB_APEX])
    Ltot = np.linalg.cholesky(Sig + 1e-20 * np.eye(9))
    lam_D = np.linalg.eigvalsh(C_DESI)
    sig_proj_ax = float(np.sqrt(e_lock @ C_DESI @ e_lock))
    rng = np.random.default_rng(seed)
    hits = 0; gateD_hits = 0; full_hits = 0; gdp_hits = 0; fullp_hits = 0; m = 0
    E_pred = P @ mean9                  # what the joint would call E (bias from S)
    chunk = 200_000
    # precompute Gate-D threshold on |y_D|^2 at sig_bar (magnitude-only: conservative FPR)
    from scipy.optimize import brentq
    f = lambda t: stats.norm.isf(max(genchi_sf(t, lam_D), 1e-300)) - sig_bar
    t_bar = brentq(f, 1e-10, 1e-2)
    while m < n:
        k = min(chunk, n - m)
        y = mean9[None, :] + rng.normal(size=(k, 9)) @ Ltot.T
        Eh = y @ P.T
        Ts = np.einsum("ij,ij->i", Eh, Eh)
        joint5 = np.sqrt(Ts) >= T5
        hits += int(joint5.sum())
        yD = y[:, 6:9]
        T2D = np.einsum("ij,ij->i", yD, yD)
        gd = T2D >= t_bar
        gdp = (yD @ e_lock) / sig_proj_ax >= sig_bar
        gateD_hits += int(gd.sum()); gdp_hits += int(gdp.sum())
        full_hits += int((joint5 & gd).sum()); fullp_hits += int((joint5 & gdp).sum())
        m += k
    return {"FPR_joint5": hits / n, "FPR_gateD": gateD_hits / n, "FPR_full": full_hits / n,
            "FPR_gateD_proj": gdp_hits / n, "FPR_full_proj": fullp_hits / n,
            "sigma_of_mean_shift": float(stats.norm.isf(max(genchi_sf(
                float(E_pred @ E_pred), lam), 1e-300)))}

# the locked prediction direction (frozen before DESI unblinding): 2-arm carried GLS direction
X2c, _, _, Sm2c = assemble2("intrinsic", KAPPA_IR_CENTRAL, SIGMA_S_POST_EXCISION / np.sqrt(3.0),
                            F_OD_NVSS_CENTRAL)
E_lock_carried, _ = gls(np.concatenate([y_ir_carried, y_nvss]), X2c, Sm2c)
E_LOCK_DIR = E_lock_carried / np.linalg.norm(E_lock_carried)

fpr_out = {}
for A in [1.0e-3, 2.0e-3, 3.0e-3, 4.3e-3]:
    r = fpr_shared_lss(A, CC, KAPPA_DESI_CENTRAL, SIGMA_S_POST_EXCISION, E_LOCK_DIR,
                       RNG_MASTER + int(A * 1e6))
    fpr_out[f"A={A:.1e}"] = r
    print(f"  |S|={A*1e3:.1f}e-3: FPR(joint5)={r['FPR_joint5']:.2e} "
          f"FPR(gateD2.5)={r['FPR_gateD']:.2e}/proj {r['FPR_gateD_proj']:.2e} "
          f"FPR(full)={r['FPR_full']:.2e}/proj {r['FPR_full_proj']:.2e}")

# ----------------------------------------------------------------------------------------------
# STEP 6 -- FPR under the WISE-ARTIFACT-PROPAGATION null: IR excess is a WISE artifact that
# leaks into DESI selection with transfer coefficient c (the independence question, quantified)
# ----------------------------------------------------------------------------------------------
print("\n=== FPR (WISE-artifact null): IR excess = artifact; DESI inherits c x artifact ===")
def fpr_wise_artifact(c_wise, C_DESI, seed, n=1_000_000, sig_bar=2.5):
    ss_ax = SIGMA_S_POST_EXCISION / np.sqrt(3.0)
    X, W, Sig, Sig_m = assemble(C_DESI, "intrinsic", KAPPA_IR_CENTRAL, KAPPA_DESI_CENTRAL,
                                ss_ax, F_OD_NVSS_CENTRAL, RHO_IR_DESI_CENTRAL)
    _, Acov = gls(np.zeros(9), X, Sig_m)
    lam = np.linalg.eigvalsh(Acov)
    T5 = t5_genchi(lam)
    Si = np.linalg.inv(Sig_m)
    P = np.linalg.inv(X.T @ Si @ X) @ X.T @ Si
    lam_D = np.linalg.eigvalsh(C_DESI)
    from scipy.optimize import brentq
    f = lambda t: stats.norm.isf(max(genchi_sf(t, lam_D), 1e-300)) - sig_bar
    t_bar = brentq(f, 1e-10, 1e-2)
    # IR arm FIXED at observed (the artifact); NVSS noise+LSS; DESI = c*artifact + LSS + noise
    rng = np.random.default_rng(seed)
    Lr = np.linalg.cholesky(C_NVSS_EMP * F_OD_NVSS_CENTRAL + 1e-20 * np.eye(3))
    LD = np.linalg.cholesky(C_DESI + 1e-20 * np.eye(3))
    hits_full = 0; hits_joint = 0; hits_gd = 0; hits_gdp = 0; hits_fullp = 0; m = 0
    chunk = 100_000
    # consistency for gate D measured against the 2-arm-predicted E (which the artifact drives)
    X2, _, _, Sm2 = assemble2("intrinsic", KAPPA_IR_CENTRAL, ss_ax, F_OD_NVSS_CENTRAL)
    while m < n:
        k = min(chunk, n - m)
        S = rng.normal(0.0, ss_ax, size=(k, 3))
        yN = S + rng.normal(size=(k, 3)) @ Lr.T
        yD = c_wise * y_ir_raw[None, :] + KAPPA_DESI_CENTRAL * S + rng.normal(size=(k, 3)) @ LD.T
        Y = np.hstack([np.tile(y_ir_raw, (k, 1)), yN, yD])
        Eh = Y @ P.T
        Ts = np.einsum("ij,ij->i", Eh, Eh)
        joint5 = np.sqrt(Ts) >= T5
        T2D = np.einsum("ij,ij->i", yD, yD)
        # Gate-D consistency: against per-draw 2-arm GLS prediction
        E2 = np.hstack([np.tile(y_ir_raw, (k, 1)), yN]) @ (np.linalg.inv(X2.T @ np.linalg.inv(Sm2) @ X2) @ X2.T @ np.linalg.inv(Sm2)).T
        d = yD - E2
        m2 = np.einsum("ij,jk,ik->i", d, np.linalg.inv(C_DESI), d)
        gd = (T2D >= t_bar) & (stats.chi2.sf(m2, 3) >= 0.05)
        # projected gate under this null: the artifact aligns with the locked prediction by
        # construction -> this is the projected gate's WORST case (quantifies the c bound)
        sig_proj_ax = float(np.sqrt(E_LOCK_DIR @ C_DESI @ E_LOCK_DIR))
        gdp = (yD @ E_LOCK_DIR) / sig_proj_ax >= sig_bar
        hits_joint += int(joint5.sum()); hits_gd += int(gd.sum()); hits_gdp += int(gdp.sum())
        hits_full += int((joint5 & gd).sum()); hits_fullp += int((joint5 & gdp).sum()); m += k
    return {"FPR_joint5": hits_joint / n, "FPR_gateD": hits_gd / n, "FPR_full": hits_full / n,
            "FPR_gateD_proj": hits_gdp / n, "FPR_full_proj": hits_fullp / n}

wise_out = {}
for c in [0.0, 0.1, 0.25, 0.5, 1.0]:
    r = fpr_wise_artifact(c, CC, RNG_MASTER + int(c * 1e3) + 5)
    wise_out[f"c={c}"] = r
    print(f"  c_WISE={c:>4}: FPR(joint5)={r['FPR_joint5']:.2e} FPR(gateD2.5)={r['FPR_gateD']:.2e}"
          f"/proj {r['FPR_gateD_proj']:.2e} FPR(full)={r['FPR_full']:.2e}"
          f"/proj {r['FPR_full_proj']:.2e}")

# ----------------------------------------------------------------------------------------------
# STEP 7 -- tomographic shells (the redshift kill made visible): per-shell standalone power
# ----------------------------------------------------------------------------------------------
print("\n=== TOMOGRAPHY (geometry A, carried-central knobs): per-shell DESI excess sigma ===")
# DR1 QSO dN/dz (DESI 2024 II): roughly flat 0.8-2.1, declining tail to 3.5. Shell fractions of
# N_eff central: [0.8,1.3]=0.30, [1.3,1.8]=0.30, [1.8,2.6]=0.27, [2.6,3.5]=0.13.
SHELLS = {"0.8-1.3": 0.30, "1.3-1.8": 0.30, "1.8-2.6": 0.27, "2.6-3.5": 0.13}
E_amp_carried = power_out["carried-central"]["E_true_amp"]
tomo = {}
for sh, frac in SHELLS.items():
    Csh = desi_cov(geomA, int(DESI_NEFF_CENTRAL * frac), DESI_C1_CENTRAL, F_TEMP_CENTRAL,
                   L_DESI_CENTRAL, 1000, RNG_MASTER + skey(sh))
    lam_sh = np.linalg.eigvalsh(Csh)
    sig_sh = float(stats.norm.isf(max(genchi_sf(E_amp_carried ** 2, lam_sh), 1e-300)))
    tomo[sh] = {"N": int(DESI_NEFF_CENTRAL * frac), "sigma_at_E": sig_sh,
                "sigma_D_vec": float(np.sqrt(np.trace(Csh)))}
    print(f"  z {sh}: N={tomo[sh]['N']:,} sigma_D={tomo[sh]['sigma_D_vec']:.5f} "
          f"standalone-excess sigma@E={sig_sh:.2f}")

out = {
    "pinned_inputs": {
        "DESI": {"f_sky": DESI_F_SKY, "area_deg2": 7249.0, "Neff_grid": DESI_NEFF_GRID,
                 "x_grid": DESI_X_GRID, "alpha": DESI_ALPHA,
                 "Dkin_grid": {str(k): v for k, v in DKIN_DESI_GRID.items()},
                 "C1_grid": DESI_C1_GRID, "f_temp_grid": F_TEMP_GRID,
                 "L_DESI_grid": L_DESI_GRID, "kappa_DESI_grid": KAPPA_DESI_GRID,
                 "rho_IR_DESI_grid": RHO_IR_DESI_GRID,
                 "source": "DESI 2024 II arXiv:2411.12020 (N=856,652 / 7,249 deg2 / 87.6%); "
                           "Chaussidon+2023 arXiv:2208.08511 (RF grz+W1W2, 16.5<r<23); "
                           "arXiv:2606.00551 (DR1 QSO 0.8<z<3.0 N=1,176,570; 3.45sigma "
                           "y-component residual warning); Cheng+ arXiv:2309.02490 (sigma_S); "
                           "Tiwari+2024 arXiv:2510.23769 (C1 anchor)"},
        "shared_LSS": {"sigma_S_primary": SIGMA_S_POST_EXCISION, "kappa_IR": KAPPA_IR_CENTRAL},
    },
    "anchors": {"ir_sigma_raw_1e4cov": sig_ir_raw_check, "ir_sigma_carried_1e4cov":
                sig_ir_car_check, "nvss_sigma": sig_nvss_check,
                "joint_gls_raw_sigmaS0_IRNVSS": sig_anchor},
    "footprint": {k: {"n_pix": g.n_unmasked, "f_sky": float(g.f_sky)} for k, g in GEOMS.items()},
    "desi_cov_report": cov_report,
    "power": power_out, "power_strips": strips,
    "fpr_shared_LSS": fpr_out, "fpr_wise_artifact": wise_out,
    "tomography": tomo,
    "runtime_s": time.time() - t_start,
}
Path(ROOT / "state/desi_power_calc.json").write_text(json.dumps(out, indent=2))
print(f"\n[done] state/desi_power_calc.json written; runtime {out['runtime_s']:.0f}s")
