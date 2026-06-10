#!/usr/bin/env python
"""A10 DESIGN (Phase 0, PROPOSAL ONLY -- NOT FROZEN): power calculation for a pre-registered
joint IR+radio matter-dipole statistic (the gate for the whole >=5sigma arc).

BLINDING: no new real dipole is computed. Inputs are (a) the LOCKED terminal IR/NVSS vectors +
null archives (finding f3ad0dc8; state/finalize_obs.json, review/fable5_nulls.npz), (b) the real
NVSS MASK only (masks are always null inputs; real NVSS counts are NOT re-fit), (c) literature-
pinned RACS-low forecast parameters (catalog NOT acquired). RACS enters as a synthetic arm only.

Proposed statistic P-A10 (to freeze only after sign-off):
  per arm i:  y_i = D_i - D_kin,i*c_CMB - L_i      (L = frozen IR leakage vector; 0 for radio)
  model:      y = (B (x) I3) E + (w (x) I3) S + eps
     E  = common cosmic excess 3-vector (the SIGNAL)
     B_i = 1,1,1 (intrinsic flavor) or D_kin,i/D_kin,IR (velocity flavor)
     S  = shared local-LSS dipole 3-vector (NUISANCE), response w = (kappa_IR, 1, 1),
          prior S ~ N(0, sigma_Sax^2 I3) with |S|_rms = sqrt(3)*sigma_Sax
     eps ~ N(0, Sigma_noise); Sigma_noise = blockdiag(C_IR, C_radio_joint(6x6)) where the radio
          6x6 carries the NVSS-RACS overlap correlation (shared sky + clustering + sources)
  GLS (S marginalized analytically):
     Sigma_m = Sigma_noise + sigma_Sax^2 (w w^T (x) I3)
     E_hat   = (X^T Sigma_m^-1 X)^-1 X^T Sigma_m^-1 y,   X = B (x) I3
     T_A10   = |E_hat|; tail = FROZEN gen-chi machinery on eigenvalues of Cov(E_hat)
               (identical D4 method; 3-dof statistic; LEE captured by construction).

Outputs: state/a10_power_calc.json + printed tables. Advisory design artifact (ANALYZE/blind).
"""
from __future__ import annotations

import json
import sys
import time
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
from cosmic_dipole.radio import (  # noqa: E402
    build_radio_geometry, fiducial_radio_clustering_cl, B_CUT_DEG as NVSS_B_CUT,
)

RNG_MASTER = 20260610

# ----------------------------------------------------------------------------------------------
# PINNED FORECAST INPUTS (every number sourced; values to be re-pinned exactly at RACS build)
# ----------------------------------------------------------------------------------------------
# RACS-low DR1 (Hale et al. 2021, PASA; catalogue dec range -80..+30, |b|>5 pre-applied,
# 887.5 MHz, ~2.1M sources, median rms ~0.25 mJy/beam). Dipole-grade cut from Wagenveld+2023
# (A&A 675 A72): S>15 mJy -> 451,003 (Nside=32 masking) / Oayda+2024 (MNRAS 531:4545): 459,276.
# Our |b|>10 + reliability cuts will shave ~10-20% -> grid below.
RACS_DEC_MIN, RACS_DEC_MAX = -80.0, 30.0
RACS_B_CUT_DEG = 10.0
# 300-450k = S>15 mJy scenarios (Wagenveld/Oayda counts, minus our |b|>10 + reliability cuts);
# 700-900k = deeper-cut scenario (S>~10 mJy; RACS median rms 0.25 mJy/beam makes 10 mJy a ~40
# sigma cut -- viable IF the rms-uniformity gate passes; decided at build, frozen rule, blind).
RACS_N_GRID = [300_000, 400_000, 450_000, 700_000, 900_000]
RACS_N_CENTRAL = 400_000
# RACS x at its flux limit ~0.78 (Wagenveld+2023 fit); alpha distribution ~N(0.75, 0.20)
# (synchrotron; same convention as NVSS R2). D_kin_RACS = [2 + x(1+alpha)]*beta.
BETA_CMB = 0.0012336                      # frozen (constants.py)
RACS_X_FORECAST = 0.78                    # Wagenveld+2023; MEASURED at build per A3 rule
RACS_ALPHA = 0.75
D_KIN_RACS = (2.0 + RACS_X_FORECAST * (1.0 + RACS_ALPHA)) * BETA_CMB   # ~4.15e-3
# Overlap source-matching: NVSS S>15mJy@1.4GHz sources sit at ~21 mJy@887.5 (alpha 0.75),
# above the RACS 15 mJy cut; spectral-index scatter takes some below -> matched fraction.
MATCH_FRACTION = 0.85
# Shared-LSS nuisance scale grid, |S|_rms (the local-structure dipole seen by the radio arms):
# Cheng+2024 (arXiv:2309.02490) LCDM NVSS clustering dipole = 2.0e-3 (min) .. 4.3e-3 (fiducial),
# ~80% from z<0.2 / z<0.05. Post-excision (2MRS+NED cross-match, Oayda+2024: -10..15% amplitude)
# residual target ~1.0e-3. Grid spans no-LSS .. pre-excision-fiducial.
SIGMA_S_GRID = [0.0, 0.5e-3, 1.0e-3, 2.0e-3, 3.0e-3, 4.3e-3]
SIGMA_S_POST_EXCISION = 1.0e-3
# IR coupling to the shared local-LSS dipole, relative to radio: ratio of clustering-dipole RMS,
# IR C1=0.91e-6 (pinned Tiwari+2024) -> 0.81e-3 vs radio C1=1e-5 -> 2.68e-3 => ~0.30; CatWISE
# z~1.4 color selection holds the z<0.1 fraction low. Grid brackets it.
KAPPA_IR_GRID = [0.2, 0.35, 0.5]
KAPPA_IR_CENTRAL = 0.35
# Radio shot-noise overdispersion (NVSS components-not-sources; RACS 25" beam likewise):
# arXiv:2509.16732 (PRL) negative-binomial -> amplitude-uncertainty inflation up to ~+60%.
# Variance inflation grid: none / mid (+30% sigma) / hi (+60% sigma) -- the locked f3ad0dc8 band.
F_OD_GRID = [1.0, 1.69, 2.56]
F_OD_CENTRAL = 1.69
# IR x-method envelope (A3): D_kin_IR at x=1.529 (pinned) vs x=2.0 (most conservative; from the
# locked fable5 sigma_vs_x scan).
D_KIN_IR_X2 = 0.007702515584965117

N_PIXMOCKS = 3000          # per RACS-N config, for the radio joint 6x6 covariance
N_POWER_DRAWS = 20_000     # signal-hypothesis draws per power config
N_FPR_DRAWS = 4_000_000    # Gaussian vector-level draws for FPR (resolves ~1e-6)
SYNFAST_LMAX = 191         # mirrors the frozen null prescription (S9)

CMB_APEX = lb_to_unitvec(264.021, 48.253)

t_start = time.time()

# ----------------------------------------------------------------------------------------------
# STEP 0 -- locked artifacts
# ----------------------------------------------------------------------------------------------
fin = json.load(open(ROOT / "state/finalize_obs.json"))
jur = json.load(open(ROOT / "state/joint_unblind_results.json"))
npz = np.load(ROOT / "review/fable5_nulls.npz")

vec_ir = np.array(fin["vec"])              # locked IR dipole vector
dkin_ir = np.array(fin["dkin_vec"])        # locked IR kinematic vector (x=1.529)
Lvec = np.array(fin["leakage_vec"])        # frozen leakage vector
y_ir_raw = vec_ir - dkin_ir
y_ir_carried = vec_ir - Lvec - dkin_ir
y_ir_loweredge = vec_ir - Lvec - D_KIN_IR_X2 * CMB_APEX   # carried + most conservative x

vec_nvss = np.array(npz["radio_vec"])
dkin_nvss = np.array(npz["radio_dkin"])
y_nvss = vec_nvss - dkin_nvss
D_KIN_NVSS = float(jur["radio"]["Dkin"])
D_KIN_IR = float(jur["ir"]["Dkin"])

ir_nulls = npz["ir_null_vecs"]             # (1e4, 3) fitted dipole vectors under the null
nvss_nulls = npz["radio_null_vecs"]
C_IR = np.cov((ir_nulls - ir_nulls.mean(0)).T)
C_NVSS_EMP = np.cov((nvss_nulls - nvss_nulls.mean(0)).T)

# convention check: reproduce the locked per-arm sigmas from the frozen gen-chi machinery
lam_ir = np.linalg.eigvalsh(C_IR)
sig_ir_raw_check = float(stats.norm.isf(genchi_sf(float(y_ir_raw @ y_ir_raw), lam_ir)))
sig_ir_car_check = float(stats.norm.isf(genchi_sf(float(y_ir_carried @ y_ir_carried), lam_ir)))
lam_nvss = np.linalg.eigvalsh(C_NVSS_EMP)
sig_nvss_check = float(stats.norm.isf(genchi_sf(float(y_nvss @ y_nvss), lam_nvss)))
print(f"[anchor] IR sigma raw/carried = {sig_ir_raw_check:.2f}/{sig_ir_car_check:.2f} "
      f"(locked 5.30/4.71, 1e4-null cov vs 1e6) | NVSS sigma = {sig_nvss_check:.2f} (locked 2.24-2.26)")

# ----------------------------------------------------------------------------------------------
# STEP 1 -- radio joint covariance from shared-sky pixel mocks (NVSS mask real; RACS forecast)
# ----------------------------------------------------------------------------------------------
def build_geom_from_keep(nside: int, keep: np.ndarray) -> Geometry:
    ipix = np.nonzero(keep)[0]
    pv = np.asarray(hp.pix2vec(nside, ipix), dtype=float).T
    design = np.column_stack([np.ones(len(ipix)), pv])
    xtx_inv = np.linalg.inv(design.T @ design)
    return Geometry(nside, keep, pv, design, xtx_inv, xtx_inv @ design.T)

NSIDE = 64
npix = hp.nside2npix(NSIDE)
keep_nvss, _counts_unused, _dec_unused = build_radio_geometry(NSIDE)   # real NVSS mask only
pl, pb = hp.pix2ang(NSIDE, np.arange(npix), lonlat=True)
pdec = SkyCoord(pl * u.deg, pb * u.deg, frame="galactic").icrs.dec.deg
keep_racs = (np.abs(pb) > RACS_B_CUT_DEG) & (pdec > RACS_DEC_MIN) & (pdec < RACS_DEC_MAX)

geom_nvss = build_geom_from_keep(NSIDE, keep_nvss)
geom_racs = build_geom_from_keep(NSIDE, keep_racs)
overlap_in_nvss = keep_racs[keep_nvss]      # NVSS-kept pixels that RACS also sees
overlap_in_racs = keep_nvss[keep_racs]      # RACS-kept pixels that NVSS also sees
N_NVSS = 345_173                            # locked R2
f_sky_racs = float(keep_racs.mean())
print(f"[geom] NVSS f_sky={geom_nvss.f_sky:.3f} n={geom_nvss.n_unmasked} | "
      f"RACS f_sky={f_sky_racs:.3f} n={geom_racs.n_unmasked} | "
      f"overlap {overlap_in_racs.mean()*100:.0f}% of RACS pixels")

cl_radio = fiducial_radio_clustering_cl(SYNFAST_LMAX)

def radio_joint_mocks(n_racs: int, n_mocks: int, seed: int):
    """Shared-sky mocks: one clustering field + shared sources in the overlap."""
    rng = np.random.default_rng(seed)
    mu1 = N_NVSS / geom_nvss.n_unmasked
    mu2 = n_racs / geom_racs.n_unmasked
    dk1 = 1.0 + geom_nvss.pix_vecs @ (D_KIN_NVSS * CMB_APEX)
    dk2 = 1.0 + geom_racs.pix_vecs @ (D_KIN_RACS * CMB_APEX)
    out = np.empty((n_mocks, 6))
    for m in range(n_mocks):
        g = hp.synfast(cl_radio, NSIDE, lmax=SYNFAST_LMAX, verbose=False) \
            if "verbose" in hp.synfast.__code__.co_varnames else hp.synfast(cl_radio, NSIDE, lmax=SYNFAST_LMAX)
        gn = np.clip(1.0 + g[keep_nvss], 0.05, None)
        gr = np.clip(1.0 + g[keep_racs], 0.05, None)
        lam1 = mu1 * gn * dk1
        c1 = rng.poisson(lam1).astype(float)
        # RACS: shared sources in overlap (binomial-thinned NVSS counts) + RACS-only Poisson
        lam2 = mu2 * gr * dk2
        c2 = rng.poisson(lam2).astype(float)
        shared_extra = np.zeros(geom_racs.n_unmasked)
        c1_overlap = c1[overlap_in_nvss]
        shared = rng.binomial(c1_overlap.astype(int), MATCH_FRACTION).astype(float)
        # replace the matched part of the independent draw with the shared component
        lam2_overlap = lam2[overlap_in_racs]
        lam_shared = MATCH_FRACTION * mu1 * gn[overlap_in_nvss] * dk1[overlap_in_nvss]
        extra = rng.poisson(np.clip(lam2_overlap - lam_shared, 0.0, None)).astype(float)
        c2_overlap = shared + extra
        c2[overlap_in_racs] = c2_overlap
        f1 = fit_dipole(c1, geom_nvss)
        f2 = fit_dipole(c2, geom_racs)
        out[m, :3] = f1.vec
        out[m, 3:] = f2.vec
    return out

RADIO_COV = {}
for n_racs in RACS_N_GRID:
    mk = radio_joint_mocks(n_racs, N_PIXMOCKS, RNG_MASTER + n_racs)
    res = mk - mk.mean(0)
    cov6 = np.cov(res.T)
    # realism rescale: NVSS block -> the locked empirical cov (includes dec-template machinery);
    # RACS + cross inherit the same inflation factor (RACS gets its own template at build).
    a2 = np.trace(C_NVSS_EMP) / np.trace(cov6[:3, :3])
    cov6_use = cov6 * a2
    cov6_use[:3, :3] = C_NVSS_EMP
    rho = cov6[:3, 3:].trace() / np.sqrt(cov6[:3, :3].trace() * cov6[3:, 3:].trace())
    RADIO_COV[n_racs] = {"cov6": cov6_use, "a2": float(a2), "rho_eff": float(rho),
                         "sigma_D_racs": float(np.sqrt(np.trace(cov6_use[3:, 3:])))}
    print(f"[radio-cov] N_RACS={n_racs:,}: sigma_D(RACS)={RADIO_COV[n_racs]['sigma_D_racs']:.5f} "
          f"realism a2={a2:.2f} NVSS-RACS rho_eff={rho:.2f}")

# ----------------------------------------------------------------------------------------------
# STEP 2 -- the P-A10 statistic (analytic GLS + frozen gen-chi tail)
# ----------------------------------------------------------------------------------------------
def assemble(arms, flavor, kappa_ir, sigma_s_ax, f_od, n_racs=None):
    """Return (X, w, Sigma_m, Sigma_noise) for the requested arm set."""
    blocks, Bs, ws = [], [], []
    for a in arms:
        if a == "IR":
            blocks.append(C_IR)
            Bs.append(1.0)
            ws.append(kappa_ir)
        elif a == "NVSS":
            Bs.append(1.0 if flavor == "intrinsic" else D_KIN_NVSS / D_KIN_IR)
            ws.append(1.0)
        elif a == "RACS":
            Bs.append(1.0 if flavor == "intrinsic" else D_KIN_RACS / D_KIN_IR)
            ws.append(1.0)
    n = len(arms)
    Sig = np.zeros((3 * n, 3 * n))
    idx = {a: i for i, a in enumerate(arms)}
    if "IR" in idx:
        i = idx["IR"]
        Sig[3*i:3*i+3, 3*i:3*i+3] = C_IR
    if "NVSS" in idx and "RACS" in idx:
        c6 = RADIO_COV[n_racs]["cov6"] * 1.0
        c6 = c6 * f_od                      # overdispersion inflates the whole radio block
        i, j = idx["NVSS"], idx["RACS"]
        Sig[3*i:3*i+3, 3*i:3*i+3] = c6[:3, :3]
        Sig[3*j:3*j+3, 3*j:3*j+3] = c6[3:, 3:]
        Sig[3*i:3*i+3, 3*j:3*j+3] = c6[:3, 3:]
        Sig[3*j:3*j+3, 3*i:3*i+3] = c6[3:, :3]
    elif "NVSS" in idx:
        i = idx["NVSS"]
        Sig[3*i:3*i+3, 3*i:3*i+3] = C_NVSS_EMP * f_od
    B = np.array(Bs); w = np.array(ws)
    X = np.kron(B[:, None], np.eye(3))
    W = np.kron(w[:, None], np.eye(3))
    Sig_m = Sig + sigma_s_ax**2 * (W @ W.T)
    return X, W, Sig, Sig_m

def gls(y, X, Sig_m):
    Si = np.linalg.inv(Sig_m)
    A = np.linalg.inv(X.T @ Si @ X)
    Ehat = A @ X.T @ Si @ y
    return Ehat, A   # A = Cov(E_hat) when Sig_m is the true covariance

def sigma_of(y, X, Sig_m, lam=None):
    Ehat, A = gls(y, X, Sig_m)
    lam = np.linalg.eigvalsh(A) if lam is None else lam
    p = genchi_sf(float(Ehat @ Ehat), lam)
    return float(stats.norm.isf(max(p, 1e-300))), Ehat, A

# anchor: reproduce the fable5 joint GLS on existing data (sigma_S=0, raw, independence)
sig_anchor, E_anchor, _ = sigma_of(
    np.concatenate([y_ir_raw, y_nvss]),
    *(lambda X, W, S, Sm: (X, Sm))(*assemble(["IR", "NVSS"], "intrinsic", KAPPA_IR_CENTRAL, 0.0, 1.0)))
print(f"[anchor] joint GLS IR+NVSS raw, sigma_S=0: {sig_anchor:.2f} "
      f"(fable5 recorded 6.03) | E_hat apex {unitvec_to_lb(E_anchor/np.linalg.norm(E_anchor))}")

# ----------------------------------------------------------------------------------------------
# STEP 3 -- existing-data cost table: what the S-marginalization does to IR+NVSS
# ----------------------------------------------------------------------------------------------
print("\n=== EXISTING DATA (IR+NVSS): joint sigma vs shared-LSS prior (intrinsic flavor) ===")
print(f"{'sigma_S(|S|rms)':>16} | {'raw':>6} {'carried':>8}")
existing_table = {}
for ss in SIGMA_S_GRID:
    ss_ax = ss / np.sqrt(3.0)
    X, W, Sig, Sig_m = assemble(["IR", "NVSS"], "intrinsic", KAPPA_IR_CENTRAL, ss_ax, F_OD_CENTRAL)
    s_raw, _, _ = sigma_of(np.concatenate([y_ir_raw, y_nvss]), X, Sig_m)
    s_car, _, _ = sigma_of(np.concatenate([y_ir_carried, y_nvss]), X, Sig_m)
    existing_table[ss] = {"raw": s_raw, "carried": s_car}
    print(f"{ss*1e3:>13.1f}e-3 | {s_raw:>6.2f} {s_car:>8.2f}")

# ----------------------------------------------------------------------------------------------
# STEP 4 -- POWER with RACS: P(joint clears 5 sigma | the dipole is real at the locked level)
# ----------------------------------------------------------------------------------------------
def power_config(ir_variant, flavor, sigma_s, f_od, n_racs, kappa_ir, seed, n_draws=N_POWER_DRAWS):
    """Conditional power: locked IR+NVSS fixed at observed; RACS drawn under H1."""
    y_ir = {"raw": y_ir_raw, "carried": y_ir_carried, "loweredge": y_ir_loweredge}[ir_variant]
    ss_ax = sigma_s / np.sqrt(3.0)
    X, W, Sig, Sig_m = assemble(["IR", "NVSS", "RACS"], flavor, kappa_ir, ss_ax, f_od, n_racs)
    # E_true: self-consistent GLS fit on the locked two arms under the same model
    X2, W2, Sig2, Sig_m2 = assemble(["IR", "NVSS"], flavor, kappa_ir, ss_ax, f_od)
    E_true, _ = gls(np.concatenate([y_ir, y_nvss]), X2, Sig_m2)
    B_R = 1.0 if flavor == "intrinsic" else D_KIN_RACS / D_KIN_IR
    # null calibration of the 3-arm statistic (eigenvalues of Cov(E_hat) under Sig_m)
    _, A = gls(np.zeros(9), X, Sig_m)
    lam = np.linalg.eigvalsh(A)
    T5 = t5_genchi(lam)
    # conditional RACS noise given the NVSS noise implied by (y_nvss, E_true, S_draw)
    c6 = RADIO_COV[n_racs]["cov6"] * f_od
    C_RN, C_NN, C_RR = c6[3:, :3], c6[:3, :3], c6[3:, 3:]
    G = C_RN @ np.linalg.inv(C_NN)
    C_cond = C_RR - G @ C_RN.T
    Lc = np.linalg.cholesky(C_cond + 1e-18 * np.eye(3))
    rng = np.random.default_rng(seed)
    S_draws = rng.normal(0.0, ss_ax if ss_ax > 0 else 0.0, size=(n_draws, 3))
    eps = rng.normal(size=(n_draws, 3)) @ Lc.T
    Ts = np.empty(n_draws)
    racs_sig = np.empty(n_draws)
    lam_R = np.linalg.eigvalsh(C_RR)
    Si = np.linalg.inv(Sig_m)
    Amat = np.linalg.inv(X.T @ Si @ X)
    P = Amat @ X.T @ Si                       # (3, 9) projector: E_hat = P @ y
    for k in range(n_draws):
        S = S_draws[k]
        eps_n_implied = y_nvss - (X2[3:, :] @ E_true) - S          # w_NVSS = 1
        y_r = B_R * E_true + S + G @ eps_n_implied + eps[k]
        y = np.concatenate([y_ir, y_nvss, y_r])
        Eh = P @ y
        Ts[k] = Eh @ Eh
        racs_sig[k] = y_r @ y_r
    power5 = float(np.mean(np.sqrt(Ts) >= T5))
    sig_central, _, _ = sigma_of(np.concatenate(
        [y_ir, y_nvss, B_R * E_true]), X, Sig_m)   # expectation point (no RACS noise)
    # proper RACS standalone sigma per draw via gen-chi:
    racs_p = np.array([genchi_sf(t, lam_R) for t in racs_sig[:2000]])
    p_racs_ge2 = float(np.mean(stats.norm.isf(np.clip(racs_p, 1e-300, 1)) >= 2.0))
    med_sig = float(stats.norm.isf(np.clip(genchi_sf(float(np.median(Ts)), lam), 1e-300, 1)))
    return {"power_5sigma": power5, "sigma_at_expectation": sig_central,
            "sigma_median_over_draws": med_sig, "T5": float(T5),
            "P_RACS_standalone_ge2sigma": p_racs_ge2,
            "E_true_amp": float(np.linalg.norm(E_true))}


def radio_sector_gate(ir_variant, sigma_s_true, f_od, n_racs, seed,
                      sig_bars=(2.0, 2.5, 3.0), n_draws=N_POWER_DRAWS,
                      ir_is_artifact=False, A_lss_fixed=None):
    """GATE R power / conditional-FPR: the RADIO-SECTOR-only common-excess test.
    Statistic: GLS common excess on (NVSS, RACS) with the shared-sky 6x6 cov (no S
    marginalization -- in the radio sector S and E are degenerate; LSS handled by excision +
    the carried band). Consistency: Mahalanobis p of (E_radio - E_IR_pred) under Cov(E_radio).
    If ir_is_artifact: radio contains NO cosmic excess, only fixed LSS (A_lss_fixed CMB-ward)
    + noise -> returns the CONDITIONAL false-positive rate of the gate."""
    y_ir = {"raw": y_ir_raw, "carried": y_ir_carried, "loweredge": y_ir_loweredge}[ir_variant]
    c6 = RADIO_COV[n_racs]["cov6"] * f_od
    Xr = np.kron(np.ones((2, 1)), np.eye(3))
    Sig_r = c6
    Si_r = np.linalg.inv(Sig_r)
    A_r = np.linalg.inv(Xr.T @ Si_r @ Xr)
    P_r = A_r @ Xr.T @ Si_r
    lam_r = np.linalg.eigvalsh(A_r)
    ss_ax = sigma_s_true / np.sqrt(3.0)
    # E_true for H1 = GLS from locked IR+NVSS (intrinsic flavor, matching variant)
    X2, W2, Sig2, Sig_m2 = assemble(["IR", "NVSS"], "intrinsic", KAPPA_IR_CENTRAL, ss_ax, f_od)
    E_true, _ = gls(np.concatenate([y_ir, y_nvss]), X2, Sig_m2)
    rng = np.random.default_rng(seed)
    L6 = np.linalg.cholesky(Sig_r + 1e-20 * np.eye(6))
    if ir_is_artifact:
        mean6 = np.concatenate([A_lss_fixed * CMB_APEX] * 2)
    else:
        # radio arms carry the common excess + a shared LSS draw + noise (NVSS re-drawn too:
        # gate R is about what the radio sector WILL show, not conditioned on past NVSS noise)
        mean6 = np.concatenate([E_true, E_true])
    sig_hits = {b: 0 for b in sig_bars}
    joint_pass = {b: 0 for b in sig_bars}
    maha_pass = 0
    for start in range(0, n_draws, 5000):
        n = min(5000, n_draws - start)
        S_d = rng.normal(0.0, ss_ax, size=(n, 3)) if (ss_ax > 0 and not ir_is_artifact) else np.zeros((n, 3))
        y6 = mean6[None, :] + np.hstack([S_d, S_d]) + rng.normal(size=(n, 6)) @ L6.T
        E_r = y6 @ P_r.T
        T2 = np.einsum("ij,ij->i", E_r, E_r)
        sig = stats.norm.isf(np.clip([genchi_sf(t, lam_r) for t in T2], 1e-300, 1))
        d = E_r - E_true[None, :]
        m2 = np.einsum("ij,jk,ik->i", d, np.linalg.inv(A_r), d)
        ok_maha = stats.chi2.sf(m2, 3) >= 0.05
        maha_pass += int(ok_maha.sum())
        for b in sig_bars:
            sig_hits[b] += int((sig >= b).sum())
            joint_pass[b] += int(((sig >= b) & ok_maha).sum())
    return {"P_sig": {str(b): sig_hits[b] / n_draws for b in sig_bars},
            "P_maha_consistent": maha_pass / n_draws,
            "P_gateR": {str(b): joint_pass[b] / n_draws for b in sig_bars},
            "sigma_at_expectation_radio_sector": float(stats.norm.isf(max(genchi_sf(
                float((P_r @ mean6) @ (P_r @ mean6)), lam_r), 1e-300)))}

print("\n=== POWER (IR+NVSS+RACS): P(T_A10 >= 5sigma threshold | dipole real at locked level) ===")
power_out = {}
HEADLINE = [
    # (label, ir_variant, flavor, sigma_S, f_od, N_RACS, kappa)
    ("raw-central",        "raw",      "intrinsic", SIGMA_S_POST_EXCISION, 1.0,  RACS_N_CENTRAL, KAPPA_IR_CENTRAL),
    ("carried-central",    "carried",  "intrinsic", SIGMA_S_POST_EXCISION, F_OD_CENTRAL, RACS_N_CENTRAL, KAPPA_IR_CENTRAL),
    ("carried-velocity",   "carried",  "velocity",  SIGMA_S_POST_EXCISION, F_OD_CENTRAL, RACS_N_CENTRAL, KAPPA_IR_CENTRAL),
    ("lower-edge",         "loweredge","intrinsic", 2.0e-3, 2.56, RACS_N_CENTRAL, KAPPA_IR_CENTRAL),
    ("no-excision(4.3e-3)","carried",  "intrinsic", 4.3e-3, F_OD_CENTRAL, RACS_N_CENTRAL, KAPPA_IR_CENTRAL),
]
for lab, irv, fl, ss, fod, nr, kap in HEADLINE:
    r = power_config(irv, fl, ss, fod, nr, kap, RNG_MASTER + hash(lab) % 10_000)
    power_out[lab] = {"config": {"ir": irv, "flavor": fl, "sigma_S": ss, "f_od": fod,
                                 "N_RACS": nr, "kappa_IR": kap}, **r}
    print(f"{lab:>22}: P(>=5sig)={r['power_5sigma']:.2f}  sigma@expect={r['sigma_at_expectation']:.2f}  "
          f"median-draw sigma={r['sigma_median_over_draws']:.2f}  P(RACS>=2sig)={r['P_RACS_standalone_ge2sigma']:.2f}")

# sensitivity strips around carried-central
print("\n--- carried-central sensitivity strips ---")
strips = {}
for ss in [0.5e-3, 1.0e-3, 2.0e-3]:
    r = power_config("carried", "intrinsic", ss, F_OD_CENTRAL, RACS_N_CENTRAL, KAPPA_IR_CENTRAL, RNG_MASTER + 1)
    strips[f"sigma_S={ss:.1e}"] = r["power_5sigma"]
    print(f"  sigma_S={ss*1e3:.1f}e-3: power={r['power_5sigma']:.2f} sigma@exp={r['sigma_at_expectation']:.2f}")
for nr in RACS_N_GRID:
    r = power_config("carried", "intrinsic", SIGMA_S_POST_EXCISION, F_OD_CENTRAL, nr, KAPPA_IR_CENTRAL, RNG_MASTER + 2)
    strips[f"N_RACS={nr}"] = r["power_5sigma"]
    print(f"  N_RACS={nr:,}: power={r['power_5sigma']:.2f} sigma@exp={r['sigma_at_expectation']:.2f}")
for fod in F_OD_GRID:
    r = power_config("carried", "intrinsic", SIGMA_S_POST_EXCISION, fod, RACS_N_CENTRAL, KAPPA_IR_CENTRAL, RNG_MASTER + 3)
    strips[f"f_od={fod}"] = r["power_5sigma"]
    print(f"  f_od={fod}: power={r['power_5sigma']:.2f} sigma@exp={r['sigma_at_expectation']:.2f}")
for kap in KAPPA_IR_GRID:
    r = power_config("carried", "intrinsic", SIGMA_S_POST_EXCISION, F_OD_CENTRAL, RACS_N_CENTRAL, kap, RNG_MASTER + 4)
    strips[f"kappa={kap}"] = r["power_5sigma"]
    print(f"  kappa_IR={kap}: power={r['power_5sigma']:.2f} sigma@exp={r['sigma_at_expectation']:.2f}")

# ----------------------------------------------------------------------------------------------
# STEP 4b -- GATE R: radio-sector-only confirmation (the genuinely NEW-data gate)
# ----------------------------------------------------------------------------------------------
print("\n=== GATE R (radio sector NVSS+RACS only): power under H1 and conditional FPR ===")
gateR = {}
for lab, nr, fod in [("central(400k,od-mid)", RACS_N_CENTRAL, F_OD_CENTRAL),
                     ("no-od(400k)", RACS_N_CENTRAL, 1.0),
                     ("deep(700k,od-mid)", 700_000, F_OD_CENTRAL),
                     ("deep(900k,od-mid)", 900_000, F_OD_CENTRAL)]:
    g = radio_sector_gate("carried", SIGMA_S_POST_EXCISION, fod, nr, RNG_MASTER + 5)
    gateR[f"H1_{lab}"] = g
    print(f"H1 {lab:>22}: sector-sig@exp={g['sigma_at_expectation_radio_sector']:.2f} "
          f"P(>=2/2.5/3sig)={g['P_sig']['2.0']:.2f}/{g['P_sig']['2.5']:.2f}/{g['P_sig']['3.0']:.2f} "
          f"P(maha-ok)={g['P_maha_consistent']:.2f} P(gateR@2)={g['P_gateR']['2.0']:.2f}")
for lab, A in [("IR-artifact+LSS-excised(1e-3)", 1.0e-3),
               ("IR-artifact+LSS-unexcised(4.3e-3)", 4.3e-3)]:
    g = radio_sector_gate("carried", 0.0, F_OD_CENTRAL, RACS_N_CENTRAL, RNG_MASTER + 6,
                          ir_is_artifact=True, A_lss_fixed=A)
    gateR[f"FPR_{lab}"] = g
    print(f"FPR {lab:>30}: P(gateR@2.0)={g['P_gateR']['2.0']:.3f} "
          f"P(gateR@2.5)={g['P_gateR']['2.5']:.3f} (sector mean-shift {g['sigma_at_expectation_radio_sector']:.2f}sig)")

# ----------------------------------------------------------------------------------------------
# STEP 4c -- FULL-VERDICT probability under H1 (carried-central): locked NVSS + fresh RACS,
# P(joint >=5sigma AND radio-sector gate R) -- the realistic unblinding-time evaluation
# ----------------------------------------------------------------------------------------------
def full_verdict_h1(ir_variant="carried", sigma_s=SIGMA_S_POST_EXCISION, f_od=F_OD_CENTRAL,
                    n_racs=RACS_N_CENTRAL, kappa_ir=KAPPA_IR_CENTRAL, seed=RNG_MASTER + 9,
                    sector_bar=2.0, n_draws=N_POWER_DRAWS):
    y_ir = {"raw": y_ir_raw, "carried": y_ir_carried, "loweredge": y_ir_loweredge}[ir_variant]
    ss_ax = sigma_s / np.sqrt(3.0)
    X, W, Sig, Sig_m = assemble(["IR", "NVSS", "RACS"], "intrinsic", kappa_ir, ss_ax, f_od, n_racs)
    X2, _, _, Sig_m2 = assemble(["IR", "NVSS"], "intrinsic", kappa_ir, ss_ax, f_od)
    E_true, _ = gls(np.concatenate([y_ir, y_nvss]), X2, Sig_m2)
    _, A = gls(np.zeros(9), X, Sig_m)
    lamj = np.linalg.eigvalsh(A)
    T5 = t5_genchi(lamj)
    Si = np.linalg.inv(Sig_m)
    Pj = np.linalg.inv(X.T @ Si @ X) @ X.T @ Si
    c6 = RADIO_COV[n_racs]["cov6"] * f_od
    C_RN, C_NN, C_RR = c6[3:, :3], c6[:3, :3], c6[3:, 3:]
    G = C_RN @ np.linalg.inv(C_NN)
    C_cond = C_RR - G @ C_RN.T
    Lc = np.linalg.cholesky(C_cond + 1e-18 * np.eye(3))
    # sector GLS on (locked NVSS, fresh RACS)
    Xr = np.kron(np.ones((2, 1)), np.eye(3))
    Si_r = np.linalg.inv(c6)
    A_r = np.linalg.inv(Xr.T @ Si_r @ Xr)
    P_r = A_r @ Xr.T @ Si_r
    lam_r = np.linalg.eigvalsh(A_r)
    C_maha = A_r + C_IR     # sector estimate vs the IR-predicted excess, both uncertain
    Cm_inv = np.linalg.inv(C_maha)
    rng = np.random.default_rng(seed)
    nJ = nR = nJR = 0
    for start in range(0, n_draws, 5000):
        n = min(5000, n_draws - start)
        S_d = rng.normal(0.0, ss_ax, size=(n, 3)) if ss_ax > 0 else np.zeros((n, 3))
        eps_n_implied = y_nvss[None, :] - E_true[None, :] - S_d
        y_r = E_true[None, :] + S_d + eps_n_implied @ G.T + rng.normal(size=(n, 3)) @ Lc.T
        y9 = np.hstack([np.tile(y_ir, (n, 1)), np.tile(y_nvss, (n, 1)), y_r])
        Ej = y9 @ Pj.T
        passJ = np.einsum("ij,ij->i", Ej, Ej) >= T5**2
        y6 = np.hstack([np.tile(y_nvss, (n, 1)), y_r])
        Er = y6 @ P_r.T
        sig_r = stats.norm.isf(np.clip([genchi_sf(t, lam_r)
                                        for t in np.einsum("ij,ij->i", Er, Er)], 1e-300, 1))
        d = Er - y_ir[None, :]
        ok_maha = stats.chi2.sf(np.einsum("ij,jk,ik->i", d, Cm_inv, d), 3) >= 0.05
        passR = (sig_r >= sector_bar) & ok_maha
        nJ += int(passJ.sum()); nR += int(passR.sum()); nJR += int((passJ & passR).sum())
    return {"P_joint5": nJ / n_draws, "P_gateR_lockedNVSS": nR / n_draws,
            "P_full_verdict": nJR / n_draws, "sector_bar": sector_bar}

print("\n=== FULL VERDICT under H1 (carried-central; locked NVSS + fresh RACS) ===")
fv = {}
for lab, kw in [("central(400k,od-mid)", {}),
                ("no-od(400k)", {"f_od": 1.0}),
                ("deep(700k,od-mid)", {"n_racs": 700_000}),
                ("deep(900k,od-mid)", {"n_racs": 900_000})]:
    r = full_verdict_h1(**kw)
    fv[lab] = r
    print(f"{lab:>22}: P(J>=5sig)={r['P_joint5']:.2f}  P(gateR@2,lockedNVSS)={r['P_gateR_lockedNVSS']:.2f}  "
          f"P(J AND R)={r['P_full_verdict']:.2f}")

# ----------------------------------------------------------------------------------------------
# STEP 5 -- FPR under a shared-LSS systematic null (no cosmic excess; fixed CMB-ward S)
# ----------------------------------------------------------------------------------------------
print("\n=== FPR: no cosmic excess; fixed shared-LSS dipole A toward the CMB apex ===")
def fpr_config(A_lss, statistic_sigma_s, f_od, n_racs, kappa_ir, seed):
    ss_ax = statistic_sigma_s / np.sqrt(3.0)
    X, W, Sig, Sig_m = assemble(["IR", "NVSS", "RACS"], "intrinsic", kappa_ir, ss_ax, f_od, n_racs)
    _, A = gls(np.zeros(9), X, Sig_m)
    lam = np.linalg.eigvalsh(A)
    T5 = t5_genchi(lam)
    Si = np.linalg.inv(Sig_m)
    P = np.linalg.inv(X.T @ Si @ X) @ X.T @ Si
    S_fix = A_lss * CMB_APEX
    w = np.array([kappa_ir, 1.0, 1.0])
    mean_y = np.kron(w, np.eye(3)).T @ S_fix if False else np.concatenate([wi * S_fix for wi in w])
    mu_E = P @ mean_y
    Ltrue = np.linalg.cholesky(Sig + 1e-20 * np.eye(9))
    rng = np.random.default_rng(seed)
    n_hit = 0
    CH = (P @ Ltrue)
    for start in range(0, N_FPR_DRAWS, 1_000_000):
        n = min(1_000_000, N_FPR_DRAWS - start)
        Eh = rng.normal(size=(n, 9)) @ CH.T + mu_E
        n_hit += int(np.sum(np.einsum("ij,ij->i", Eh, Eh) >= T5**2))
    fpr = n_hit / N_FPR_DRAWS
    sig_of_mean = float(stats.norm.isf(max(genchi_sf(float(mu_E @ mu_E), lam), 1e-300)))
    return {"FPR_5sigma": fpr, "n_hit": n_hit, "sigma_of_mean_shift": sig_of_mean, "T5": float(T5)}

fpr_out = {}
for A_lss in [1.0e-3, 2.0e-3, 3.0e-3, 4.3e-3]:
    marg = fpr_config(A_lss, SIGMA_S_POST_EXCISION, F_OD_CENTRAL, RACS_N_CENTRAL, KAPPA_IR_CENTRAL, RNG_MASTER + 7)
    naive = fpr_config(A_lss, 0.0, F_OD_CENTRAL, RACS_N_CENTRAL, KAPPA_IR_CENTRAL, RNG_MASTER + 8)
    fpr_out[f"A={A_lss:.1e}"] = {"marginalized": marg, "naive_independence": naive}
    print(f"A_LSS={A_lss*1e3:.1f}e-3: marginalized FPR={marg['FPR_5sigma']:.2e} (mean-shift {marg['sigma_of_mean_shift']:.2f}sig) | "
          f"naive FPR={naive['FPR_5sigma']:.2e} (mean-shift {naive['sigma_of_mean_shift']:.2f}sig)")

# ----------------------------------------------------------------------------------------------
# STEP 6 -- apex-error forecasts (the cross-check power deliverable)
# ----------------------------------------------------------------------------------------------
def apex_err_68(E_vec, C, n=200_000, seed=0):
    rng = np.random.default_rng(seed)
    L = np.linalg.cholesky(C + 1e-20 * np.eye(3))
    V = E_vec[None, :] + rng.normal(size=(n, 3)) @ L.T
    Vn = V / np.linalg.norm(V, axis=1, keepdims=True)
    t = E_vec / np.linalg.norm(E_vec)
    seps = np.degrees(np.arccos(np.clip(Vn @ t, -1, 1)))
    return float(np.percentile(seps, 68))

E_radio_locked = y_nvss  # the observed NVSS excess vector as the truth scale
apex = {"NVSS_alone_locked_no_od": 20.5}
Xr = np.kron(np.ones((2, 1)), np.eye(3))
for od_lab, fod in [("no_od", 1.0), ("od_mid", F_OD_CENTRAL)]:
    for nr in [RACS_N_CENTRAL, 700_000]:
        c6c = RADIO_COV[nr]["cov6"] * fod
        A_r = np.linalg.inv(Xr.T @ np.linalg.inv(c6c) @ Xr)
        apex[f"RACS_alone_{od_lab}_{nr}"] = apex_err_68(E_radio_locked, c6c[3:, 3:], seed=11)
        apex[f"radio_combined_{od_lab}_{nr}"] = apex_err_68(E_radio_locked, A_r, seed=12)
print("\n[apex-68%, excess-vector scale 0.0117] NVSS alone (locked, no od): 20.5 deg")
for nr in [RACS_N_CENTRAL, 700_000]:
    print(f"  N_RACS={nr:,}: RACS alone {apex[f'RACS_alone_no_od_{nr}']:.1f} (no od) / "
          f"{apex[f'RACS_alone_od_mid_{nr}']:.1f} (od-mid) | combined "
          f"{apex[f'radio_combined_no_od_{nr}']:.1f} (no od) / {apex[f'radio_combined_od_mid_{nr}']:.1f} (od-mid)")

# LSS-bias of the E estimate: how much of a fixed CMB-ward LSS dipole leaks into E_hat
# (the amplitude-interpretation argument for marginalization, beyond FPR)
bias = {}
for ss_lab, ss in [("naive(sigma_S=0)", 0.0), ("marginalized(1e-3)", SIGMA_S_POST_EXCISION)]:
    X, W, Sig, Sig_m = assemble(["IR", "NVSS", "RACS"], "intrinsic", KAPPA_IR_CENTRAL,
                                ss / np.sqrt(3.0), F_OD_CENTRAL, RACS_N_CENTRAL)
    Si = np.linalg.inv(Sig_m)
    P = np.linalg.inv(X.T @ Si @ X) @ X.T @ Si
    mu = P @ np.concatenate([wi * (4.3e-3 * CMB_APEX) for wi in (KAPPA_IR_CENTRAL, 1.0, 1.0)])
    bias[ss_lab] = float(np.linalg.norm(mu))
print(f"[E-bias from un-modeled fiducial LSS 4.3e-3]: naive {bias['naive(sigma_S=0)']*1e3:.2f}e-3 "
      f"vs marginalized {bias['marginalized(1e-3)']*1e3:.2f}e-3 (of excess ~11.5e-3)")

out = {
    "pinned_inputs": {
        "RACS": {"dec_range": [RACS_DEC_MIN, RACS_DEC_MAX], "b_cut": RACS_B_CUT_DEG,
                 "N_grid": RACS_N_GRID, "x_forecast": RACS_X_FORECAST, "alpha": RACS_ALPHA,
                 "D_kin_forecast": D_KIN_RACS, "f_sky": f_sky_racs,
                 "source": "Hale+2021 PASA (DR1); Wagenveld+2023 A&A 675 A72 (S>15mJy counts, x); Oayda+2024 MNRAS 531:4545"},
        "shared_LSS": {"sigma_S_grid": SIGMA_S_GRID, "post_excision_target": SIGMA_S_POST_EXCISION,
                       "kappa_IR_grid": KAPPA_IR_GRID,
                       "source": "Cheng+ arXiv:2309.02490 (LCDM NVSS clustering dipole 2.0-4.3e-3); Tiwari&Nusser 2016 (z<0.1 dominance); Oayda+2024 (2MRS+NED excision -10-15%)"},
        "overdispersion": {"f_od_grid": F_OD_GRID, "source": "arXiv:2509.16732 PRL (neg-binomial, up to +60% amp uncertainty)"},
        "match_fraction_overlap": MATCH_FRACTION,
    },
    "anchors": {"ir_sigma_raw_1e4cov": sig_ir_raw_check, "ir_sigma_carried_1e4cov": sig_ir_car_check,
                "nvss_sigma": sig_nvss_check, "joint_gls_raw_sigmaS0": sig_anchor,
                "fable5_recorded": {"ir_raw": 5.30, "ir_carried": 4.71, "joint_gls": 6.03}},
    "radio_cov_forecast": {str(k): {kk: vv for kk, vv in v.items() if kk != "cov6"}
                           for k, v in RADIO_COV.items()},
    "existing_data_sigma_vs_sigmaS": existing_table,
    "power": power_out, "power_strips": strips, "gateR": gateR, "full_verdict_h1": fv,
    "fpr_shared_LSS": fpr_out, "apex_err_deg": apex, "E_bias_from_LSS_4p3em3": bias,
    "runtime_s": time.time() - t_start,
}
(ROOT / "state/a10_power_calc.json").write_text(json.dumps(out, indent=2))
print(f"\n[done] {out['runtime_s']:.0f}s -> state/a10_power_calc.json")
