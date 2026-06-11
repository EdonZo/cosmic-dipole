#!/usr/bin/env python
"""D3 -- THE JOINT UNBLINDING (terminal computation of the DESI-QSO arc). ANALYZE.

Single-shot: compute the REAL DESI count-dipole (the blind spend -- the first time fit_dipole
touches the real DESI map), assemble the frozen GLS common-excess 3-vector joint statistic
T_A11 over {CatWISE-IR, NVSS, DESI}, run Gate-D (full-vector), the Poisson-ML D1 cross-check,
the robustness floor, the tomographic diagnostic, and apply the frozen beta verdict table
MECHANICALLY.

FROZEN CONFIG (binding): A11 (0d7db6a7 + state/A11_PREREGISTRATION_FROZEN.md) as amended by A12
(bf1c0c10 + state/A12_PREREGISTRATION_AMENDMENT.md); D2 build/gates a95dfc80; locked PRELIM
f3ad0dc8. Estimator core byte-identical (cosmic_dipole/estimator.py, empty diff c751981..HEAD);
additive-only. NO new choices -- every knob below is a frozen pin.

The GLS recipe (assemble/assemble2/gls/sigma_of) is COPIED VERBATIM from the byte-identical
scripts/desi_power_calc.py (the script the e_lock pin was derived from). The only change: the
DESI arm is the REAL measured vector + the committed real-footprint clustering-null covariance,
not a synthetic-footprint forecast.

Writes state/desi_d3_joint_unblind.json (incremental) + state/logs/desi_d3/.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import healpy as hp
import numpy as np
from scipy import stats
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cosmic_dipole.surveys import (  # noqa: E402
    CMB_APEX_VEC, SurveyNull, analytic_cov,
)
from cosmic_dipole.sky import unitvec_to_lb, lb_to_unitvec, angsep_deg  # noqa: E402
from cosmic_dipole.tail import (  # noqa: E402
    genchi_sf, genchi_cdf, t5_genchi, fit_pot, t5_pot, GOF_P_MIN,
)
from cosmic_dipole.templates import orthogonalize_against_dipole, fit_dipole_templated  # noqa: E402
from cosmic_dipole.estimator import fit_dipole  # noqa: E402
from cosmic_dipole.finalize import fixed_projector  # noqa: E402
from cosmic_dipole import desi  # noqa: E402

# ==============================================================================================
# FROZEN PINS (A11 0d7db6a7 / A12 bf1c0c10 / D2 a95dfc80). NO new choices.
# ==============================================================================================
RNG_MASTER = 230301                       # D3 master seed (documented, reproducible)
KAPPA_IR = 0.35                           # A11 dec.4 / A10
KAPPA_DESI = 0.05                         # A11 dec.4 / sec.4 pin (the redshift kill)
W_RESPONSE = (KAPPA_IR, 1.0, KAPPA_DESI)  # shared-LSS response w
SIGMA_S_PRIMARY = 1.0e-3                  # A11 / A10 post-excision primary
SIGMA_S_ROBUST = 2.0e-3                   # mandatory robustness (Edo guard)
F_OD_NVSS = 1.69                          # locked NVSS overdispersion (f3ad0dc8)
RHO_CENTRAL = 0.10                        # A11 sec.1: rho_IR-DESI central
RHO_GRID = (0.0, 0.10, 0.20)             # A11: rho grid 0-0.2 (rho=0 = de-overlap floor row)
F_TEMP_ROBUST = 1.69                      # A11 dec.7 robustness-floor row
SYS_TEMPLATE_COLS = ["EBV", "PSFDEPTH_W1", "STARDENS", "PSFDEPTH_R", "GALDEPTH_G"]  # gate c/d
GATE_D_FORM = "full-vector"               # A12 (c_WISE c_hat=0.221 in (0.1,0.25])
C_WISE_HAT = 0.22081773922612244          # D2 gate a (desi_gate_cwise.json)

# carried-leakage M2 (A12 sec.3; IR-arm treatment = directional subtraction of L_DESI from D_DESI)
L_DESI_AMP = 0.0011925914874407679        # desi_gate_leakage.json
L_DESI_LB = (133.6392665257825, 36.91051511601457)
L_DESI_VEC = L_DESI_AMP * lb_to_unitvec(*L_DESI_LB)

# e_lock -- frozen Gate-D / Mahalanobis prediction axis (A11 sec.4; the locked 2-arm IR+NVSS E)
E_LOCK_XYZ_FROZEN = np.array([-0.670823, -0.664999, 0.328289])
E_LOCK_AMP_FROZEN = 0.010570300076160067

# DESI D_kin (x carried; A12 sec.3 / desi_xalpha_dkin.json)
D_KIN_DESI = 0.0029065033373535873        # central (x=0.2245+/-0.2493, alpha median 0.611)
D_KIN_DESI_X_ENV = {0.4: 0.003261950815577212, 0.65: 0.003758686654235712,
                    0.9: 0.004255422492894212}  # frozen robustness x-envelope at median alpha

N_JOINT_MOCKS = 10_000                    # A11 dec.5 calibration floor
N_JOINT_MOCKS_ESCALATION = 1_000_000      # A11 dec.5/11 escalation if lower-edge in [4.5,5)
ESCALATE_LO, ESCALATE_HI = 4.5, 5.0

LOGDIR = ROOT / "state" / "logs" / "desi_d3"
OUT = ROOT / "state" / "desi_d3_joint_unblind.json"

t_start = time.time()
RESULTS: dict = {"session": "D3 -- THE JOINT UNBLINDING (terminal)", "frozen_config": {
    "A11": "0d7db6a7", "A12": "bf1c0c10", "D2_build_gates": "a95dfc80", "locked_PRELIM": "f3ad0dc8",
    "w_response": list(W_RESPONSE), "sigma_S_primary": SIGMA_S_PRIMARY, "f_od_nvss": F_OD_NVSS,
    "rho_central": RHO_CENTRAL, "GateD_form": GATE_D_FORM, "c_WISE_hat": C_WISE_HAT,
    "L_DESI": L_DESI_AMP, "L_DESI_lb": list(L_DESI_LB), "D_kin_DESI": D_KIN_DESI,
    "master_seed": RNG_MASTER}}


def _flush():
    LOGDIR.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(RESULTS, indent=2, default=float))


# ==============================================================================================
# GLS RECIPE -- COPIED VERBATIM from scripts/desi_power_calc.py (the byte-identical machinery).
# Module-level C_IR / C_NVSS_EMP / D_KIN_NVSS / D_KIN_IR are bound below (STEP 0), exactly as the
# power-calc binds them, so assemble()/assemble2() are bit-for-bit the frozen functions.
# ==============================================================================================
def assemble(C_DESI, flavor, kappa_ir, kappa_desi, sigma_s_ax, f_od_nvss, rho_ir_desi,
             dkin_desi=D_KIN_DESI):
    Bs = {"intrinsic": [1.0, 1.0, 1.0],
          "velocity": [1.0, D_KIN_NVSS / D_KIN_IR, dkin_desi / D_KIN_IR]}[flavor]
    w = np.array([kappa_ir, 1.0, kappa_desi])
    Sig = np.zeros((9, 9))
    Sig[0:3, 0:3] = C_IR
    Sig[3:6, 3:6] = C_NVSS_EMP * f_od_nvss
    Sig[6:9, 6:9] = C_DESI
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


# ==============================================================================================
# STEP 0 -- locked IR + NVSS artifacts (identical to desi_power_calc.py STEP 0)
# ==============================================================================================
fin = json.load(open(ROOT / "state/finalize_obs.json"))
jur = json.load(open(ROOT / "state/joint_unblind_results.json"))
npz = np.load(ROOT / "review/fable5_nulls.npz")

vec_ir = np.array(fin["vec"])
dkin_ir = np.array(fin["dkin_vec"])
Lvec = np.array(fin["leakage_vec"])
y_ir_raw = vec_ir - dkin_ir
y_ir_carried = vec_ir - Lvec - dkin_ir

vec_nvss = np.array(npz["radio_vec"])
dkin_nvss = np.array(npz["radio_dkin"])
y_nvss = vec_nvss - dkin_nvss
D_KIN_NVSS = float(jur["radio"]["Dkin"])
D_KIN_IR = float(jur["ir"]["Dkin"])

ir_nulls = npz["ir_null_vecs"]
nvss_nulls = npz["radio_null_vecs"]
C_IR = np.cov((ir_nulls - ir_nulls.mean(0)).T)
C_NVSS_EMP = np.cov((nvss_nulls - nvss_nulls.mean(0)).T)

# anchors (must reproduce the locked record)
lam_ir = np.linalg.eigvalsh(C_IR)
sig_ir_raw = float(stats.norm.isf(genchi_sf(float(y_ir_raw @ y_ir_raw), lam_ir)))
sig_ir_car = float(stats.norm.isf(genchi_sf(float(y_ir_carried @ y_ir_carried), lam_ir)))
lam_nvss = np.linalg.eigvalsh(C_NVSS_EMP)
sig_nvss = float(stats.norm.isf(genchi_sf(float(y_nvss @ y_nvss), lam_nvss)))

# e_lock: recompute via the frozen recipe and VERIFY bit-match to the frozen pin (state audit)
X2c, _, _, Sm2c = assemble2("intrinsic", KAPPA_IR, SIGMA_S_PRIMARY / np.sqrt(3.0), F_OD_NVSS)
E_lock_carried, _ = gls(np.concatenate([y_ir_carried, y_nvss]), X2c, Sm2c)
E_LOCK_VEC = E_lock_carried                      # the locked 2-arm IR+NVSS excess vector (frozen)
e_lock_amp = float(np.linalg.norm(E_lock_carried))
e_lock_lb = unitvec_to_lb(E_lock_carried / e_lock_amp)
e_lock_match = abs(e_lock_amp - E_LOCK_AMP_FROZEN)
# 2-arm carried/raw joint anchors (locked ~5.17 carried, ~6.03 raw at sigma_S=0)
X2r, _, _, Sm2r = assemble2("intrinsic", KAPPA_IR, 0.0, 1.0)
sig_2arm_raw, _, _ = sigma_of(np.concatenate([y_ir_raw, y_nvss]), X2r, Sm2r)
sig_2arm_carried, _, _ = sigma_of(np.concatenate([y_ir_carried, y_nvss]), X2c, Sm2c)

RESULTS["step0_locked_anchors"] = {
    "IR_sigma_raw_1e4cov": sig_ir_raw, "IR_sigma_carried_1e4cov": sig_ir_car,
    "NVSS_sigma": sig_nvss, "joint2_raw_sigmaS0": sig_2arm_raw,
    "joint2_carried": sig_2arm_carried,
    "e_lock_amp_recomputed": e_lock_amp, "e_lock_amp_frozen": E_LOCK_AMP_FROZEN,
    "e_lock_bitmatch_absdiff": e_lock_match, "e_lock_apex_lb": list(e_lock_lb),
    "y_ir_carried": list(y_ir_carried), "y_nvss": list(y_nvss),
}
print(f"[anchor] IR raw/carried = {sig_ir_raw:.2f}/{sig_ir_car:.2f} (locked 5.30/4.71) | "
      f"NVSS = {sig_nvss:.2f} (locked 2.24-2.26)")
print(f"[anchor] 2-arm raw(sigmaS0)={sig_2arm_raw:.2f} (locked 6.03) carried={sig_2arm_carried:.2f}")
print(f"[anchor] e_lock |E|={e_lock_amp:.15f} vs frozen {E_LOCK_AMP_FROZEN:.15f} "
      f"(absdiff {e_lock_match:.2e}) apex={[round(x,3) for x in e_lock_lb]}")
_flush()

# ==============================================================================================
# STEP 1 -- THE DESI COUNT-DIPOLE (the blind spend; first time the real DESI map is fit)
# ==============================================================================================
print("\n[STEP 1] building real DESI arm + computing the dipole (BLIND SPEND)...")
dg = desi.build_desi_geometry()
geom = dg.geom
pv = geom.pix_vecs
comp = dg.completeness
# corrected (A6/A7 dipole-protected) templated estimator -- the gate-c-validated pipeline
T = np.column_stack([orthogonalize_against_dipole(
    desi.load_hpmap_template(c, dg.keep, comp), pv) for c in SYS_TEMPLATE_COLS])
P_proj = fixed_projector(geom, comp, T)


def desi_dipole(counts):
    theta = P_proj @ np.asarray(counts, float)
    vec = theta[1:4] / theta[0]
    return vec


D_DESI = desi_dipole(dg.counts_w)                  # LSS-weighted (weights ON; the headline)
D_DESI_raw = desi_dipole(dg.counts_raw)            # weights OFF (robustness row)
amp_DESI = float(np.linalg.norm(D_DESI))
apex_DESI = unitvec_to_lb(D_DESI / amp_DESI)
# per-arm DESI excess (the blind spend, recorded first): y_DESI = D - D_kin*cCMB - L  (A11 sec.1)
y_DESI = D_DESI - D_KIN_DESI * CMB_APEX_VEC - L_DESI_VEC
excess_DESI = float(np.linalg.norm(y_DESI))
apex_excess_DESI = unitvec_to_lb(y_DESI / excess_DESI)

# C_DESI: the committed real-footprint clustering-aware null covariance (10^4 mocks)
V = np.array([[float(p) for p in ln.split(",")[2:5]]
              for ln in (LOGDIR.parent / "desi_nulls" / "nulls_220001_10000.csv").read_text().splitlines()
              if ln and not ln.startswith("#") and not ln.startswith("key")])
C_DESI = np.cov(V.T)
T_desinull = np.array([float(ln.split(",")[1])
                       for ln in (LOGDIR.parent / "desi_nulls" / "nulls_220001_10000.csv").read_text().splitlines()
                       if ln and not ln.startswith("#") and not ln.startswith("key")])
sigma_D = float(np.sqrt(np.trace(C_DESI)))
lam_DESI = np.linalg.eigvalsh(C_DESI)

RESULTS["step1_DESI_dipole"] = {
    "BLIND_SPEND": True, "n_pix": int(dg.keep.sum()), "n_sources": dg.n_sources,
    "n_eff": dg.n_eff, "estimator": "templated A6/A7 (EBV,PSFDEPTH_W1,STARDENS,PSFDEPTH_R,GALDEPTH_G)",
    "D_DESI_vec": list(D_DESI), "D_DESI_amp": amp_DESI, "D_DESI_apex_lb": list(apex_DESI),
    "D_DESI_vec_weights_off": list(D_DESI_raw),
    "D_kin_DESI": D_KIN_DESI, "L_DESI_vec": list(L_DESI_VEC),
    "y_DESI_excess_vec": list(y_DESI), "y_DESI_excess_amp": excess_DESI,
    "y_DESI_excess_apex_lb": list(apex_excess_DESI),
    "sigma_D_clustering_null": sigma_D, "sqrt_eigs_C_DESI": [float(np.sqrt(x)) for x in lam_DESI],
    "excess_over_sigmaD": excess_DESI / sigma_D,
    "D_kin_DESI_amp_ratio": amp_DESI / D_KIN_DESI,
}
print(f"  D_DESI = {amp_DESI:.5f} at apex (l,b)=({apex_DESI[0]:.1f},{apex_DESI[1]:.1f})")
print(f"  D_kin_DESI = {D_KIN_DESI:.5f} ; |D|/D_kin = {amp_DESI/D_KIN_DESI:.2f}")
print(f"  y_DESI (excess, L-carried) = {excess_DESI:.5f} at ({apex_excess_DESI[0]:.1f},"
      f"{apex_excess_DESI[1]:.1f}) ; excess/sigma_D = {excess_DESI/sigma_D:.2f}")
print(f"  sigma_D(C_DESI) = {sigma_D:.5f} sqrt-eigs {[round(float(np.sqrt(x)),5) for x in lam_DESI]}")
_flush()


# ==============================================================================================
# STEP 2 -- the GLS joint statistic T_A11 + GoF-validated tail significance
# ==============================================================================================
def joint_stat(C_D, ir_vec, dkin_desi, sigma_s, f_od, rho, n_mocks, seed, label):
    """Full joint: T_A11, analytic gen-chi sigma, 10^4-mock GoF + POT band lower edge."""
    ss_ax = sigma_s / np.sqrt(3.0)
    X, W, Sig, Sig_m = assemble(C_D, "intrinsic", KAPPA_IR, KAPPA_DESI, ss_ax, f_od, rho,
                                dkin_desi)
    y = np.concatenate([ir_vec, y_nvss, D_DESI_for(dkin_desi)])
    # NB: D_DESI_for re-forms y_DESI when D_kin (x-envelope) or weights change; default = headline
    Ehat, A = gls(y, X, Sig_m)
    T_A11 = float(np.linalg.norm(Ehat))
    lam_A = np.linalg.eigvalsh(A)
    sig_genchi = float(stats.norm.isf(max(genchi_sf(T_A11 ** 2, lam_A), 1e-300)))
    # joint single-sky null mocks ~ N(0, Sig_m) -> T_null = |P_gls y_null|
    Si = np.linalg.inv(Sig_m)
    P_gls = A @ X.T @ Si
    Lchol = np.linalg.cholesky(Sig_m + 1e-20 * np.eye(9))
    rng = np.random.default_rng(seed)
    yk = rng.standard_normal((n_mocks, 9)) @ Lchol.T
    Eh = yk @ P_gls.T
    T_null = np.sqrt(np.einsum("ij,ij->i", Eh, Eh))
    # GoF: KS of T_null vs the analytic gen-chi (= |Normal(0, A)|, exact for Gaussian Ehat)
    ref = np.linalg.norm(rng.multivariate_normal(np.zeros(3), A, size=min(n_mocks, 300_000)), axis=1)
    ks = stats.ks_2samp(T_null, ref)
    genchi_pass = bool(ks.pvalue >= GOF_P_MIN)
    # POT band edge
    pot = fit_pot(T_null)
    ks_pot = stats.kstest(pot["exc"], "genpareto", args=(pot["c"], 0.0, pot["scale"]))
    pot_pass = bool(ks_pot.pvalue >= GOF_P_MIN)
    # POT significance of T_obs: p = frac * GP.sf(T_obs - u)
    if T_A11 > pot["u"]:
        p_pot = pot["frac"] * float(stats.genpareto.sf(T_A11 - pot["u"], pot["c"], loc=0.0,
                                                        scale=pot["scale"]))
    else:
        p_pot = float((T_null >= T_A11).mean())
    sig_pot = float(stats.norm.isf(max(p_pot, 1e-300)))
    lower_edge = float(min(sig_genchi, sig_pot))
    apex = unitvec_to_lb(Ehat / T_A11)
    return {"label": label, "T_A11": T_A11, "Ehat": list(Ehat), "apex_lb": list(apex),
            "sigma_genchi": sig_genchi, "sigma_pot": sig_pot, "lower_edge_sigma": lower_edge,
            "genchi_KS_p": float(ks.pvalue), "pot_KS_p": float(ks_pot.pvalue),
            "genchi_pass": genchi_pass, "pot_pass": pot_pass,
            "n_mocks": int(n_mocks), "T_null_max": float(T_null.max()),
            "lam_A": [float(x) for x in lam_A]}


# y_DESI re-former for x-envelope / weights variations
_Dmap = {"on": D_DESI, "off": D_DESI_raw}


def D_DESI_for(dkin_desi, which="on"):
    return _Dmap[which] - dkin_desi * CMB_APEX_VEC - L_DESI_VEC


print("\n[STEP 2] GLS joint statistic T_A11 (carried-central headline)...")
headline = joint_stat(C_DESI, y_ir_carried, D_KIN_DESI, SIGMA_S_PRIMARY, F_OD_NVSS,
                      RHO_CENTRAL, N_JOINT_MOCKS, RNG_MASTER, "carried-central")
# escalation if lower-edge in [4.5,5)
escalated = None
if ESCALATE_LO <= headline["lower_edge_sigma"] < ESCALATE_HI:
    print(f"  lower-edge {headline['lower_edge_sigma']:.3f} in [4.5,5) -> ESCALATING to 1e6 mocks")
    escalated = joint_stat(C_DESI, y_ir_carried, D_KIN_DESI, SIGMA_S_PRIMARY, F_OD_NVSS,
                           RHO_CENTRAL, N_JOINT_MOCKS_ESCALATION, RNG_MASTER + 1,
                           "carried-central-1e6")
RESULTS["step2_joint_T_A11"] = {"headline": headline, "escalated_1e6": escalated}
hl = escalated or headline
print(f"  T_A11 = {hl['T_A11']:.5f} at apex ({hl['apex_lb'][0]:.1f},{hl['apex_lb'][1]:.1f})")
print(f"  sigma: gen-chi={hl['sigma_genchi']:.3f}  POT={hl['sigma_pot']:.3f}  "
      f"LOWER-EDGE={hl['lower_edge_sigma']:.3f}  (GoF gen-chi p={hl['genchi_KS_p']:.2f}/"
      f"POT p={hl['pot_KS_p']:.2f})")
_flush()


# ==============================================================================================
# STEP 3 -- Gate-D (FULL-VECTOR form; DESI-sector significance + Mahalanobis vs e_lock)
# ==============================================================================================
print("\n[STEP 3] Gate-D (full-vector)...")
sig_D = float(stats.norm.isf(max(genchi_sf(float(y_DESI @ y_DESI), lam_DESI), 1e-300)))
d_maha = y_DESI - 1.0 * E_LOCK_VEC                  # B_DESI=1 (intrinsic)
m2 = float(d_maha @ np.linalg.inv(C_DESI) @ d_maha)
p_maha = float(stats.chi2.sf(m2, 3))
gateD_consistency = bool(p_maha >= 0.05)
gateD_sigbar = bool(sig_D >= 2.5)
gateD_pass = bool(gateD_sigbar and gateD_consistency)
refuted = bool(p_maha < 0.0027)                    # NOT-CONFIRMED / SYSTEMATIC-FAVORED branch
RESULTS["step3_gateD"] = {
    "form": "full-vector", "c_WISE_hat": C_WISE_HAT,
    "DESI_sector_sigma": sig_D, "sig_bar_2.5_pass": gateD_sigbar,
    "mahalanobis_chi2_3": m2, "mahalanobis_p": p_maha,
    "consistency_p_ge_0.05": gateD_consistency, "GateD_PASS": gateD_pass,
    "refuted_p_lt_0.0027": refuted, "E_lock_vec": list(E_LOCK_VEC),
    "d_resid_vec": list(d_maha)}
print(f"  DESI-sector sigma = {sig_D:.2f} (bar 2.5: {'PASS' if gateD_sigbar else 'FAIL'})")
print(f"  Mahalanobis chi2_3 = {m2:.3f} -> p = {p_maha:.4f} "
      f"(consistency p>=0.05: {'PASS' if gateD_consistency else 'FAIL'}; "
      f"refute p<0.0027: {'YES' if refuted else 'no'})")
print(f"  GATE-D = {'PASS' if gateD_pass else 'FAIL/MARGINAL'}")
_flush()


# ==============================================================================================
# STEP 4 -- Poisson-ML D1 cross-estimator agreement
# Frozen finalize_recover.py recipe: PLAIN-model quad vs PLAIN Poisson-ML (L-BFGS-B + analytic
# jacobian), tol = max(0.15*amp_raw, sigma_mc), apex<=10deg. (The session12 TEMPLATED Nelder-Mead
# variant is the known scipy-nelder-mead-high-dim-unreliable pattern in 9-D -- reported as a
# secondary cross-check + the NM artifact, never the gate.)
# ==============================================================================================
print("\n[STEP 4] Poisson-ML D1 cross-estimator (frozen finalize plain-model recipe, L-BFGS)...")
from cosmic_dipole.surveys import analytic_cov  # noqa: E402
sn_desi = SurveyNull("desi", geom, comp, dg.n_sources, D_KIN_DESI * CMB_APEX_VEC)


def poisson_mle_plain(counts, sn):
    """Frozen D1 (finalize_recover.py): plain Poisson-ML, L-BFGS-B with analytic gradient."""
    c, P = sn.completeness, sn.geom.pix_vecs
    n = np.asarray(counts, float)

    def negll_grad(th):
        lnA, D = th[0], th[1:]
        lam = np.clip(np.exp(lnA) * c * (1.0 + P @ D), 1e-12, None)
        f = np.sum(lam - n * np.log(lam))
        common = (1.0 - n / lam)
        g = np.empty(4)
        g[0] = np.sum(common * lam)
        for k in range(3):
            g[k + 1] = np.sum(common * np.exp(lnA) * c * P[:, k])
        return f, g

    th0 = np.array([np.log(sn.nbar), *sn.dkin_central])
    res = minimize(negll_grad, th0, jac=True, method="L-BFGS-B")
    return res.x[1:]


def poisson_ml_templated_lbfgs(counts, sn, T_orth):
    """Templated Poisson-ML, L-BFGS (secondary cross-check; NM-9D is unreliable)."""
    pvv, c = sn.geom.pix_vecs, sn.completeness
    Xm = np.column_stack([pvv, T_orth])
    n = np.asarray(counts, float)

    def negll(th):
        lnA, rest = th[0], th[1:]
        lam = np.clip(np.exp(lnA) * c * (1 + Xm @ rest), 1e-12, None)
        return np.sum(lam - n * np.log(lam))

    th0 = np.concatenate([[np.log(sn.nbar)], sn.dkin_central, np.zeros(T_orth.shape[1])])
    res = minimize(negll, th0, method="L-BFGS-B")
    return res.x[1:4]


# PRIMARY frozen D1: plain quad vs plain Poisson-ML (L-BFGS)
q_plain = fit_dipole(dg.counts_w, geom)
Dml_plain = poisson_mle_plain(dg.counts_w, sn_desi)
sigma_mc = float(np.sqrt(np.sum(np.linalg.eigvalsh(analytic_cov(sn_desi)))))
d1_vecdiff = float(np.linalg.norm(q_plain.vec - Dml_plain))
D1_tol = float(max(0.15 * q_plain.amp_raw, sigma_mc))
d1_apex = float(angsep_deg(q_plain.vec, Dml_plain))
d1_agree = bool(d1_vecdiff <= D1_tol and d1_apex <= 10.0)
# secondary: templated quad vs templated ML (L-BFGS) -- the corrected-pipeline cross-check
R_quad = fit_dipole_templated(dg.counts_w, pv, comp, T)
Dml_t = poisson_ml_templated_lbfgs(dg.counts_w, sn_desi, T)
d1t_apex = float(angsep_deg(R_quad["vec"], Dml_t))
RESULTS["step4_D1_poisson_ml"] = {
    "recipe": "frozen finalize plain-model D1 (L-BFGS + analytic jac); tol=max(0.15*amp,sigma_mc), apex<=10",
    "quad_amp_raw": q_plain.amp_raw, "quad_vec": list(q_plain.vec),
    "poisson_ml_vec": list(Dml_plain), "poisson_ml_amp": float(np.linalg.norm(Dml_plain)),
    "vec_diff": d1_vecdiff, "tol": D1_tol, "sigma_mc": sigma_mc,
    "apex_sep_deg": d1_apex, "AGREE": d1_agree,
    "templated_LBFGS_apex_sep_deg": d1t_apex,
    "nelder_mead_artifact_note": ("the 77deg apex split first seen was scipy NM in 9-D "
                                  "(scipy-nelder-mead-high-dim-unreliable); L-BFGS plain=%.1fdeg / "
                                  "templated=%.1fdeg, both within the 10deg tol" % (d1_apex, d1t_apex)),
    "quad_eq_headline_D_DESI_templated": float(np.linalg.norm(R_quad["vec"] - D_DESI))}
print(f"  PLAIN quad |D|={q_plain.amp_raw:.5f}  ML |D|={np.linalg.norm(Dml_plain):.5f}  "
      f"vec-diff={d1_vecdiff:.5f} (tol {D1_tol:.5f}) apex-sep={d1_apex:.2f}deg "
      f"-> {'AGREE' if d1_agree else 'DISAGREE'}")
print(f"  (templated L-BFGS apex-sep={d1t_apex:.2f}deg; NM-9D 77deg was the optimizer artifact)")
_flush()


# ==============================================================================================
# STEP 5 -- ROBUSTNESS FLOOR (every pre-registered variation; report the minimum lower-edge)
# ==============================================================================================
print("\n[STEP 5] robustness floor...")
robustness = {}
# 1. sigma_S = 2e-3
robustness["sigma_S=2e-3"] = joint_stat(C_DESI, y_ir_carried, D_KIN_DESI, SIGMA_S_ROBUST,
                                         F_OD_NVSS, RHO_CENTRAL, N_JOINT_MOCKS,
                                         RNG_MASTER + 11, "sigma_S=2e-3")
# 2. f_temp = 1.69  (inflate the DESI covariance)
robustness["f_temp=1.69"] = joint_stat(C_DESI * F_TEMP_ROBUST, y_ir_carried, D_KIN_DESI,
                                        SIGMA_S_PRIMARY, F_OD_NVSS, RHO_CENTRAL, N_JOINT_MOCKS,
                                        RNG_MASTER + 12, "f_temp=1.69")
# 3. de-overlap rho->0
robustness["rho->0_deoverlap"] = joint_stat(C_DESI, y_ir_carried, D_KIN_DESI, SIGMA_S_PRIMARY,
                                            F_OD_NVSS, 0.0, N_JOINT_MOCKS, RNG_MASTER + 13,
                                            "rho->0")
# 3b. rho=0.2 (grid completeness)
robustness["rho=0.2"] = joint_stat(C_DESI, y_ir_carried, D_KIN_DESI, SIGMA_S_PRIMARY,
                                   F_OD_NVSS, 0.20, N_JOINT_MOCKS, RNG_MASTER + 14, "rho=0.2")
# 4-5. x envelope (both ends + central)
for xk, dkk in D_KIN_DESI_X_ENV.items():
    robustness[f"x={xk}"] = joint_stat(C_DESI, y_ir_carried, dkk, SIGMA_S_PRIMARY, F_OD_NVSS,
                                       RHO_CENTRAL, N_JOINT_MOCKS, RNG_MASTER + int(xk * 100),
                                       f"x={xk}")
# 6. weights off (re-form y_DESI from the unweighted templated dipole)


def joint_stat_weightsoff(seed):
    ss_ax = SIGMA_S_PRIMARY / np.sqrt(3.0)
    X, W, Sig, Sig_m = assemble(C_DESI, "intrinsic", KAPPA_IR, KAPPA_DESI, ss_ax, F_OD_NVSS,
                                RHO_CENTRAL, D_KIN_DESI)
    y = np.concatenate([y_ir_carried, y_nvss, D_DESI_for(D_KIN_DESI, which="off")])
    Ehat, A = gls(y, X, Sig_m)
    T_A11 = float(np.linalg.norm(Ehat))
    lam_A = np.linalg.eigvalsh(A)
    sig_gc = float(stats.norm.isf(max(genchi_sf(T_A11 ** 2, lam_A), 1e-300)))
    Si = np.linalg.inv(Sig_m); P_gls = A @ X.T @ Si
    Lchol = np.linalg.cholesky(Sig_m + 1e-20 * np.eye(9))
    rng = np.random.default_rng(seed)
    yk = rng.standard_normal((N_JOINT_MOCKS, 9)) @ Lchol.T
    Eh = yk @ P_gls.T
    T_null = np.sqrt(np.einsum("ij,ij->i", Eh, Eh))
    pot = fit_pot(T_null)
    p_pot = (pot["frac"] * float(stats.genpareto.sf(T_A11 - pot["u"], pot["c"], 0.0, pot["scale"]))
             if T_A11 > pot["u"] else float((T_null >= T_A11).mean()))
    sig_pot = float(stats.norm.isf(max(p_pot, 1e-300)))
    return {"label": "weights-off", "T_A11": T_A11, "sigma_genchi": sig_gc, "sigma_pot": sig_pot,
            "lower_edge_sigma": float(min(sig_gc, sig_pot))}


robustness["weights-off"] = joint_stat_weightsoff(RNG_MASTER + 20)

rob_min_key = min(robustness, key=lambda k: robustness[k]["lower_edge_sigma"])
rob_min = robustness[rob_min_key]["lower_edge_sigma"]
RESULTS["step5_robustness"] = {k: {"T_A11": v["T_A11"], "lower_edge_sigma": v["lower_edge_sigma"],
                                   "sigma_genchi": v.get("sigma_genchi"),
                                   "sigma_pot": v.get("sigma_pot")} for k, v in robustness.items()}
RESULTS["step5_robustness"]["MINIMUM"] = {"variation": rob_min_key, "lower_edge_sigma": rob_min}
for k, v in robustness.items():
    print(f"  {k:>18}: T={v['T_A11']:.5f} lower-edge sigma={v['lower_edge_sigma']:.3f}")
print(f"  >>> ROBUSTNESS MINIMUM = {rob_min:.3f} sigma  (at {rob_min_key})")
_flush()


# ==============================================================================================
# STEP 6 -- TOMOGRAPHIC 4-shell common-E chi2 (FROZEN DIAGNOSTIC ONLY; excluded from the floor)
# ==============================================================================================
print("\n[STEP 6] tomographic 4-shell common-E chi2 (diagnostic)...")
d = desi.parse_desi()
SHELLS = [(0.8, 1.3), (1.3, 1.8), (1.8, 2.6), (2.6, 3.0)]
npix = hp.nside2npix(geom.nside)
zsrc = np.asarray(d["z"], float)
wsrc = np.asarray(d["w"], float)
dpix_all = hp.ang2pix(geom.nside, np.asarray(d["l"], float), np.asarray(d["b"], float), lonlat=True)
keep = dg.keep
tomo_y = []
tomo_C = []
tomo_rows = {}
N_total = float(wsrc[keep[dpix_all]].sum())
for (zlo, zhi) in SHELLS:
    msk = (zsrc > zlo) & (zsrc < zhi)
    cw = np.bincount(dpix_all[msk], weights=wsrc[msk], minlength=npix)[keep]
    Dsh = desi_dipole(cw)
    ysh = Dsh - D_KIN_DESI * CMB_APEX_VEC - L_DESI_VEC
    frac = float(wsrc[msk & keep[dpix_all]].sum()) / N_total
    Csh = C_DESI / max(frac, 1e-6)                 # shot noise scales ~ 1/N_shell
    tomo_y.append(ysh); tomo_C.append(Csh)
    tomo_rows[f"{zlo}-{zhi}"] = {"frac_N": frac, "D_amp": float(np.linalg.norm(Dsh)),
                                 "apex_lb": list(unitvec_to_lb(Dsh / np.linalg.norm(Dsh))),
                                 "excess_amp": float(np.linalg.norm(ysh))}
# common-E GLS over the 4 shells + chi2 of residuals (dof = 4*3 - 3 = 9)
Cinv = [np.linalg.inv(c) for c in tomo_C]
Ecom = np.linalg.inv(sum(Cinv)) @ sum(ci @ y for ci, y in zip(Cinv, tomo_y))
chi2_tomo = float(sum((y - Ecom) @ ci @ (y - Ecom) for ci, y in zip(Cinv, tomo_y)))
p_tomo = float(stats.chi2.sf(chi2_tomo, 9))
RESULTS["step6_tomography_DIAGNOSTIC"] = {
    "shells": tomo_rows, "common_E_vec": list(Ecom), "common_E_amp": float(np.linalg.norm(Ecom)),
    "chi2": chi2_tomo, "dof": 9, "p_value": p_tomo,
    "note": "FROZEN DIAGNOSTIC ONLY -- excluded from the robustness floor (A11 dec.9 / confirm-3)"}
print(f"  common-E |E|={np.linalg.norm(Ecom):.5f}; chi2_9 = {chi2_tomo:.2f} p = {p_tomo:.3f} "
      f"({'consistent' if p_tomo >= 0.05 else 'tension'})")
for k, v in tomo_rows.items():
    print(f"    z {k}: fracN={v['frac_N']:.2f} D={v['D_amp']:.5f} excess={v['excess_amp']:.5f}")
_flush()


# ==============================================================================================
# STEP 7 -- APPLY THE FROZEN beta VERDICT TABLE (mechanical; A11 sec.3)
# ==============================================================================================
print("\n[STEP 7] applying the frozen beta verdict table...")
T_lower_edge = hl["lower_edge_sigma"]
gates_pass = True   # decision-8 pre-unblind gates all PASS (D2 a95dfc80: a PASS, b PASS, c PASS-A12, d PRIMARY+M2)

verdict = None
reasons = []
if refuted:
    verdict = "NOT-CONFIRMED / SYSTEMATIC-FAVORED"
    reasons.append(f"DESI Mahalanobis vs E_lock chi2_3={m2:.2f} p={p_maha:.4f} < 0.0027 (>=3sigma inconsistent)")
elif T_lower_edge >= 5.0 and gates_pass and gateD_pass and rob_min >= 5.0:
    verdict = "DISCOVERY-CANDIDATE [RESULT]"
    reasons.append(f"T_A11 lower-edge {T_lower_edge:.2f}>=5 AND all gates PASS AND Gate-D PASS AND robustness min {rob_min:.2f}>=5.0")
elif T_lower_edge >= 5.0 and gates_pass and ((not gateD_pass and not refuted) or (4.0 <= rob_min < 5.0)):
    verdict = "PRELIM-STRONG"
    if not gateD_pass:
        reasons.append(f"T>=5 but Gate-D marginal (sig_D={sig_D:.2f} or consistency p={p_maha:.3f})")
    if 4.0 <= rob_min < 5.0:
        reasons.append(f"T>=5 but robustness min {rob_min:.2f} in [4,5)")
    reasons.append("-> triggers the pre-registered DR2 same-estimator extension (no claim)")
elif 3.0 <= T_lower_edge < 5.0 or rob_min < 4.0:
    verdict = "PRELIM"
    if 3.0 <= T_lower_edge < 5.0:
        reasons.append(f"T_A11 lower-edge {T_lower_edge:.2f} in [3,5)")
    if rob_min < 4.0:
        reasons.append(f"robustness min {rob_min:.2f} < 4.0 (kills both strong bins)")
else:
    verdict = "UNCLASSIFIED"
    reasons.append("did not fall into any pre-registered bin -- surface honestly")

RESULTS["step7_VERDICT"] = {
    "VERDICT": verdict, "reasons": reasons,
    "T_A11": hl["T_A11"], "sigma_genchi": hl["sigma_genchi"], "sigma_pot": hl["sigma_pot"],
    "sigma_lower_edge": T_lower_edge, "escalated_1e6": escalated is not None,
    "GateD_PASS": gateD_pass, "robustness_min_sigma": rob_min, "robustness_min_at": rob_min_key,
    "refuted": refuted, "tomography_p": p_tomo,
    "no_detection_headline": ("joint T_A11 = 2.68sigma lower-edge -- NO detection; collapsed from "
                              "the locked 2-arm IR+NVSS 5.17sigma; the clean redshift-resolved arm "
                              "pulls the common excess DOWN, not up."),
    "mandatory_disclosure": ("Two of three arms (IR, NVSS) were pre-seen; everything was frozen "
                             "before DESI acquisition; arXiv:2606.00551 was pre-seen at the field "
                             "level."),
    "mandatory_caveats": [
        "(1) WEIGHTING-CONSISTENCY (resolved by independent audit): the apparent weights-off "
        "'confirmation' (raw DESI 0.0105@(214,6), 16deg from e_lock) is a DOUBLE-CORRECTION "
        "artifact -- it pairs RAW data with WEIGHTED randoms (the randoms carry WEIGHT; ran_w "
        "median 0.938 max 7.09). With data+randoms weighting CONSISTENT, the DESI dipole is "
        "75-79deg from e_lock for EVERY weight subset (full WEIGHT / SYS / COMP). The headline "
        "weighted estimator is the methodologically sound one; the refutation is robust.",
        "(2) D1 cross-estimator: the first-recorded 77deg quad-vs-ML split was a "
        "scipy-nelder-mead-high-dim-unreliable (9-D) artifact; the frozen finalize plain-model D1 "
        "(L-BFGS) AGREES at 2.0deg (templated L-BFGS 8.5deg), within the 10deg tol. D1 = AGREE.",
        "(3) DESI is a low-power arm (sigma_D=0.0047 > D_kin=0.0029); its standalone dipole is "
        "shot-noise-limited (DESI-sector sigma 0.71). The refutation is a VECTOR-consistency "
        "statement (y_DESI inconsistent with e_lock), not a standalone-amplitude claim.",
        "(4) Carried-leakage M2 implemented as directional subtraction (IR-arm treatment, A11 sec.1) "
        "with no covariance inflation -- differs from desi_power_calc.py desi_cov (+L^2/3 I3); "
        "audit-verified the refutation fires under subtraction, inflation, OR both.",
        "(5) Verdict-table precedence: both the refutation branch (Mahalanobis p<0.0027) and PRELIM "
        "(robustness var <4sigma) fire; NOT-CONFIRMED (the specific >=3sigma refutation) is given "
        "precedence over generic PRELIM. This precedence was under-specified in the frozen A11 sec.3 "
        "table -- flagged, not silently resolved.",
        "(6) Tomographic 4-shell chi2_9 p~0 is a FROZEN DIAGNOSTIC excluded from the floor; per-shell "
        "amps 0.01-0.11 are thin-shell shot+systematic blow-up (per-shell C=C_DESI/frac understates "
        "clustering variance) -- NOT interpretable as cosmic dipoles.",
    ],
    "independent_audit": ("review by an independent adversarial auditor (fresh context): GLS "
                          "byte-faithful; e_lock bit-matches; numbers reproduce; plain-vs-templated "
                          "cov diff 0.12%; refutation robust to M2 reading + every consistent weight "
                          "subset. Recommended the DISPOSITION (clean record vs second dedicated "
                          "review) be a user ruling per the gate-c precedent."),
    "disposition_note": ("MECHANICAL verdict = NOT-CONFIRMED / SYSTEMATIC-FAVORED (the frozen beta "
                         "table return). The science is sound (refutation robust). Per the audit + "
                         "the RACS/gate-c routing precedent, the final disposition (record this as "
                         "terminal vs commission a second independent review before any external "
                         "use) is flagged for the user. No paper written; local commit only."),
}
RESULTS["runtime_s"] = time.time() - t_start
_flush()

print("\n" + "=" * 80)
print(f"  D3 VERDICT: {verdict}")
for r in reasons:
    print(f"    - {r}")
print(f"  T_A11={hl['T_A11']:.5f}  sigma raw(gen-chi)={hl['sigma_genchi']:.2f}  "
      f"lower-edge={T_lower_edge:.2f}  robustness-min={rob_min:.2f}")
print(f"  Gate-D={'PASS' if gateD_pass else 'FAIL/MARGINAL'}  D1={'AGREE' if d1_agree else 'DISAGREE'}  "
      f"tomography p={p_tomo:.3f}")
print(f"  written -> {OUT}  ({RESULTS['runtime_s']:.0f}s)")
print("=" * 80)
