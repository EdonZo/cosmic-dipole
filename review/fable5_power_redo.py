#!/usr/bin/env python
"""FABLE-5 REVIEW (read-only): redo the joint review's power/LR analysis with CORRECT scatter
calibration, and compute the full-VECTOR likelihood ratios the apex-only analysis discards.

Issue being checked: review/power_lr.py feeds the 68%-RADIUS apex errors (20.5/9.0 deg, defined
in joint_unblind.py as the 68th pct of angular separations) into a tangent-plane Gaussian as the
PER-AXIS sigma. For a symmetric 2D Gaussian the 68% radius is ~1.515 sigma_axis, so that
overstates the scatter by ~1.5x and understates P(agree | real common dipole).
"""
import json
import numpy as np
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
J = json.load(open(ROOT / "state/joint_unblind_results.json"))
LK = json.load(open(ROOT / "state/s13_leakage.json"))
D2R = np.pi / 180

def lb_to_vec(l, b):
    l, b = l * D2R, b * D2R
    return np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])

def sep_deg(v1, v2):
    c = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    return np.degrees(np.arccos(np.clip(c, -1, 1)))

CMB = lb_to_vec(264.021, 48.253)
r, i = J["radio"], J["ir"]
v_rad = r["amp"] * lb_to_vec(*r["lb"])
v_ir = i["amp"] * lb_to_vec(*i["lb"])
Lvec = LK["leakage_L"] * lb_to_vec(*LK["leakage_dir_lb"])
v_ir_corr = v_ir - Lvec
dk_ir = i["Dkin"] * CMB
dk_rad = r["Dkin"] * CMB
E_ir = v_ir_corr - dk_ir          # leakage-corrected IR excess vector
E_rad = v_rad - dk_rad

print("--- recorded-geometry checks ---")
print(f"sep(corr IR, radio) = {sep_deg(v_ir_corr, v_rad):.3f} (recorded {J['sep_full_corrected_vs_radio_deg']:.3f})")
print(f"sep(excess corr)    = {sep_deg(E_ir, E_rad):.3f} (recorded {J['sep_excess_corrected_deg']:.3f})")
print(f"sep(radio, CMB)     = {sep_deg(v_rad, CMB):.2f} deg ; sep(IRcorr, CMB) = {sep_deg(v_ir_corr, CMB):.2f} deg")
print(f"kinematic fraction  IR {i['Dkin']/i['amp']:.3f}  radio {r['Dkin']/r['amp']:.3f}")

rng = np.random.default_rng(20260609)
N = 2_000_000

def scatter(truth, r68_deg, n, rng):
    """tangent-plane Gaussian with PER-AXIS sigma = r68/1.5152 so the 68% RADIUS = r68."""
    t = truth / np.linalg.norm(truth)
    a = np.cross(t, [0, 0, 1.0]); a /= np.linalg.norm(a); b = np.cross(t, a)
    s = (r68_deg / 1.5152) * D2R
    dx = rng.normal(0, s, n); dy = rng.normal(0, s, n)
    V = t[None, :] + dx[:, None] * a[None, :] + dy[:, None] * b[None, :]
    return V / np.linalg.norm(V, axis=1, keepdims=True)

def sep_arr(V, w):
    Vn = V / np.linalg.norm(V, axis=1, keepdims=True)
    return np.degrees(np.arccos(np.clip(Vn @ (w / np.linalg.norm(w)), -1, 1)))

err_ir, err_rad = J["ir_apex_err_total_deg"], J["radio_apex_err_deg"]

# --- H_real, CORRECT calibration (68% radius preserved) ---
truth = v_rad / np.linalg.norm(v_rad)
ir_s = scatter(truth, err_ir, N, rng)
rad_s = scatter(truth, err_rad, N, rng)
s_real = np.degrees(np.arccos(np.clip(np.sum(ir_s * rad_s, axis=1), -1, 1)))
P_real_correct = float(np.mean(s_real <= 15))

# --- H_real, the reviewer's MIScalibration (r68 used as per-axis sigma) ---
def scatter_bad(truth, sig_deg, n, rng):
    t = truth / np.linalg.norm(truth)
    a = np.cross(t, [0, 0, 1.0]); a /= np.linalg.norm(a); b = np.cross(t, a)
    s = sig_deg * D2R
    dx = rng.normal(0, s, n); dy = rng.normal(0, s, n)
    V = t[None, :] + dx[:, None] * a[None, :] + dy[:, None] * b[None, :]
    return V / np.linalg.norm(V, axis=1, keepdims=True)

ir_b = scatter_bad(truth, err_ir, N, rng)
rad_b = scatter_bad(truth, err_rad, N, rng)
P_real_reviewer = float(np.mean(np.degrees(np.arccos(np.clip(np.sum(ir_b * rad_b, axis=1), -1, 1))) <= 15))

# --- H_sys: IR excess uniform-random; FULL apex incl. kinematic pull; radio fixed observed ---
g = rng.normal(size=(N, 3)); u = g / np.linalg.norm(g, axis=1, keepdims=True)
ir_null_full = dk_ir[None, :] + i["excess_T"] * u
P_sys_full = float(np.mean(sep_arr(ir_null_full, v_rad) <= 15))
P_sys_pure = float(np.mean(sep_arr(u, v_rad) <= 15))

print("\n--- direction-test power (P(sep<=15)) ---")
print(f"H_real reviewer-calibration (r68 as sigma): {P_real_reviewer:.3f}   <- review's 0.22")
print(f"H_real CORRECT calibration (r68 preserved): {P_real_correct:.3f}")
print(f"H_sys uniform-random excess (full apex):    {P_sys_full:.4f}")
print(f"H_sys pure-random direction:                {P_sys_pure:.4f}")
print(f"LR (reviewer): {P_real_reviewer/P_sys_full:.1f}   LR (correct): {P_real_correct/P_sys_full:.1f}")

# --- full-VECTOR Gaussian LR for the radio measurement (the discarded amplitude information) ---
# sigma per component from the recorded radio sigma_D ~ excess/2.26-ish is crude; use the
# clustering-aware trace from the S13-style budget: radio sigma_D ~ 0.0059 (R2: sigma_D=0.0059).
sig_rad_D = 0.0059
sig_c = sig_rad_D / np.sqrt(3)

def loglike(vobs, mean, sig):
    rvec = (vobs - mean) / sig
    return -0.5 * float(rvec @ rvec)

ll_sys = loglike(v_rad, dk_rad, sig_c)                       # no excess anywhere
ll_real_intr = loglike(v_rad, dk_rad + E_ir, sig_c)          # intrinsic: same excess vector
boost = i["Dkin"] / r["Dkin"]
ll_real_vel = loglike(v_rad, dk_rad + E_ir / boost, sig_c)   # velocity: scaled by boost ratio
print("\n--- full-vector likelihood ratios for the radio measurement ---")
print(f"LR(real-intrinsic vs no-excess) = exp({ll_real_intr - ll_sys:.2f}) = {np.exp(ll_real_intr - ll_sys):.0f}")
print(f"LR(real-velocity  vs no-excess) = exp({ll_real_vel - ll_sys:.2f}) = {np.exp(ll_real_vel - ll_sys):.0f}")
print(f"|E_rad - E_ir| = {np.linalg.norm(E_rad - E_ir):.5f}  |E_rad - E_ir/1.46| = {np.linalg.norm(E_rad - E_ir/boost):.5f}")
print(f"|E_rad| = {np.linalg.norm(E_rad):.5f}  sig_c = {sig_c:.5f}")

# --- the radio arm's own standalone evidence (amplitude tail, direction-blind) ---
print(f"\nradio own MC tail p = {r['frac_ge']:.4f} -> the systematic hypothesis must absorb a "
      f"{r['frac_ge']*100:.1f}% fluctuation in radio ALONE (before any direction info)")
