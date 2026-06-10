#!/usr/bin/env python
"""ADVERSARIAL REVIEW (read-only): independently re-derive the joint-unblinding numbers from
the recorded apex/amplitude point estimates, and run the discriminating-power attacks.
Does NOT touch the pipeline; only reads state/*.json and reconstructs vectors from the
recorded (amp, l, b). Throwaway, lives under review/ only."""
import json, numpy as np
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
J = json.load(open(ROOT / "state/joint_unblind_results.json"))
LK = json.load(open(ROOT / "state/s13_leakage.json"))

# --- sky helpers (independent re-implementation, NOT importing pipeline) ---
D2R = np.pi / 180.0
def lb_to_vec(l, b):
    l, b = l * D2R, b * D2R
    return np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])
def vec_to_lb(v):
    v = v / np.linalg.norm(v)
    b = np.degrees(np.arcsin(np.clip(v[2], -1, 1)))
    l = np.degrees(np.arctan2(v[1], v[0])) % 360.0
    return l, b
def sep(v1, v2):
    c = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    return np.degrees(np.arccos(np.clip(c, -1, 1)))
def cap_frac(theta_deg):
    """fraction of the sphere within angular radius theta of a point"""
    return (1.0 - np.cos(theta_deg * D2R)) / 2.0

CMB = lb_to_vec(264.021, 48.253)

# ----- reconstruct the full-dipole vectors from recorded (amp, l, b) -----
r = J["radio"]; i = J["ir"]
v_radio = r["amp"] * lb_to_vec(*r["lb"])
v_ir    = i["amp"] * lb_to_vec(*i["lb"])
Dkin_radio, Dkin_ir = r["Dkin"], i["Dkin"]
dkin_radio_vec = Dkin_radio * CMB
dkin_ir_vec    = Dkin_ir * CMB

# leakage vector
L = LK["leakage_L"]; Lvec = L * lb_to_vec(*LK["leakage_dir_lb"])
v_ir_corr = v_ir - Lvec

print("="*72)
print("1. INDEPENDENT RE-DERIVATION")
print("="*72)
print(f"radio apex      recorded {r['lb']}  rederived {vec_to_lb(v_radio)}")
print(f"IR raw apex     recorded {J['ir_apex_raw']}  rederived {vec_to_lb(v_ir)}")
print(f"IR corr apex    recorded {J['ir_apex_leakage_corrected']}  rederived {vec_to_lb(v_ir_corr)}")
print(f"IR apex shift   recorded {J['ir_apex_shift_deg']:.3f}  rederived {sep(v_ir, v_ir_corr):.3f}")
print(f"sep raw  IR-radio   recorded {J['sep_raw_vs_radio_deg']:.3f}  rederived {sep(v_ir, v_radio):.3f}")
print(f"sep corr IR-radio   recorded {J['sep_corrected_vs_radio_deg']:.3f}  rederived {sep(v_ir_corr, v_radio):.3f}")
# excess magnitudes (vector difference)
exc_ir  = np.linalg.norm(v_ir  - dkin_ir_vec)
exc_rad = np.linalg.norm(v_radio - dkin_radio_vec)
print(f"IR excess |v-dkin|   recorded {i['excess_T']:.5f}  rederived {exc_ir:.5f}")
print(f"radio excess|v-dkin| recorded {r['excess_T']:.5f}  rederived {exc_rad:.5f}")
print(f"combined apex err  recorded {J['combined_apex_err_deg']:.3f}  rederived "
      f"{np.hypot(J['ir_apex_err_total_deg'], J['radio_apex_err_deg']):.3f}")

print()
print("="*72)
print("2. DISCRIMINATING POWER  (null: IR excess is a random-direction systematic)")
print("="*72)
# decision rule actually applied in joint_unblind.py:
#   sep<=15 -> AGREE(positive);  15<sep<=15+comberr -> UNCLASSIFIED;  sep>15+comberr -> DISAGREE
comb = J["combined_apex_err_deg"]
print(f"AGREE zone  sep<=15deg                  -> sky fraction {cap_frac(15):.4f}")
print(f"combined-err zone sep<={comb:.1f}deg          -> sky fraction {cap_frac(comb):.4f}")
print(f"DISAGREE only when sep>15+comberr={15+comb:.1f}deg -> 'not-disagree' fraction {cap_frac(15+comb):.4f}")

# Monte-Carlo: FULL apex under null, accounting for the SHARED kinematic component.
# IR full vec(null) = Dkin_ir*CMB + |excess_ir| * u_rand ;  compare to recorded radio apex.
rng = np.random.default_rng(12345)
N = 2_000_000
g = rng.normal(size=(N, 3)); u = g / np.linalg.norm(g, axis=1, keepdims=True)
ir_null_full = dkin_ir_vec[None, :] + exc_ir * u          # shared kinematic pull included
def sep_arr(V, w):
    Vn = V / np.linalg.norm(V, axis=1, keepdims=True)
    return np.degrees(np.arccos(np.clip(Vn @ (w / np.linalg.norm(w)), -1, 1)))
s_full = sep_arr(ir_null_full, v_radio)
# pure-random (no kinematic) excess-direction baseline
s_pure = sep_arr(u, v_radio)
print()
print("Fraction of random-direction IR systematics that would PASS each bar:")
for lbl, s in [("FULL apex (incl shared kinematic pull)", s_full),
               ("PURE random direction (no kinematic)", s_pure)]:
    print(f"  {lbl}")
    print(f"      P(sep<=15  AGREE)      = {np.mean(s<=15):.4f}")
    print(f"      P(sep<={comb:.0f} comb-err)   = {np.mean(s<=comb):.4f}")
    print(f"      P(sep<={15+comb:.0f} not-disagree)= {np.mean(s<=15+comb):.4f}")

print()
print("="*72)
print("3. LEAKAGE-CORRECTION ROBUSTNESS  (sign / direction sensitivity)")
print("="*72)
for name, vv in [("subtract L (as applied)", v_ir - Lvec),
                 ("no correction (raw)", v_ir),
                 ("ADD L (sign flip)", v_ir + Lvec)]:
    print(f"  {name:28s}: IR apex {tuple(round(x,1) for x in vec_to_lb(vv))}  "
          f"sep->radio {sep(vv, v_radio):.1f}deg")
# direction-uncertainty of L: was it propagated? code uses err_L = deg(0.09*L/amp) (magnitude only)
err_L_code = np.degrees(0.09 * L / i["amp"])
# a fairer err including +-20deg direction wander of L:
samp = []
for _ in range(20000):
    dth = rng.normal(0, 20) * D2R           # 20deg 1-sigma direction wander of L
    # rotate Lvec by dth about a random axis
    ax = rng.normal(size=3); ax /= np.linalg.norm(ax)
    Lr = Lvec*np.cos(dth) + np.cross(ax, Lvec)*np.sin(dth) + ax*(ax@Lvec)*(1-np.cos(dth))
    samp.append(sep(v_ir - Lr, v_ir - Lvec))
print(f"  err_L in code (magnitude only)        = {err_L_code:.2f} deg")
print(f"  apex wander if L-direction +-20deg     = {np.percentile(samp,68):.2f} deg (NOT in code budget)")

print()
print("="*72)
print("4. AMPLITUDE AGREEMENT  (is 0.0115 vs 0.0117 meaningful?)")
print("="*72)
sig_ir, sig_rad = i["sigma"], r["sigma"]
se_ir  = exc_ir  / sig_ir
se_rad = exc_rad / sig_rad
print(f"IR  excess {exc_ir:.5f} at {sig_ir:.2f}sigma -> sigma_excess ~ {se_ir:.5f}")
print(f"rad excess {exc_rad:.5f} at {sig_rad:.2f}sigma -> sigma_excess ~ {se_rad:.5f} ({100*se_rad/exc_rad:.0f}% of value)")
dd = abs(exc_ir - exc_rad); sdd = np.hypot(se_ir, se_rad)
print(f"|delta excess| = {dd:.5f} +- {sdd:.5f}  -> {dd/sdd:.2f} sigma  (radio err dominates)")
print(f"radio excess 1-sigma band: [{exc_rad-se_rad:.5f}, {exc_rad+se_rad:.5f}]"
      f"  = [{(exc_rad-se_rad)/Dkin_radio:.2f}, {(exc_rad+se_rad)/Dkin_radio:.2f}] x Dkin_radio")
print()
print("Dimensionless tension ratios (the physically-meaningful comparison):")
print(f"  IR    D/D_kin = {i['amp']/Dkin_ir:.2f}   excess/D_kin = {exc_ir/Dkin_ir:.2f}")
print(f"  radio D/D_kin = {r['amp']/Dkin_radio:.2f}   excess/D_kin = {exc_rad/Dkin_radio:.2f}")
print(f"  boost factor ratio [2+x(1+a)]_IR/_radio = Dkin_IR/Dkin_radio = {Dkin_ir/Dkin_radio:.3f}")
print(f"  -> kinematic-excess hypothesis PREDICTS excess_IR/excess_radio = {Dkin_ir/Dkin_radio:.3f}")
print(f"  -> OBSERVED excess_IR/excess_radio = {exc_ir/exc_rad:.3f}")
print(f"  -> discrepancy from kinematic prediction = "
      f"{100*abs(exc_ir/exc_rad - Dkin_ir/Dkin_radio)/(Dkin_ir/Dkin_radio):.0f}%")
