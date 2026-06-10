#!/usr/bin/env python
"""Effective discriminating power: likelihood ratio P(sep<=15|real)/P(sep<=15|systematic)
under (a) the over-generous uniform-random systematic null and (b) a realistic
axis-restricted systematic null. Read-only; uses recorded errors."""
import json, numpy as np
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
J = json.load(open(ROOT / "state/joint_unblind_results.json"))
D2R=np.pi/180
def lb_to_vec(l,b):
    l,b=l*D2R,b*D2R; return np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)])
def randdir(n,rng): g=rng.normal(size=(n,3)); return g/np.linalg.norm(g,axis=1,keepdims=True)
def sep_arr(V,w):
    Vn=V/np.linalg.norm(V,axis=1,keepdims=True); return np.degrees(np.arccos(np.clip(Vn@(w/np.linalg.norm(w)),-1,1)))
rng=np.random.default_rng(7)
N=2_000_000
err_ir=J["ir_apex_err_total_deg"]; err_rad=J["radio_apex_err_deg"]
r=J["radio"]; i=J["ir"]
v_radio=r["amp"]*lb_to_vec(*r["lb"])

def scatter(truth, sigma_deg, n, rng):
    """isotropic Fisher-like scatter: tangent gaussian of given 68% radius, renormalised"""
    t=truth/np.linalg.norm(truth)
    a=np.cross(t,[0,0,1.0]); a/=np.linalg.norm(a); b=np.cross(t,a)
    s=sigma_deg*D2R
    dx=rng.normal(0,s,n); dy=rng.normal(0,s,n)
    V=t[None,:]+dx[:,None]*a[None,:]+dy[:,None]*b[None,:]
    return V/np.linalg.norm(V,axis=1,keepdims=True)

# H_real: both arms scatter around a common true apex (use radio apex as stand-in truth)
truth=v_radio.copy()
ir_real=scatter(truth, err_ir, N, rng)
rad_real=scatter(truth, err_rad, N, rng)
sep_real=np.degrees(np.arccos(np.clip(np.sum(ir_real*rad_real,axis=1),-1,1)))
P_real=np.mean(sep_real<=15)

# H_sys uniform: IR full apex = kin pull + |excess| random; radio fixed measured
exc_ir=i["excess_T"]; CMB=lb_to_vec(264.021,48.253)
ir_sys=i["Dkin"]*CMB[None,:]+exc_ir*randdir(N,rng)
P_sys_unif=np.mean(sep_arr(ir_sys,v_radio)<=15)

# H_sys axis-restricted: IR excess constrained to a 30deg cone around the ecliptic-gradient
# / leakage axis (the known systematic direction); radio fixed
LK=json.load(open(ROOT/"state/s13_leakage.json"))
axis=lb_to_vec(*LK["leakage_dir_lb"])
exc_axis=scatter(-axis, 30.0, N, rng)*1.0   # excess near anti-leakage axis +-30deg
ir_sys2=i["Dkin"]*CMB[None,:]+exc_ir*exc_axis
P_sys_axis=np.mean(sep_arr(ir_sys2,v_radio)<=15)

print(f"apex errs: IR {err_ir:.1f}deg  radio {err_rad:.1f}deg")
print(f"P(sep<=15 | REAL common apex)            = {P_real:.3f}")
print(f"P(sep<=15 | SYSTEMATIC, uniform random)  = {P_sys_unif:.3f}  -> LR = {P_real/max(P_sys_unif,1e-6):.1f}")
print(f"P(sep<=15 | SYSTEMATIC, axis-restricted) = {P_sys_axis:.3f}  -> LR = {P_real/max(P_sys_axis,1e-6):.1f}")
print()
print("Interpretation: LR>>1 means agreement favors real dipole; LR~1 means no discrimination.")
print("The uniform-random null is over-generous; real IR systematics point along fixed axes.")
