#!/usr/bin/env python
"""ADDENDUM: isolate the shared-kinematic inflation of apex agreement, and locate the
apexes relative to the CMB axis and the ecliptic/galactic systematic axes."""
import json, numpy as np
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
J = json.load(open(ROOT / "state/joint_unblind_results.json"))
LK = json.load(open(ROOT / "state/s13_leakage.json"))
D2R = np.pi/180
def lb_to_vec(l,b):
    l,b=l*D2R,b*D2R; return np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)])
def vec_to_lb(v):
    v=v/np.linalg.norm(v); b=np.degrees(np.arcsin(np.clip(v[2],-1,1)))
    return np.degrees(np.arctan2(v[1],v[0]))%360, b
def sep(a,b): return np.degrees(np.arccos(np.clip(np.dot(a,b)/np.linalg.norm(a)/np.linalg.norm(b),-1,1)))
CMB = lb_to_vec(264.021,48.253)
r=J["radio"]; i=J["ir"]
v_radio=r["amp"]*lb_to_vec(*r["lb"]); v_ir=i["amp"]*lb_to_vec(*i["lb"])
Lvec=LK["leakage_L"]*lb_to_vec(*LK["leakage_dir_lb"])
v_ir_corr=v_ir-Lvec
exc_ir_vec  = v_ir - i["Dkin"]*CMB
exc_rad_vec = v_radio - r["Dkin"]*CMB
exc_ir_corr_vec = v_ir_corr - i["Dkin"]*CMB

print("FULL-apex vs EXCESS-apex separation (does the shared kinematic inflate agreement?)")
print(f"  FULL  apex sep (corr IR vs radio)   = {sep(v_ir_corr, v_radio):5.1f} deg  [the headline 8.0]")
print(f"  EXCESS apex sep (corr IR vs radio)  = {sep(exc_ir_corr_vec, exc_rad_vec):5.1f} deg")
print(f"  EXCESS apex sep (raw  IR vs radio)  = {sep(exc_ir_vec, exc_rad_vec):5.1f} deg")
print()
print("Excess apex directions (the actual science vectors):")
print(f"  IR excess apex (raw)  = {tuple(round(x,1) for x in vec_to_lb(exc_ir_vec))}")
print(f"  IR excess apex (corr) = {tuple(round(x,1) for x in vec_to_lb(exc_ir_corr_vec))}")
print(f"  radio excess apex     = {tuple(round(x,1) for x in vec_to_lb(exc_rad_vec))}")
print()
print("Distances to reference axes (deg):")
ecl_pole = lb_to_vec(96.38, 29.81)       # north ecliptic pole in galactic coords
for nm, v in [("radio full apex", v_radio), ("IR full apex(corr)", v_ir_corr),
              ("IR excess apex(corr)", exc_ir_corr_vec), ("radio excess apex", exc_rad_vec),
              ("leakage dir", Lvec)]:
    print(f"  {nm:22s}: to CMB {sep(v,CMB):5.1f} | to N-ecl-pole {sep(v,ecl_pole):5.1f}")
print()
print(f"kinematic fraction of full vector:  IR {i['Dkin']/i['amp']:.2f}   radio {r['Dkin']/r['amp']:.2f}")
