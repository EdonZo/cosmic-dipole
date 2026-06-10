#!/usr/bin/env python
"""FABLE-5 REVIEW addendum: leakage-corrected joint GLS, exact T5, amplitude-ratio tension,
all from review/fable5_nulls.npz (no new mocks)."""
import json
import numpy as np
from pathlib import Path
from scipy import stats
import sys

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from cosmic_dipole.tail import genchi_sf, t5_genchi  # noqa: E402

d = np.load(ROOT / "review/fable5_nulls.npz")
res_ir = d["ir_null_vecs"] - d["ir_dkin"]
res_rad = d["radio_null_vecs"] - d["radio_dkin"]
E_ir_raw = d["ir_vec"] - d["ir_dkin"]
E_ir_corr = d["ir_vec"] - d["Lvec"] - d["ir_dkin"]
E_rad = d["radio_vec"] - d["radio_dkin"]
cov_ir = np.cov(res_ir.T); cov_rad = np.cov(res_rad.T)
Ci, Cr = np.linalg.inv(cov_ir), np.linalg.inv(cov_rad)
lam_ir = np.clip(np.linalg.eigvalsh(cov_ir), 1e-30, None)


def gls(EI, ER):
    A = Ci + Cr
    return np.linalg.solve(A, Ci @ EI + Cr @ ER), np.linalg.inv(A)


def sig_of(T, lam):
    return float(stats.norm.isf(min(max(genchi_sf(T**2, np.asarray(lam)), 1e-300), 1 - 1e-16)))


# exact T5 for the IR arm (5-sigma-global threshold under gen-chi)
T5 = t5_genchi(lam_ir)
print(f"IR T5(gen-chi, 5sigma-global) = {T5:.6f} ; Tobs_raw = {np.linalg.norm(E_ir_raw):.6f} "
      f"({np.linalg.norm(E_ir_raw)/T5:.3f} x T5) ; Tobs_leakcorr = {np.linalg.norm(E_ir_corr):.6f} "
      f"({np.linalg.norm(E_ir_corr)/T5:.3f} x T5)")

# leakage-corrected joint GLS
Eh_raw, covE = gls(E_ir_raw, E_rad)
Eh_corr, _ = gls(E_ir_corr, E_rad)
lamE = np.clip(np.linalg.eigvalsh(covE), 1e-30, None)
nullj = np.array([np.linalg.norm(gls(res_ir[i], res_rad[i])[0]) for i in range(len(res_ir))])
for nm, Eh in (("joint GLS raw-IR", Eh_raw), ("joint GLS leakage-corrected-IR", Eh_corr)):
    T = float(np.linalg.norm(Eh))
    print(f"{nm}: T={T:.6f} sigma_genchi={sig_of(T, lamE):.2f} frac_null={(nullj>=T).mean():.5f}")

# leakage carried as a coherent systematic on the joint statistic: add Lvec (IR-weighted) to nulls
W = np.linalg.solve(Ci + Cr, Ci)            # the IR weight matrix in the GLS
Lj = W @ d["Lvec"]                           # leakage's image in the joint statistic
nullj_infl = np.array([np.linalg.norm(gls(res_ir[i] + d["Lvec"], res_rad[i])[0]) for i in range(2000)])
Tj_raw = float(np.linalg.norm(Eh_raw))
print(f"joint with leakage-inflated nulls (2000): frac>=Tobs_raw = {(nullj_infl>=Tj_raw).mean():.5f} "
      f"(|L image in joint| = {np.linalg.norm(Lj):.6f})")

# amplitude-ratio tension, noise-debiased, with proper per-component errors
exc_ir_deb = np.sqrt(max(np.linalg.norm(E_ir_raw)**2 - np.trace(cov_ir), 0))
exc_rad_deb = np.sqrt(max(np.linalg.norm(E_rad)**2 - np.trace(cov_rad), 0))
sig_c_ir = np.sqrt(np.trace(cov_ir) / 3); sig_c_rad = np.sqrt(np.trace(cov_rad) / 3)
ratio = exc_ir_deb / exc_rad_deb
# error on the ratio (first order)
rel = np.sqrt((sig_c_ir / exc_ir_deb) ** 2 + (sig_c_rad / exc_rad_deb) ** 2)
print(f"debiased excesses: IR {exc_ir_deb:.5f}+-{sig_c_ir:.5f}  radio {exc_rad_deb:.5f}+-{sig_c_rad:.5f}")
print(f"debiased ratio = {ratio:.2f} +- {ratio*rel:.2f} ; velocity-flavor predicts 1.46 "
      f"-> tension {(1.46-ratio)/(ratio*rel):.2f} sigma ; intrinsic-flavor predicts ~1 "
      f"-> tension {(ratio-1.0)/(ratio*rel):.2f} sigma")
