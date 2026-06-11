#!/usr/bin/env python
"""Render the D3 terminal-result figure: (a) sky map of the key apex directions showing the DESI
dipole points AWAY from the locked IR+NVSS common excess; (b) per-variation joint significance +
the weighting-consistency stability bar. Reproducible from the committed D3 JSONs."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from cosmic_dipole.sky import unitvec_to_lb  # noqa: E402

d3 = json.load(open(ROOT / "state/desi_d3_joint_unblind.json"))
diag = json.load(open(ROOT / "state/desi_d3_diagnostic.json"))
anc = d3["step0_locked_anchors"]


def lb_rad(l, b):
    l = l % 360.0
    return np.radians(l - 360.0 if l > 180 else l), np.radians(b)


def apex(vec):
    v = np.array(vec); return unitvec_to_lb(v / np.linalg.norm(v))


pts = {
    "CMB apex": ((264.021, 48.253), "k", "*", 320),
    "e_lock (IR+NVSS excess)": (tuple(anc["e_lock_apex_lb"]), "tab:green", "o", 160),
    "IR excess (carried)": (apex(anc["y_ir_carried"]), "tab:orange", "o", 110),
    "NVSS excess": (apex(anc["y_nvss"]), "tab:red", "o", 110),
    "joint Ehat": (tuple(d3["step2_joint_T_A11"]["headline"]["apex_lb"]), "tab:green", "P", 200),
    "DESI dipole (weighted=HEADLINE)": (tuple(d3["step1_DESI_dipole"]["D_DESI_apex_lb"]), "tab:blue", "D", 170),
    "DESI dipole (raw, inconsistent)": (tuple(diag["dipole_matrix"]["raw_templated"]["apex_lb"]), "tab:cyan", "d", 120),
}

fig = plt.figure(figsize=(13, 6.2))
ax = fig.add_subplot(1, 2, 1, projection="mollweide")
ax.grid(True, alpha=0.3)
for name, (lb, col, mk, sz) in pts.items():
    x, y = lb_rad(*lb)
    ax.scatter(x, y, c=col, marker=mk, s=sz, edgecolors="k", linewidths=0.6, zorder=5, label=name)
ax.set_title("D3 apex directions (Galactic)\nDESI(weighted) is 79deg from the IR+NVSS excess", fontsize=10)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.08), fontsize=7.4, ncol=2)
ax.tick_params(labelsize=6)

ax2 = fig.add_subplot(1, 2, 2)
rob = d3["step5_robustness"]
order = ["sigma_S=2e-3", "x=0.9", "x=0.65", "x=0.4", "rho=0.2", "rho->0_deoverlap",
         "f_temp=1.69", "weights-off"]
vals = [rob[k]["lower_edge_sigma"] for k in order]
cols = ["tab:gray"] * 7 + ["tab:cyan"]
ax2.barh(range(len(order)), vals, color=cols, edgecolor="k")
ax2.axvline(5.0, color="tab:green", ls="--", lw=1, label="5sigma discovery bar")
ax2.axvline(4.0, color="tab:orange", ls=":", lw=1, label="4sigma floor")
ax2.axvline(d3["step2_joint_T_A11"]["headline"]["lower_edge_sigma"], color="tab:blue", ls="-",
            lw=1.5, label="headline 2.68sigma")
ax2.set_yticks(range(len(order))); ax2.set_yticklabels(order, fontsize=8)
ax2.set_xlabel("joint lower-edge sigma"); ax2.set_xlim(0, 6)
ax2.set_title("Robustness floor (min 2.46sigma)\nweights-off=double-correction artifact (cyan)",
              fontsize=10)
ax2.legend(fontsize=7, loc="lower right")
fig.suptitle("D3 TERMINAL: NOT-CONFIRMED / SYSTEMATIC-FAVORED  |  joint 2.68sigma (no detection; "
             "down from 5.17sigma 2-arm)  |  Gate-D refuted (p=2e-10)", fontsize=10.5, y=0.99)
fig.tight_layout(rect=[0, 0, 1, 0.96])
out = ROOT / "state/figures/d3_joint_unblind.png"
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out, dpi=130, bbox_inches="tight")
print(f"wrote {out}")
