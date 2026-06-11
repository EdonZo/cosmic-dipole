#!/usr/bin/env python
"""Figure for the D3 protected-weight recompute (additive; reads the recompute JSON)."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
J = json.load(open(ROOT / "state" / "desi_d3_protected_recompute.json"))
OUT = ROOT / "state" / "figures" / "d3_protected_recompute.png"

arms = J["step1_dipole_matrix"]["arms"]
order = ["headline_unprotected_SYSNet", "raw_weights_off_doublecorr", "protected_linear",
         "no_imaging_weight", "PROTECTED_stripL1"]
labels = ["headline\n(SYSNet, un-prot)", "raw\n(double-corr)", "protected\nlinear",
          "no imaging wt\n(ell>=2 only)", "PROTECTED\nstrip-ell1"]
amps = [arms[k]["amp_over_Dkin"] for k in order]
angs = [arms[k]["ang_to_Elock_deg"] for k in order]

fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))

# panel 1: amplitude (in D_kin units), colored by angle-to-e_lock
sc = ax[0].bar(range(len(order)), amps, color=plt.cm.coolwarm(np.array(angs) / 90.0),
               edgecolor="k")
for i, (a, g) in enumerate(zip(amps, angs)):
    ax[0].text(i, a + 0.15, f"{g:.0f}deg", ha="center", fontsize=9)
ax[0].axhline(1.0, ls="--", c="gray", lw=1, label="D_kin")
ax[0].axhline(arms["headline_unprotected_SYSNet"]["amp_over_Dkin"], ls=":", c="navy", lw=1)
ax[0].set_xticks(range(len(order)))
ax[0].set_xticklabels(labels, fontsize=8)
ax[0].set_ylabel("|D_DESI| / D_kin")
ax[0].set_title("DESI dipole by weight treatment\n(bar color = angle to e_lock; label = deg)")
sm = plt.cm.ScalarMappable(cmap="coolwarm", norm=plt.Normalize(0, 90))
plt.colorbar(sm, ax=ax[0], label="angle to e_lock [deg]", fraction=0.046)

# panel 2: certification retention at the excess amplitude across directions
cert = J["step2_certification"]["grid"]
exc_keys = [k for k in cert if k.endswith(f"{0.010570300076160067:.5f}")]
dirs = [k.split("|")[0] for k in exc_keys]
x = np.arange(len(exc_keys))
for m, c, lab in [("none", "tab:green", "no weight"), ("stripL1", "tab:blue", "protected strip-ell1"),
                  ("linprot", "tab:cyan", "protected linear"), ("unprot", "tab:red", "un-protected")]:
    ys = [cert[k][m]["proj_frac"] for k in exc_keys]
    ax[1].plot(x, ys, "o-", color=c, label=lab)
ax[1].axhspan(0.95, 1.05, color="green", alpha=0.12, label="+/-5% bar")
ax[1].axhline(1.0, ls="--", c="gray", lw=1)
ax[1].set_xticks(x); ax[1].set_xticklabels(dirs)
ax[1].set_ylabel("recovered dipole / injected (proj_frac)")
ax[1].set_ylim(0.5, 1.2)
ax[1].set_title("Injection-recovery at the EXCESS amplitude\n(certifies the protected tool is signal-safe)")
ax[1].legend(fontsize=8, loc="lower left")

sb = J["SIDE_BY_SIDE"]
fig.suptitle("D3 protected-weight recompute (post-unblinding diagnostic; NO verdict re-fire) -- "
             f"certified signal-safe: {sb['certified_signal_safe']}", fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.95])
OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT, dpi=130)
print(f"wrote {OUT}")
