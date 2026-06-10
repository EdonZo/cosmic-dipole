#!/usr/bin/env python
"""Render the leakage-budget comparison (paper Fig. 3): IR vs RACS ell>=2->ell=1
leakage against the frozen A8 acceptance thresholds, plus the RACS shared-with-NVSS
decomposition.

Reproducible PUBLISH-mode figure: reads ONLY recorded artifacts; NO new analysis.

Sources:
  * state/racs_leakage.json -- RACS, NVSS, and the embedded IR reference (afc0a426):
      IR:   L/sigma_D = 0.75,  L/(0.1 D_kin) = 3.57   -> A8 REJECTED by review
      RACS: L/sigma_D = 1.25,  L/(0.1 D_kin) = 16.87  -> FAILS BOTH frozen thresholds
      NVSS: L/sigma_D = 0.066                          -> negligible (dec fitness PASS)
  * Frozen A8 thresholds (b6a4d03b): PRIMARY  L < sigma_D  (i.e. L/sigma_D < 1).
  * RACS shared decomposition: 98% co-linear with the NVSS declination axis
    (angle 11.1 deg); NVSS-independent component only 0.24 sigma_D / 0.32 D_kin.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "state" / "figures"
STATE = ROOT / "state"


def main():
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    d = json.loads((STATE / "racs_leakage.json").read_text())
    ir = d["frozen_A8_thresholds"]["IR_reference_afc0a426"]
    racs = d["RACS_leakage"]
    nvss = d["NVSS_leakage"]
    shared = d["shared_with_NVSS"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))

    # --- Panel 1: L/sigma_D for the three arms vs the primary threshold ---------------
    arms = ["NVSS\n(dec PASS)", "IR / CatWISE\n(A8 REJECTED)", "RACS\n(FAILS both)"]
    vals = [nvss["L_over_sigmaD"], ir["L_over_sigmaD"], racs["L_over_sigmaD"]]
    colors = ["seagreen", "darkorange", "firebrick"]
    bars = ax1.bar(arms, vals, color=colors, alpha=0.85)
    ax1.axhline(1.0, color="black", ls="--", lw=1.3, label=r"PRIMARY threshold $L=\sigma_D$")
    for b, v in zip(bars, vals):
        ax1.text(b.get_x() + b.get_width() / 2, v + 0.03, f"{v:.2f}",
                 ha="center", fontsize=10, fontweight="bold")
    ax1.set_ylabel(r"$L / \sigma_D$  (leakage / dipole stat. error)")
    ax1.set_title("ell>=2 -> ell=1 leakage vs the frozen A8 primary threshold")
    ax1.legend(fontsize=9)
    ax1.set_ylim(0, max(vals) * 1.25)

    # --- Panel 2: RACS shared-with-NVSS decomposition ---------------------------------
    L_racs = racs["L"]
    shared_comp = shared["RACS_L_shared_on_NVSSdir"]
    indep_comp = shared["RACS_L_independent_perp"]
    sigma_D = racs["sigma_D"]
    ax2.bar(["RACS leakage |L|"], [L_racs * 1e3], color="firebrick", alpha=0.4,
            label="total |L|")
    ax2.bar(["RACS leakage |L|"], [shared_comp * 1e3], color="firebrick", alpha=0.9,
            label=f"shared w/ NVSS axis (98%, angle {shared['angle_RACS_leak_to_NVSS_leak_deg']:.1f} deg)")
    ax2.bar(["RACS leakage |L|"], [indep_comp * 1e3], bottom=[shared_comp * 1e3],
            color="steelblue", alpha=0.95,
            label=f"NVSS-independent ({indep_comp / sigma_D:.2f} sigma_D)")
    ax2.axhline(sigma_D * 1e3, color="black", ls=":", lw=1.2,
                label=f"sigma_D = {sigma_D * 1e3:.2f}e-3")
    ax2.axhline(racs["D_kin"] * 1e3, color="green", ls="--", lw=1.0,
                label=f"D_kin = {racs['D_kin'] * 1e3:.2f}e-3")
    ax2.set_ylabel(r"dipole amplitude  [$\times 10^{-3}$]")
    ax2.set_title("RACS leakage is 98% co-linear with the NVSS declination axis\n"
                  "-> only ~0.24 sigma_D is independent radio evidence")
    ax2.legend(fontsize=8, loc="upper right")

    fig.tight_layout()
    out = FIG_DIR / "fig_leakage_budget.png"
    fig.savefig(out, dpi=140)
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
