#!/usr/bin/env python
"""Render the significance-vs-x figure (paper Fig. 1).

Reproducible PUBLISH-mode figure: reads ONLY recorded on-disk artifacts + the
recorded blind significance forecast; performs NO new analysis.

Sources (every number traceable):
  * Blind significance-vs-x forecast (Session 6 finding 7b1add21): the literature-level
    excess D_ref forecasts to ~4.4-4.9 sigma-global across the plausible x range -- it does
    NOT reach 5 sigma for ANY x (the curve is flat because lowering x lowers BOTH D_kin and
    the tail threshold). Recorded points reproduced verbatim below.
  * Operative measured x pin (A3 integral-count-slope re-measurement,
    state/x_alpha_dkin_a3.json): x = 1.529 +/- 0.0247 (total).
  * Post-unblinding measured IR significance band at the pin
    (state/finalize_results.json): raw [5.30, 5.82], leakage-carried [4.71, 4.98];
    lower edge 4.71 -> PRELIM; direct-MC carried floor 4.33 (95% CL).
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

# --- Recorded blind forecast (finding 7b1add21; literature D_ref, blind-safe) ----------
FORECAST_X = np.array([1.50, 1.53, 1.70, 1.85, 2.00])
FORECAST_SIGMA = np.array([4.93, 4.90, 4.73, 4.57, 4.43])


def main():
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    a3 = json.loads((STATE / "x_alpha_dkin_a3.json").read_text())
    fin = json.loads((STATE / "finalize_results.json").read_text())["STEP1_ir_significance_band"]

    x_pin = a3["catwise"]["x_central"]
    x_err = a3["catwise"]["x_total"]
    raw_band = fin["summary"]["sigma_raw_band"]
    carried_band = fin["summary"]["sigma_carried_band"]
    carried_lower = fin["summary"]["tail_band_lower_edge_sigma"]
    mc_floor = fin["summary"]["direct_mc_floor_carried_95CL"]

    fig, ax = plt.subplots(figsize=(7.2, 4.8))

    # Blind forecast curve
    ax.plot(FORECAST_X, FORECAST_SIGMA, "o-", color="0.45", lw=1.5, ms=5,
            label="blind forecast (literature $D_{ref}$, S6)")

    # 5-sigma RESULT bar and 3-sigma PRELIM floor
    ax.axhline(5.0, color="crimson", ls="--", lw=1.3, label=r"5$\sigma$ RESULT bar (frozen)")
    ax.axhline(3.0, color="darkorange", ls=":", lw=1.1, label=r"3$\sigma$ PRELIM floor")

    # Operative x pin (vertical band)
    ax.axvspan(x_pin - x_err, x_pin + x_err, color="steelblue", alpha=0.12)
    ax.axvline(x_pin, color="steelblue", lw=1.2)
    ax.annotate(f"measured $x$ = {x_pin:.3f}±{x_err:.3f}\n(A3, incompleteness-corrected)",
                xy=(x_pin, 4.30), xytext=(1.62, 4.18), fontsize=8.5, color="steelblue")

    # Post-unblinding measured IR band at the pin (raw + leakage-carried)
    ax.errorbar([x_pin - 0.012], [(raw_band[0] + raw_band[1]) / 2],
                yerr=[[(raw_band[1] - raw_band[0]) / 2]], fmt="s", color="navy", capsize=4,
                label=f"measured IR raw band [{raw_band[0]:.2f},{raw_band[1]:.2f}]")
    ax.errorbar([x_pin + 0.012], [(carried_band[0] + carried_band[1]) / 2],
                yerr=[[(carried_band[1] - carried_band[0]) / 2]], fmt="D", color="teal", capsize=4,
                label=f"leakage-carried [{carried_band[0]:.2f},{carried_band[1]:.2f}] (lower edge {carried_lower:.2f})")
    ax.plot([x_pin + 0.012], [mc_floor], "v", color="purple", ms=7,
            label=f"direct-MC floor {mc_floor:.2f} (95% CL)")

    ax.set_xlabel("count-slope $x$  (integral slope at the flux/mag limit)")
    ax.set_ylabel(r"$\sigma_{global}$ of the excess  $T=|D_{fit}-D_{kin}|$")
    ax.set_title("CatWISE-IR excess significance vs $x$: forecast (blind) and measured band")
    ax.set_xlim(1.43, 2.05)
    ax.set_ylim(4.0, 6.1)
    ax.legend(fontsize=7.5, loc="upper right")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    out = FIG_DIR / "fig_significance_vs_x.png"
    fig.savefig(out, dpi=140)
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
