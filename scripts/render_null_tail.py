#!/usr/bin/env python
"""Render the null / tail-validation figure (paper Fig. 4): the GoF-validated empirical
generalized-chi null for the IR excess statistic, with the observed raw + leakage-carried
statistics, the 5-sigma threshold T5, and the 10^6-mock direct-MC floor.

Reproducible PUBLISH-mode figure: the smooth null reference is sampled from the RECORDED
covariance eigenvalues (state/finalize_results.json empirical_cov.lam); fixed seed; NO new
analysis of the catalog. The 23 MB per-mock null logs are gitignored/regenerable; this
figure renders the recorded summary, not the raw logs.

Sources (state/finalize_results.json STEP1 + state/finalize_obs.json):
  * empirical_cov.lam (clustering-inflated; KS p=0.65 PASS -> PRIMARY)
  * T_obs_raw = 0.0115016 ; T_obs_carried = 0.0104055 ; T5 = 0.0109388
  * sigma_raw = 5.30 ; sigma_carried = 4.71 (lower edge -> PRELIM)
  * direct-MC (10^6 templated nulls): raw 0/1e6 exceed, carried 2/1e6; max_null_T=0.0114849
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
RNG = np.random.default_rng(900001)  # finalize master_seed (recorded), reproducible


def main():
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fin = json.loads((STATE / "finalize_results.json").read_text())["STEP1_ir_significance_band"]
    emp = fin["tail_band"]["empirical_cov"]
    lam = np.asarray(emp["lam"], float)
    t5 = emp["t5"]
    sig_raw = emp["sigma_raw"]
    sig_carried = emp["sigma_carried"]
    mc = fin["direct_mc"]
    T_raw = fin["tail_band"]  # not used; obs from STEP2
    obs = json.loads((STATE / "finalize_obs.json").read_text())
    T_obs_raw = obs["T_obs_raw"]
    T_obs_carried = obs["T_obs_carried"]
    ks_p = fin["gof"]["ks_p_empirical_genchi"]

    # gen-chi null: T = |R|, R ~ N(0, diag(lam))  ->  sample to draw the smooth body
    n = 2_000_000
    z = RNG.standard_normal((n, 3)) * np.sqrt(lam)[None, :]
    T = np.linalg.norm(z, axis=1)

    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    ax.hist(T, bins=400, density=True, histtype="stepfilled", color="steelblue",
            alpha=0.35, label=f"empirical gen-$\\chi$ null (KS p={ks_p:.2f} PASS)")

    ax.axvline(t5, color="crimson", ls="--", lw=1.3, label=f"$T_5$ (5$\\sigma$) = {t5:.4f}")
    ax.axvline(T_obs_raw, color="navy", lw=1.6,
               label=f"$T_{{obs}}$ raw = {T_obs_raw:.4f}  ({sig_raw:.2f}$\\sigma$)")
    ax.axvline(T_obs_carried, color="teal", lw=1.6, ls="-.",
               label=f"$T_{{obs}}$ leakage-carried = {T_obs_carried:.4f}  ({sig_carried:.2f}$\\sigma$)")
    ax.axvline(mc["max_null_T"], color="purple", lw=1.0, ls=":",
               label=f"max of 10$^6$ direct nulls = {mc['max_null_T']:.4f}\n"
                     f"(raw {mc['exceedances_raw']}/1e6, carried {mc['exceedances_carried']}/1e6)")

    ax.set_xlabel(r"excess statistic  $T = |D_{fit} - D_{kin}|$")
    ax.set_ylabel("null density")
    ax.set_title("CatWISE-IR excess vs the GoF-validated null: lower edge 4.71$\\sigma$ < 5$\\sigma$ -> PRELIM")
    ax.set_xlim(0, max(T_obs_raw, t5) * 1.12)
    ax.legend(fontsize=8, loc="upper right")
    fig.tight_layout()
    out = FIG_DIR / "fig_null_tail.png"
    fig.savefig(out, dpi=140)
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
