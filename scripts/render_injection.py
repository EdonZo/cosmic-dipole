#!/usr/bin/env python
"""Render injection-recovery + null-tail figures from the on-disk logs.

Produces (under state/figures/):
  * injection_recovery.png : median fractional amplitude bias and apex error vs injected
    amplitude, per direction, with the frozen D7 acceptance bands.
  * null_tail.png          : the null excess-statistic histogram with the chi_3 and GEV fits
    and the 5-sigma threshold.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.constants import (  # noqa: E402
    INJECTION_DIRECTIONS_LB,
    RECOVERY_APEX_ERR_MAX_DEG,
    RECOVERY_BIAS_MAX,
)
from cosmic_dipole.nulls import fit_tail  # noqa: E402
from cosmic_dipole.sky import angsep_deg, lb_to_unitvec  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
LOG_DIR = ROOT / "state" / "logs"
FIG_DIR = ROOT / "state" / "figures"
DIR_LABELS = ["CMB apex", "Secrest apex", "N Gal pole", "off-axis"]


def _load(path):
    return np.genfromtxt(path, delimiter=",", names=True, comments="#", encoding="utf-8")


def render_recovery():
    rows = _load(LOG_DIR / "injection_grid.log")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    for dir_idx, (l_inj, b_inj) in enumerate(INJECTION_DIRECTIONS_LB):
        u_inj = lb_to_unitvec(l_inj, b_inj)
        sel_d = rows["dir_idx"] == dir_idx
        factors = sorted(set(rows["amp_factor"][sel_d]))
        bias, apex, xs = [], [], []
        for f in factors:
            if f == 0.0:
                continue
            sel = sel_d & (rows["amp_factor"] == f)
            d_true = float(np.median(rows["D_true"][sel]))
            med = float(np.median(rows["amp_rec"][sel]))
            bias.append((med - d_true) / d_true)
            uvecs = np.array([lb_to_unitvec(l, b)
                              for l, b in zip(rows["l_rec"][sel], rows["b_rec"][sel])])
            apex.append(angsep_deg(uvecs.mean(axis=0), u_inj))
            xs.append(f)
        ax1.plot(xs, bias, "o-", label=DIR_LABELS[dir_idx])
        ax2.plot(xs, apex, "o-", label=DIR_LABELS[dir_idx])
    ax1.axhspan(-RECOVERY_BIAS_MAX, RECOVERY_BIAS_MAX, color="green", alpha=0.1)
    ax1.axhline(0, color="k", lw=0.6)
    ax1.set_xlabel("injected amplitude / D_kin"); ax1.set_ylabel("frac. amplitude bias")
    ax1.set_title("D7 amplitude recovery"); ax1.legend(fontsize=8)
    ax2.axhspan(0, RECOVERY_APEX_ERR_MAX_DEG, color="green", alpha=0.1)
    ax2.set_xlabel("injected amplitude / D_kin"); ax2.set_ylabel("apex error [deg]")
    ax2.set_title("D7 apex recovery"); ax2.legend(fontsize=8)
    fig.tight_layout()
    out = FIG_DIR / "injection_recovery.png"
    fig.savefig(out, dpi=130); plt.close(fig)
    return out


def render_tail():
    rows = _load(LOG_DIR / "null_T.log")
    t = np.asarray(rows["T"], float)
    tail = fit_tail(t)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.hist(t, bins=60, density=True, alpha=0.4, color="steelblue", label="null mocks")
    xs = np.linspace(0, t.max() * 1.05, 400)
    ax.plot(xs, stats.chi.pdf(xs, 3, scale=tail.chi3_scale), "r-",
            label=f"chi_3 (scale={tail.chi3_scale:.2e})")
    gc, gloc, gscale = tail.gev_params
    ax.plot(xs, stats.genextreme.pdf(xs, gc, loc=gloc, scale=gscale), "g--", label="GEV")
    ax.axvline(tail.t5_chi3, color="k", ls=":",
               label=f"5-sigma T5={tail.t5_chi3:.2e}")
    ax.set_xlabel("excess T = |D_fit - D_kin|"); ax.set_ylabel("density")
    ax.set_title(f"Null excess tail (n={len(t)}), KS p={tail.ks_chi3[1]:.2f}")
    ax.legend(fontsize=8)
    fig.tight_layout()
    out = FIG_DIR / "null_tail.png"
    fig.savefig(out, dpi=130); plt.close(fig)
    return out


def main():
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    print("wrote", render_recovery())
    print("wrote", render_tail())


if __name__ == "__main__":
    main()
