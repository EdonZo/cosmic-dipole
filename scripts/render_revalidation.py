#!/usr/bin/env python
"""Render Session-3 re-validation figures (A1 recovery + A2 corrected tail) from the logs."""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.acceptance import VECTOR_GATE_NSIGMA  # noqa: E402
from cosmic_dipole.constants import (  # noqa: E402
    D_KIN_FIDUCIAL,
    INJECTION_DIRECTIONS_LB,
    RECOVERY_BIAS_MAX,
)
from cosmic_dipole.sky import build_geometry, lb_to_unitvec  # noqa: E402
from cosmic_dipole.tail import (  # noqa: E402
    analytic_dipole_cov,
    fit_pot,
    t5_genchi,
    t5_pot,
)

ROOT = Path(__file__).resolve().parent.parent
LOG_DIR = ROOT / "state" / "logs"
FIG_DIR = ROOT / "state" / "figures"
LABELS = ["CMB apex", "Secrest apex", "N Gal pole", "off-axis"]
SECREST_EXCESS = 0.01554 - D_KIN_FIDUCIAL


def render_recovery():
    rows = np.genfromtxt(LOG_DIR / "revalidation_grid.log", delimiter=",", names=True,
                         comments="#", encoding="utf-8")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    for di, (l_inj, b_inj) in enumerate(INJECTION_DIRECTIONS_LB):
        u = lb_to_unitvec(l_inj, b_inj)
        sd = rows["dir_idx"] == di
        xs, zmax, bias = [], [], []
        for f in sorted(set(rows["amp_factor"][sd])):
            sel = sd & (rows["amp_factor"] == f)
            n = int(sel.sum())
            vecs = np.column_stack([rows["vx"][sel], rows["vy"][sel], rows["vz"][sel]])
            true_vec = float(np.median(rows["D_true"][sel])) * u
            sem = vecs.std(0, ddof=1) / np.sqrt(n)
            zmax.append(np.max(np.abs((vecs.mean(0) - true_vec) / sem)))
            xs.append(f)
            if f >= 1.0:
                bias.append((np.median(rows["amp_deb"][sel]) - float(np.median(rows["D_true"][sel]))) /
                            float(np.median(rows["D_true"][sel])))
            else:
                bias.append(np.nan)
        ax1.plot(xs, zmax, "o-", label=LABELS[di])
        ax2.plot(xs, bias, "o-", label=LABELS[di])
    ax1.axhline(VECTOR_GATE_NSIGMA, color="r", ls="--", label=f"gate {VECTOR_GATE_NSIGMA}sigma")
    ax1.set_xlabel("injected amp / D_kin"); ax1.set_ylabel("max |z| of mean vector")
    ax1.set_title("A1 vector gate (all amps)"); ax1.legend(fontsize=8)
    ax2.axhspan(-RECOVERY_BIAS_MAX, RECOVERY_BIAS_MAX, color="green", alpha=0.1)
    ax2.axhline(0, color="k", lw=0.6)
    ax2.set_xlabel("injected amp / D_kin"); ax2.set_ylabel("frac amp bias (amp>=Dkin)")
    ax2.set_title("A1 magnitude gate"); ax2.legend(fontsize=8)
    fig.tight_layout(); out = FIG_DIR / "revalidation_recovery.png"
    fig.savefig(out, dpi=130); plt.close(fig); return out


def render_tail():
    null = np.genfromtxt(LOG_DIR / "revalidation_null.log", delimiter=",", names=True,
                         comments="#", encoding="utf-8")
    t = np.asarray(null["T"], float)
    geom = build_geometry()
    cov = analytic_dipole_cov(geom)
    lam = np.linalg.eigvalsh(cov)
    rng = np.random.default_rng(1)
    ref = np.linalg.norm(rng.multivariate_normal(np.zeros(3), cov, size=300000), axis=1)
    t5gc = t5_genchi(lam)

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(11, 4.3))
    ax.hist(t, bins=60, density=True, alpha=0.4, color="steelblue", label="null mocks")
    ax.hist(ref, bins=200, density=True, histtype="step", color="red",
            label="generalized-chi (geom)")
    ax.axvline(t5gc, color="k", ls=":", label=f"5sigma T5={t5gc:.2e}")
    ax.axvline(SECREST_EXCESS, color="purple", ls="--", label=f"Secrest excess {SECREST_EXCESS:.2e}")
    ax.set_xlim(0, max(t5gc * 1.05, t.max() * 1.1))
    ax.set_xlabel("excess T=|D_fit-D_kin|"); ax.set_ylabel("density")
    ax.set_title("A2 corrected null tail"); ax.legend(fontsize=8)

    # POT threshold stability
    pcts = [90, 92.5, 95, 97, 98, 99]
    ksp, t5p = [], []
    for p in pcts:
        pot = fit_pot(t, pctile=p)
        ksp.append(stats.kstest(pot["exc"], "genpareto", args=(pot["c"], 0.0, pot["scale"])).pvalue)
        t5p.append(t5_pot(pot))
    axb = ax2.twinx()
    ax2.plot(pcts, ksp, "o-", color="darkorange", label="POT KS p")
    ax2.axhline(0.05, color="r", ls="--", lw=0.8)
    axb.plot(pcts, np.array(t5p), "s--", color="teal", label="T5 POT")
    axb.axhline(t5gc, color="k", ls=":", label="T5 gen-chi")
    ax2.set_xlabel("POT threshold percentile"); ax2.set_ylabel("KS p (POT)")
    axb.set_ylabel("T5")
    ax2.set_title("A2 POT threshold stability")
    ax2.legend(fontsize=8, loc="upper left"); axb.legend(fontsize=8, loc="lower right")
    fig.tight_layout(); out = FIG_DIR / "revalidation_tail.png"
    fig.savefig(out, dpi=130); plt.close(fig); return out


def main():
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    print("wrote", render_recovery())
    print("wrote", render_tail())


if __name__ == "__main__":
    main()
