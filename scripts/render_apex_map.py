#!/usr/bin/env python
"""Render the apex map (paper Fig. 2): IR raw + IR leakage-corrected + NVSS apexes
with their error circles, against the CMB and Secrest-2021 apexes, in Galactic coords.

Reproducible PUBLISH-mode figure: reads ONLY recorded artifacts; NO new analysis.

Sources (state/joint_unblind_results.json unless noted):
  * CMB apex (264.021, 48.253): frozen constant cosmic_dipole/constants.py.
  * Secrest-2021 apex (238.2, 28.8): frozen INJECTION_DIRECTIONS_LB / literature.
  * IR raw apex (243.26, 26.68), err 8.96 deg (total); leakage-corrected apex
    (237.01, 31.21); NVSS apex (227.73, 32.81), err 20.55 deg.
  * sep(IR-corrected, NVSS) full = 8.03 deg; tolerance Dtheta = 15 deg.
  * Leakage direction (where the IR ell>=2->ell=1 leakage points): (284.5, -14.9).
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
CMB_APEX = (264.021, 48.253)
SECREST_APEX = (238.2, 28.8)


def _wrap(l_deg):
    """Galactic longitude -> mollweide x in radians, increasing to the LEFT (astro convention)."""
    l = (np.asarray(l_deg) + 180.0) % 360.0 - 180.0
    return -np.deg2rad(l)


def _unit(l_deg, b_deg):
    l, b = np.deg2rad(l_deg), np.deg2rad(b_deg)
    return np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])


def _small_circle(l0, b0, radius_deg, n=200):
    """Points on a small circle of angular radius radius_deg around (l0,b0)."""
    c = _unit(l0, b0)
    # build orthonormal basis (c, e1, e2)
    tmp = np.array([0.0, 0.0, 1.0]) if abs(c[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(c, tmp); e1 /= np.linalg.norm(e1)
    e2 = np.cross(c, e1)
    r = np.deg2rad(radius_deg)
    t = np.linspace(0, 2 * np.pi, n)
    pts = (np.cos(r) * c[:, None]
           + np.sin(r) * (np.cos(t) * e1[:, None] + np.sin(t) * e2[:, None]))
    x, y, z = pts
    b = np.arcsin(np.clip(z, -1, 1))
    l = np.rad2deg(np.arctan2(y, x))
    return _wrap(l), b


def main():
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    j = json.loads((STATE / "joint_unblind_results.json").read_text())
    ir_raw = tuple(j["ir_apex_raw"])
    ir_corr = tuple(j["ir_apex_leakage_corrected"])
    ir_err = j["ir_apex_err_total_deg"]
    nvss = tuple(j["radio"]["lb"])
    nvss_err = j["radio_apex_err_deg"]
    leak_dir = tuple(j["leakage_dir"])
    sep = j["sep_full_corrected_vs_radio_deg"]

    fig = plt.figure(figsize=(9.5, 5.4))
    ax = fig.add_subplot(111, projection="mollweide")
    ax.grid(alpha=0.25)

    def mark(lb, **kw):
        ax.plot([_wrap(lb[0])], [np.deg2rad(lb[1])], **kw)

    # reference apexes
    mark(CMB_APEX, marker="*", ms=18, color="goldenrod", ls="none",
         label="CMB apex (264.0, 48.3)", zorder=5)
    mark(SECREST_APEX, marker="P", ms=11, color="dimgray", ls="none",
         label="Secrest-2021 apex (238.2, 28.8)", zorder=5)

    # measured apexes
    mark(ir_raw, marker="o", ms=9, color="firebrick", ls="none",
         label=f"IR raw ({ir_raw[0]:.1f}, {ir_raw[1]:.1f})", zorder=6)
    mark(ir_corr, marker="o", ms=10, color="navy", ls="none",
         label=f"IR leakage-corrected ({ir_corr[0]:.1f}, {ir_corr[1]:.1f})", zorder=6)
    mark(nvss, marker="s", ms=10, color="seagreen", ls="none",
         label=f"NVSS radio ({nvss[0]:.1f}, {nvss[1]:.1f})", zorder=6)
    mark(leak_dir, marker="x", ms=9, color="purple", ls="none", mew=2,
         label=f"IR leakage axis ({leak_dir[0]:.1f}, {leak_dir[1]:.1f})", zorder=6)

    # error circles
    cx, cy = _small_circle(*ir_corr, ir_err)
    ax.plot(cx, cy, color="navy", lw=1.0, alpha=0.7, ls="-")
    cx, cy = _small_circle(*nvss, nvss_err)
    ax.plot(cx, cy, color="seagreen", lw=1.0, alpha=0.7, ls="-")

    # connect IR-corrected and NVSS (the cross-wavelength separation)
    ax.annotate("", xy=(_wrap(nvss[0]), np.deg2rad(nvss[1])),
                xytext=(_wrap(ir_corr[0]), np.deg2rad(ir_corr[1])),
                arrowprops=dict(arrowstyle="<->", color="black", lw=1.0))
    ax.set_title(f"Dipole apexes (Galactic): IR-corrected vs NVSS separation = {sep:.1f} deg "
                 f"(tolerance 15 deg)\nerror circles = IR {ir_err:.1f} deg, NVSS {nvss_err:.1f} deg "
                 f"(68%); radio underpowered", fontsize=10)
    ax.legend(fontsize=7.6, loc="lower center", bbox_to_anchor=(0.5, -0.32), ncol=3)
    fig.tight_layout()
    out = FIG_DIR / "fig_apex_map.png"
    fig.savefig(out, dpi=140, bbox_inches="tight")
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
