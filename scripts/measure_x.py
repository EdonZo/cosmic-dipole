#!/usr/bin/env python
"""Session 5 TASK 1: measure x and alpha per survey, compute D_kin. BLIND-SAFE (non-directional).

x = Ellis-Baldwin count slope at the flux/mag limit (Poisson-weighted fit, window systematic).
alpha = WISE IR spectral-index DISTRIBUTION (not a point). D_kin = [2 + x(1+alpha)]*beta with
uncertainty propagated by Monte-Carlo over (x +/- sigma_x) and the alpha distribution.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.constants import BETA, FIDUCIAL_X  # noqa: E402
from cosmic_dipole.numbercounts import alpha_from_w1w2, measure_x  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
FREEZE_GUARD = 0.05            # CatWISE x must stay within +/-0.05 of the frozen fiducial (1.7)
ALPHA_CLIP = (-1.0, 4.0)       # physical quasar IR spectral-index range (drop bad-photometry outliers)
N_MC = 200_000


def d_kin_mc(x_c, x_sig, alpha_samples, seed):
    rng = np.random.default_rng(seed)
    xv = rng.normal(x_c, x_sig, N_MC)
    av = rng.choice(alpha_samples, N_MC, replace=True)
    dk = (2.0 + xv * (1.0 + av)) * BETA
    return float(np.median(dk)), float(np.std(dk)), float(np.percentile(dk, 16)), float(np.percentile(dk, 84))


def summarize_alpha(a):
    a = a[np.isfinite(a)]
    a = a[(a >= ALPHA_CLIP[0]) & (a <= ALPHA_CLIP[1])]
    return a, {"median": float(np.median(a)), "mean": float(np.mean(a)), "std": float(np.std(a)),
               "p16": float(np.percentile(a, 16)), "p84": float(np.percentile(a, 84)), "n": int(len(a))}


def main():
    out = {}

    # ---- CatWISE ----
    with fits.open(ROOT / "data/catwise2020_agn/catwise_agns_masked_final_w1lt16p5_alpha.fits") as h:
        d = h[1].data
        w1 = np.asarray(d["w1"], float)
        alpha_cw = -np.asarray(d["alpha_W1"], float)   # E-B convention = -alpha_W1
    cs = measure_x(w1, mag_lim=16.4)
    a_cw, a_cw_s = summarize_alpha(alpha_cw)
    dk = d_kin_mc(cs.x_central, cs.x_total, a_cw, seed=51)
    drift = cs.x_central - FIDUCIAL_X
    out["catwise"] = {
        "x_central": cs.x_central, "x_stat": cs.x_stat, "x_syst": cs.x_syst, "x_total": cs.x_total,
        "central_window": cs.central_window, "turnover_mag": cs.turnover_mag,
        "per_window": [[round(p[0], 2), p[1], round(p[2], 4), round(p[3], 4)] for p in cs.per_window],
        "alpha": a_cw_s, "D_kin": dk[0], "D_kin_std": dk[1], "D_kin_16_84": [dk[2], dk[3]],
        "x_drift_from_fiducial": drift, "within_freeze_guard": bool(abs(drift) <= FREEZE_GUARD),
    }

    # ---- Quaia ----
    with fits.open(ROOT / "data/quaia/quaia_G20.0.fits") as h:
        d = h[1].data
        g = np.asarray(d["phot_g_mean_mag"], float)
        qw1 = np.asarray(d["mag_w1_vg"], float); qw2 = np.asarray(d["mag_w2_vg"], float)
    qs = measure_x(g, mag_lim=20.0)
    alpha_q = alpha_from_w1w2(qw1 - qw2)
    a_q, a_q_s = summarize_alpha(alpha_q)
    dkq = d_kin_mc(qs.x_central, qs.x_total, a_q, seed=52)
    out["quaia"] = {
        "x_central": qs.x_central, "x_stat": qs.x_stat, "x_syst": qs.x_syst, "x_total": qs.x_total,
        "central_window": qs.central_window, "turnover_mag": qs.turnover_mag,
        "per_window": [[round(p[0], 2), p[1], round(p[2], 4), round(p[3], 4)] for p in qs.per_window],
        "alpha": a_q_s, "D_kin": dkq[0], "D_kin_std": dkq[1], "D_kin_16_84": [dkq[2], dkq[3]],
        "note_alpha_band": "WISE IR alpha; Quaia selection is optical-G -> band caveat (see Brain caveat 97e75db8)",
    }

    (ROOT / "state/x_alpha_dkin.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
