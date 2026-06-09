#!/usr/bin/env python
"""Session 6 / Amendment A3: re-measure x via the INTEGRAL-count slope (the pinned rule).

Blind-safe (non-directional). Saves the pinned x / alpha-distribution / D_kin per survey and
the alpha pools used for the marginalized null. NO dipole computed.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.constants import BETA, FIDUCIAL_X  # noqa: E402
from cosmic_dipole.numbercounts import alpha_from_w1w2, measure_x_integral  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
ALPHA_CLIP = (-1.0, 4.0)
N_MC = 200_000


def alpha_summary(a):
    a = a[np.isfinite(a)]
    a = a[(a >= ALPHA_CLIP[0]) & (a <= ALPHA_CLIP[1])]
    return a, {"median": float(np.median(a)), "mean": float(np.mean(a)), "std": float(np.std(a)),
               "p16": float(np.percentile(a, 16)), "p84": float(np.percentile(a, 84)), "n": int(a.size)}


def dkin_mc(x_c, x_sig, apool, seed):
    rng = np.random.default_rng(seed)
    xv = rng.normal(x_c, x_sig, N_MC)
    av = rng.choice(apool, N_MC)
    dk = (2.0 + xv * (1.0 + av)) * BETA
    return float(np.median(dk)), float(np.std(dk)), float(np.percentile(dk, 16)), float(np.percentile(dk, 84))


def main():
    out = {}
    # CatWISE
    with fits.open(ROOT / "data/catwise2020_agn/catwise_agns_masked_final_w1lt16p5_alpha.fits") as h:
        w1 = np.asarray(h[1].data["w1"], float)
        a_cw = -np.asarray(h[1].data["alpha_W1"], float)
    cs = measure_x_integral(w1, 16.4, pinned_width=1.0)
    apool_cw, a_cw_s = alpha_summary(a_cw)
    dk = dkin_mc(cs.x_central, cs.x_total, apool_cw, 61)
    out["catwise"] = {"x_central": cs.x_central, "x_stat": cs.x_stat, "x_syst": cs.x_syst,
                      "x_total": cs.x_total, "central_window": cs.central_window,
                      "per_window": [[round(p[0], 2), p[1], round(p[2], 4), round(p[3], 4)] for p in cs.per_window],
                      "alpha": a_cw_s, "D_kin": dk[0], "D_kin_std": dk[1], "D_kin_16_84": [dk[2], dk[3]],
                      "x_drift_from_fiducial_1p7": cs.x_central - FIDUCIAL_X}
    np.save(ROOT / "state/alpha_pool_catwise.npy", np.random.default_rng(1).choice(apool_cw, 100000))

    # Quaia
    with fits.open(ROOT / "data/quaia/quaia_G20.0.fits") as h:
        g = np.asarray(h[1].data["phot_g_mean_mag"], float)
        a_q = alpha_from_w1w2(np.asarray(h[1].data["mag_w1_vg"], float) - np.asarray(h[1].data["mag_w2_vg"], float))
    qs = measure_x_integral(g, 20.0, pinned_width=1.0)
    apool_q, a_q_s = alpha_summary(a_q)
    dkq = dkin_mc(qs.x_central, qs.x_total, apool_q, 62)
    out["quaia"] = {"x_central": qs.x_central, "x_stat": qs.x_stat, "x_syst": qs.x_syst,
                    "x_total": qs.x_total, "central_window": qs.central_window,
                    "per_window": [[round(p[0], 2), p[1], round(p[2], 4), round(p[3], 4)] for p in qs.per_window],
                    "alpha": a_q_s, "D_kin": dkq[0], "D_kin_std": dkq[1], "D_kin_16_84": [dkq[2], dkq[3]]}
    np.save(ROOT / "state/alpha_pool_quaia.npy", np.random.default_rng(2).choice(apool_q, 100000))

    (ROOT / "state/x_alpha_dkin_a3.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
