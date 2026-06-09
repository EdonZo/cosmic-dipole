#!/usr/bin/env python
"""Session 6 TASK 3: build the real-mask / real-selection nulls (kill-and-recover RUN half).

Per survey, generates three >=1e4-mock null sets (fixed-D_kin, marginalized-over-x, and a
fresh independently-seeded set for the A2' threshold-stability confirmation), each logged
append-only + fsync. Reconstructs the Secrest CatWISE mask from the artifact table; uses the
published Quaia selection function as per-pixel completeness. NO dipole computed.
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import healpy as hp
import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.constants import N_MOCKS_FLOOR, WATCHDOG_WALL_SEC  # noqa: E402
from cosmic_dipole.surveys import (  # noqa: E402
    CATWISE_FITS,
    QUAIA_FITS,
    SurveyNull,
    d_kin_vec,
    load_quaia_completeness,
    make_geometry,
    reconstruct_catwise_mask,
    run_null_T,
)

ROOT = Path(__file__).resolve().parent.parent
LOG_DIR = ROOT / "state/logs"
X_MARG_SIGMA = 0.15   # marginalized-headline x spread (honest cross-method systematic; documented)
SEED_FIXED, SEED_MARG, SEED_FRESH = 60001, 60002, 60003


def fsync_writer(path):
    fh = open(path, "w", buffering=1)
    fh.write("# seed,T\n"); fh.flush(); os.fsync(fh.fileno())

    def w(line):
        fh.write(line + "\n"); fh.flush(); os.fsync(fh.fileno())
    return fh, w


def masked_count(fits_path, keep, nside):
    with fits.open(fits_path) as h:
        l = np.asarray(h[1].data["l"], float); b = np.asarray(h[1].data["b"], float)
        if "w1" in h[1].columns.names:                # CatWISE: apply W1<16.4 headline cut
            sel = np.asarray(h[1].data["w1"], float) < 16.4
            l, b = l[sel], b[sel]
    pix = hp.ang2pix(nside, l, b, lonlat=True)
    return int(np.count_nonzero(keep[pix]))


def build_survey(name, meta):
    a3 = json.load(open(ROOT / "state/x_alpha_dkin_a3.json"))[name]
    x_pin, amed = a3["x_central"], a3["alpha"]["median"]
    if name == "catwise":
        keep = reconstruct_catwise_mask()
        geom, comp = make_geometry(keep, None)
        n_src = masked_count(CATWISE_FITS, keep, geom.nside)
    else:
        sf, keep = load_quaia_completeness()
        geom, comp = make_geometry(keep, sf)
        n_src = masked_count(QUAIA_FITS, keep, geom.nside)
    dkv = d_kin_vec(x_pin, amed)
    sn = SurveyNull(name, geom, comp, n_src, dkv)
    apool = np.load(ROOT / f"state/alpha_pool_{name}.npy")
    meta[name] = {"x_pin": x_pin, "alpha_median": amed, "n_sources": n_src,
                  "f_sky": geom.f_sky, "n_unmasked": geom.n_unmasked,
                  "dkin_central": dkv.tolist(), "x_marg_sigma": X_MARG_SIGMA,
                  "completeness_mean": float(comp.mean())}
    return sn, apool


def main():
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()
    meta = {}
    for name in ["catwise", "quaia"]:
        sn, apool = build_survey(name, meta)
        print(f"{name}: f_sky={sn.geom.f_sky:.3f} n_unmasked={sn.geom.n_unmasked} "
              f"N_src={sn.n_sources} |D_kin|={np.linalg.norm(sn.dkin_central):.5f}")
        for tag, seed in [("fixed", SEED_FIXED), ("marg", SEED_MARG), ("fresh", SEED_FRESH)]:
            fh, w = fsync_writer(LOG_DIR / f"nulls_{name}_{tag}.log")
            run_null_T(sn, N_MOCKS_FLOOR, seed,
                       x_draw=((meta[name]["x_pin"], X_MARG_SIGMA) if tag == "marg" else None),
                       alpha_pool=(apool if tag == "marg" else None), writer=w)
            fh.close()
            if time.monotonic() - t0 > WATCHDOG_WALL_SEC:
                raise SystemExit("watchdog wall-cap; state on disk")
            print(f"  {tag} done -> nulls_{name}_{tag}.log")
    (ROOT / "state/survey_meta.json").write_text(json.dumps(meta, indent=2))
    print("meta ->", ROOT / "state/survey_meta.json")


if __name__ == "__main__":
    main()
