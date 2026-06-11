#!/usr/bin/env python
"""D2 STEP 3 GATE (b): three-frame fitness (FROZEN A11 decision 8; D5/A4 P2 gate).

Frames: ECLIPTIC (sin ecl-lat) + EQUATORIAL/CAP (sin dec; the NGC/SGC two-cap + imaging-depth
frame) + GALACTIC (sin b). In each frame, remove the best-fit monopole+dipole from the
selection-corrected DESI overdensity and regress the residual on P2(sin lat); compare |slope| to
3 * sigma_null calibrated on the clustering-aware null (synfast(C_ell)+Poisson on the real
footprint). Exceed 3 sigma in ANY frame -> UNCLASSIFIED-by-unfitness -> DESI-DISQUALIFIED, arc
closes at the locked PRELIM.

BLIND-SAFE: the best-fit dipole is removed and DISCARDED (gate-internal); the reported slopes are
ell=2 (non-directional). NO DESI dipole is reported. Writes state/desi_gate_fitness.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.fitness import FITNESS_NSIGMA  # noqa: E402  (frozen 3.0)
from cosmic_dipole.surveys import CMB_APEX_VEC, d_kin_scalar  # noqa: E402
from cosmic_dipole import desi  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
N_NULL = 3000
SEED = 220301
SYNFAST_LMAX = 191


def _p2(s):
    return 0.5 * (3.0 * np.asarray(s) ** 2 - 1.0)


def _resid_slope_p2(delta, pix_vecs, p2):
    X = np.column_stack([np.ones(len(delta)), pix_vecs])
    theta, *_ = np.linalg.lstsq(X, delta, rcond=None)   # best-fit monopole+dipole (DISCARDED)
    resid = delta - X @ theta
    return float(np.polyfit(p2, resid, 1)[0])


def main():
    dg = desi.build_desi_geometry()
    geom = dg.geom
    pv = geom.pix_vecs
    ipix = np.nonzero(dg.keep)[0]
    l, b = hp.pix2ang(geom.nside, ipix, lonlat=True)
    sc = SkyCoord(l, b, frame="galactic", unit="deg")
    sin_ecl = np.sin(np.radians(sc.barycentricmeanecliptic.lat.deg))
    sin_dec = np.sin(np.radians(sc.icrs.dec.deg))
    sin_gal = np.sin(np.radians(b))
    frames = {"ecliptic": _p2(sin_ecl), "equatorial_cap": _p2(sin_dec), "galactic": _p2(sin_gal)}

    nbar = dg.counts_w.sum() / dg.completeness.sum()
    delta = dg.counts_w / (nbar * dg.completeness) - 1.0
    delta[~np.isfinite(delta)] = 0.0
    obs = {f: _resid_slope_p2(delta, pv, p2) for f, p2 in frames.items()}

    # clustering-aware null: synfast(C_ell)+Poisson on the real footprint, central D_kin injected
    xa = json.loads((ROOT / "state" / "desi_xalpha_dkin.json").read_text())
    dk_vec = xa["D_kin_central"]["D_kin"] * CMB_APEX_VEC
    cl = desi.fiducial_desi_clustering_cl(SYNFAST_LMAX)
    base = nbar * dg.completeness
    rng = np.random.default_rng(SEED)
    null = {f: np.empty(N_NULL) for f in frames}
    for i in range(N_NULL):
        np.random.seed(int(rng.integers(0, 2**31 - 1)))
        dgr = hp.synfast(cl, geom.nside, lmax=SYNFAST_LMAX)[dg.keep]
        mean = base * (1.0 + dgr) * (1.0 + pv @ dk_vec)
        c = rng.poisson(np.clip(mean, 0.0, None)).astype(float)
        dm = c / (nbar * dg.completeness) - 1.0
        dm[~np.isfinite(dm)] = 0.0
        for f, p2 in frames.items():
            null[f][i] = _resid_slope_p2(dm, pv, p2)

    res = {}
    all_pass = True
    for f in frames:
        sig = float(np.std(null[f]))
        z = abs(obs[f]) / sig
        passed = bool(z <= FITNESS_NSIGMA)
        all_pass &= passed
        res[f] = {"slope": obs[f], "sigma_null": sig, "z": z, "pass": passed}

    out = {"gate": "b-three_frame_fitness", "blind": True, "n_null": N_NULL,
           "nsigma_threshold": FITNESS_NSIGMA, "frames": res,
           "verdict": "PASS" if all_pass else "UNCLASSIFIED-by-unfitness -> DESI-DISQUALIFIED",
           "all_pass": all_pass,
           "note": "best-fit dipole removed+discarded (gate-internal); P2 slopes are ell=2 (non-directional)"}
    (ROOT / "state" / "desi_gate_fitness.json").write_text(json.dumps(out, indent=2))
    print(f"[GATE b fitness] threshold {FITNESS_NSIGMA}sigma, clustering-aware null (n={N_NULL})")
    for f, r in res.items():
        print(f"  {f:16s} z={r['z']:.2f}  (slope {r['slope']:+.2e}, sigma_null {r['sigma_null']:.2e})  {'PASS' if r['pass'] else 'FAIL'}")
    print(f"  VERDICT: {out['verdict']}")


if __name__ == "__main__":
    main()
