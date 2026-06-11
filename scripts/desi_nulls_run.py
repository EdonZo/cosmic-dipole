#!/usr/bin/env python
"""D2 STEP 2: DESI clustering-aware null generator (kill-and-recover; ADDITIVE).

Null model (frozen D4 + D3 clustering term, DESI geometry): isotropic sky + the central
kinematic dipole at D_kin(DESI) toward the CMB apex + a fiducial QSO clustering field
synfast(C_ell) + Poisson shot noise on the REAL completeness-weighted footprint. x is
marginalized per mock (x ~ Normal(x_mid, x_total_honest), alpha ~ measured pool) so the D_kin
uncertainty widens the null tail. fit_dipole is applied to MOCKS ONLY (no real DESI dipole).

Append-only fsync log per mock: "{seed}_{i},T,vx,vy,vz" -> state/logs/desi_nulls/.
Watchdog 24h hard wall (constants.WATCHDOG_WALL_SEC). Recover with desi_nulls_recover.py.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import healpy as hp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.constants import WATCHDOG_WALL_SEC  # noqa: E402
from cosmic_dipole.estimator import fit_dipole  # noqa: E402
from cosmic_dipole.surveys import SurveyNull, CMB_APEX_VEC, d_kin_scalar  # noqa: E402
from cosmic_dipole import desi  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
LOGDIR = ROOT / "state" / "logs" / "desi_nulls"
N_MOCKS = int(sys.argv[1]) if len(sys.argv) > 1 else 10_000
MASTER_SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 220001
SYNFAST_LMAX = 191


def main():
    LOGDIR.mkdir(parents=True, exist_ok=True)
    xa = json.loads((ROOT / "state" / "desi_xalpha_dkin.json").read_text())
    x_mid = xa["x_adopted_midpoint"]; x_unc = xa["x_total_honest_unc"]
    alpha_pool = np.load(ROOT / "state" / "alpha_pool_desi.npy")
    dkc = xa["D_kin_central"]["D_kin"]
    dk_vec = dkc * CMB_APEX_VEC

    dg = desi.build_desi_geometry()
    sn = SurveyNull("desi", dg.geom, dg.completeness, dg.n_sources, dk_vec)
    cl = desi.fiducial_desi_clustering_cl(SYNFAST_LMAX)

    base = sn.nbar * sn.completeness
    rng = np.random.default_rng(MASTER_SEED)
    logpath = LOGDIR / f"nulls_{MASTER_SEED}_{N_MOCKS}.csv"
    t0 = time.time()
    with open(logpath, "w") as fh:
        fh.write(f"# DESI clustering-aware nulls; master_seed={MASTER_SEED} n={N_MOCKS} "
                 f"D_kin={dkc:.6e} x={x_mid:.3f}+/-{x_unc:.3f} C1={desi.DESI_CLUST_C1:.1e}\n")
        fh.write("key,T,vx,vy,vz\n")
        for i in range(N_MOCKS):
            if time.time() - t0 > WATCHDOG_WALL_SEC:
                fh.write(f"# WATCHDOG hard wall at i={i}\n")
                break
            # x-marginalized kinematic dipole this mock
            x = rng.normal(x_mid, x_unc)
            a = rng.choice(alpha_pool)
            dvec = d_kin_scalar(x, a) * CMB_APEX_VEC
            # clustering field (synfast uses the global RNG; seed it from rng)
            np.random.seed(int(rng.integers(0, 2**31 - 1)))
            dgr = hp.synfast(cl, dg.geom.nside, lmax=SYNFAST_LMAX)[dg.geom.keep]
            mean = base * (1.0 + dgr) * (1.0 + dg.geom.pix_vecs @ dvec)
            counts = rng.poisson(np.clip(mean, 0.0, None))
            fit = fit_dipole(counts, dg.geom)
            r = fit.vec - dk_vec
            T = float(np.linalg.norm(r))
            fh.write(f"{MASTER_SEED}_{i},{T:.8e},{r[0]:.8e},{r[1]:.8e},{r[2]:.8e}\n")
            if i % 1000 == 0:
                fh.flush()
                import os
                os.fsync(fh.fileno())
    print(f"DONE {N_MOCKS} mocks in {time.time()-t0:.1f}s -> {logpath}")


if __name__ == "__main__":
    main()
