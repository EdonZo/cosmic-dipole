#!/usr/bin/env python
"""Session-3 re-validation RUN (kill-and-recover half) for amendments A1 + A2.

Additive to Session 2: identical estimator/geometry/mocks, but the grid log additionally
records the RAW recovered dipole vector (vx, vy, vz) needed by the A1 vector gate. Writes:
  * state/logs/revalidation_grid.log : D7 grid (amp x dir x R), raw vector + debiased amp.
  * state/logs/revalidation_null.log : >=N_MOCKS_FLOOR isotropic+kinematic nulls (T).

Append-only + fsync per line (kill-durable); 24h watchdog wall-cap.

Usage: python scripts/revalidate_run.py [--realizations R] [--nulls N] [--seed S] [--b-cut DEG]
"""

from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.constants import (  # noqa: E402
    D_KIN_FIDUCIAL,
    GAL_B_CUT_DEG,
    INJECTION_AMP_FACTORS,
    INJECTION_DIRECTIONS_LB,
    N_MOCKS_FLOOR,
    WATCHDOG_WALL_SEC,
)
from cosmic_dipole.estimator import fit_dipole  # noqa: E402
from cosmic_dipole.nulls import d_kin_vector, excess_T, mock_counts  # noqa: E402
from cosmic_dipole.sky import build_geometry, lb_to_unitvec  # noqa: E402

LOG_DIR = Path(__file__).resolve().parent.parent / "state" / "logs"
GRID_LOG = LOG_DIR / "revalidation_grid.log"
NULL_LOG = LOG_DIR / "revalidation_null.log"


class FsyncWriter:
    def __init__(self, path: Path, header: str):
        new = not path.exists() or path.stat().st_size == 0
        self.fh = open(path, "a", buffering=1)
        if new:
            self.write(header)

    def write(self, line: str) -> None:
        self.fh.write(line + "\n")
        self.fh.flush()
        os.fsync(self.fh.fileno())

    def close(self) -> None:
        self.fh.close()


def _watchdog(t0: float) -> None:
    if time.monotonic() - t0 > WATCHDOG_WALL_SEC:
        raise SystemExit(f"watchdog: exceeded {WATCHDOG_WALL_SEC}s wall-cap; state on disk")


def run_grid(geom, realizations: int, seed: int, t0: float) -> None:
    w = FsyncWriter(
        GRID_LOG,
        "# seed,amp_factor,dir_idx,l_inj,b_inj,D_true,amp_deb,vx,vy,vz,l_rec,b_rec,T",
    )
    dkv = d_kin_vector()
    for dir_idx, (l_inj, b_inj) in enumerate(INJECTION_DIRECTIONS_LB):
        u = lb_to_unitvec(l_inj, b_inj)
        for amp_factor in INJECTION_AMP_FACTORS:
            d_true = amp_factor * D_KIN_FIDUCIAL
            dvec = d_true * u
            for r in range(realizations):
                _watchdog(t0)
                mseed = (seed * 1_000_003 + dir_idx * 9_973 + int(amp_factor * 2) * 97 + r)
                rng = np.random.default_rng(mseed)
                fit = fit_dipole(mock_counts(geom, dvec, rng), geom)
                t = excess_T(fit.vec, dkv)
                w.write(
                    f"{mseed},{amp_factor:.3f},{dir_idx},{l_inj:.4f},{b_inj:.4f},"
                    f"{d_true:.8e},{fit.amp:.8e},{fit.vec[0]:.8e},{fit.vec[1]:.8e},"
                    f"{fit.vec[2]:.8e},{fit.l_deg:.4f},{fit.b_deg:.4f},{t:.8e}"
                )
    w.close()


def run_null(geom, n_mocks: int, seed: int, t0: float) -> None:
    w = FsyncWriter(NULL_LOG, "# seed,amp_rec,l_rec,b_rec,T")
    dkv = d_kin_vector()
    rng = np.random.default_rng(seed)
    for i in range(n_mocks):
        _watchdog(t0)
        fit = fit_dipole(mock_counts(geom, dkv, rng), geom)
        w.write(f"{seed}_{i},{fit.amp:.8e},{fit.l_deg:.4f},{fit.b_deg:.4f},"
                f"{excess_T(fit.vec, dkv):.8e}")
    w.close()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--realizations", type=int, default=300)
    ap.add_argument("--nulls", type=int, default=N_MOCKS_FLOOR)
    ap.add_argument("--seed", type=int, default=20260608)
    ap.add_argument("--b-cut", type=float, default=GAL_B_CUT_DEG)
    ap.add_argument("--skip-grid", action="store_true")
    ap.add_argument("--skip-null", action="store_true")
    args = ap.parse_args()

    LOG_DIR.mkdir(parents=True, exist_ok=True)
    geom = build_geometry(b_cut_deg=args.b_cut)
    t0 = time.monotonic()
    print(f"geometry: nside={geom.nside} f_sky={geom.f_sky:.3f} n_unmasked={geom.n_unmasked}")
    if not args.skip_grid:
        run_grid(geom, args.realizations, args.seed, t0)
        print(f"grid done -> {GRID_LOG}")
    if not args.skip_null:
        run_null(geom, args.nulls, args.seed, t0)
        print(f"null done ({args.nulls}) -> {NULL_LOG}")


if __name__ == "__main__":
    main()
