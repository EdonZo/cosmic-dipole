#!/usr/bin/env python
"""Injection-recovery + null RUN script (kill-and-recover half).

Writes an append-only, fsync'd log of per-mock recovered dipoles so a kill at any point
leaves the partial result on disk; ``injection_recover.py`` computes statistics from the log.

Two products, both with the real (test) mask geometry:
  * GRID  -> state/logs/injection_grid.log : the frozen D7 amplitude x direction grid,
             R realizations each, for the bias / apex-error recovery test.
  * NULL  -> state/logs/null_T.log          : >=N_MOCKS_FLOOR isotropic+kinematic mocks
             for the excess-statistic tail.

A 24h watchdog wall-cap raises SystemExit with all state already on disk.

Usage:
    python scripts/injection_run.py [--realizations R] [--nulls N] [--seed S]
                                    [--b-cut DEG] [--skip-grid] [--skip-null]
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
GRID_LOG = LOG_DIR / "injection_grid.log"
NULL_LOG = LOG_DIR / "null_T.log"


class FsyncWriter:
    """Append-only writer that flushes + fsyncs each line (kill-durable)."""

    def __init__(self, path: Path, header: str):
        self.path = path
        new = not path.exists() or path.stat().st_size == 0
        self.fh = open(path, "a", buffering=1)
        if new:
            self._write(header)

    def _write(self, line: str) -> None:
        self.fh.write(line + "\n")
        self.fh.flush()
        os.fsync(self.fh.fileno())

    write = _write

    def close(self) -> None:
        self.fh.close()


def _watchdog(t0: float) -> None:
    if time.monotonic() - t0 > WATCHDOG_WALL_SEC:
        raise SystemExit(f"watchdog: exceeded {WATCHDOG_WALL_SEC}s wall-cap; state on disk")


def run_grid(geom, realizations: int, seed: int, t0: float) -> None:
    w = FsyncWriter(
        GRID_LOG,
        "# seed,amp_factor,dir_idx,l_inj,b_inj,D_true,amp_rec,l_rec,b_rec,T",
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
                counts = mock_counts(geom, dvec, rng)
                fit = fit_dipole(counts, geom)
                t = excess_T(fit.vec, dkv)
                w.write(
                    f"{mseed},{amp_factor:.3f},{dir_idx},{l_inj:.4f},{b_inj:.4f},"
                    f"{d_true:.8e},{fit.amp:.8e},{fit.l_deg:.4f},{fit.b_deg:.4f},{t:.8e}"
                )
    w.close()


def run_null(geom, n_mocks: int, seed: int, t0: float) -> None:
    w = FsyncWriter(NULL_LOG, "# seed,amp_rec,l_rec,b_rec,T")
    dkv = d_kin_vector()
    rng = np.random.default_rng(seed)
    for i in range(n_mocks):
        _watchdog(t0)
        counts = mock_counts(geom, dkv, rng)
        fit = fit_dipole(counts, geom)
        t = excess_T(fit.vec, dkv)
        w.write(
            f"{seed}_{i},{fit.amp:.8e},{fit.l_deg:.4f},{fit.b_deg:.4f},{t:.8e}"
        )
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
        print(f"null done ({args.nulls} mocks) -> {NULL_LOG}")


if __name__ == "__main__":
    main()
