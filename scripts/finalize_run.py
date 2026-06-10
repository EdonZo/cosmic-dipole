#!/usr/bin/env python
"""FINALIZATION run-half (kill-and-recover): escalated direct-MC nulls for the IR excess.

Completes the never-invoked escalation machinery (nulls.escalation_n_mocks) at the one real
measurement. The terminal joint_unblind.py floored the IR significance at norm.isf(1e-5)=4.26
because the excess beat all 1e4 nulls (frac_ge=0). The frozen D4 escalation clause says: when
the statistic nears the 5-sigma bar, run >=1e6 DIRECT mocks instead of extrapolating. This is
that run.

Additive: imports the FROZEN build_ir() from joint_unblind.py (geometry/templates/counts
byte-identical to the terminal measurement); the estimator core + joint_unblind.py are
untouched. The null model is identical to joint_unblind._mock (clustering-aware synfast +
kinematic dipole + real mask/selection), but each null is fit via the fixed linear projector
(finalize.fixed_projector) so a fit is one matmul -- making 1e6 tractable. Each mock is seeded
deterministically from (master_seed, index) so the run is reproducible AND resume-safe.

Kill-durable: residual 3-vectors are checkpointed to chunk .npy files every CHUNK mocks with
fsync; finalize_recover.py concatenates them. A 24h watchdog raises SystemExit with state on
disk.

Usage: python scripts/finalize_run.py [--nulls N] [--seed S] [--chunk C]
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import healpy as hp
import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.constants import N_MOCKS_FLOOR, WATCHDOG_WALL_SEC  # noqa: E402
from cosmic_dipole.finalize import fixed_projector, templated_dipole_cov  # noqa: E402
from cosmic_dipole.nulls import escalation_n_mocks  # noqa: E402
from cosmic_dipole.sky import lb_to_unitvec  # noqa: E402
from cosmic_dipole.tail import genchi_sf  # noqa: E402
from cosmic_dipole.templates import fit_dipole_templated  # noqa: E402

# Reuse the FROZEN terminal IR build (no mutation).
from joint_unblind import LMAX, build_ir  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
LOG_DIR = ROOT / "state" / "logs" / "finalize_ir_nulls"
MASTER_SEED = 900001  # next in the 700001(radio)/800001(IR) terminal sequence


def _parametric_sigma(T_obs: float, lam: np.ndarray) -> float:
    p = max(genchi_sf(T_obs**2, lam), 1e-300)
    return float(stats.norm.isf(p))


def _one_null(idx, seed, nside, cl, nbar_c, pdk, keep, P, dkin):
    """One clustering-aware templated null residual vector, deterministically seeded."""
    mr = np.random.default_rng([seed, idx])
    np.random.seed(int(mr.integers(0, 2**31 - 1)))      # healpy synfast uses the global RNG
    dg = hp.synfast(cl, nside, lmax=LMAX)
    c = mr.poisson(np.clip(nbar_c * (1.0 + dg[keep]) * pdk, 0, None))
    theta = P @ c
    return theta[1:4] / theta[0] - dkin


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--nulls", type=int, default=0, help="0 = let escalation_n_mocks decide")
    ap.add_argument("--seed", type=int, default=MASTER_SEED)
    ap.add_argument("--chunk", type=int, default=100_000)
    args = ap.parse_args()

    sn, counts, T, cl = build_ir()                     # frozen terminal IR build
    geom, comp = sn.geom, sn.completeness
    dkin = sn.dkin_central
    P = fixed_projector(geom, comp, T)                 # fixed linear projector

    # real IR dipole (deterministic) + leakage vector
    R = fit_dipole_templated(counts, geom.pix_vecs, comp, T)
    vec = R["vec"]
    leak = json.load(open(ROOT / "state/s13_leakage.json"))
    Lvec = leak["leakage_L"] * lb_to_unitvec(*leak["leakage_dir_lb"])
    T_raw = float(np.linalg.norm(vec - dkin))
    T_carried = float(np.linalg.norm(vec - Lvec - dkin))  # M2: leakage carried into the statistic

    # analytic templated tail -> parametric sigma -> escalation decision (wire in the policy).
    # The escalation trigger keys on the LOWER edge of the band (the leakage-carried sigma),
    # mirroring classify_sigma's lower-edge verdict semantics: when the lower edge is near the
    # 5-sigma bar, the >=1e4 floor cannot resolve the tail and we escalate to direct mocks.
    lam = np.linalg.eigvalsh(templated_dipole_cov(geom, comp, T, dkin, sn.nbar))
    lam = np.clip(lam, 1e-30, None)
    sig_param_raw = _parametric_sigma(T_raw, lam)
    sig_param_carried = _parametric_sigma(T_carried, lam)  # lower edge (M2: leakage carried)
    n_mocks = args.nulls or escalation_n_mocks(sig_param_carried)

    obs = {"master_seed": args.seed, "T_obs_raw": T_raw, "T_obs_carried": T_carried,
           "vec": list(vec), "dkin_vec": list(dkin), "leakage_vec": list(Lvec),
           "analytic_lam": list(lam), "sigma_parametric_raw_analytic": sig_param_raw,
           "sigma_parametric_carried_analytic": sig_param_carried,
           "n_mocks_planned": int(n_mocks), "nbar": sn.nbar,
           "n_unmasked": int(geom.n_unmasked), "clip_floor_sigma": float(stats.norm.isf(1e-5))}
    (ROOT / "state/finalize_obs.json").write_text(json.dumps(obs, indent=2, default=float))
    print(f"IR T_obs raw={T_raw:.6e} carried={T_carried:.6e}; analytic-tail parametric "
          f"sigma raw={sig_param_raw:.3f} carried(lower-edge)={sig_param_carried:.3f}")
    print(f"escalation_n_mocks({sig_param_carried:.3f}) -> {n_mocks:,} mocks "
          f"(floor {N_MOCKS_FLOOR:,}); clip floor was {obs['clip_floor_sigma']:.3f}")

    LOG_DIR.mkdir(parents=True, exist_ok=True)
    done = sorted(int(p.stem.split("-")[1]) for p in LOG_DIR.glob("chunk_*.npy"))
    n_done = max(done) if done else 0
    if n_done:
        print(f"resume: {n_done:,} mocks already on disk")

    t0 = time.monotonic()
    nside = geom.nside
    nbar_c = sn.nbar * comp
    pdk = 1.0 + geom.pix_vecs @ dkin
    keep = geom.keep
    buf = np.empty((args.chunk, 3))
    bi = 0
    i = n_done
    while i < n_mocks:
        if time.monotonic() - t0 > WATCHDOG_WALL_SEC:
            raise SystemExit(f"watchdog: exceeded {WATCHDOG_WALL_SEC}s; {i} mocks on disk")
        buf[bi] = _one_null(i, args.seed, nside, cl, nbar_c, pdk, keep, P, dkin)
        bi += 1
        i += 1
        if bi == args.chunk or i == n_mocks:
            start = i - bi
            path = LOG_DIR / f"chunk_{start}-{i}.npy"
            np.save(path, buf[:bi])
            with open(path, "rb") as fh:
                os.fsync(fh.fileno())
            bi = 0
            rate = (i - n_done) / max(time.monotonic() - t0, 1e-9)
            print(f"  checkpoint {i:,}/{n_mocks:,} ({rate:.0f} mocks/s)", flush=True)
    print(f"DONE: {n_mocks:,} IR nulls -> {LOG_DIR}")


if __name__ == "__main__":
    main()
