#!/usr/bin/env python
"""D2 STEP 3 GATE (c): injection-recovery WITH corrections (FROZEN A1-amended D7, decision 8).

Inject the frozen amplitude grid {0,.5,1,1.5,2,2.5,3} x D_kin(DESI) toward the frozen directions
{CMB apex, Secrest apex, NGP, off-axis} into clustering-aware DESI mocks (synfast(C_ell)+Poisson
on the real completeness-weighted footprint), recover with the CORRECTED estimator (A6/A7
dipole-protected deprojection of the orthogonalized DESI imaging-systematics templates), and
apply the frozen A1 acceptance gate: VECTOR |z|<=4 (all amps); magnitude bias <=5% and apex <=5deg
(amp >= D_kin). A diagnostic confirms the corrections add ~zero bias vs the plain estimator
(orthogonal templates cannot eat ell=1 -> signal-safe).

BLIND-SAFE: dipoles are fit on MOCKS only; no real DESI dipole. Writes state/desi_injrec.json.
Kill-and-recover: append-only progress log; fixed projector so a mock fit is one matvec.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import healpy as hp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.acceptance import evaluate_grid_point, d7_passes  # noqa: E402
from cosmic_dipole.constants import INJECTION_AMP_FACTORS, INJECTION_DIRECTIONS_LB, WATCHDOG_WALL_SEC  # noqa: E402
from cosmic_dipole.estimator import fit_dipole  # noqa: E402
from cosmic_dipole.finalize import fixed_projector, templated_dipole_cov  # noqa: E402
from cosmic_dipole.templates import orthogonalize_against_dipole  # noqa: E402
from cosmic_dipole.surveys import CMB_APEX_VEC  # noqa: E402
from cosmic_dipole.sky import lb_to_unitvec, unitvec_to_lb  # noqa: E402
from cosmic_dipole import desi  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
N_MOCK = int(sys.argv[1]) if len(sys.argv) > 1 else 300
SEED = 220401
SYNFAST_LMAX = 191
SYS_TEMPLATE_COLS = ["EBV", "PSFDEPTH_W1", "STARDENS", "PSFDEPTH_R", "GALDEPTH_G"]


def main():
    dg = desi.build_desi_geometry()
    geom = dg.geom
    pv = geom.pix_vecs
    comp = dg.completeness
    nbar = dg.n_eff / comp.sum()  # effective shot-noise level
    xa = json.loads((ROOT / "state" / "desi_xalpha_dkin.json").read_text())
    d_kin = xa["D_kin_central"]["D_kin"]

    # corrected-estimator templates: orthogonalized DESI imaging-systematics maps (ell>=2 only)
    T = np.column_stack([orthogonalize_against_dipole(
        desi.load_hpmap_template(c, dg.keep, comp), pv) for c in SYS_TEMPLATE_COLS])
    P = fixed_projector(geom, comp, T)             # (4+k, npix); theta = P @ counts
    cl = desi.fiducial_desi_clustering_cl(SYNFAST_LMAX)
    base = nbar * comp

    logp = ROOT / "state" / "logs" / "desi_injrec.log"
    logp.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    results = []
    rng = np.random.default_rng(SEED)
    with open(logp, "w") as log:
        for di, (l, b) in enumerate(INJECTION_DIRECTIONS_LB):
            u = lb_to_unitvec(l, b)
            for amp in INJECTION_AMP_FACTORS:
                if time.time() - t0 > WATCHDOG_WALL_SEC:
                    log.write("# WATCHDOG\n"); break
                dvec = amp * d_kin * u
                recs = np.empty((N_MOCK, 3)); amps = np.empty(N_MOCK); lbs = np.empty((N_MOCK, 2))
                for i in range(N_MOCK):
                    np.random.seed(int(rng.integers(0, 2**31 - 1)))
                    dgr = hp.synfast(cl, geom.nside, lmax=SYNFAST_LMAX)[dg.keep]
                    mean = base * (1.0 + dgr) * (1.0 + pv @ dvec)
                    counts = rng.poisson(np.clip(mean, 0.0, None)).astype(float)
                    theta = P @ counts
                    vec = theta[1:4] / theta[0]
                    recs[i] = vec
                    cov = templated_dipole_cov(geom, comp, T, dvec if amp > 0 else CMB_APEX_VEC * d_kin, nbar)
                    amps[i] = np.sqrt(max(0.0, vec @ vec - np.trace(cov)))
                    lbs[i] = unitvec_to_lb(vec)
                gp = evaluate_grid_point(dvec, recs, amps, lbs, amp, di)
                results.append(gp)
                log.write(f"dir{di} amp{amp}: maxz={gp.max_abs_z:.2f} bias={gp.frac_bias} apex={gp.apex_err_deg}\n")
                log.flush()

    # signal-safety diagnostic: templated vs plain at amp=2 D_kin toward CMB (corrections add ~0 bias)
    u = CMB_APEX_VEC; dvec = 2.0 * d_kin * u
    dt = []; dp = []
    rng2 = np.random.default_rng(SEED + 7)
    for i in range(300):
        np.random.seed(int(rng2.integers(0, 2**31 - 1)))
        dgr = hp.synfast(cl, geom.nside, lmax=SYNFAST_LMAX)[dg.keep]
        counts = rng2.poisson(np.clip(base * (1.0 + dgr) * (1.0 + pv @ dvec), 0.0, None)).astype(float)
        th = P @ counts; dt.append(th[1:4] / th[0])
        dp.append(fit_dipole(counts, geom).vec)
    dt = np.array(dt); dp = np.array(dp)
    diag = {"templated_mean_bias": list((dt.mean(0) - dvec)), "plain_mean_bias": list((dp.mean(0) - dvec)),
            "templated_minus_plain_meanabs": float(np.mean(np.abs(dt.mean(0) - dp.mean(0))))}

    out = {"gate": "c-injection_recovery_with_corrections", "blind": True,
           "n_mock_per_point": N_MOCK, "d_kin_desi": d_kin,
           "sys_templates": SYS_TEMPLATE_COLS,
           "vector_gate_nsigma": 4.0, "recovery_bias_max": 0.05, "apex_err_max_deg": 5.0,
           "grid": [dict(dir_idx=r.dir_idx, amp_factor=r.amp_factor, max_abs_z=r.max_abs_z,
                         vector_pass=r.vector_pass, frac_bias=(None if not np.isfinite(r.frac_bias) else r.frac_bias),
                         apex_err_deg=(None if not np.isfinite(r.apex_err_deg) else r.apex_err_deg),
                         magnitude_applies=r.magnitude_applies, magnitude_pass=r.magnitude_pass,
                         apex_pass=r.apex_pass) for r in results],
           "signal_safety_diagnostic": diag,
           "worst_vector_z": float(max(r.max_abs_z for r in results)),
           "worst_bias_at_amp_ge_dkin": float(max((abs(r.frac_bias) for r in results
                                                   if r.magnitude_applies and np.isfinite(r.frac_bias)), default=float("nan"))),
           "worst_apex_at_amp_ge_dkin": float(max((r.apex_err_deg for r in results
                                                  if r.magnitude_applies and np.isfinite(r.apex_err_deg)), default=float("nan"))),
           "D7_PASS": bool(d7_passes(results))}
    (ROOT / "state" / "desi_injrec.json").write_text(json.dumps(out, indent=2))
    print(f"[GATE c injrec] n={N_MOCK}/pt, {len(results)} grid points, {time.time()-t0:.0f}s")
    print(f"  worst vector |z| = {out['worst_vector_z']:.2f} (gate 4.0)")
    print(f"  worst |bias| (amp>=D_kin) = {out['worst_bias_at_amp_ge_dkin']:.3f} (gate 0.05)")
    print(f"  worst apex (amp>=D_kin) = {out['worst_apex_at_amp_ge_dkin']:.2f} deg (gate 5.0)")
    print(f"  signal-safety: |templated - plain| mean = {diag['templated_minus_plain_meanabs']:.2e} (orthogonal templates add ~0 bias)")
    print(f"  D7 PASS = {out['D7_PASS']}")


if __name__ == "__main__":
    main()
