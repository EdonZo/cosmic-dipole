#!/usr/bin/env python
"""Reviewer re-run of the OFFICIAL gate (c) logic, writing ONLY to review/.

Imports and calls the exact frozen machinery used by scripts/desi_gate_injrec.py
(same constants, same estimator, same templates, same projector, same seed), to
confirm the committed state/desi_injrec.json D7_PASS=false is reproducible. Does
NOT import the script's main() (which writes to state/); reproduces its body here
verbatim except the output path. BLIND: dipoles on MOCKS only.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import healpy as hp
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cosmic_dipole.acceptance import evaluate_grid_point, d7_passes
from cosmic_dipole.constants import INJECTION_AMP_FACTORS, INJECTION_DIRECTIONS_LB, WATCHDOG_WALL_SEC
from cosmic_dipole.estimator import fit_dipole
from cosmic_dipole.finalize import fixed_projector, templated_dipole_cov
from cosmic_dipole.templates import orthogonalize_against_dipole
from cosmic_dipole.surveys import CMB_APEX_VEC
from cosmic_dipole.sky import lb_to_unitvec, unitvec_to_lb
from cosmic_dipole import desi

N_MOCK = int(sys.argv[1]) if len(sys.argv) > 1 else 300
SEED = 220401  # IDENTICAL to the official script
SYNFAST_LMAX = 191
SYS_TEMPLATE_COLS = ["EBV", "PSFDEPTH_W1", "STARDENS", "PSFDEPTH_R", "GALDEPTH_G"]

dg = desi.build_desi_geometry(); geom = dg.geom; pv = geom.pix_vecs; comp = dg.completeness
nbar = dg.n_eff / comp.sum()
xa = json.loads((ROOT / "state" / "desi_xalpha_dkin.json").read_text())
d_kin = xa["D_kin_central"]["D_kin"]
T = np.column_stack([orthogonalize_against_dipole(desi.load_hpmap_template(c, dg.keep, comp), pv) for c in SYS_TEMPLATE_COLS])
P = fixed_projector(geom, comp, T)
cl = desi.fiducial_desi_clustering_cl(SYNFAST_LMAX)
base = nbar * comp
t0 = time.time(); results = []; rng = np.random.default_rng(SEED)
for di, (l, b) in enumerate(INJECTION_DIRECTIONS_LB):
    u = lb_to_unitvec(l, b)
    for amp in INJECTION_AMP_FACTORS:
        dvec = amp * d_kin * u
        recs = np.empty((N_MOCK, 3)); amps = np.empty(N_MOCK); lbs = np.empty((N_MOCK, 2))
        for i in range(N_MOCK):
            np.random.seed(int(rng.integers(0, 2**31 - 1)))
            dgr = hp.synfast(cl, geom.nside, lmax=SYNFAST_LMAX)[dg.keep]
            mean = base * (1.0 + dgr) * (1.0 + pv @ dvec)
            counts = rng.poisson(np.clip(mean, 0.0, None)).astype(float)
            theta = P @ counts; vec = theta[1:4] / theta[0]; recs[i] = vec
            cov = templated_dipole_cov(geom, comp, T, dvec if amp > 0 else CMB_APEX_VEC * d_kin, nbar)
            amps[i] = np.sqrt(max(0.0, vec @ vec - np.trace(cov))); lbs[i] = unitvec_to_lb(vec)
        results.append(evaluate_grid_point(dvec, recs, amps, lbs, amp, di))

worst_vec = float(max(r.max_abs_z for r in results))
worst_bias = float(max((abs(r.frac_bias) for r in results if r.magnitude_applies and np.isfinite(r.frac_bias)), default=float("nan")))
worst_apex = float(max((r.apex_err_deg for r in results if r.magnitude_applies and np.isfinite(r.apex_err_deg)), default=float("nan")))
out = {"reviewer_rerun_of": "scripts/desi_gate_injrec.py", "n_mock": N_MOCK, "seed": SEED,
       "worst_vector_z": worst_vec, "worst_bias_at_amp_ge_dkin": worst_bias,
       "worst_apex_at_amp_ge_dkin": worst_apex, "D7_PASS": bool(d7_passes(results)),
       "elapsed_sec": time.time() - t0,
       "grid": [dict(dir_idx=r.dir_idx, amp_factor=r.amp_factor, max_abs_z=r.max_abs_z,
                     vector_pass=r.vector_pass,
                     frac_bias=(None if not np.isfinite(r.frac_bias) else r.frac_bias),
                     apex_err_deg=(None if not np.isfinite(r.apex_err_deg) else r.apex_err_deg),
                     magnitude_pass=r.magnitude_pass, apex_pass=r.apex_pass) for r in results]}
(ROOT / "review" / "desi_injrec_REVIEWER_RERUN.json").write_text(json.dumps(out, indent=2))
print(f"D7_PASS={out['D7_PASS']} worst_vec_z={worst_vec:.2f} worst_bias={worst_bias:.3f} worst_apex={worst_apex:.2f} ({out['elapsed_sec']:.0f}s)")
