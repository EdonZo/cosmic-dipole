#!/usr/bin/env python
"""FABLE-5 REVIEW: direct (extrapolation-free) MC floor on the IR excess p-value.

3x10^5 clustering-aware nulls with a precomputed least-squares projector (verified to match
fit_dipole_templated to ~1e-12 on the real data). If zero nulls exceed Tobs, the direct
statement is p < 1/3e5 = 3.3e-6 (sigma > 4.51) with no tail model at all.
Writes review/fable5_direct_out.json only.
"""
import json
import sys
import time
from pathlib import Path

import healpy as hp
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cosmic_dipole.surveys import (  # noqa: E402
    CMB_APEX_VEC, d_kin_scalar, fiducial_clustering_cl, make_geometry, real_counts,
    reconstruct_catwise_mask,
)
from cosmic_dipole.templates import (  # noqa: E402
    catwise_ebv_template, catwise_w1cov_template, fit_dipole_templated,
    orthogonalize_against_dipole,
)

LMAX = 3 * 64 - 1
N_DIRECT = 300_000

a3 = json.load(open(ROOT / "state/x_alpha_dkin_a3.json"))["catwise"]
geom, comp = make_geometry(reconstruct_catwise_mask(), None)
counts = real_counts("catwise", geom)
pv = geom.pix_vecs
T = np.column_stack([orthogonalize_against_dipole(catwise_ebv_template(geom), pv),
                     orthogonalize_against_dipole(catwise_w1cov_template(geom), pv)])
dkv = d_kin_scalar(a3["x_central"], a3["alpha"]["median"]) * CMB_APEX_VEC
nbar = counts.sum() / comp.sum()

# fast projector: theta = P @ counts, vec = theta[1:4]/theta[0]
X = comp[:, None] * np.column_stack([np.ones(len(comp)), pv, T])
P = np.linalg.solve(X.T @ X, X.T)

ref = fit_dipole_templated(counts, pv, comp, T)["vec"]
th = P @ counts
fast = th[1:4] / th[0]
assert np.max(np.abs(fast - ref)) < 1e-10, "fast projector mismatch"
Tobs = float(np.linalg.norm(fast - dkv))
print(f"Tobs = {Tobs:.6f} (projector check passed, |diff| < 1e-10)", flush=True)

cl = fiducial_clustering_cl(LMAX)
rng = np.random.default_rng(20260609)
base = nbar * comp
t0 = time.time()
n_ge = 0
tmax = 0.0
for i in range(N_DIRECT):
    np.random.seed(int(rng.integers(0, 2**31 - 1)))
    dg = hp.synfast(cl, geom.nside, lmax=LMAX)[geom.keep]
    cc = rng.poisson(np.clip(base * (1 + dg) * (1 + pv @ dkv), 0, None))
    th = P @ cc
    t = float(np.linalg.norm(th[1:4] / th[0] - dkv))
    tmax = max(tmax, t)
    n_ge += t >= Tobs
    if i % 20000 == 0:
        print(f"  {i}/{N_DIRECT} ({time.time()-t0:.0f}s) max={tmax:.6f} n_ge={n_ge}", flush=True)

out = {"N": N_DIRECT, "Tobs": Tobs, "n_ge": int(n_ge), "max_null_T": tmax,
       "p_direct_upper": (n_ge + 1) / N_DIRECT}
(ROOT / "review/fable5_direct_out.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2), flush=True)
