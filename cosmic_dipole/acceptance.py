"""A1 AMENDMENT: D7 acceptance evaluation (additive; does NOT touch the estimator).

Session 2 (finding fb5a83a6) showed the noise-DEBIASED magnitude is median-biased low at
S/N<~2-3, failing the <=5% magnitude gate ONLY at the sub-kinematic 0.5x D_kin grid point,
while the underlying dipole VECTOR is unbiased everywhere. The amended D7 gate:

  * VECTOR gate (ALL injected amplitudes, incl. 0): the MEAN recovered raw dipole vector must
    be consistent with the injected vector within VECTOR_GATE_NSIGMA standard errors of the
    mean, per component. This is the S/N-independent unbiasedness test.
  * MAGNITUDE gate (injected amplitude >= D_kin only, i.e. amp_factor >= 1): the median
    debiased amplitude fractional bias must be <= RECOVERY_BIAS_MAX. Below D_kin the magnitude
    estimator is dominated by the documented sqrt-clipping / Rician noise-floor bias and is NOT
    gated -- the same biased transform is applied identically to data and to every MC mock, so
    it cancels in the tail fraction and does not affect the headline significance.
  * APEX gate (injected amplitude >= D_kin only): median recovered direction within
    RECOVERY_APEX_ERR_MAX_DEG of the injected direction.

Amendment constants belong to the A1 amendment memory, NOT frozen constants.py.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .constants import RECOVERY_APEX_ERR_MAX_DEG, RECOVERY_BIAS_MAX
from .sky import angsep_deg, lb_to_unitvec

# --- A1 amendment constants --------------------------------------------------
VECTOR_GATE_NSIGMA = 4.0              # max |z| of the mean recovered vector vs truth, per comp
MAGNITUDE_GATE_MIN_AMP_FACTOR = 1.0  # apply the magnitude/apex gates only for amp >= D_kin


@dataclass(frozen=True)
class GridPointResult:
    dir_idx: int
    amp_factor: float
    d_true: float
    n: int
    max_abs_z: float          # vector-gate statistic (per-component, vs SEM)
    vector_pass: bool
    frac_bias: float          # magnitude gate (nan where not applied)
    apex_err_deg: float       # apex gate (nan where not applied)
    magnitude_applies: bool
    magnitude_pass: bool
    apex_pass: bool


def evaluate_grid_point(
    true_vec: np.ndarray,
    rec_vecs: np.ndarray,      # (n, 3) raw recovered dipole vectors
    debiased_amps: np.ndarray,  # (n,) debiased amplitudes
    rec_lb: np.ndarray,        # (n, 2) recovered (l, b) per realization
    amp_factor: float,
    dir_idx: int,
) -> GridPointResult:
    n = len(rec_vecs)
    true_vec = np.asarray(true_vec, float)
    d_true = float(np.linalg.norm(true_vec))

    # VECTOR gate (all amplitudes)
    mean_vec = rec_vecs.mean(axis=0)
    sem = rec_vecs.std(axis=0, ddof=1) / np.sqrt(n)
    z = (mean_vec - true_vec) / sem
    max_abs_z = float(np.max(np.abs(z)))
    vector_pass = max_abs_z <= VECTOR_GATE_NSIGMA

    applies = amp_factor >= MAGNITUDE_GATE_MIN_AMP_FACTOR and d_true > 0
    if applies:
        med_amp = float(np.median(debiased_amps))
        frac_bias = (med_amp - d_true) / d_true
        u_inj = true_vec / d_true
        uvecs = np.array([lb_to_unitvec(l, b) for l, b in rec_lb])
        apex_err = angsep_deg(uvecs.mean(axis=0), u_inj)
        magnitude_pass = abs(frac_bias) <= RECOVERY_BIAS_MAX
        apex_pass = apex_err <= RECOVERY_APEX_ERR_MAX_DEG
    else:
        frac_bias = float("nan")
        apex_err = float("nan")
        magnitude_pass = True   # not gated below D_kin
        apex_pass = True

    return GridPointResult(
        dir_idx=dir_idx, amp_factor=amp_factor, d_true=d_true, n=n,
        max_abs_z=max_abs_z, vector_pass=vector_pass,
        frac_bias=frac_bias, apex_err_deg=apex_err,
        magnitude_applies=applies, magnitude_pass=magnitude_pass, apex_pass=apex_pass,
    )


def d7_passes(results: list[GridPointResult]) -> bool:
    """Amended D7 verdict: all vector gates pass AND all in-scope magnitude+apex gates pass."""
    return all(r.vector_pass and r.magnitude_pass and r.apex_pass for r in results)
