"""Finalization helpers (additive; touches NO frozen file).

Completes the never-invoked significance machinery for the TEMPLATED (A6/A7) IR pipeline:

  * ``templated_dipole_cov`` -- the analytic shot-noise covariance of the *templated* dipole
    fit (the frozen ``surveys.analytic_cov`` / ``tail.analytic_dipole_cov`` use the
    un-templated [1,x,y,z] design, which is the WRONG covariance for the deprojected pipeline
    the IR dipole was actually measured with). Same (X^T X)^-1 (X^T Sigma X)(X^T X)^-1 sandwich,
    augmented design X = c * [1, x, y, z, T_1..T_k]. Blind-safe: Sigma from geometry + the
    frozen kinematic dipole, no real counts.

  * ``fixed_projector`` -- P = (X^T X)^-1 X^T for the templated design. ``fit_dipole_templated``
    is a single linear solve theta = P @ counts with X FIXED across nulls, so a null fit is one
    matrix-vector product. This is what makes a >=1e6-mock escalation tractable (the cost is the
    synfast clustering realization, not the fit).

These only feed the frozen tail functions (``tail.t5_genchi``, ``tail.genchi_sf``,
``tail.fit_pot``) and the frozen ``nulls.classify_sigma`` / ``nulls.escalation_n_mocks``; the
estimator core and constants are untouched.
"""

from __future__ import annotations

import numpy as np

from .sky import Geometry


def _templated_design(geom: Geometry, completeness: np.ndarray,
                      templates: np.ndarray) -> np.ndarray:
    """Augmented design X = completeness[:,None] * [1, x, y, z, T_1..T_k] (matches
    templates._design exactly)."""
    cols = [np.ones(len(completeness)), geom.pix_vecs[:, 0], geom.pix_vecs[:, 1],
            geom.pix_vecs[:, 2]]
    cols += [templates[:, k] for k in range(templates.shape[1])]
    return completeness[:, None] * np.column_stack(cols)


def templated_dipole_cov(geom: Geometry, completeness: np.ndarray, templates: np.ndarray,
                         dkin_vec: np.ndarray, nbar: float) -> np.ndarray:
    """Analytic Cov[D_vec] under the null for the TEMPLATED fit (geometry + shot noise).

    mean counts = nbar * completeness * (1 + dkin . r_hat); Cov(theta) =
    (X^T X)^-1 (X^T diag(mean) X)(X^T X)^-1; Cov(D_vec) = Cov(theta)[1:4,1:4]/nbar^2.
    """
    X = _templated_design(geom, completeness, templates)
    mean = nbar * completeness * (1.0 + geom.pix_vecs @ np.asarray(dkin_vec, float))
    xtx_inv = np.linalg.inv(X.T @ X)
    cov_theta = xtx_inv @ (X.T @ (mean[:, None] * X)) @ xtx_inv
    return cov_theta[1:4, 1:4] / (nbar**2)


def fixed_projector(geom: Geometry, completeness: np.ndarray,
                    templates: np.ndarray) -> np.ndarray:
    """P = (X^T X)^-1 X^T for the templated design, so theta = P @ counts (a fixed linear
    projection identical to ``fit_dipole_templated``'s lstsq for full-rank X)."""
    X = _templated_design(geom, completeness, templates)
    return np.linalg.inv(X.T @ X) @ X.T


def empirical_dipole_cov(resid_vecs: np.ndarray) -> np.ndarray:
    """3x3 covariance of the null residual vectors R = (D_fit - D_kin); includes the clustering
    inflation the shot-noise-only analytic covariance omits. resid_vecs shape (N, 3)."""
    return np.cov(np.asarray(resid_vecs, float).T)
