"""PRIMARY estimator: masked, monopole-marginalized quadratic count-dipole estimator.

Frozen per Brain hypothesis 0ac4f578 (decision D1): Crawford 2009 (bias-corrected) /
Secrest et al. 2021, evaluated on HEALPix Nside=64 density maps.

Method
------
Model the per-pixel counts over the unmasked sky as a linear monopole+dipole field:

    n_i = A * (1 + D . r_hat_i) + noise        (i over unmasked pixels)

Stacking the monopole and dipole into theta = [A, A*Dx, A*Dy, A*Dz], this is an exact
linear model n = X theta with design rows X_i = [1, x_i, y_i, z_i]. Ordinary least squares
over the unmasked pixels gives the monopole-marginalized dipole (the monopole column is fit
jointly, so (X^T X)^-1 decorrelates the dipole from the monopole given the mask geometry):

    theta_hat = (X^T X)^-1 X^T n
    D_vec     = theta_hat[1:] / theta_hat[0]

The estimator is unbiased in the dipole VECTOR for any mask (the truth is exactly this linear
model). The scalar amplitude |D_vec| is positive-noise-biased at low S/N; following Crawford
2009 we report a NOISE-DEBIASED amplitude that subtracts the fitted vector covariance:

    amp_debiased = sqrt(max(0, |D_vec|^2 - trace(Cov[D_vec])))

The excess statistic used for significance (decision D4) is built from the RAW vector,
T = |D_vec - D_kin_vec| (see nulls.py); only the reported scalar amplitude is debiased.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .sky import Geometry, unitvec_to_lb


@dataclass(frozen=True)
class DipoleFit:
    """Result of a single count-dipole fit."""

    vec: np.ndarray        # (3,) raw fitted dipole vector D_vec = theta[1:]/A
    amp_raw: float         # |D_vec|
    amp_debiased: float    # Crawford noise-debiased amplitude
    l_deg: float           # apex Galactic longitude
    b_deg: float           # apex Galactic latitude
    monopole: float        # A = theta[0] (mean counts per pixel)
    cov_vec: np.ndarray    # (3, 3) covariance of D_vec (Poisson propagation)

    @property
    def amp(self) -> float:
        """Reported amplitude = the noise-debiased amplitude (Crawford 2009)."""
        return self.amp_debiased


def fit_dipole(counts: np.ndarray, geom: Geometry) -> DipoleFit:
    """Fit the masked monopole-marginalized count-dipole to one density map.

    Parameters
    ----------
    counts : (n_unmasked,) array of integer counts on the kept pixels, in the SAME order as
        ``geom.pix_vecs`` / ``geom.design``.
    geom : cached :class:`Geometry` for the mask in use.
    """
    counts = np.asarray(counts, dtype=float)
    if counts.shape[0] != geom.design.shape[0]:
        raise ValueError(
            f"counts length {counts.shape[0]} != n_unmasked {geom.design.shape[0]}"
        )

    theta = geom.proj @ counts            # (4,)
    monopole = float(theta[0])
    vec = theta[1:] / monopole            # (3,)
    amp_raw = float(np.linalg.norm(vec))

    # Poisson covariance propagation: Cov(theta) = (X^T X)^-1 (X^T Sigma X) (X^T X)^-1,
    # Sigma = diag(counts) (Poisson variance ~ mean ~ counts).
    xt_sigma_x = geom.design.T @ (counts[:, None] * geom.design)   # (4, 4)
    cov_theta = geom.xtx_inv @ xt_sigma_x @ geom.xtx_inv           # (4, 4)
    # First-order covariance of D_vec = theta[1:]/A (dominant term).
    cov_vec = cov_theta[1:, 1:] / (monopole**2)                    # (3, 3)

    amp_debiased = float(np.sqrt(max(0.0, amp_raw**2 - np.trace(cov_vec))))
    l_deg, b_deg = unitvec_to_lb(vec)

    return DipoleFit(
        vec=vec,
        amp_raw=amp_raw,
        amp_debiased=amp_debiased,
        l_deg=l_deg,
        b_deg=b_deg,
        monopole=monopole,
        cov_vec=cov_vec,
    )
