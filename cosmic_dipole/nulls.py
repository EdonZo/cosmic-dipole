"""Monte-Carlo null generation + tail machinery (frozen decision D4).

Null model: isotropic sky + a kinematic dipole at D_kin toward the CMB apex + Poisson shot
noise + the real mask. The excess statistic is the magnitude of the 3-vector residual between
the fitted dipole and the kinematic dipole:

    T = | D_fit_vec - D_kin_vec |

Because the fitted dipole is a single 3-vector, T/sigma ~ chi-distribution with 3 dof under
the null; mask coupling makes the per-component covariance anisotropic, so the tail is fit
EMPIRICALLY. Primary tail model = scaled chi_3 (Maxwell-Boltzmann); alternative = GEV. The
spread between the two is the model uncertainty. The look-elsewhere effect is captured by
construction (the 3 dipole dof), so no separate trials factor is applied.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats

from .constants import (
    CMB_APEX_B_DEG,
    CMB_APEX_L_DEG,
    D_KIN_FIDUCIAL,
    FIDUCIAL_N_SOURCES,
    N_MOCKS_ESCALATION,
    N_MOCKS_FLOOR,
    SIGMA_GLOBAL_PRELIM_LOW,
    SIGMA_GLOBAL_RESULT,
)
from .estimator import fit_dipole
from .sky import Geometry, lb_to_unitvec

# One-sided normal tail probability at the headline 5-sigma bar.
P_RESULT = float(stats.norm.sf(SIGMA_GLOBAL_RESULT))  # ~2.87e-7


def d_kin_vector() -> np.ndarray:
    """The fiducial kinematic dipole 3-vector: D_kin toward the CMB apex."""
    return D_KIN_FIDUCIAL * lb_to_unitvec(CMB_APEX_L_DEG, CMB_APEX_B_DEG)


def mock_counts(
    geom: Geometry,
    dipole_vec: np.ndarray,
    rng: np.random.Generator,
    n_sources: int = FIDUCIAL_N_SOURCES,
) -> np.ndarray:
    """Poisson-sample counts on the kept pixels for an injected dipole vector.

    Mean per kept pixel = nbar * (1 + dipole_vec . r_hat), nbar = n_sources / n_unmasked.
    """
    nbar = n_sources / geom.n_unmasked
    mean = nbar * (1.0 + geom.pix_vecs @ np.asarray(dipole_vec, float))
    mean = np.clip(mean, 0.0, None)
    return rng.poisson(mean)


def excess_T(dipole_vec_fit: np.ndarray, d_kin_vec: np.ndarray | None = None) -> float:
    """Excess statistic T = |D_fit_vec - D_kin_vec|."""
    if d_kin_vec is None:
        d_kin_vec = d_kin_vector()
    return float(np.linalg.norm(np.asarray(dipole_vec_fit, float) - d_kin_vec))


def run_null_batch(
    geom: Geometry,
    n_mocks: int,
    seed: int,
    n_sources: int = FIDUCIAL_N_SOURCES,
):
    """Generate `n_mocks` null mocks (isotropic + kinematic dipole) and fit each.

    Returns a structured dict of per-mock arrays: amp, l, b, T. The null injects the
    kinematic dipole at D_kin toward the CMB apex (so the residual T is the pure shot-noise
    fluctuation about the kinematic expectation).
    """
    rng = np.random.default_rng(seed)
    dkv = d_kin_vector()
    amp = np.empty(n_mocks)
    lon = np.empty(n_mocks)
    lat = np.empty(n_mocks)
    tstat = np.empty(n_mocks)
    for i in range(n_mocks):
        counts = mock_counts(geom, dkv, rng, n_sources)
        fit = fit_dipole(counts, geom)
        amp[i] = fit.amp
        lon[i] = fit.l_deg
        lat[i] = fit.b_deg
        tstat[i] = excess_T(fit.vec, dkv)
    return {"amp": amp, "l": lon, "b": lat, "T": tstat}


# --- Tail fitting ------------------------------------------------------------

@dataclass(frozen=True)
class TailFit:
    """Parametric fit to the null excess-statistic distribution."""

    chi3_scale: float          # scale of the chi_3 (Maxwell-Boltzmann) fit
    gev_params: tuple          # (c, loc, scale) of the GEV fit
    ks_chi3: tuple             # (statistic, pvalue) KS test vs chi_3
    ad_chi3: float             # Anderson-Darling statistic vs chi_3 (calibrated by bootstrap)
    t5_chi3: float             # T threshold at 5-sigma-global under chi_3
    t5_gev: float              # T threshold at 5-sigma-global under GEV
    t5_chi3_boot_std: float    # bootstrap std of t5_chi3
    sigma_model_spread: float  # |5 - sigma_GEV(t5_chi3)|: model disagreement in sigma at T5


def _chi3_scale_mle(t: np.ndarray) -> float:
    """ML scale for T ~ scale * chi(df=3): scale^2 = mean(T^2)/3."""
    return float(np.sqrt(np.mean(t**2) / 3.0))


def fit_tail(t: np.ndarray, n_boot: int = 500, seed: int = 0) -> TailFit:
    """Fit the chi_3 and GEV tail models and validate (KS/AD + bootstrap on T5)."""
    t = np.asarray(t, float)
    scale = _chi3_scale_mle(t)

    ks = stats.kstest(t, "chi", args=(3, 0.0, scale))
    # Anderson-Darling for the chi_3 fit, p-value via parametric bootstrap calibration.
    ad_obs = _ad_chi3(t, scale)

    gc, gloc, gscale = stats.genextreme.fit(t)

    t5_chi3 = float(stats.chi.isf(P_RESULT, 3, loc=0.0, scale=scale))
    t5_gev = float(stats.genextreme.isf(P_RESULT, gc, loc=gloc, scale=gscale))

    # Bootstrap the 5-sigma chi_3 threshold (extrapolation uncertainty).
    rng = np.random.default_rng(seed)
    n = len(t)
    boot = np.empty(n_boot)
    for i in range(n_boot):
        sample = t[rng.integers(0, n, n)]
        boot[i] = stats.chi.isf(P_RESULT, 3, loc=0.0, scale=_chi3_scale_mle(sample))
    t5_boot_std = float(np.std(boot))

    # Model spread in sigma at the chi_3 5-sigma threshold: where does GEV put it?
    p_gev_at_t5 = float(stats.genextreme.sf(t5_chi3, gc, loc=gloc, scale=gscale))
    p_gev_at_t5 = min(max(p_gev_at_t5, 1e-300), 1.0 - 1e-16)
    sigma_gev = float(stats.norm.isf(p_gev_at_t5))
    sigma_model_spread = abs(SIGMA_GLOBAL_RESULT - sigma_gev)

    return TailFit(
        chi3_scale=scale,
        gev_params=(float(gc), float(gloc), float(gscale)),
        ks_chi3=(float(ks.statistic), float(ks.pvalue)),
        ad_chi3=ad_obs,
        t5_chi3=t5_chi3,
        t5_gev=t5_gev,
        t5_chi3_boot_std=t5_boot_std,
        sigma_model_spread=sigma_model_spread,
    )


def _ad_chi3(t: np.ndarray, scale: float) -> float:
    """Anderson-Darling statistic of T against the fitted chi_3 CDF."""
    t = np.sort(np.asarray(t, float))
    n = len(t)
    cdf = stats.chi.cdf(t, 3, loc=0.0, scale=scale)
    cdf = np.clip(cdf, 1e-12, 1.0 - 1e-12)
    i = np.arange(1, n + 1)
    s = np.sum((2 * i - 1) * (np.log(cdf) + np.log(1.0 - cdf[::-1])))
    return float(-n - s / n)


def detectable_excess_at_5sigma(tail: TailFit) -> float:
    """Smallest excess |D - D_kin| the machinery resolves at 5-sigma-global (chi_3 model)."""
    return tail.t5_chi3


def sigma_global_from_T(t_obs: float, tail: TailFit) -> float:
    """Map an observed T to a global sigma using the chi_3 tail model."""
    p = float(stats.chi.sf(t_obs, 3, loc=0.0, scale=tail.chi3_scale))
    p = min(max(p, 1e-300), 1.0 - 1e-16)
    return float(stats.norm.isf(p))


def classify_sigma(sigma_global_low_edge: float) -> str:
    """Map the lower-edge global sigma of the excess to the frozen sigma-bar bins.

    NOTE: this is ONLY the sigma-bar mapping (decision D4). The full verdict table (D1
    cross-estimator agreement, D5 fitness, cross-survey/cross-wavelength) is applied in a
    later session. CP-TENSION requires sigma >= 5 at the LOWER edge of the tail band.
    """
    if sigma_global_low_edge >= SIGMA_GLOBAL_RESULT:
        return "CP-TENSION-eligible"
    if sigma_global_low_edge >= SIGMA_GLOBAL_PRELIM_LOW:
        return "PRELIM"
    return "KINEMATIC-CONSISTENT-eligible"


def escalation_n_mocks(sigma_low_edge: float, near_threshold: float = 0.5) -> int:
    """Escalation policy (D4): if the real statistic nears the 5-sigma threshold, the
    >=1e4-mock floor cannot directly measure the tail and we escalate to direct mocks.

    Returns the number of mocks to run: the floor normally, or the escalation count
    (N_MOCKS_ESCALATION, up to 1e7) when within `near_threshold` sigma of the 5-sigma bar.
    The kill-and-recover run/recover scripts execute this count; this function only sets it.
    """
    if abs(sigma_low_edge - SIGMA_GLOBAL_RESULT) <= near_threshold:
        return N_MOCKS_ESCALATION
    return N_MOCKS_FLOOR
