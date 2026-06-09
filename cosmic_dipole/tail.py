"""A2 AMENDMENT tail models (additive; does NOT touch nulls.py).

Replaces the single-scale chi_3 tail (rejected by KS in Session 2, finding fb5a83a6) with:

  * GENERALIZED 3-EIGENVALUE chi: the excess statistic T = |D_fit - D_kin| under the null is
    the norm of a 3-vector residual R ~ Normal(0, Cov), so T^2 = sum_i lambda_i z_i^2 with
    lambda_i the eigenvalues of Cov[D_vec]. Cov is computed ANALYTICALLY from the MASK
    GEOMETRY + the frozen shot-noise level (NOT from the data -> blind-safe). The deep tail is
    evaluated with the Lugannani-Rice saddlepoint approximation (robust at 5 sigma, where a
    finite null sample cannot reach).

  * GENERALIZED-PARETO peaks-over-threshold (POT): the agnostic EVT alternative, fit to the
    null-sample exceedances over a high threshold. Replaces the misspecified GEV.

Both are validated (KS + Anderson-Darling on the null sample, bootstrap on the threshold);
BOTH must pass the GoF gate before any 5-sigma claim is permitted (amendment rule).

Amendment constants (belong to the A2 amendment memory, NOT to frozen constants.py):
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats
from scipy.optimize import brentq

from .constants import FIDUCIAL_N_SOURCES, SIGMA_GLOBAL_RESULT
from .nulls import d_kin_vector
from .sky import Geometry

# --- A2 amendment constants --------------------------------------------------
POT_THRESHOLD_PCTILE = 95.0   # peaks-over-threshold: exceedances above this null percentile
GOF_P_MIN = 0.05              # min KS/AD p-value for a tail model to PASS the GoF gate
P_RESULT = float(stats.norm.sf(SIGMA_GLOBAL_RESULT))  # one-sided 5-sigma tail prob ~2.87e-7


# --- analytic dipole covariance (blind-safe) ---------------------------------

def analytic_dipole_cov(geom: Geometry, n_sources: int = FIDUCIAL_N_SOURCES) -> np.ndarray:
    """Covariance of the fitted dipole vector under the null, from geometry + shot noise.

    Cov(theta) = (X^T X)^-1 (X^T Sigma X) (X^T X)^-1, Sigma = diag(mean counts),
    mean counts = nbar * (1 + D_kin . r_hat). Uses only the mask geometry and the frozen
    fiducial source count / kinematic dipole -- no real data is read.
    """
    nbar = n_sources / geom.n_unmasked
    mean_counts = nbar * (1.0 + geom.pix_vecs @ d_kin_vector())
    xt_sigma_x = geom.design.T @ (mean_counts[:, None] * geom.design)
    cov_theta = geom.xtx_inv @ xt_sigma_x @ geom.xtx_inv
    return cov_theta[1:, 1:] / (nbar**2)  # Cov(D_vec), same first-order form as the estimator


# --- generalized chi (weighted sum of chi^2_1) via saddlepoint ---------------

def _cgf_derivs(s: float, lam: np.ndarray):
    """K, K', K'' of Q = sum lam_i chi^2_1 at s."""
    d = 1.0 - 2.0 * lam * s
    K = -0.5 * np.sum(np.log(d))
    Kp = np.sum(lam / d)
    Kpp = np.sum(2.0 * lam**2 / d**2)
    return K, Kp, Kpp


def genchi_sf(q: float, lam: np.ndarray) -> float:
    """P(Q > q) for Q = sum_i lam_i chi^2_1, via the Lugannani-Rice saddlepoint.

    Valid on both sides of the mean (upper and lower tail); only a measure-zero seam at
    q == E[Q] falls back to the Satterthwaite chi^2 limit.
    """
    lam = np.asarray(lam, float)
    mean = float(lam.sum())

    def _satterthwaite() -> float:
        k = mean**2 / np.sum(lam**2)
        scale = np.sum(lam**2) / mean
        return float(stats.chi2.sf(q / scale, k))

    if abs(q - mean) < 1e-6 * mean:
        return _satterthwaite()

    smax = 1.0 / (2.0 * lam.max())
    if q > mean:
        shat = brentq(lambda s: _cgf_derivs(s, lam)[1] - q, 1e-15, smax * (1 - 1e-12))
    else:
        lo = -1.0
        while _cgf_derivs(lo, lam)[1] > q:
            lo *= 2.0
        shat = brentq(lambda s: _cgf_derivs(s, lam)[1] - q, lo, -1e-15)

    K, _, Kpp = _cgf_derivs(shat, lam)
    w = np.sign(shat) * np.sqrt(max(2.0 * (shat * q - K), 0.0))
    u = shat * np.sqrt(Kpp)
    # Near the mean the Lugannani-Rice (1/u - 1/w) term has a removable singularity that is
    # numerically unstable; fall back to the moment-matched chi^2 there. The deep tail (used
    # for T5) is far from this region and stable.
    if abs(w) < 1e-3 or u == 0.0 or not np.isfinite(w):
        return _satterthwaite()
    # Lugannani-Rice: P(Q>q) = sf(w) + pdf(w) * (1/u - 1/w)
    return float(stats.norm.sf(w) + stats.norm.pdf(w) * (1.0 / u - 1.0 / w))


def genchi_cdf(t: np.ndarray, lam: np.ndarray) -> np.ndarray:
    """CDF of T = sqrt(Q) at values t (for KS/AD against the null sample)."""
    t = np.atleast_1d(np.asarray(t, float))
    return np.array([1.0 - genchi_sf(ti**2, lam) for ti in t])


def t5_genchi(lam: np.ndarray, p: float = P_RESULT) -> float:
    """5-sigma-global excess threshold T5 under the generalized-chi tail."""
    mean = float(np.sum(lam))
    q_hi = mean
    while genchi_sf(q_hi, lam) > p:
        q_hi *= 2.0
    q5 = brentq(lambda q: genchi_sf(q, lam) - p, mean, q_hi, xtol=1e-300, rtol=1e-10)
    return float(np.sqrt(q5))


# --- generalized-Pareto peaks-over-threshold ---------------------------------

def fit_pot(t: np.ndarray, pctile: float = POT_THRESHOLD_PCTILE):
    """Fit a generalized-Pareto tail to exceedances of the `pctile` threshold."""
    t = np.asarray(t, float)
    u = float(np.percentile(t, pctile))
    exc = t[t > u] - u
    c, loc, scale = stats.genpareto.fit(exc, floc=0.0)
    frac = len(exc) / len(t)
    return {"u": u, "c": float(c), "scale": float(scale), "n_exc": int(len(exc)),
            "frac": float(frac), "exc": exc}


def t5_pot(pot: dict, p: float = P_RESULT) -> float:
    """5-sigma-global threshold under the POT tail: P(T>t) = frac * GP.sf(t-u)."""
    target = p / pot["frac"]
    return float(pot["u"] + stats.genpareto.isf(target, pot["c"], loc=0.0, scale=pot["scale"]))


# --- goodness of fit ---------------------------------------------------------

def _ad_from_cdf(t: np.ndarray, cdf_vals: np.ndarray) -> float:
    """Anderson-Darling statistic given sorted-sample CDF values."""
    order = np.argsort(t)
    f = np.clip(cdf_vals[order], 1e-12, 1.0 - 1e-12)
    n = len(f)
    i = np.arange(1, n + 1)
    s = np.sum((2 * i - 1) * (np.log(f) + np.log(1.0 - f[::-1])))
    return float(-n - s / n)


@dataclass(frozen=True)
class TailValidation:
    lam: tuple
    genchi_ks: tuple
    genchi_ad: float
    pot: dict
    pot_ks: tuple
    t5_genchi: float
    t5_pot: float
    t5_pot_boot_std: float
    t5_spread: float
    genchi_pass: bool
    pot_pass: bool

    @property
    def both_pass(self) -> bool:
        return self.genchi_pass and self.pot_pass


def validate_tail(t_null: np.ndarray, geom: Geometry, n_boot: int = 300,
                  seed: int = 0, n_ref: int = 300_000) -> TailValidation:
    """Validate both A2 tail models on the null sample; compute T5 and its uncertainty.

    The generalized-chi BODY goodness-of-fit is evaluated by comparing the null sample to a
    large geometry-seeded reference sample drawn from Normal(0, Cov) -- i.e. the exact
    generalized-chi distribution, blind-safe (Cov from mask geometry, not data). The DEEP 5
    sigma tail (T5) uses the Lugannani-Rice saddlepoint, which a finite reference sample
    cannot reach.
    """
    t_null = np.asarray(t_null, float)
    cov = analytic_dipole_cov(geom)
    lam = np.linalg.eigvalsh(cov)
    lam = np.clip(lam, 1e-30, None)

    # generalized-chi GoF: 2-sample vs a geometry-seeded |Normal(0, Cov)| reference
    rng0 = np.random.default_rng(seed + 12345)
    ref = np.linalg.norm(rng0.multivariate_normal(np.zeros(3), cov, size=n_ref), axis=1)
    ks_gc = stats.ks_2samp(t_null, ref)
    try:
        ad_gc = float(stats.anderson_ksamp([t_null, ref]).statistic)
    except Exception:
        ad_gc = float("nan")
    t5_gc = t5_genchi(lam)

    # POT GoF on the exceedances
    pot = fit_pot(t_null)
    ks_pot = stats.kstest(pot["exc"], "genpareto", args=(pot["c"], 0.0, pot["scale"]))
    t5_p = t5_pot(pot)

    # bootstrap the POT threshold (extrapolation uncertainty)
    rng = np.random.default_rng(seed)
    n = len(t_null)
    boot = np.empty(n_boot)
    for i in range(n_boot):
        s = t_null[rng.integers(0, n, n)]
        try:
            boot[i] = t5_pot(fit_pot(s))
        except Exception:
            boot[i] = np.nan
    boot_std = float(np.nanstd(boot))

    return TailValidation(
        lam=tuple(float(x) for x in lam),
        genchi_ks=(float(ks_gc.statistic), float(ks_gc.pvalue)),
        genchi_ad=ad_gc,
        pot={k: pot[k] for k in ("u", "c", "scale", "n_exc", "frac")},
        pot_ks=(float(ks_pot.statistic), float(ks_pot.pvalue)),
        t5_genchi=t5_gc,
        t5_pot=t5_p,
        t5_pot_boot_std=boot_std,
        t5_spread=abs(t5_gc - t5_p),
        genchi_pass=bool(ks_gc.pvalue >= GOF_P_MIN),
        pot_pass=bool(ks_pot.pvalue >= GOF_P_MIN),
    )
