"""D5 fitness pre-check (Session 7; additive). MUST run + be recorded BEFORE the dipole.

Regress the (completeness-corrected) overdensity on sin(ecliptic lat) and sin(galactic lat),
AFTER removing the best-fit monopole+dipole, and compare each residual slope to 3 * the slope
scatter calibrated from the real-mask nulls (which have no latitude gradient by construction).
Exceeding either -> UNCLASSIFIED-by-unfitness for that arm.
"""

from __future__ import annotations

from dataclasses import dataclass

import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord

from .surveys import SurveyNull

FITNESS_NSIGMA = 3.0  # frozen D5: |residual slope| <= 3 * sigma_slope,null


def pixel_lat_regressors(sn: SurveyNull):
    """sin(ecliptic lat) and sin(galactic lat) for each unmasked pixel."""
    ipix = np.nonzero(sn.geom.keep)[0]
    l, b = hp.pix2ang(sn.geom.nside, ipix, lonlat=True)
    ecl_lat = SkyCoord(l, b, frame="galactic", unit="deg").barycentricmeanecliptic.lat.deg
    return np.sin(np.radians(ecl_lat)), np.sin(np.radians(b))


def _residual_slopes(delta, pix_vecs, sin_ecl, sin_gal):
    """Remove monopole+dipole from delta, then regress the residual on each latitude sine."""
    X = np.column_stack([np.ones(len(delta)), pix_vecs])      # [1, x, y, z]
    theta, *_ = np.linalg.lstsq(X, delta, rcond=None)
    resid = delta - X @ theta
    slope_ecl = np.polyfit(sin_ecl, resid, 1)[0]
    slope_gal = np.polyfit(sin_gal, resid, 1)[0]
    return float(slope_ecl), float(slope_gal)


def _overdensity(sn: SurveyNull, counts):
    return counts / (sn.nbar * sn.completeness) - 1.0


@dataclass(frozen=True)
class FitnessResult:
    name: str
    slope_ecl: float
    slope_gal: float
    sigma_ecl_null: float
    sigma_gal_null: float
    z_ecl: float
    z_gal: float
    passes: bool


def _p2(s):
    """Legendre P2 of a sine-latitude: (3 s^2 - 1)/2 (even, ell=2, orthogonal to the dipole)."""
    return 0.5 * (3.0 * np.asarray(s) ** 2 - 1.0)


def _residual_slopes_p2(delta, pix_vecs, p2_ecl, p2_gal):
    """A4: remove monopole+dipole, then regress the residual on the ell=2 P2(sin lat) modes."""
    X = np.column_stack([np.ones(len(delta)), pix_vecs])
    theta, *_ = np.linalg.lstsq(X, delta, rcond=None)
    resid = delta - X @ theta
    return float(np.polyfit(p2_ecl, resid, 1)[0]), float(np.polyfit(p2_gal, resid, 1)[0])


@dataclass(frozen=True)
class FitnessResultP2:
    name: str
    slope_ecl: float
    slope_gal: float
    sigma_ecl_null: float
    sigma_gal_null: float
    z_ecl: float
    z_gal: float
    passes: bool


def fitness_check_p2(sn: SurveyNull, counts, n_null: int = 3000, seed: int = 7100) -> FitnessResultP2:
    """A4 corrected fitness: P2(sin ecl-lat) / P2(sin gal-lat) residual slopes vs 3 sigma_null."""
    sin_ecl, sin_gal = pixel_lat_regressors(sn)
    p2e, p2g = _p2(sin_ecl), _p2(sin_gal)
    se, sg = _residual_slopes_p2(_overdensity(sn, counts), sn.geom.pix_vecs, p2e, p2g)

    rng = np.random.default_rng(seed)
    base = sn.nbar * sn.completeness * (1.0 + sn.geom.pix_vecs @ sn.dkin_central)
    ne = np.empty(n_null); ng = np.empty(n_null)
    for i in range(n_null):
        c = rng.poisson(np.clip(base, 0.0, None))
        ne[i], ng[i] = _residual_slopes_p2(_overdensity(sn, c), sn.geom.pix_vecs, p2e, p2g)
    sig_e, sig_g = float(np.std(ne)), float(np.std(ng))
    z_e, z_g = abs(se) / sig_e, abs(sg) / sig_g
    return FitnessResultP2(sn.name, se, sg, sig_e, sig_g, z_e, z_g,
                           bool(z_e <= FITNESS_NSIGMA and z_g <= FITNESS_NSIGMA))


def fitness_check_p2_clustered(sn: SurveyNull, counts, cl_clust, n_null: int = 3000,
                               seed: int = 9100) -> FitnessResultP2:
    """A4 fitness with the D3 clustering-aware null: sigma_null calibrated on mocks that include
    the fiducial clustering field (synfast(cl_clust)) + Poisson, on the depth-corrected c_eff."""
    import healpy as hp  # local import
    sin_ecl, sin_gal = pixel_lat_regressors(sn)
    p2e, p2g = _p2(sin_ecl), _p2(sin_gal)
    se, sg = _residual_slopes_p2(_overdensity(sn, counts), sn.geom.pix_vecs, p2e, p2g)

    rng = np.random.default_rng(seed)
    base = sn.nbar * sn.completeness
    ne = np.empty(n_null); ng = np.empty(n_null)
    for i in range(n_null):
        np.random.seed(int(rng.integers(0, 2**31 - 1)))  # synfast uses the global RNG
        dg = hp.synfast(cl_clust, sn.geom.nside, lmax=len(cl_clust) - 1)[sn.geom.keep]
        mean = base * (1.0 + dg) * (1.0 + sn.geom.pix_vecs @ sn.dkin_central)
        c = rng.poisson(np.clip(mean, 0.0, None))
        ne[i], ng[i] = _residual_slopes_p2(_overdensity(sn, c), sn.geom.pix_vecs, p2e, p2g)
    sig_e, sig_g = float(np.std(ne)), float(np.std(ng))
    z_e, z_g = abs(se) / sig_e, abs(sg) / sig_g
    return FitnessResultP2(sn.name, se, sg, sig_e, sig_g, z_e, z_g,
                           bool(z_e <= FITNESS_NSIGMA and z_g <= FITNESS_NSIGMA))


def fitness_check(sn: SurveyNull, counts, n_null: int = 2000, seed: int = 7000) -> FitnessResult:
    sin_ecl, sin_gal = pixel_lat_regressors(sn)
    se, sg = _residual_slopes(_overdensity(sn, counts), sn.geom.pix_vecs, sin_ecl, sin_gal)

    # calibrate the null slope scatter on real-mask isotropic+kinematic mocks
    rng = np.random.default_rng(seed)
    base = sn.nbar * sn.completeness * (1.0 + sn.geom.pix_vecs @ sn.dkin_central)
    ne = np.empty(n_null); ng = np.empty(n_null)
    for i in range(n_null):
        c = rng.poisson(np.clip(base, 0.0, None))
        ne[i], ng[i] = _residual_slopes(_overdensity(sn, c), sn.geom.pix_vecs, sin_ecl, sin_gal)
    sig_e, sig_g = float(np.std(ne)), float(np.std(ng))
    z_e, z_g = abs(se) / sig_e, abs(sg) / sig_g
    return FitnessResult(sn.name, se, sg, sig_e, sig_g, z_e, z_g,
                         bool(z_e <= FITNESS_NSIGMA and z_g <= FITNESS_NSIGMA))
