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
