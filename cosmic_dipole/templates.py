"""A5 template deprojection (Session 10; additive). External extinction template only.

Augments the count-dipole linear model with an external E(B-V) template so the dipole is
estimated jointly with (and cleaned of) extinction-correlated density. The estimator CORE
(estimator.py) is untouched; this is a separate templated solver.
"""

from __future__ import annotations

import healpy as hp
import numpy as np
from astropy.io import fits

from .sky import unitvec_to_lb
from .surveys import CATWISE_FITS


def catwise_ebv_template(geom) -> np.ndarray:
    """Standardized per-pixel mean E(B-V) (SFD98, from the CatWISE 'ebv' column) on kept pixels."""
    with fits.open(CATWISE_FITS) as h:
        d = h[1].data
        sel = np.asarray(d["w1"], float) < 16.4
        l = np.asarray(d["l"], float)[sel]; b = np.asarray(d["b"], float)[sel]
        ebv = np.asarray(d["ebv"], float)[sel]
    npix = hp.nside2npix(geom.nside)
    pix = hp.ang2pix(geom.nside, l, b, lonlat=True)
    ssum = np.bincount(pix, weights=ebv, minlength=npix)
    cnt = np.bincount(pix, minlength=npix)
    mean = np.zeros(npix); nz = cnt > 0; mean[nz] = ssum[nz] / cnt[nz]
    t = mean[geom.keep]
    return (t - t.mean()) / t.std()


def orthogonalize_against_dipole(template, pix_vecs):
    """A6: remove the [monopole + dipole] (ell<=1) part of a template so deprojecting it can
    only touch ell>=2 and is mathematically incapable of biasing the ell=1 dipole subspace."""
    X = np.column_stack([np.ones(len(template)), pix_vecs])
    beta, *_ = np.linalg.lstsq(X, template, rcond=None)
    return template - X @ beta


def dipole_of_template(template, pix_vecs):
    """The ell=1 (dipole) vector component of a template (its projection onto x,y,z)."""
    X = np.column_stack([np.ones(len(template)), pix_vecs])
    beta, *_ = np.linalg.lstsq(X, template, rcond=None)
    return beta[1:4]  # coefficients on (x,y,z)


def catwise_w1cov_template(geom) -> np.ndarray:
    """Standardized per-pixel mean W1 coverage (w1cov) -- the physical ecliptic scan-depth
    driver (deeper coverage toward the ecliptic poles). A7 deprojects its ell>=2 part."""
    with fits.open(CATWISE_FITS) as h:
        d = h[1].data
        sel = np.asarray(d["w1"], float) < 16.4
        l = np.asarray(d["l"], float)[sel]; b = np.asarray(d["b"], float)[sel]
        w1cov = np.asarray(d["w1cov"], float)[sel]
    npix = hp.nside2npix(geom.nside)
    pix = hp.ang2pix(geom.nside, l, b, lonlat=True)
    ssum = np.bincount(pix, weights=w1cov, minlength=npix)
    cnt = np.bincount(pix, minlength=npix)
    mean = np.zeros(npix); nz = cnt > 0; mean[nz] = ssum[nz] / cnt[nz]
    t = mean[geom.keep]
    return (t - t.mean()) / t.std()


def _design(pix_vecs, completeness, templates):
    cols = [np.ones(len(completeness)), pix_vecs[:, 0], pix_vecs[:, 1], pix_vecs[:, 2]]
    cols += [templates[:, k] for k in range(templates.shape[1])]
    return completeness[:, None] * np.column_stack(cols)


def fit_dipole_templated(counts, pix_vecs, completeness, templates):
    """Joint OLS for [monopole, dipole(x,y,z), template coeffs]; returns the cleaned dipole."""
    X = _design(pix_vecs, completeness, templates)
    theta, *_ = np.linalg.lstsq(X, counts, rcond=None)
    A = theta[0]; vec = theta[1:4] / A
    xtx_inv = np.linalg.inv(X.T @ X)
    cov_theta = xtx_inv @ (X.T @ (counts[:, None] * X)) @ xtx_inv
    cov_vec = cov_theta[1:4, 1:4] / A**2
    amp_raw = float(np.linalg.norm(vec))
    amp_deb = float(np.sqrt(max(0.0, amp_raw**2 - np.trace(cov_vec))))
    l, b = unitvec_to_lb(vec)
    return {"vec": vec, "amp_raw": amp_raw, "amp_debiased": amp_deb, "l": l, "b": b,
            "template_coeffs": theta[4:] / A}


def residual_slopes_templated(delta, pix_vecs, templates, p2_ecl, p2_gal):
    """A4 fitness with template deprojection: remove [1,x,y,z,templates], regress resid on P2."""
    X = np.column_stack([np.ones(len(delta)), pix_vecs, templates])
    theta, *_ = np.linalg.lstsq(X, delta, rcond=None)
    resid = delta - X @ theta
    return float(np.polyfit(p2_ecl, resid, 1)[0]), float(np.polyfit(p2_gal, resid, 1)[0])
