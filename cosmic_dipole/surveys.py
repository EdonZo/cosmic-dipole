"""Real-mask / real-selection survey geometry + nulls (Session 6; additive, blind-safe).

Reconstructs the Secrest CatWISE mask from the pinned 291-region artifact table and loads the
published Quaia selection function as per-pixel completeness, builds completeness-WEIGHTED
estimator geometries (the standard estimator for c==1), and generates the frozen real-mask
nulls: isotropic sky + kinematic dipole at D_kin(x) + Poisson shot noise + real mask + real
selection. No real catalog dipole is ever taken here.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits

from .constants import BETA, CMB_APEX_B_DEG, CMB_APEX_L_DEG, NSIDE
from .estimator import fit_dipole
from .sky import Geometry, lb_to_unitvec

ROOT = Path(__file__).resolve().parent.parent
CATWISE_FITS = ROOT / "data/catwise2020_agn/catwise_agns_masked_final_w1lt16p5_alpha.fits"
CATWISE_MASK_FITS = ROOT / "data/catwise2020_agn/MASKS_exclude_master_final.fits"
QUAIA_FITS = ROOT / "data/quaia/quaia_G20.0.fits"
QUAIA_SELFUNC_FITS = ROOT / "data/quaia/selection_function_NSIDE64_G20.0.fits"

CATWISE_B_CUT_DEG = 30.0          # Secrest galactic cut (already in the catalog; reconstructed here)
QUAIA_SELFUNC_THRESH_FRAC = 0.5   # mask Quaia pixels below 0.5 x max completeness (frozen S6 choice)

CMB_APEX_VEC = lb_to_unitvec(CMB_APEX_L_DEG, CMB_APEX_B_DEG)


def d_kin_scalar(x: float, alpha: float) -> float:
    """Ellis-Baldwin kinematic dipole amplitude D_kin = [2 + x(1+alpha)] * beta."""
    return (2.0 + x * (1.0 + alpha)) * BETA


def d_kin_vec(x: float, alpha: float) -> np.ndarray:
    return d_kin_scalar(x, alpha) * CMB_APEX_VEC


# --- CatWISE mask reconstruction ---------------------------------------------

def reconstruct_catwise_mask(nside: int = NSIDE) -> np.ndarray:
    """Keep-mask: |b|>30 (Galactic) minus the 291 artifact-exclusion regions.

    Regions are excluded as discs of their major-axis radius (the table is ba~1 for most;
    circular exclusion slightly over-masks the few elliptical regions -- documented approx).
    """
    npix = hp.nside2npix(nside)
    _, b = hp.pix2ang(nside, np.arange(npix), lonlat=True)
    keep = np.abs(b) > CATWISE_B_CUT_DEG

    with fits.open(CATWISE_MASK_FITS) as h:
        m = h[1].data
        ra = np.asarray(m["ra"], float); dec = np.asarray(m["dec"], float)
        radius = np.asarray(m["radius"], float)
    gal = SkyCoord(ra=ra, dec=dec, unit="deg").galactic
    lon, lat = gal.l.deg, gal.b.deg
    for i in range(len(radius)):
        vec = hp.ang2vec(lon[i], lat[i], lonlat=True)
        bad = hp.query_disc(nside, vec, np.radians(radius[i]))
        keep[bad] = False
    return keep


def load_quaia_completeness(nside: int = NSIDE, thresh_frac: float = QUAIA_SELFUNC_THRESH_FRAC):
    """Return (completeness_full, keep_mask) for Quaia from the published selection function."""
    with fits.open(QUAIA_SELFUNC_FITS) as h:
        sf = np.asarray(h[1].data["T"], float).ravel()
    if sf.size != hp.nside2npix(nside):
        raise ValueError(f"selfunc npix {sf.size} != {hp.nside2npix(nside)}")
    keep = sf > thresh_frac * sf.max()
    return sf, keep


# --- completeness-weighted geometry (reuses the frozen Geometry + fit_dipole) -

def make_geometry(keep: np.ndarray, completeness: np.ndarray | None = None,
                  nside: int = NSIDE) -> tuple[Geometry, np.ndarray]:
    """Build a (completeness-weighted) estimator Geometry. Returns (geom, completeness_unmasked).

    Model: counts_i = c_i * A * (1 + D.r_hat_i). Design rows = c_i * [1, x, y, z]; for c==1 this
    is exactly the frozen estimator. fit_dipole works unchanged (theta = proj @ counts).
    """
    ipix = np.nonzero(keep)[0]
    pix_vecs = np.asarray(hp.pix2vec(nside, ipix), dtype=float).T
    c = np.ones(len(ipix)) if completeness is None else np.asarray(completeness[ipix], float)
    base = np.column_stack([np.ones(len(ipix)), pix_vecs])     # [1, x, y, z]
    design = c[:, None] * base                                  # completeness-weighted
    xtx = design.T @ design
    xtx_inv = np.linalg.inv(xtx)
    proj = xtx_inv @ design.T
    geom = Geometry(nside, keep, pix_vecs, design, xtx_inv, proj)
    return geom, c


# --- survey null model -------------------------------------------------------

@dataclass(frozen=True)
class SurveyNull:
    name: str
    geom: Geometry
    completeness: np.ndarray   # per kept pixel
    n_sources: int             # real masked source count (monopole only; blind-safe)
    dkin_central: np.ndarray   # central kinematic dipole vector

    @property
    def nbar(self) -> float:
        return self.n_sources / float(self.completeness.sum())


def analytic_cov(sn: SurveyNull) -> np.ndarray:
    """Completeness-weighted analytic Cov[D_vec] under the null (geometry + shot noise)."""
    mean = sn.nbar * sn.completeness * (1.0 + sn.geom.pix_vecs @ sn.dkin_central)
    xt_sig_x = sn.geom.design.T @ (mean[:, None] * sn.geom.design)
    cov_theta = sn.geom.xtx_inv @ xt_sig_x @ sn.geom.xtx_inv
    return cov_theta[1:, 1:] / (sn.nbar**2)


def real_counts(name: str, geom: Geometry) -> np.ndarray:
    """Real per-pixel source counts on geom's unmasked pixels (UNBLINDING — touches the sky).

    CatWISE: apply the frozen W1<16.4 headline cut. Quaia: the file is already G<20.0.
    """
    path = CATWISE_FITS if name == "catwise" else QUAIA_FITS
    with fits.open(path) as h:
        d = h[1].data
        l = np.asarray(d["l"], float); b = np.asarray(d["b"], float)
        if name == "catwise":
            sel = np.asarray(d["w1"], float) < 16.4
            l, b = l[sel], b[sel]
    full = np.bincount(hp.ang2pix(geom.nside, l, b, lonlat=True),
                       minlength=hp.nside2npix(geom.nside)).astype(float)
    return full[geom.keep]


def _draw_dkin(rng, x_draw, alpha_pool):
    x = rng.normal(*x_draw)
    a = rng.choice(alpha_pool)
    return d_kin_scalar(x, a) * CMB_APEX_VEC


def run_null_T(sn: SurveyNull, n_mocks: int, seed: int,
               x_draw: tuple | None = None, alpha_pool: np.ndarray | None = None,
               writer=None) -> np.ndarray:
    """Generate n_mocks real-mask nulls; return the excess statistic T per mock.

    Fixed mode (x_draw None): inject sn.dkin_central. Marginalized mode (x_draw=(mu,sigma)):
    draw D_kin per mock from x~Normal(mu,sigma) and alpha~alpha_pool; the residual is always
    measured vs the CENTRAL D_kin, so the D_kin uncertainty widens the null tail.
    """
    rng = np.random.default_rng(seed)
    c = sn.completeness
    base_mean = sn.nbar * c
    T = np.empty(n_mocks)
    for i in range(n_mocks):
        dvec = sn.dkin_central if x_draw is None else _draw_dkin(rng, x_draw, alpha_pool)
        mean = base_mean * (1.0 + sn.geom.pix_vecs @ dvec)
        counts = rng.poisson(np.clip(mean, 0.0, None))
        fit = fit_dipole(counts, sn.geom)
        T[i] = float(np.linalg.norm(fit.vec - sn.dkin_central))
        if writer is not None:
            writer(f"{seed}_{i},{T[i]:.8e}")
    return T
