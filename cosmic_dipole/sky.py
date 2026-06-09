"""Sky geometry: HEALPix pixel directions, coordinate helpers, and masks.

All maps are treated in Galactic coordinates; HEALPix `lonlat=True` longitude is Galactic l,
latitude is Galactic b. Pixel direction vectors (pix2vec) and direction vectors built from
(l, b) via ang2vec share the same frame, so dot products between them are valid.
"""

from __future__ import annotations

from dataclasses import dataclass

import healpy as hp
import numpy as np

from .constants import GAL_B_CUT_DEG, NSIDE


def lb_to_unitvec(l_deg: float, b_deg: float) -> np.ndarray:
    """Galactic (l, b) in degrees -> unit 3-vector in the HEALPix frame."""
    return np.asarray(hp.ang2vec(l_deg, b_deg, lonlat=True), dtype=float)


def unitvec_to_lb(vec: np.ndarray) -> tuple[float, float]:
    """Unit 3-vector -> Galactic (l, b) in degrees."""
    lon, lat = hp.vec2ang(np.asarray(vec, dtype=float), lonlat=True)
    return float(lon[0] % 360.0), float(lat[0])


def angsep_deg(v1: np.ndarray, v2: np.ndarray) -> float:
    """Angular separation between two 3-vectors, in degrees."""
    a = np.asarray(v1, float)
    b = np.asarray(v2, float)
    cos = np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b))
    return float(np.degrees(np.arccos(np.clip(cos, -1.0, 1.0))))


def build_galactic_mask(nside: int = NSIDE, b_cut_deg: float = GAL_B_CUT_DEG) -> np.ndarray:
    """Boolean keep-mask (True = kept) for the Galactic-plane cut |b| > b_cut_deg."""
    npix = hp.nside2npix(nside)
    _, lat = hp.pix2ang(nside, np.arange(npix), lonlat=True)
    return np.abs(lat) > b_cut_deg


@dataclass(frozen=True)
class Geometry:
    """Precomputed, mask-fixed geometry for the linear count-dipole estimator.

    Holds the unmasked-pixel direction vectors and the cached design-matrix factors so each
    mock fit is a single matrix-vector product (theta = M @ counts).
    """

    nside: int
    keep: np.ndarray          # boolean keep-mask over all npix
    pix_vecs: np.ndarray      # (n_unmasked, 3) unit vectors of kept pixels
    design: np.ndarray        # (n_unmasked, 4) [1, x, y, z]
    xtx_inv: np.ndarray       # (4, 4) (X^T X)^-1
    proj: np.ndarray          # (4, n_unmasked) = (X^T X)^-1 X^T  (theta = proj @ counts)

    @property
    def n_unmasked(self) -> int:
        return int(self.keep.sum())

    @property
    def f_sky(self) -> float:
        return float(self.keep.mean())


def build_geometry(nside: int = NSIDE, b_cut_deg: float = GAL_B_CUT_DEG) -> Geometry:
    """Build the cached estimator geometry for a Galactic |b| > b_cut_deg mask."""
    keep = build_galactic_mask(nside, b_cut_deg)
    ipix = np.nonzero(keep)[0]
    pix_vecs = np.asarray(hp.pix2vec(nside, ipix), dtype=float).T  # (n, 3)
    design = np.column_stack([np.ones(len(ipix)), pix_vecs])        # (n, 4)
    xtx = design.T @ design
    xtx_inv = np.linalg.inv(xtx)
    proj = xtx_inv @ design.T                                       # (4, n)
    return Geometry(nside, keep, pix_vecs, design, xtx_inv, proj)
