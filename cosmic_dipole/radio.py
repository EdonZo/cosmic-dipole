"""Radio (NVSS) arm: parse/cache the catalog, build the masked geometry + declination template.

Reuses the frozen estimator + the A6/A7 dipole-protected deprojection. Blind-safe: counts +
non-directional flux statistics only; no dipole is taken here.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

from .constants import NSIDE
from .surveys import CMB_APEX_VEC, d_kin_scalar  # noqa: F401

ROOT = Path(__file__).resolve().parent.parent
NVSS_DAT = ROOT / "data/nvss/nvss.dat.gz"
NVSS_CACHE = ROOT / "state/nvss_parsed.npz"

# Frozen radio selection (pre-reg fda03001)
FLUX_MIN_MJY = 15.0
B_CUT_DEG = 10.0
DEC_FLOOR_DEG = -40.0
N_DEC_BINS = 20

# Fiducial radio clustering for the null (prescription (a); representative NVSS amplitude from
# the NVSS angular clustering literature, w(theta)~1e-3 at 1deg; C_ell = C1/ell). Refine if needed.
RADIO_CLUST_C1 = 1.0e-5
RADIO_CLUST_SOURCE = "fiducial NVSS clustering, C1=1e-5, C_ell=C1/ell (Blake&Wall 2002 / Overzier 2003 w(theta) scale)"


def fiducial_radio_clustering_cl(lmax: int) -> np.ndarray:
    cl = np.zeros(lmax + 1)
    ell = np.arange(1, lmax + 1)
    cl[1:] = RADIO_CLUST_C1 / ell
    return cl


def parse_nvss():
    """Parse RA[deg], Dec[deg], S1.4[mJy], and Galactic (l,b) from nvss.dat.gz (cached)."""
    if NVSS_CACHE.exists():
        d = np.load(NVSS_CACHE)
        return d["ra"], d["dec"], d["flux"], d["l"], d["b"]
    ra = []; dec = []; flux = []
    with gzip.open(NVSS_DAT, "rt") as f:
        for line in f:
            try:
                rah = int(line[40:42]); ram = int(line[43:45]); ras = float(line[46:51])
                sign = -1.0 if line[52] == "-" else 1.0
                ded = int(line[53:55]); dem = int(line[56:58]); des = float(line[59:63])
                s = float(line[75:83])
            except Exception:
                continue
            ra.append((rah + ram / 60 + ras / 3600) * 15.0)
            dec.append(sign * (ded + dem / 60 + des / 3600)); flux.append(s)
    ra = np.array(ra); dec = np.array(dec); flux = np.array(flux)
    gc = SkyCoord(ra * u.deg, dec * u.deg).galactic
    l = gc.l.deg; b = gc.b.deg
    NVSS_CACHE.parent.mkdir(parents=True, exist_ok=True)
    np.savez(NVSS_CACHE, ra=ra, dec=dec, flux=flux, l=l, b=b)
    return ra, dec, flux, l, b


def build_radio_geometry(nside: int = NSIDE, b_cut: float = B_CUT_DEG,
                         flux_min: float = FLUX_MIN_MJY):
    """Return (keep mask, counts on kept pixels, dec_per_kept_pixel). Mask = |b|>b_cut AND
    within the NVSS footprint (dec > DEC_FLOOR)."""
    ra, dec, flux, l, b = parse_nvss()
    npix = hp.nside2npix(nside)
    # per-pixel declination (pixel centers -> equatorial)
    pl, pb = hp.pix2ang(nside, np.arange(npix), lonlat=True)
    pdec = SkyCoord(pl * u.deg, pb * u.deg, frame="galactic").icrs.dec.deg
    keep = (np.abs(pb) > b_cut) & (pdec > DEC_FLOOR_DEG)
    sel = (flux > flux_min)
    counts_full = np.bincount(hp.ang2pix(nside, l[sel], b[sel], lonlat=True),
                              minlength=npix).astype(float)
    return keep, counts_full[keep], pdec[keep]


def declination_template(counts, pdec_kept, n_bins: int = N_DEC_BINS) -> np.ndarray:
    """External declination-depth profile: standardized per-declination-bin mean density."""
    edges = np.linspace(DEC_FLOOR_DEG, 90.0, n_bins + 1)
    idx = np.clip(np.digitize(pdec_kept, edges) - 1, 0, n_bins - 1)
    gmean = counts.mean()
    prof = np.ones(len(counts))
    for bb in range(n_bins):
        m = idx == bb
        if m.any():
            prof[m] = counts[m].mean() / gmean
    return (prof - prof.mean()) / prof.std()
