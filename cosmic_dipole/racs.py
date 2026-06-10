"""RACS-low DR1 arm (ADDITIVE; touches NO frozen file): parse/cache, local-source excision,
masked geometry, and the dipole-protected per-tile + dec-rms templates.

Reuses the frozen quadratic estimator + the A6/A7 dipole-protected deprojection (templates.py)
+ the radio clustering null (radio.py). Blind-safe: counts + non-directional flux/rms statistics
only; NO dipole is taken here. RACS is the unblinded-last arm (frozen A10 amendment df1e02eb).

Mirrors radio.py (NVSS) with RACS specifics:
  * SOUTHERN footprint (occupancy-defined, |b|>10) instead of NVSS's dec>-40;
  * the dominant systematic is the ASKAP per-tile / declination / local-rms variation
    (caveat memory 1ecffe5e), so the external template is per-tile density + per-local-rms
    density (the ASKAP analog of NVSS's single declination template);
  * 2MRS local-source excision + the Wagenveld flux conventions (frozen A10 systematics).
"""

from __future__ import annotations

from pathlib import Path

import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

from .constants import NSIDE

ROOT = Path(__file__).resolve().parent.parent
RACS_CACHE = ROOT / "state" / "racs_parsed.npz"
TWOMRS_CSV = ROOT / "data" / "racs" / "twomrs_table3.csv"

# Frozen RACS selection (A10 deep-cut rule -> fallback 15 mJy; gate state/racs_deepcut_gate.json)
FLUX_MIN_MJY = 15.0
B_CUT_DEG = 10.0
MIN_PIX_OCCUPANCY = 20          # operational southern footprint (drop partial-coverage edges)
N_TILE_MIN = 30                 # min sources to trust a per-tile mean density
N_RMS_BINS = 20                 # per-local-rms density profile bins

# Frozen local-source excision (A10 systematics; Oayda-2024 / Wagenveld-2023 conventions)
EXCISION_RADIUS_ARCSEC = 5.0    # 2MRS cross-match radius
FLUX_CAP_MJY = 1000.0           # excise Ftot > 1000 mJy (bright local/extended)
BRIGHT_MJY = 2500.0             # >2.5 Jy sources
BRIGHT_EXCL_DEG = 0.3           # 0.3 deg exclusion around >2.5 Jy sources

C_KMS = 299792.458


def parse_racs():
    """RA[deg], Dec[deg], Ftot[mJy], Fpk[mJy/beam], Noise[mJy/beam local rms], (l,b)[deg], tile."""
    d = np.load(RACS_CACHE, allow_pickle=True)
    return (d["ra"], d["dec"], d["ftot"], d["fpk"], d["noise"], d["l"], d["b"], d["tile"])


def load_2mrs():
    a = np.genfromtxt(TWOMRS_CSV, delimiter=",", names=True)
    return a["RAJ2000"], a["DEJ2000"], a["cz"]


def local_source_excision(ra, dec, ftot):
    """Boolean keep-mask over the input sources (True = kept). Excises:
      (1) sources within 5" of any 2MRS galaxy (known local z<~0.1 galaxies),
      (2) Ftot > 1000 mJy (bright local/extended), and
      (3) anything within 0.3 deg of a >2.5 Jy source.
    Returns (keep_src, stats)."""
    n = len(ra)
    keep = np.ones(n, bool)
    src = SkyCoord(ra * u.deg, dec * u.deg)

    # (1) 2MRS 5" cross-match
    mra, mdec, _ = load_2mrs()
    cat = SkyCoord(mra * u.deg, mdec * u.deg)
    idx, sep, _ = src.match_to_catalog_sky(cat)
    near_2mrs = sep.arcsec < EXCISION_RADIUS_ARCSEC
    keep &= ~near_2mrs

    # (2) flux cap
    over_cap = ftot > FLUX_CAP_MJY
    keep &= ~over_cap

    # (3) 0.3 deg around >2.5 Jy sources
    bright = ftot > BRIGHT_MJY
    near_bright = np.zeros(n, bool)
    if bright.any():
        bidx, bsep, _ = src.match_to_catalog_sky(src[bright])
        near_bright = bsep.deg < BRIGHT_EXCL_DEG
        near_bright &= ~bright            # don't double-count the bright source itself here
    keep &= ~near_bright
    stats = {
        "n_input": int(n),
        "n_excised_2mrs_5arcsec": int(near_2mrs.sum()),
        "n_excised_fluxcap_1000mJy": int(over_cap.sum()),
        "n_excised_bright_halo_0p3deg": int(near_bright.sum()),
        "n_bright_gt_2p5Jy": int(bright.sum()),
        "n_kept": int(keep.sum()),
        "frac_excised": float(1 - keep.mean()),
    }
    return keep, stats


def build_racs_geometry(nside: int = NSIDE, flux_min: float = FLUX_MIN_MJY,
                        b_cut: float = B_CUT_DEG, excise: bool = True):
    """Return dict with keep-mask, per-kept-pixel counts/dec/rms/tile-id, and excision stats.

    Footprint = pixels with |b|>b_cut AND >= MIN_PIX_OCCUPANCY total (pre-flux-cut) RACS sources
    (the operational southern coverage; excludes partial-coverage edge pixels)."""
    ra, dec, ftot, fpk, noise, l, b, tile = parse_racs()
    npix = hp.nside2npix(nside)
    pix_all = hp.ang2pix(nside, l, b, lonlat=True)
    occ = np.bincount(pix_all, minlength=npix)
    _, plat = hp.pix2ang(nside, np.arange(npix), lonlat=True)
    keep = (np.abs(plat) > b_cut) & (occ >= MIN_PIX_OCCUPANCY)

    # per-pixel local rms (MEAN Noise of ALL sources in pixel; flux-cut-independent proxy).
    # NOTE: the deep-cut gate (scripts/racs_deepcut_gate.py) uses the per-pixel MEDIAN Noise; each
    # consumer is internally consistent (its data and its nulls share the same convention), so the
    # mean-vs-median difference does not bias either. Comment corrected per A10 close-out review nit 1.
    rms_pix = np.full(npix, np.nan)
    sums = np.bincount(pix_all, weights=noise, minlength=npix)
    with np.errstate(invalid="ignore"):
        rms_pix = sums / np.maximum(occ, 1)
    keep &= occ > 0

    # selection + excision
    if excise:
        keep_src, exc_stats = local_source_excision(ra, dec, ftot)
    else:
        keep_src = np.ones(len(ra), bool); exc_stats = {"frac_excised": 0.0}
    sel = (ftot > flux_min) & keep_src
    counts_full = np.bincount(pix_all[sel], minlength=npix).astype(float)

    # per-pixel dominant tile id (modal tile among the pixel's selected sources)
    tile_ids, tile_inv = np.unique(tile, return_inverse=True)
    pix_tile = np.full(npix, -1, int)
    sel_pix = pix_all[sel]; sel_tile = tile_inv[sel]
    order = np.lexsort((sel_tile, sel_pix))
    sp, st = sel_pix[order], sel_tile[order]
    # modal tile per pixel via run-length over sorted (pix,tile)
    if len(sp):
        bounds = np.r_[0, 1 + np.nonzero(np.diff(sp))[0], len(sp)]
        for a, c in zip(bounds[:-1], bounds[1:]):
            seg = st[a:c]
            vals, cnts = np.unique(seg, return_counts=True)
            pix_tile[sp[a]] = vals[np.argmax(cnts)]

    # pixel-center declination (galactic l,b -> icrs dec)
    ipix = np.nonzero(keep)[0]
    pl, pb = hp.pix2ang(nside, ipix, lonlat=True)
    pdec = SkyCoord(pl * u.deg, pb * u.deg, frame="galactic").icrs.dec.deg

    return {
        "keep": keep,
        "counts": counts_full[keep],
        "pdec": pdec,
        "prms": rms_pix[keep],
        "ptile": pix_tile[keep],
        "n_tiles": int(tile_ids.size),
        "N_sources": int(counts_full[keep].sum()),   # footprint analysis sample (pixel-mask conv.)
        "N_selected_allsky": int(sel.sum()),          # all |b|>5 selected (pre-footprint)
        "excision": exc_stats,
        "pb": pb,
    }


def _standardize(x):
    return (x - x.mean()) / x.std()


def tile_template(counts, ptile, n_min: int = N_TILE_MIN) -> np.ndarray:
    """Per-tile mean-density profile (standardized): the ASKAP per-tile systematic analog of the
    NVSS declination template. Pixels in tiles with < n_min sources fall back to the global mean."""
    gmean = counts.mean()
    prof = np.ones(len(counts))
    for t in np.unique(ptile):
        m = ptile == t
        if m.sum() and counts[m].sum() >= n_min:
            prof[m] = counts[m].mean() / gmean
    return _standardize(prof)


def declination_template(counts, pdec, n_bins: int = N_RMS_BINS) -> np.ndarray:
    """Per-declination mean-density profile (standardized): the ASKAP elevation/beam/completeness
    trend with declination (the prompt's 'declination/tile/rms' family; the RACS analog of the
    frozen NVSS declination template radio.declination_template). Quantile-binned over the RACS
    dec range so each bin is equally populated; deprojected at ell>=2 only."""
    edges = np.quantile(pdec, np.linspace(0, 1, n_bins + 1))
    idx = np.clip(np.digitize(pdec, edges) - 1, 0, n_bins - 1)
    gmean = counts.mean()
    prof = np.ones(len(counts))
    for bb in range(n_bins):
        m = idx == bb
        if m.any():
            prof[m] = counts[m].mean() / gmean
    return _standardize(prof)


def rms_template(counts, prms, n_bins: int = N_RMS_BINS) -> np.ndarray:
    """Per-local-rms mean-density profile (standardized): captures the density-vs-local-rms
    coupling the deep-cut gate surfaced (confusion + completeness). Deprojected at ell>=2 only."""
    edges = np.quantile(prms, np.linspace(0, 1, n_bins + 1))
    idx = np.clip(np.digitize(prms, edges) - 1, 0, n_bins - 1)
    gmean = counts.mean()
    prof = np.ones(len(counts))
    for bb in range(n_bins):
        m = idx == bb
        if m.any():
            prof[m] = counts[m].mean() / gmean
    return _standardize(prof)
