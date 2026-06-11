"""DESI DR1 QSO LSS arm (ADDITIVE; touches NO frozen file). D2 build, frozen A11 (0d7db6a7).

Third arm of the Ellis-Baldwin matter-dipole test. Spectroscopic-optical QSOs, 0.8<z<3.0
(excises the local-LSS dipole the cross-wavelength logic cannot reject). Mirrors radio.py /
racs.py: parse/cache -> masked geometry from the real randoms -> imaging-systematics templates
(A6/A7 dipole-protected) -> NGC/SGC cap structure -> clustering-aware nulls. UNBLINDED-LAST.

BLIND-SAFE: counts, weights, redshifts, number-count slopes, latitude profiles, template ell=1
geometry only. ``fit_dipole`` is NEVER called on the real DESI map here (no DESI dipole / ell=1
moment / Gate-D / joint is computed this session). The clustering null fits the dipole on MOCKS
only.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u

from .constants import NSIDE
from .surveys import CMB_APEX_VEC, SurveyNull, make_geometry, d_kin_scalar  # noqa: F401

ROOT = Path(__file__).resolve().parent.parent
DESI_DIR = ROOT / "data" / "desi"
CACHE = ROOT / "state" / "desi_parsed.npz"

# Frozen A11 sample (decision 1)
ZMIN, ZMAX = 0.8, 3.0
HPMAP_NSIDE = 256  # native hpmaps resolution (nested)

# QSO target selection faint limit (Chaussidon+2023: 16.5 < r < 23); x measured at this limit.
R_FAINT_LIMIT = 23.0
R_BRIGHT_LIMIT = 16.5

# DECam g,r,z effective wavelengths [Angstrom] for the optical spectral index alpha_opt
# (S_nu ~ nu^-alpha; nanomaggie fluxes are AB f_nu). Effective wavelengths from the DECam/Legacy
# Surveys filter curves (Dey+2019).
LAM_G, LAM_R, LAM_Z = 4730.0, 6415.0, 9260.0  # Angstrom

# Footprint from the random coverage map. Fractional per-pixel coverage = ran_count / P95(ran_count)
# (P95 ~ the fully-covered level, robust to clustering-over-dense pixels). Keep pixels at least
# half-covered (standard DESI footprint definition); use the coverage as the per-pixel completeness
# weight. The effective area = sum(min(coverage,1)) * pixarea reproduces the published 7249 deg^2.
COVERAGE_KEEP_FRAC = 0.5
COVERAGE_FULL_PCTILE = 95.0

# Fiducial QSO angular clustering for the null (prescription (a); power-calc C1 grid central).
# C_ell = C1/ell. DESI QSO clustering amplitude (DESI 2024 II / Chaussidon+2023 scale).
DESI_CLUST_C1 = 1.0e-6
DESI_CLUST_SOURCE = "power-calc central C1=1e-6 (grid 0.5e-6..2e-6); C_ell=C1/ell"


def _gal(ra, dec):
    g = SkyCoord(np.asarray(ra) * u.deg, np.asarray(dec) * u.deg).galactic
    return g.l.deg, g.b.deg


def parse_desi(force: bool = False):
    """Parse + cache the DESI clustering sample (both caps, 0.8<z<3.0), the matched randoms, and
    the per-object imaging properties joined from the full catalogue by TARGETID. Blind-safe.

    Cache arrays (per kept data source unless noted):
      l,b,z, w (WEIGHT), w_sys (WEIGHT_SYS imaging), w_comp (WEIGHT_COMP), photsys ('N'/'S' as 0/1)
      rmag (dereddened r), alpha_opt (per-source optical spectral index), w1_nmgy (FLUX_W1 dered)
      ran_l, ran_b, ran_w  (randoms, 0.8<z<3.0)
    """
    if CACHE.exists() and not force:
        d = np.load(CACHE, allow_pickle=False)
        return {k: d[k] for k in d.files}

    # --- clustering data (NGC+SGC) ---
    dl, db, dz, dw, dwsys, dwcomp, dphot, dtid = ([] for _ in range(8))
    for fn in ["QSO_NGC_clustering.dat.fits", "QSO_SGC_clustering.dat.fits"]:
        with fits.open(DESI_DIR / fn, memmap=True) as h:
            t = h[1].data
            z = np.asarray(t["Z"], float)
            sel = (z > ZMIN) & (z < ZMAX)
            ra = np.asarray(t["RA"], float)[sel]; dec = np.asarray(t["DEC"], float)[sel]
            l, b = _gal(ra, dec)
            dl.append(l); db.append(b); dz.append(z[sel])
            dw.append(np.asarray(t["WEIGHT"], float)[sel])
            dwsys.append(np.asarray(t["WEIGHT_SYS"], float)[sel])
            dwcomp.append(np.asarray(t["WEIGHT_COMP"], float)[sel])
            dphot.append((np.asarray(t["PHOTSYS"]) == "N").astype(np.int8)[sel])
            dtid.append(np.asarray(t["TARGETID"], np.int64)[sel])
    l = np.concatenate(dl); b = np.concatenate(db); z = np.concatenate(dz)
    w = np.concatenate(dw); w_sys = np.concatenate(dwsys); w_comp = np.concatenate(dwcomp)
    photsys = np.concatenate(dphot); tid = np.concatenate(dtid)

    # --- imaging join from the full catalogue (FLUX_G/R/Z + MW_TRANSMISSION + FLUX_W1) ---
    with fits.open(DESI_DIR / "QSO_full_HPmapcut.dat.fits", memmap=True) as h:
        f = h[1].data
        ftid = np.asarray(f["TARGETID"], np.int64)
        fg = np.asarray(f["FLUX_G"], float); fr = np.asarray(f["FLUX_R"], float)
        fz = np.asarray(f["FLUX_Z"], float); fw1 = np.asarray(f["FLUX_W1"], float)
        mg = np.asarray(f["MW_TRANSMISSION_G"], float); mr = np.asarray(f["MW_TRANSMISSION_R"], float)
        mz = np.asarray(f["MW_TRANSMISSION_Z"], float); mw1 = np.asarray(f["MW_TRANSMISSION_W1"], float)
    order = np.argsort(ftid)
    pos = np.searchsorted(ftid[order], tid)
    pos = np.clip(pos, 0, len(ftid) - 1)
    idx = order[pos]
    matched = ftid[idx] == tid
    # dereddened fluxes (nanomaggies)
    gflux = np.where(matched, fg[idx] / np.where(mg[idx] > 0, mg[idx], np.nan), np.nan)
    rflux = np.where(matched, fr[idx] / np.where(mr[idx] > 0, mr[idx], np.nan), np.nan)
    zflux = np.where(matched, fz[idx] / np.where(mz[idx] > 0, mz[idx], np.nan), np.nan)
    w1flux = np.where(matched, fw1[idx] / np.where(mw1[idx] > 0, mw1[idx], np.nan), np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        rmag = 22.5 - 2.5 * np.log10(rflux)
        # optical alpha: f_nu ~ nu^-alpha; fit log10(flux) vs log10(nu) over g,r,z; slope=-alpha
        nu = np.array([2.99792458e18 / LAM_G, 2.99792458e18 / LAM_R, 2.99792458e18 / LAM_Z])  # Hz
        logn = np.log10(nu)
        F = np.vstack([gflux, rflux, zflux])  # (3, N)
        logF = np.log10(np.where(F > 0, F, np.nan))
        xm = logn - logn.mean()
        slope = np.nansum(xm[:, None] * (logF - np.nanmean(logF, axis=0)), axis=0) / np.sum(xm**2)
        alpha_opt = -slope

    # --- randoms (0.8<z<3.0), both caps ---
    rl, rb, rw = [], [], []
    for fn in ["QSO_NGC_0_clustering.ran.fits", "QSO_SGC_0_clustering.ran.fits"]:
        with fits.open(DESI_DIR / fn, memmap=True) as h:
            t = h[1].data
            rz = np.asarray(t["Z"], float)
            sel = (rz > ZMIN) & (rz < ZMAX)
            ra = np.asarray(t["RA"], float)[sel]; dec = np.asarray(t["DEC"], float)[sel]
            ll, bb = _gal(ra, dec)
            rl.append(ll); rb.append(bb); rw.append(np.asarray(t["WEIGHT"], float)[sel])
    ran_l = np.concatenate(rl); ran_b = np.concatenate(rb); ran_w = np.concatenate(rw)

    CACHE.parent.mkdir(parents=True, exist_ok=True)
    np.savez(CACHE, l=l, b=b, z=z, w=w, w_sys=w_sys, w_comp=w_comp, photsys=photsys,
             rmag=rmag.astype(np.float32), alpha_opt=alpha_opt.astype(np.float32),
             w1_nmgy=w1flux.astype(np.float32), matched=matched,
             ran_l=ran_l, ran_b=ran_b, ran_w=ran_w)
    d = np.load(CACHE, allow_pickle=False)
    return {k: d[k] for k in d.files}


@dataclass(frozen=True)
class DesiGeometry:
    geom: object                  # cosmic_dipole.sky.Geometry (completeness-weighted)
    keep: np.ndarray              # boolean keep-mask over npix
    completeness: np.ndarray      # per kept pixel (random-derived angular selection, normalized)
    counts_w: np.ndarray          # LSS-weighted data counts per kept pixel  (BLIND -- monopole only used)
    counts_raw: np.ndarray        # unweighted data counts per kept pixel
    pdec: np.ndarray              # pixel-center declination [deg] per kept pixel (equatorial/cap frame)
    photsys_pix: np.ndarray       # per kept pixel: fraction of sources in the N cap (cap structure)
    n_eff: float                  # effective N for shot noise = (sum w)^2 / sum w^2
    n_sources: int                # raw source count in footprint


def build_desi_geometry(nside: int = NSIDE, force: bool = False) -> DesiGeometry:
    """Real-footprint, completeness-weighted DESI geometry from the randoms. Blind-safe."""
    d = parse_desi(force=force)
    npix = hp.nside2npix(nside)
    # angular selection from randoms (weighted random density = footprint x completeness)
    rpix = hp.ang2pix(nside, d["ran_l"], d["ran_b"], lonlat=True)
    ran_map = np.bincount(rpix, weights=d["ran_w"], minlength=npix)
    in_foot = ran_map > 0
    full_level = np.percentile(ran_map[in_foot], COVERAGE_FULL_PCTILE)
    frac_cov = ran_map / full_level                         # fractional per-pixel coverage
    keep = frac_cov > COVERAGE_KEEP_FRAC                     # half-covered footprint
    completeness_full = np.zeros(npix)
    completeness_full[keep] = np.minimum(frac_cov[keep], 1.0)

    # data counts (weighted + raw) on kept pixels
    dpix = hp.ang2pix(nside, d["l"], d["b"], lonlat=True)
    counts_w_full = np.bincount(dpix, weights=d["w"], minlength=npix)
    counts_raw_full = np.bincount(dpix, minlength=npix).astype(float)
    # per-pixel N-cap fraction (cap structure)
    ncap_full = np.bincount(dpix, weights=d["photsys"].astype(float), minlength=npix)
    with np.errstate(invalid="ignore", divide="ignore"):
        photsys_pix = np.where(counts_raw_full > 0, ncap_full / counts_raw_full, np.nan)

    geom, comp = make_geometry(keep, completeness=completeness_full, nside=nside)
    ipix = np.nonzero(keep)[0]
    pl, pb = hp.pix2ang(nside, ipix, lonlat=True)
    pdec = SkyCoord(pl * u.deg, pb * u.deg, frame="galactic").icrs.dec.deg

    # effective N for shot noise over the FOOTPRINT sources only (kept pixels), not the full
    # pre-footprint sample (review fix: the all-source n_eff made the injrec nbar ~6% optimistic).
    w = d["w"][keep[dpix]]
    n_eff = float(w.sum() ** 2 / np.sum(w ** 2))
    return DesiGeometry(
        geom=geom, keep=keep, completeness=comp,
        counts_w=counts_w_full[keep], counts_raw=counts_raw_full[keep],
        pdec=pdec, photsys_pix=photsys_pix[keep],
        n_eff=n_eff, n_sources=int(counts_raw_full[keep].sum()),
    )


def fiducial_desi_clustering_cl(lmax: int) -> np.ndarray:
    cl = np.zeros(lmax + 1)
    ell = np.arange(1, lmax + 1)
    cl[1:] = DESI_CLUST_C1 / ell
    return cl


def cap_axis_vec(dg: DesiGeometry) -> np.ndarray:
    """Unit galactic 3-vector of the NGC/SGC cap-offset axis b_cap: the dipole direction induced
    by a uniform fractional density offset between the N and S photometric caps. = the ell=1
    projection of the per-pixel N-cap indicator (the cap geometry; non-directional re the data
    dipole -- it is a fixed footprint property)."""
    pv = dg.geom.pix_vecs
    cap = np.where(np.isfinite(dg.photsys_pix), dg.photsys_pix, 0.0)  # ~1 in N, ~0 in S
    # ell=1 component of the cap indicator on the footprint (dipole-protected design)
    X = np.column_stack([np.ones(len(cap)), pv])
    beta, *_ = np.linalg.lstsq(X * dg.completeness[:, None], cap * dg.completeness, rcond=None)
    v = beta[1:4]
    n = np.linalg.norm(v)
    return v / n if n > 0 else v


def catwise_phys_template_on_desi(colname: str, keep: np.ndarray, nside: int = NSIDE) -> np.ndarray:
    """Reproject a CatWISE physical systematic (e.g. 'ebv' extinction, 'w1cov' W1 depth-of-
    coverage -- the A6/A7 template family) onto the DESI footprint: bin ALL CatWISE W1<16.4
    sources to per-pixel means, evaluate on the DESI kept pixels, mean-fill the |b|<30 region
    where CatWISE has no coverage, then standardize. Used by the c_WISE transfer gate to test
    whether the CatWISE selection systematic is present in the DESI density (the transfer)."""
    from .surveys import CATWISE_FITS
    with fits.open(CATWISE_FITS) as h:
        d = h[1].data
        sel = np.asarray(d["w1"], float) < 16.4
        l = np.asarray(d["l"], float)[sel]; b = np.asarray(d["b"], float)[sel]
        val = np.asarray(d[colname], float)[sel]
    npix = hp.nside2npix(nside)
    pix = hp.ang2pix(nside, l, b, lonlat=True)
    ssum = np.bincount(pix, weights=val, minlength=npix)
    cnt = np.bincount(pix, minlength=npix)
    mean = np.full(npix, np.nan)
    nz = cnt > 0
    mean[nz] = ssum[nz] / cnt[nz]
    t = mean[keep]
    good = np.isfinite(t)
    t = t.copy()
    t[~good] = np.nanmean(t[good])   # mean-fill the |b|<30 DESI pixels (no CatWISE coverage)
    return (t - t.mean()) / t.std()


def load_hpmap_template(colname: str, keep: np.ndarray, completeness: np.ndarray,
                        nside: int = NSIDE) -> np.ndarray:
    """Per-kept-pixel imaging-systematics template from the DESI hpmaps (N+S merged, degraded to
    `nside`), standardized. Used as an A6/A7 dipole-protected deprojection regressor / c_WISE
    regressor (e.g. colname='PSFDEPTH_W1' = unWISE W1-depth; 'EBV')."""
    full = np.full(hp.nside2npix(HPMAP_NSIDE), np.nan)
    for cap in ["N", "S"]:
        with fits.open(DESI_DIR / f"QSO_mapprops_healpix_nested_nside256_{cap}.fits", memmap=True) as h:
            col = np.asarray(h[1].data[colname], float)  # nested, npix256
        m = np.isfinite(col)
        # merge: take the cap that has coverage (S dominates; N fills the north)
        take = m & ~np.isfinite(full)
        full[take] = col[take]
        # where both exist, average (overlap is negligible for N/S photometric split)
        both = m & np.isfinite(full) & ~take
        full[both] = 0.5 * (full[both] + col[both])
    # nested(256) -> ring(nside)
    full_ring = hp.reorder(full, n2r=True)
    deg = hp.ud_grade(full_ring, nside, order_in="RING", order_out="RING")
    t = deg[keep]
    # fill any NaN on kept pixels with the footprint mean, then standardize
    good = np.isfinite(t)
    if not good.all():
        t = t.copy(); t[~good] = np.nanmean(t[good])
    return (t - t.mean()) / t.std()
