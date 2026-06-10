#!/usr/bin/env python
"""ADVERSARIAL REVIEW throwaway: independent re-derivation of the RACS declination-leakage
disqualification numbers (state/racs_leakage.json, memory 97546feb) WITHOUT importing any
cosmic_dipole/ module. Reviewer-owned code, reviewer-owned seeds.

BLINDING: the real RACS/NVSS dipole is fit internally only to form residuals; its dipole
components are discarded immediately and never stored or printed. Only systematic-budget
quantities, null statistics, and literature/locked-fiducial projections are surfaced.

Usage: .venv/bin/python review/racs_disq_rederive.py
"""
from __future__ import annotations

import json
from pathlib import Path

import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent.parent
NSIDE = 64
NPIX = hp.nside2npix(NSIDE)
LMAX = 3 * 64 - 1
BETA = 369.82 / 299792.458
CMB_APEX = np.asarray(hp.ang2vec(264.021, 48.253, lonlat=True), float)
C1 = 1.0e-5  # fiducial radio clustering C_ell = C1/ell
REVIEW_SEED = 424242  # reviewer's own master seed (NOT the pipeline's 700013/700014)
N_NULLS = 400

# frozen RACS selection / excision constants (racs.py spec, re-implemented)
FLUX_MIN, B_CUT, MIN_OCC = 15.0, 10.0, 20
N_BINS = 20
N_TILE_MIN = 30
EXC_RAD_ARCSEC, FLUX_CAP, BRIGHT_MJY, BRIGHT_EXCL_DEG = 5.0, 1000.0, 2500.0, 0.3
# NVSS (radio.py spec)
NVSS_DEC_FLOOR = -40.0


def p2(x):
    return 0.5 * (3 * x * x - 1)


def lb_vec(l, b):
    return np.asarray(hp.ang2vec(l, b, lonlat=True), float)


def vec_lb(v):
    lon, lat = hp.vec2ang(np.asarray(v, float), lonlat=True)
    return float(lon[0] % 360.0), float(lat[0])


def ang_deg(a, b):
    c = np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b))
    return float(np.degrees(np.arccos(np.clip(c, -1, 1))))


def radec_to_unit(ra, dec):
    cr, sr = np.cos(np.radians(ra)), np.sin(np.radians(ra))
    cd, sd = np.cos(np.radians(dec)), np.sin(np.radians(dec))
    return np.column_stack([cd * cr, cd * sr, sd])


def chord(theta_deg):
    return 2 * np.sin(np.radians(theta_deg) / 2)


def standardize(x):
    return (x - x.mean()) / x.std()


def orth_against_dipole(t, pv):
    X = np.column_stack([np.ones(len(t)), pv])
    beta, *_ = np.linalg.lstsq(X, t, rcond=None)
    return t - X @ beta


def dipole_part(t, pv):
    """ell=1 coefficients (on x,y,z) of a map t."""
    X = np.column_stack([np.ones(len(t)), pv])
    beta, *_ = np.linalg.lstsq(X, t, rcond=None)
    return beta[1:4]


def binned_profile_template(counts, key, edges_quantile=True, n_bins=N_BINS, edges=None):
    if edges is None:
        edges = np.quantile(key, np.linspace(0, 1, n_bins + 1))
    idx = np.clip(np.digitize(key, edges) - 1, 0, n_bins - 1)
    gmean = counts.mean()
    prof = np.ones(len(counts))
    for bb in range(n_bins):
        m = idx == bb
        if m.any():
            prof[m] = counts[m].mean() / gmean
    return standardize(prof)


# ---------------------------------------------------------------- RACS geometry
def build_racs():
    d = np.load(ROOT / "state/racs_parsed.npz", allow_pickle=True)
    ra, dec, ftot, noise = d["ra"], d["dec"], d["ftot"], d["noise"]
    l, b, tile = d["l"], d["b"], d["tile"]

    # excision, own implementation
    src_u = radec_to_unit(ra, dec)
    m = np.genfromtxt(ROOT / "data/racs/twomrs_table3.csv", delimiter=",", names=True)
    mrs_u = radec_to_unit(m["RAJ2000"], m["DEJ2000"])
    tree = cKDTree(src_u)
    near_2mrs = np.zeros(len(ra), bool)
    for idxs in tree.query_ball_point(mrs_u, r=chord(EXC_RAD_ARCSEC / 3600.0)):
        near_2mrs[idxs] = True
    over_cap = ftot > FLUX_CAP
    bright = ftot > BRIGHT_MJY
    near_bright = np.zeros(len(ra), bool)
    if bright.any():
        for idxs in tree.query_ball_point(src_u[bright], r=chord(BRIGHT_EXCL_DEG)):
            near_bright[idxs] = True
        near_bright &= ~bright
    keep_src = ~(near_2mrs | over_cap | near_bright)
    exc = dict(n_input=int(len(ra)), n_2mrs=int(near_2mrs.sum()), n_cap=int(over_cap.sum()),
               n_halo=int(near_bright.sum()), n_bright=int(bright.sum()),
               n_kept=int(keep_src.sum()))

    pix_all = hp.ang2pix(NSIDE, l, b, lonlat=True)
    occ = np.bincount(pix_all, minlength=NPIX)
    _, plat = hp.pix2ang(NSIDE, np.arange(NPIX), lonlat=True)
    keep = (np.abs(plat) > B_CUT) & (occ >= MIN_OCC)

    rms_pix = np.bincount(pix_all, weights=noise, minlength=NPIX) / np.maximum(occ, 1)

    sel = (ftot > FLUX_MIN) & keep_src
    counts_full = np.bincount(pix_all[sel], minlength=NPIX).astype(float)

    # modal tile per pixel among SELECTED sources
    tile_ids, tile_inv = np.unique(tile, return_inverse=True)
    pix_tile = np.full(NPIX, -1, int)
    sp_all, st_all = pix_all[sel], tile_inv[sel]
    order = np.lexsort((st_all, sp_all))
    sp, st = sp_all[order], st_all[order]
    if len(sp):
        bounds = np.r_[0, 1 + np.nonzero(np.diff(sp))[0], len(sp)]
        for a, c in zip(bounds[:-1], bounds[1:]):
            seg = st[a:c]
            vals, cnts = np.unique(seg, return_counts=True)
            pix_tile[sp[a]] = vals[np.argmax(cnts)]

    ipix = np.nonzero(keep)[0]
    pl, pb = hp.pix2ang(NSIDE, ipix, lonlat=True)
    pdec = SkyCoord(pl * u.deg, pb * u.deg, frame="galactic").icrs.dec.deg
    pv = np.asarray(hp.pix2vec(NSIDE, ipix), float).T
    return dict(keep=keep, counts=counts_full[keep], pdec=pdec, pb=pb, pv=pv,
                prms=rms_pix[keep], ptile=pix_tile[keep], exc=exc,
                ftot_all=ftot, sel=sel, pix_all=pix_all)


def racs_templates(counts, pdec, ptile, prms, pv):
    t_dec = binned_profile_template(counts, pdec)
    gmean = counts.mean()
    prof = np.ones(len(counts))
    for t in np.unique(ptile):
        mm = ptile == t
        if mm.sum() and counts[mm].sum() >= N_TILE_MIN:
            prof[mm] = counts[mm].mean() / gmean
    t_tile = standardize(prof)
    t_rms = binned_profile_template(counts, prms)
    raw = [t_dec, t_tile, t_rms]
    T = np.column_stack([orth_against_dipole(t, pv) for t in raw])
    return T, raw


# ---------------------------------------------------------------- NVSS geometry (R2 spec)
def build_nvss():
    d = np.load(ROOT / "state/nvss_parsed.npz")
    flux, l, b = d["flux"], d["l"], d["b"]
    _, plat = hp.pix2ang(NSIDE, np.arange(NPIX), lonlat=True)
    plon, _ = hp.pix2ang(NSIDE, np.arange(NPIX), lonlat=True)
    pl, pb_all = hp.pix2ang(NSIDE, np.arange(NPIX), lonlat=True)
    pdec_all = SkyCoord(pl * u.deg, pb_all * u.deg, frame="galactic").icrs.dec.deg
    keep = (np.abs(pb_all) > B_CUT) & (pdec_all > NVSS_DEC_FLOOR)
    sel = flux > FLUX_MIN
    counts_full = np.bincount(hp.ang2pix(NSIDE, l[sel], b[sel], lonlat=True),
                              minlength=NPIX).astype(float)
    ipix = np.nonzero(keep)[0]
    pv = np.asarray(hp.pix2vec(NSIDE, ipix), float).T
    pdec = pdec_all[keep]
    pb = pb_all[keep]
    # NVSS dec template: 20 LINEAR bins over [-40, 90]
    edges = np.linspace(NVSS_DEC_FLOOR, 90.0, N_BINS + 1)
    t_dec = binned_profile_template(counts_full[keep], pdec, edges=edges)
    T = orth_against_dipole(t_dec, pv).reshape(-1, 1)
    return dict(counts=counts_full[keep], pdec=pdec, pb=pb, pv=pv, T=T, keep=keep)


# ---------------------------------------------------------------- leakage chain
def leakage_chain(counts, pv, T, pdec, pb):
    """Returns betas (joint), leak vector, per-term leak vectors, and the fit residual.
    The internal dipole is discarded; only theta[4:] (template coeffs) is retained."""
    n = len(counts)
    X = np.column_stack([np.ones(n), pv, T])
    nbar = counts.mean()
    delta = counts / nbar - 1.0
    theta, *_ = np.linalg.lstsq(X, delta, rcond=None)
    resid = delta - X @ theta
    tcoeffs = theta[4:].copy()
    del theta  # blind: internal dipole discarded

    p2d, p2g = p2(np.sin(np.radians(pdec))), p2(np.sin(np.radians(pb)))
    P = np.column_stack([np.ones(n), p2d, p2g])
    c2, *_ = np.linalg.lstsq(P, resid, rcond=None)
    bd, bg = float(c2[1]), float(c2[2])

    def leak_of(Smap):
        th, *_ = np.linalg.lstsq(X, Smap, rcond=None)
        return th[1:4]

    Dl = leak_of(bd * p2d + bg * p2g)
    Dl_dec = leak_of(bd * p2d)
    Dl_gal = leak_of(bg * p2g)
    # univariate-convention slopes (the A4 fitness statistic)
    sd_uni = float(np.polyfit(p2d, resid, 1)[0])
    sg_uni = float(np.polyfit(p2g, resid, 1)[0])
    return dict(beta_dec=bd, beta_gal=bg, D_leak=Dl, D_leak_dec=Dl_dec, D_leak_gal=Dl_gal,
                sd_uni=sd_uni, sg_uni=sg_uni, p2d=p2d, p2g=p2g, X=X, tcoeffs=tcoeffs)


def run_nulls(pv, T, p2d, p2g, nbar, keep, dkin, seed, n_nulls=N_NULLS):
    """Reviewer-seeded clustering-aware nulls: per-mock templated dipole vec (counts space),
    joint-P2 residual betas, and univariate slopes."""
    n = len(pv)
    Xc = np.column_stack([np.ones(n), pv, T])
    Mc = np.linalg.pinv(Xc)                       # counts-space solve
    P = np.column_stack([np.ones(n), p2d, p2g])
    Mp = np.linalg.pinv(P)
    resid_op = np.eye(0)  # placeholder, computed per mock cheaply below
    cl = np.zeros(LMAX + 1)
    cl[1:] = C1 / np.arange(1, LMAX + 1)
    dkv = dkin * CMB_APEX
    boost = 1 + pv @ dkv
    rng = np.random.default_rng(seed)
    vecs = np.empty((n_nulls, 3))
    betas = np.empty((n_nulls, 2))
    unis = np.empty((n_nulls, 2))
    for i in range(n_nulls):
        np.random.seed(int(rng.integers(0, 2**31 - 1)))
        dg = hp.synfast(cl, NSIDE, lmax=LMAX)[keep]
        cc = rng.poisson(np.clip(nbar * (1 + dg) * boost, 0, None)).astype(float)
        th = Mc @ cc
        vecs[i] = th[1:4] / th[0]
        dlt = cc / cc.mean() - 1.0
        thd = Mc @ dlt
        rr = dlt - Xc @ thd
        c2 = Mp @ rr
        betas[i] = c2[1], c2[2]
        unis[i] = np.polyfit(p2d, rr, 1)[0], np.polyfit(p2g, rr, 1)[0]
    return vecs, betas, unis


def main():
    out = {}

    # ---------- RACS ----------
    g = build_racs()
    print(f"[racs] excision: {g['exc']}")
    print(f"[racs] n_unmasked={len(g['counts'])} N_sources={int(g['counts'].sum())}")
    T, raw = racs_templates(g["counts"], g["pdec"], g["ptile"], g["prms"], g["pv"])
    ch = leakage_chain(g["counts"], g["pv"], T, g["pdec"], g["pb"])

    L = float(np.linalg.norm(ch["D_leak"]))
    dir_lb = vec_lb(ch["D_leak"] / L)
    L_dec = float(np.linalg.norm(ch["D_leak_dec"]))
    L_gal = float(np.linalg.norm(ch["D_leak_gal"]))

    x_racs = 0.8646819395671913  # sR3 recorded; independently spot-checked below
    dkin_racs = (2 + x_racs * 1.75) * BETA

    vecs, betas, unis = run_nulls(g["pv"], T, ch["p2d"], ch["p2g"], g["counts"].mean(),
                                  g["keep"], dkin_racs, REVIEW_SEED)
    sigma_D = float(np.sqrt(np.trace(np.cov(vecs.T))))
    sig_bd, sig_bg = betas.std(0, ddof=1)
    z_dec_joint = abs(ch["beta_dec"]) / sig_bd
    z_dec_uni = abs(ch["sd_uni"]) / unis[:, 0].std(ddof=1)
    z_gal_uni = abs(ch["sg_uni"]) / unis[:, 1].std(ddof=1)

    # leakage uncertainty from null beta scatter (L is linear in betas)
    dL_dbd = L_dec / abs(ch["beta_dec"])
    dL_dbg = L_gal / abs(ch["beta_gal"])
    sig_L = float(np.hypot(dL_dbd * sig_bd, dL_dbg * sig_bg))

    # independent x spot-check (integral counts, brighter-side windows)
    ftot = g["ftot_all"]
    xs = []
    for w_dex in (0.3, 0.4, 0.5):
        grid = np.linspace(np.log10(FLUX_MIN), np.log10(FLUX_MIN) + w_dex, 12)
        lgN = np.log10([np.sum(ftot > 10**s) for s in grid])
        xs.append(-np.polyfit(grid, lgN, 1)[0])
    out["x_check"] = dict(windows_dex=[0.3, 0.4, 0.5], x=[float(v) for v in xs],
                          x_recorded=x_racs)

    # reviewer diagnostic: direct ell=1 left in-data by the dipole-protected templates
    direct_l1 = np.zeros(3)
    for coeff, traw in zip(ch["tcoeffs"], raw):
        direct_l1 += coeff * dipole_part(traw, g["pv"])
    direct_l1_mag = float(np.linalg.norm(direct_l1))

    out["RACS"] = dict(
        beta_dec=ch["beta_dec"], beta_gal=ch["beta_gal"],
        L=L, dir_lb=dir_lb, L_dec_term=L_dec, L_gal_term=L_gal,
        sigma_D=sigma_D, sigma_D_recorded=0.005843092974680723,
        D_kin=dkin_racs, L_over_sigmaD=L / sigma_D, L_over_Dkin=L / dkin_racs,
        L_over_0p1Dkin=L / (0.1 * dkin_racs),
        per_axis_sigma=sigma_D / np.sqrt(3), L_per_axis_z=L / (sigma_D / np.sqrt(3)),
        sigma_L=sig_L, L_minus_2sigma=L - 2 * sig_L,
        z_dec_P2_joint=float(z_dec_joint), z_dec_P2_uni=float(z_dec_uni),
        z_gal_P2_uni=float(z_gal_uni),
        direct_l1_template_budget=direct_l1_mag,
        direct_l1_over_Dkin=direct_l1_mag / dkin_racs,
        direct_l1_dir=vec_lb(direct_l1 / direct_l1_mag),
    )

    # ---------- NVSS ----------
    nv = build_nvss()
    nch = leakage_chain(nv["counts"], nv["pv"], nv["T"], nv["pdec"], nv["pb"])
    Ln = float(np.linalg.norm(nch["D_leak"]))
    ndir = vec_lb(nch["D_leak"] / Ln)
    out["NVSS"] = dict(beta_dec=nch["beta_dec"], beta_gal=nch["beta_gal"], L=Ln, dir_lb=ndir)

    # ---------- shared-axis geometry ----------
    ncp = lb_vec(*[float(v) for v in
                   (SkyCoord(ra=0 * u.deg, dec=90 * u.deg).galactic.l.deg,
                    SkyCoord(ra=0 * u.deg, dec=90 * u.deg).galactic.b.deg)])
    Dr, Dn = ch["D_leak"], nch["D_leak"]
    cosrn = float(Dr @ Dn / (L * Ln))
    out["shared"] = dict(
        ncp_lb=vec_lb(ncp),
        racs_polar_frac=float(abs(Dr @ ncp) / L),
        nvss_polar_frac=float(abs(Dn @ ncp) / Ln),
        ang_racs_ncp=ang_deg(Dr, ncp),
        ang_racs_cmb=ang_deg(Dr, CMB_APEX),
        ang_racs_nvss=float(np.degrees(np.arccos(np.clip(cosrn, -1, 1)))),
        cos_racs_nvss=cosrn,
        shared_on_nvss=float(Dr @ Dn / Ln),
        indep_perp=float(np.linalg.norm(Dr - (Dr @ Dn) / Ln**2 * Dn)),
    )
    out["shared"]["perp_over_sigmaD"] = out["shared"]["indep_perp"] / sigma_D

    # ---------- fiducial impact projections (blind-safe: locked/literature numbers only) ----
    # locked NVSS radio dipole (f3ad0dc8): D=0.01530 toward (227.7, 32.8); excess 0.01173
    D_fid = 0.01530 * lb_vec(227.7, 32.8)
    E_fid = 0.01173 * lb_vec(227.7, 32.8)  # excess-scale, same direction (conservative)
    out["fiducial_impact"] = dict(
        tilt_on_locked_radio_dipole_deg=ang_deg(D_fid + ch["D_leak"], D_fid),
        tilt_on_locked_radio_excess_deg=ang_deg(E_fid + ch["D_leak"], E_fid),
        cmb_parallel_component=float(ch["D_leak"] @ CMB_APEX),
        cmb_parallel_over_Dkin=float(ch["D_leak"] @ CMB_APEX) / dkin_racs,
    )

    # ---------- deep-cut gate spot-check (15 mJy, pre-excision, per gate convention) ------
    sel15 = g["ftot_all"] > 15.0
    c15 = np.bincount(g["pix_all"][sel15], minlength=NPIX).astype(float)[g["keep"]]
    reldens = c15 / c15.mean() - 1.0
    relrms = g["prms"] / np.median(g["prms"]) - 1.0
    slope = float(np.polyfit(relrms, reldens, 1)[0])
    span = float(np.quantile(relrms, 0.95) - np.quantile(relrms, 0.05))
    out["deepcut_check_15mJy"] = dict(ols_slope=slope, relspan_p05_p95=span,
                                      swing=slope * span, recorded_slope=0.0696917754158933,
                                      recorded_swing=0.0896187732276994)

    (ROOT / "review/racs_disq_rederive_out.json").write_text(
        json.dumps(out, indent=2, default=float))

    R, S = out["RACS"], out["shared"]
    print("\n=== REVIEWER RE-DERIVATION (independent code + seed) ===")
    print(f"RACS beta_dec={R['beta_dec']:+.6e}  beta_gal={R['beta_gal']:+.6e}")
    print(f"     [recorded +9.415486e-03 / -2.099053e-03]")
    print(f"L_RACS = {R['L']:.6e} toward (l,b)=({R['dir_lb'][0]:.2f},{R['dir_lb'][1]:.2f})")
    print(f"     [recorded 7.311022e-03 toward (302.83,-25.25)]")
    print(f"  dec-term L={R['L_dec_term']:.4e}  gal-term L={R['L_gal_term']:.4e}")
    print(f"sigma_D = {R['sigma_D']:.5e} (recorded 5.84309e-03; reviewer seed, {N_NULLS} mocks)")
    print(f"L/sigma_D = {R['L_over_sigmaD']:.3f} [claimed 1.251]   "
          f"L/D_kin = {R['L_over_Dkin']:.3f} [claimed 1.687]   "
          f"L/(0.1 D_kin) = {R['L_over_0p1Dkin']:.1f} [claimed 16.9]")
    print(f"per-axis coherent bias L/(sigma_D/sqrt3) = {R['L_per_axis_z']:.2f} "
          f"(IR rejected case: 1.30)")
    print(f"sigma_L = {R['sigma_L']:.3e}; L - 2*sigma_L = {R['L_minus_2sigma']:.4e} "
          f"(vs sigma_D {R['sigma_D']:.4e})")
    print(f"fitness z_dec(uni) = {R['z_dec_P2_uni']:.2f} [recorded 4.92]; "
          f"z_gal(uni) = {R['z_gal_P2_uni']:.2f} [recorded 0.90]; "
          f"z_dec(joint) = {R['z_dec_P2_joint']:.2f}")
    print(f"x spot-check (0.3/0.4/0.5 dex windows): "
          f"{[round(v,3) for v in out['x_check']['x']]} [recorded 0.865]")
    print(f"REVIEWER direct-ell=1 template budget (left in-data by design) = "
          f"{R['direct_l1_template_budget']:.3e} = {R['direct_l1_over_Dkin']:.2f} D_kin "
          f"toward ({R['direct_l1_dir'][0]:.1f},{R['direct_l1_dir'][1]:.1f})")
    print(f"\nNVSS L = {out['NVSS']['L']:.4e} toward "
          f"({out['NVSS']['dir_lb'][0]:.2f},{out['NVSS']['dir_lb'][1]:.2f}) "
          f"[recorded 3.995e-04 toward (302.97,-14.18)]")
    print(f"\nangle(L_RACS, L_NVSS) = {S['ang_racs_nvss']:.2f} deg [claimed 11.08]; "
          f"cos = {S['cos_racs_nvss']:.4f} [claimed 0.9814]")
    print(f"RACS polar fraction = {S['racs_polar_frac']:.4f} [claimed 0.99946]; "
          f"NVSS polar fraction = {S['nvss_polar_frac']:.4f} [claimed 0.97456]")
    print(f"angle(L_RACS, NCP) = {S['ang_racs_ncp']:.2f} deg [claimed 178.12]; "
          f"angle(L_RACS, CMB apex) = {S['ang_racs_cmb']:.2f} deg [claimed 81.32]")
    print(f"shared on NVSS dir = {S['shared_on_nvss']:.4e} [claimed 7.1748e-03]; "
          f"indep perp = {S['indep_perp']:.4e} [claimed 1.4046e-03] "
          f"= {S['perp_over_sigmaD']:.3f} sigma_D [claimed 0.240]")
    F = out["fiducial_impact"]
    print(f"\nfiducial impact: tilt on locked radio dipole = "
          f"{F['tilt_on_locked_radio_dipole_deg']:.1f} deg; on excess scale = "
          f"{F['tilt_on_locked_radio_excess_deg']:.1f} deg; CMB-parallel component = "
          f"{F['cmb_parallel_component']:+.3e} ({F['cmb_parallel_over_Dkin']:+.2f} D_kin)")
    D = out["deepcut_check_15mJy"]
    print(f"\ndeep-cut gate check (15 mJy): slope={D['ols_slope']:.4f} "
          f"[recorded 0.0697], swing={D['swing']:.4f} [recorded 0.0896]")
    print("\n*** No real dipole computed or surfaced. ***")


if __name__ == "__main__":
    main()
