#!/usr/bin/env python
"""ADVERSARIAL REVIEW throwaway #2: (a) deep-cut gate check under the gate script's exact
median-rms convention; (b) direct-ell=1 diagnostic stability (per-template breakdown,
collinearity); (c) model-free dec-profile ell=1 for RACS vs NVSS. Blind: no dipole surfaced.
"""
from __future__ import annotations

import json
from pathlib import Path

import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from racs_disq_rederive import (  # noqa: E402  (reviewer's own module)
    B_CUT, FLUX_MIN, MIN_OCC, NPIX, NSIDE, NVSS_DEC_FLOOR, N_BINS, ROOT,
    binned_profile_template, build_nvss, build_racs, dipole_part, lb_vec, orth_against_dipole,
    racs_templates, standardize, vec_lb,
)

D_KIN_RACS = (2 + 0.8646819395671913 * 1.75) * (369.82 / 299792.458)


def frac_profile(counts, key, edges=None, n_bins=N_BINS, quantile=True):
    """Per-bin mean density / global mean - 1 (fractional-density profile map, UNstandardized)."""
    if edges is None:
        edges = np.quantile(key, np.linspace(0, 1, n_bins + 1))
    idx = np.clip(np.digitize(key, edges) - 1, 0, n_bins - 1)
    gmean = counts.mean()
    prof = np.zeros(len(counts))
    for bb in range(n_bins):
        m = idx == bb
        if m.any():
            prof[m] = counts[m].mean() / gmean - 1.0
    return prof


def main():
    out = {}
    g = build_racs()
    counts, pdec, ptile, prms, pv = g["counts"], g["pdec"], g["ptile"], g["prms"], g["pv"]

    # ---------- (a) deep-cut gate, exact median-rms convention ----------
    d = np.load(ROOT / "state/racs_parsed.npz", allow_pickle=True)
    l, b, ftot, noise = d["l"], d["b"], d["ftot"], d["noise"]
    pix = hp.ang2pix(NSIDE, l, b, lonlat=True)
    occ = np.bincount(pix, minlength=NPIX)
    _, plat = hp.pix2ang(NSIDE, np.arange(NPIX), lonlat=True)
    keep = (np.abs(plat) > B_CUT) & (occ >= MIN_OCC)
    rms_med = np.full(NPIX, np.nan)
    order = np.argsort(pix)
    pix_s, noise_s = pix[order], noise[order]
    edges = np.searchsorted(pix_s, np.arange(NPIX + 1))
    for p in np.nonzero(keep)[0]:
        seg = noise_s[edges[p]:edges[p + 1]]
        if seg.size:
            rms_med[p] = np.nanmedian(seg)
    keep &= np.isfinite(rms_med)
    kpix = np.nonzero(keep)[0]
    rms_k = rms_med[kpix]
    relrms = (rms_k - np.median(rms_k)) / np.median(rms_k)
    span = float(np.percentile(relrms, 95) - np.percentile(relrms, 5))
    gate = {}
    for F in (15.0, 12.0, 10.0):
        nk = np.bincount(pix[ftot > F], minlength=NPIX).astype(float)[kpix]
        reldens = nk / nk.mean() - 1.0
        A = np.column_stack([np.ones_like(relrms), relrms])
        coef, *_ = np.linalg.lstsq(A, reldens, rcond=None)
        gate[f"{int(F)}mJy"] = dict(slope=float(coef[1]), swing=float(coef[1] * span))
    out["deepcut_median_convention"] = dict(relspan=span, cuts=gate,
                                            recorded={"15mJy": 0.0896, "12mJy": 0.0783,
                                                      "10mJy": 0.0662})

    # ---------- (b) direct-ell=1 stability ----------
    T, raw = racs_templates(counts, pdec, ptile, prms, pv)
    n = len(counts)
    X = np.column_stack([np.ones(n), pv, T])
    delta = counts / counts.mean() - 1.0
    theta, *_ = np.linalg.lstsq(X, delta, rcond=None)
    tco = theta[4:].copy()
    del theta  # blind
    names = ["dec", "tile", "rms"]
    contribs = {}
    total = np.zeros(3)
    for nm, c, tr in zip(names, tco, raw):
        v = c * dipole_part(tr, pv)
        contribs[nm] = dict(coeff=float(c), raw_l1_mag=float(np.linalg.norm(dipole_part(tr, pv))),
                            contrib_mag=float(np.linalg.norm(v)),
                            contrib_dir=vec_lb(v / np.linalg.norm(v)))
        total += v
    corr = np.corrcoef(np.column_stack(raw).T)
    out["direct_l1"] = dict(
        per_template=contribs,
        template_corr=dict(dec_tile=float(corr[0, 1]), dec_rms=float(corr[0, 2]),
                           tile_rms=float(corr[1, 2])),
        vector_sum_mag=float(np.linalg.norm(total)),
        vector_sum_over_Dkin=float(np.linalg.norm(total) / D_KIN_RACS),
        vector_sum_dir=vec_lb(total / np.linalg.norm(total)),
    )

    # ---------- (c) model-free fractional dec-profile ell=1: RACS vs NVSS ----------
    prof_racs = frac_profile(counts, pdec)
    l1_racs = dipole_part(prof_racs, pv)
    nv = build_nvss()
    edges_nv = np.linspace(NVSS_DEC_FLOOR, 90.0, N_BINS + 1)
    prof_nvss = frac_profile(nv["counts"], nv["pdec"], edges=edges_nv)
    l1_nvss = dipole_part(prof_nvss, nv["pv"])
    out["model_free_dec_profile_l1"] = dict(
        racs_profile_p2p=float(prof_racs.max() - prof_racs.min()),
        racs_l1_mag=float(np.linalg.norm(l1_racs)),
        racs_l1_over_Dkin=float(np.linalg.norm(l1_racs) / D_KIN_RACS),
        racs_l1_dir=vec_lb(l1_racs / np.linalg.norm(l1_racs)),
        nvss_profile_p2p=float(prof_nvss.max() - prof_nvss.min()),
        nvss_l1_mag=float(np.linalg.norm(l1_nvss)),
        nvss_l1_over_Dkin=float(np.linalg.norm(l1_nvss) / 0.004431275019773304),
        nvss_l1_dir=vec_lb(l1_nvss / np.linalg.norm(l1_nvss)),
    )

    (ROOT / "review/racs_disq_followup_out.json").write_text(json.dumps(out, indent=2,
                                                                        default=float))
    print(json.dumps(out, indent=2, default=float))
    print("\n*** No real dipole computed or surfaced. ***")


if __name__ == "__main__":
    main()
