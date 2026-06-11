#!/usr/bin/env python
"""REVIEWER B: probe the 'linear proxy = LOWER BOUND on nonlinear absorption' assertion.

Stand-in for a more-flexible regression: iterated decile-binned per-template multiplicative
corrections (the eBOSS/'systot'-style nonparametric class; more flexible than a joint linear
fit in each 1-D trend, no interactions). Inject dipoles at the excess amplitude toward e_lock
and CMB; measure retention under (a) linear unprotected weight, (b) binned-flex weight.
Seed 424242 (fresh), N=60. Writes review/d3_dispB_nonlinear_out.json.
"""
import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parent.parent
NSIDE = 64
NPIX = hp.nside2npix(NSIDE)
TEMPLATES = ["EBV", "PSFDEPTH_W1", "STARDENS", "PSFDEPTH_R", "GALDEPTH_G"]
EXCESS = 0.010570300076160067
LMAX, C1 = 191, 1.0e-6
SEED, NMOCK = 424242, 60


def lb2v(l, b):
    lr, br = np.radians(l), np.radians(b)
    return np.array([np.cos(br) * np.cos(lr), np.cos(br) * np.sin(lr), np.sin(br)])


def ang(u, v):
    c = (u @ v) / (np.linalg.norm(u) * np.linalg.norm(v))
    return float(np.degrees(np.arccos(np.clip(c, -1, 1))))


d = np.load(ROOT / "state/desi_parsed.npz")
rpix = hp.ang2pix(NSIDE, d["ran_l"], d["ran_b"], lonlat=True)
ran_map = np.bincount(rpix, weights=d["ran_w"], minlength=NPIX)
full_level = np.percentile(ran_map[ran_map > 0], 95.0)
keep = ran_map / full_level > 0.5
comp = np.minimum((ran_map / full_level)[keep], 1.0)
ipix = np.nonzero(keep)[0]
th, ph = hp.pix2ang(NSIDE, ipix)
pv = np.column_stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
dpix = hp.ang2pix(NSIDE, d["l"], d["b"], lonlat=True)
w_src = np.asarray(d["w"], float)
in_keep = keep[dpix]
n_eff = float(w_src[in_keep].sum() ** 2 / np.sum(w_src[in_keep] ** 2))


def load_template(col):
    full = np.full(hp.nside2npix(256), np.nan)
    for cap in ["N", "S"]:
        with fits.open(ROOT / f"data/desi/QSO_mapprops_healpix_nested_nside256_{cap}.fits",
                       memmap=True) as h:
            c = np.asarray(h[1].data[col], float)
        m = np.isfinite(c)
        take = m & ~np.isfinite(full)
        full[take] = c[take]
        both = m & np.isfinite(full) & ~take
        full[both] = 0.5 * (full[both] + c[both])
    ring = hp.reorder(full, n2r=True)
    deg = hp.ud_grade(ring, NSIDE, order_in="RING", order_out="RING")
    t = deg[keep].copy()
    good = np.isfinite(t)
    t[~good] = np.nanmean(t[good])
    return (t - t.mean()) / t.std()


Tmat = np.column_stack([load_template(c) for c in TEMPLATES])
X1 = np.column_stack([np.ones(len(comp)), pv])
T_orth = np.column_stack([Tmat[:, j] - X1 @ np.linalg.lstsq(X1, Tmat[:, j], rcond=None)[0]
                          for j in range(Tmat.shape[1])])
XFIT = comp[:, None] * np.column_stack([np.ones(len(comp)), pv, T_orth])
qbins = [np.quantile(Tmat[:, j], np.linspace(0, 1, 11)) for j in range(Tmat.shape[1])]
qidx = [np.clip(np.digitize(Tmat[:, j], qbins[j][1:-1]), 0, 9) for j in range(Tmat.shape[1])]


def fit_est(counts):
    theta, *_ = np.linalg.lstsq(XFIT, counts, rcond=None)
    return theta[1:4] / theta[0]


def derive_linear(counts):
    nbar = counts.sum() / comp.sum()
    delta = counts / (nbar * comp) - 1.0
    delta[~np.isfinite(delta)] = 0.0
    X = np.column_stack([np.ones(len(comp)), Tmat])
    sw = np.sqrt(comp)
    coef, *_ = np.linalg.lstsq(X * sw[:, None], delta * sw, rcond=None)
    return np.clip(1.0 / (1.0 + X @ coef), 0.5, 2.0)


def derive_binned_flex(counts, n_iter=2):
    """Iterated decile-binned per-template multiplicative correction (comp-weighted)."""
    w = np.ones(len(comp))
    for _ in range(n_iter):
        for j in range(Tmat.shape[1]):
            cw = counts * w
            nbar = cw.sum() / comp.sum()
            dens = cw / (nbar * comp)
            corr = np.ones(10)
            for b in range(10):
                m = qidx[j] == b
                if m.sum() > 0 and comp[m].sum() > 0:
                    corr[b] = np.average(dens[m], weights=comp[m])
            w = w / corr[qidx[j]]
    return np.clip(w, 0.5, 2.0)


nbar0 = n_eff / comp.sum()
base = nbar0 * comp
cl = np.zeros(LMAX + 1)
cl[1:] = C1 / np.arange(1, LMAX + 1)

OUT = {"seed": SEED, "n_mock": NMOCK}
for dname, dlb in [("e_lock", (224.75019056101777, 19.164941979431873)),
                   ("CMB", (264.021, 48.253))]:
    dvec = EXCESS * lb2v(*dlb)
    rng = np.random.default_rng(SEED)
    rec = {"none": [], "lin": [], "flex": []}
    for _ in range(NMOCK):
        np.random.seed(int(rng.integers(0, 2 ** 31 - 1)))
        dgr = hp.synfast(cl, NSIDE, lmax=LMAX)[keep]
        mean = base * (1.0 + dgr) * (1.0 + pv @ dvec)
        counts = rng.poisson(np.clip(mean, 0.0, None)).astype(float)
        rec["none"].append(fit_est(counts))
        rec["lin"].append(fit_est(counts * derive_linear(counts)))
        rec["flex"].append(fit_est(counts * derive_binned_flex(counts)))
    u = dvec / EXCESS
    row = {}
    for m, arr in rec.items():
        arr = np.array(arr)
        row[m] = {"proj_frac": float(np.median(arr @ u) / EXCESS),
                  "absorb_pct": float(100 * (1 - np.median(arr @ u) / EXCESS)),
                  "apex_deg": ang(np.median(arr, axis=0), dvec)}
    OUT[dname] = row
    print(dname, json.dumps(row, indent=1))

(ROOT / "review/d3_dispB_nonlinear_out.json").write_text(json.dumps(OUT, indent=1))
print("done")
