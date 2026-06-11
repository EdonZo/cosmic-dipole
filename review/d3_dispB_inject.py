#!/usr/bin/env python
"""REVIEWER B independent injection-recovery (claim 1 stress-test).

PART A: exact reproduction of the recompute certification cell e_lock|excess
        (cell_idx=4 -> seed 230601+4000=234601, N=200) with MY OWN estimator/weight code.
PART B: claim-1 (c2228a52 "9-31% absorption") re-run with a DIFFERENT seed (777013),
        dirs {CMB, e_lock, NGP, off-axis} x amps {D_kin, excess}, N=120.
Writes review/d3_dispB_inject_out.json.
"""
import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
NSIDE = 64
NPIX = hp.nside2npix(NSIDE)
TEMPLATES = ["EBV", "PSFDEPTH_W1", "STARDENS", "PSFDEPTH_R", "GALDEPTH_G"]
WSYS_CLIP = (0.5, 2.0)
D_KIN_DESI = 0.0029065033373535873
EXCESS = 0.010570300076160067
LMAX = 191
C1 = 1.0e-6


def lb2v(l, b):
    lr, br = np.radians(l), np.radians(b)
    return np.array([np.cos(br) * np.cos(lr), np.cos(br) * np.sin(lr), np.sin(br)])


def ang(u, v):
    c = (u @ v) / (np.linalg.norm(u) * np.linalg.norm(v))
    return float(np.degrees(np.arccos(np.clip(c, -1, 1))))


# geometry + templates (same own-code build as d3_dispB_rederive.py)
from astropy.io import fits  # noqa: E402

d = np.load(ROOT / "state/desi_parsed.npz")
rpix = hp.ang2pix(NSIDE, d["ran_l"], d["ran_b"], lonlat=True)
ran_map = np.bincount(rpix, weights=d["ran_w"], minlength=NPIX)
full_level = np.percentile(ran_map[ran_map > 0], 95.0)
frac = ran_map / full_level
keep = frac > 0.5
comp = np.minimum(frac[keep], 1.0)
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


def orth_dipole(t):
    beta, *_ = np.linalg.lstsq(X1, t, rcond=None)
    return t - X1 @ beta


T_orth = np.column_stack([orth_dipole(Tmat[:, j]) for j in range(Tmat.shape[1])])
XFIT = comp[:, None] * np.column_stack([np.ones(len(comp)), pv, T_orth])


def fit_est(counts):
    theta, *_ = np.linalg.lstsq(XFIT, counts, rcond=None)
    return theta[1:4] / theta[0]


def derive_wsys(counts, protect):
    nbar = counts.sum() / comp.sum()
    delta = counts / (nbar * comp) - 1.0
    delta[~np.isfinite(delta)] = 0.0
    T = T_orth if protect else Tmat
    X = np.column_stack([np.ones(len(comp)), T])
    sw = np.sqrt(comp)
    coef, *_ = np.linalg.lstsq(X * sw[:, None], delta * sw, rcond=None)
    return np.clip(1.0 / (1.0 + X @ coef), *WSYS_CLIP)


def strip_ell1(field):
    beta, *_ = np.linalg.lstsq(X1, field, rcond=None)
    return field - pv @ beta[1:4]


nbar = n_eff / comp.sum()
base = nbar * comp
cl = np.zeros(LMAX + 1)
cl[1:] = C1 / np.arange(1, LMAX + 1)

DIRS = {"CMB": (264.021, 48.253), "e_lock": (224.75019056101777, 19.164941979431873),
        "NGP": (0.0, 90.0), "off-axis": (330.0, -60.0)}


def run_cell(dvec, n_mock, seed, methods=("none", "unprot", "linprot", "stripL1")):
    rng = np.random.default_rng(seed)
    rec = {m: [] for m in methods}
    for _ in range(n_mock):
        np.random.seed(int(rng.integers(0, 2 ** 31 - 1)))
        dgr = hp.synfast(cl, NSIDE, lmax=LMAX)[keep]
        mean = base * (1.0 + dgr) * (1.0 + pv @ dvec)
        counts = rng.poisson(np.clip(mean, 0.0, None)).astype(float)
        if "none" in methods:
            rec["none"].append(fit_est(counts))
        w_un = derive_wsys(counts, protect=False)
        if "unprot" in methods:
            rec["unprot"].append(fit_est(counts * w_un))
        if "linprot" in methods:
            w_pr = derive_wsys(counts, protect=True)
            rec["linprot"].append(fit_est(counts * w_pr))
        if "stripL1" in methods:
            rec["stripL1"].append(fit_est(counts * strip_ell1(w_un.copy())))
    return {m: np.array(v) for m, v in rec.items()}


def summarize(rc, dvec, amp):
    out = {}
    for m, arr in rc.items():
        med = np.median(arr, axis=0)
        if amp > 0:
            u = dvec / amp
            out[m] = {"proj_frac": float(np.median(arr @ u) / amp),
                      "absorb_pct": float(100 * (1 - np.median(arr @ u) / amp)),
                      "apex_deg": ang(med, dvec)}
        else:
            out[m] = {"resid_amp": float(np.linalg.norm(med))}
    return out


RES = {"n_eff": n_eff, "nbar": nbar}

# ---- PART A: exact reproduction of recompute cert cell 4 (e_lock | excess, seed 234601)
dvec = EXCESS * lb2v(*DIRS["e_lock"])
rcA = run_cell(dvec, 200, 230601 + 4000)
RES["partA_exact_repro_elock_excess_seed234601"] = summarize(rcA, dvec, EXCESS)
RES["partA_recorded"] = {
    "none": {"proj_frac": 1.0110871499815832, "apex_deg": 2.368283254816701},
    "unprot": {"proj_frac": 0.6887629978925724, "apex_deg": 9.241376587851905},
    "linprot": {"proj_frac": 1.0113414938570218, "apex_deg": 2.3636341158001546},
    "stripL1": {"proj_frac": 1.0105828128159078, "apex_deg": 2.279939653632691}}
print("PART A (seed 234601, N=200) mine vs recorded:")
for m in ["none", "unprot", "linprot", "stripL1"]:
    a = RES["partA_exact_repro_elock_excess_seed234601"][m]
    b = RES["partA_recorded"][m]
    print(f"  {m:>8}: proj {a['proj_frac']:.10f} vs {b['proj_frac']:.10f} | "
          f"apex {a['apex_deg']:.6f} vs {b['apex_deg']:.6f}")

# ---- PART B: different-seed claim-1 grid
SEED_B = 777013
NB = 120
grid = {}
for dname, dlb in DIRS.items():
    u = lb2v(*dlb)
    for amp in [D_KIN_DESI, EXCESS]:
        dvec = amp * u
        rc = run_cell(dvec, NB, SEED_B + hash((dname, round(amp, 7))) % 100000)
        key = f"{dname}|{amp:.5f}"
        grid[key] = summarize(rc, dvec, amp)
        g = grid[key]
        print(f"  B {key:>20}: unprot absorb={g['unprot']['absorb_pct']:+.1f}% "
              f"apex={g['unprot']['apex_deg']:.1f} | linprot {g['linprot']['absorb_pct']:+.1f}% | "
              f"stripL1 {g['stripL1']['absorb_pct']:+.1f}% | none {g['none']['absorb_pct']:+.1f}%")
RES["partB_seed"] = SEED_B
RES["partB_nmock"] = NB
RES["partB_grid"] = grid

(ROOT / "review/d3_dispB_inject_out.json").write_text(json.dumps(RES, indent=1, default=float))
print("done -> review/d3_dispB_inject_out.json")
