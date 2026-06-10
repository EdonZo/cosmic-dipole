#!/usr/bin/env python
"""STEP 2 -- the FROZEN A10 deep-cut rule (ADDITIVE; blind; NO dipole).

A10 sign-off #1 (df1e02eb) froze the RULE and the METRIC: "adopt the deepest of {15,12,10} mJy
that passes a pre-set rms-uniformity gate (density-vs-local-rms residual-slope bound); fallback
15 mJy". The frozen artifact did NOT pin the numeric slope bound. We pin it HERE, BEFORE looking
at any dipole (the gate is a pure selection-quality screen on rms uniformity -- it cannot be
tuned to the answer), with a physical justification, and report the metric for ALL THREE cuts
regardless of which passes. This is a cite-forward micro-specification of df1e02eb, not a
mutation of any frozen constant.

GATE METRIC (frozen by A10; quantified here): pixelize at Nside=64 over the RACS mask (|b|>10,
RACS footprint = well-occupied pixels). Per pixel: rms_pix = median local rms (Noise column) of
ALL galcut sources in the pixel (a flux-cut-independent sensitivity proxy); n_pix(F) = count of
sources with Ftot>F. Regress relative density (n/<n> - 1) on relative rms ((rms-median)/median)
by OLS. The gate value = the predicted FRACTIONAL density swing across the central rms range
(5th->95th percentile pixel rms) = slope * (relrms_p95 - relrms_p05). A completeness-uniform cut
(well above the local noise floor) has |swing| ~ 0; a cut near the detection floor shows density
rising steeply where rms is low (deeper completeness) -> large |swing|.

PRE-COMMITTED BOUND = 0.05 (5%). Justification (blind to any dipole): the kinematic+excess
dipole is O(1%) in amplitude; a residual rms-driven selection gradient must be controlled well
below the ell>=2 structure the A6/A7 template removes and comfortably below the dipole scale. 5%
is a conservative screen -- loose enough that a genuinely deep, completeness-uniform cut passes,
tight enough that a near-floor cut fails. A stricter 0.03 reference is also reported for
sensitivity; the adopted cut is reported with BOTH so the reader sees the margin.

Usage: PYTHONPATH=. .venv/bin/python scripts/racs_deepcut_gate.py
"""

from __future__ import annotations

import json
from pathlib import Path

import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

from cosmic_dipole.constants import NSIDE

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / "state" / "racs_parsed.npz"
OUT = ROOT / "state" / "racs_deepcut_gate.json"

# --- FROZEN / pre-committed (blind) ---
CUTS_MJY = [15.0, 12.0, 10.0]      # A10 sign-off #1 candidate set (shallow->deep)
B_CUT_DEG = 10.0                   # project galactic mask
GATE_BOUND = 0.05                  # PRE-COMMITTED rms-uniformity bound (fractional density swing)
GATE_BOUND_STRICT = 0.03           # reported sensitivity reference (not the decision bound)
MIN_PIX_OCCUPANCY = 20             # min total galcut sources/pixel -> RACS footprint (drop edges)
RMS_LO_PCTL, RMS_HI_PCTL = 5.0, 95.0
FALLBACK_MJY = 15.0                # A10 fallback (literature-anchored)


def racs_footprint_mask(l, b, nside=NSIDE):
    """Keep pixels with |b|>B_CUT and >= MIN_PIX_OCCUPANCY total galcut sources (operational
    RACS footprint -- excludes partial-coverage edge pixels that would bias the rms relation)."""
    npix = hp.nside2npix(nside)
    pix = hp.ang2pix(nside, l, b, lonlat=True)
    occ = np.bincount(pix, minlength=npix)
    _, plat = hp.pix2ang(nside, np.arange(npix), lonlat=True)
    keep = (np.abs(plat) > B_CUT_DEG) & (occ >= MIN_PIX_OCCUPANCY)
    return keep, pix, occ


def main() -> None:
    d = np.load(CACHE, allow_pickle=True)
    l, b, ftot, noise = d["l"], d["b"], d["ftot"], d["noise"]
    nside = NSIDE
    npix = hp.nside2npix(nside)

    keep, pix, occ = racs_footprint_mask(l, b, nside)
    # per-pixel median local rms from ALL galcut sources (flux-cut-independent sensitivity proxy)
    rms_pix = np.full(npix, np.nan)
    order = np.argsort(pix)
    pix_s, noise_s = pix[order], noise[order]
    edges = np.searchsorted(pix_s, np.arange(npix + 1))
    for p in np.nonzero(keep)[0]:
        seg = noise_s[edges[p]:edges[p + 1]]
        if seg.size:
            rms_pix[p] = np.nanmedian(seg)
    keep &= np.isfinite(rms_pix)

    kpix = np.nonzero(keep)[0]
    rms_k = rms_pix[kpix]
    relrms = (rms_k - np.median(rms_k)) / np.median(rms_k)
    rlo, rhi = np.percentile(relrms, [RMS_LO_PCTL, RMS_HI_PCTL])
    rms_span = float(rhi - rlo)

    results = {}
    for F in CUTS_MJY:
        cut_pix = np.bincount(pix[ftot > F], minlength=npix).astype(float)
        n_k = cut_pix[kpix]
        reldens = n_k / n_k.mean() - 1.0
        # OLS slope of relative density on relative rms
        A = np.column_stack([np.ones_like(relrms), relrms])
        coef, *_ = np.linalg.lstsq(A, reldens, rcond=None)
        slope = float(coef[1])
        swing = float(slope * rms_span)            # fractional density swing across p05->p95 rms
        # slope uncertainty (OLS) for transparency
        resid = reldens - A @ coef
        dof = len(reldens) - 2
        s2 = float(resid @ resid / dof)
        cov = s2 * np.linalg.inv(A.T @ A)
        slope_err = float(np.sqrt(cov[1, 1]))
        results[f"{int(F)}mJy"] = {
            "flux_mJy": F,
            "n_sources_in_mask": int(n_k.sum()),
            "n_pixels": int(len(n_k)),
            "ols_slope_reldens_vs_relrms": slope,
            "ols_slope_err": slope_err,
            "rms_driven_density_swing_p05_p95": swing,
            "abs_swing": abs(swing),
            "pass_bound_0.05": abs(swing) < GATE_BOUND,
            "pass_bound_strict_0.03": abs(swing) < GATE_BOUND_STRICT,
        }

    # adopt the DEEPEST cut (largest index in CUTS_MJY order is shallowest -> reverse) that passes
    deepest_pass = None
    for F in sorted(CUTS_MJY):                      # ascending = deepest first
        if results[f"{int(F)}mJy"]["pass_bound_0.05"]:
            deepest_pass = F
            break
    adopted = deepest_pass if deepest_pass is not None else FALLBACK_MJY

    out = {
        "gate_metric": "fractional source-density swing across p05-p95 local-rms, from OLS slope "
                       "of relative density vs relative rms; cut passes if |swing| < bound",
        "gate_bound_precommitted": GATE_BOUND,
        "gate_bound_strict_reference": GATE_BOUND_STRICT,
        "min_pixel_occupancy": MIN_PIX_OCCUPANCY,
        "b_cut_deg": B_CUT_DEG,
        "nside": nside,
        "n_footprint_pixels": int(keep.sum()),
        "rms_pix_median_mJybeam": float(np.median(rms_k)),
        "rms_relspan_p05_p95": rms_span,
        "cuts": results,
        "deepest_passing_cut_mJy": deepest_pass,
        "fallback_mJy": FALLBACK_MJY,
        "ADOPTED_FLUX_CUT_MJY": adopted,
        "dipole_computed": False,
    }
    OUT.write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
    print(f"\n-> ADOPTED RACS flux cut = {adopted} mJy (deepest passing rms-uniformity gate; "
          f"fallback {FALLBACK_MJY}). Written {OUT}")


if __name__ == "__main__":
    main()
