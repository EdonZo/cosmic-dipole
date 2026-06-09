#!/usr/bin/env python
"""JOINT UNBLINDING: compute the real IR (CatWISE) + radio (NVSS) dipoles and apply the frozen
IR-vs-radio cross-check (fda03001 + A9). This is the arc's terminal measurement."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.constants import N_MOCKS_FLOOR  # noqa: E402
from cosmic_dipole.radio import (  # noqa: E402
    build_radio_geometry, declination_template, fiducial_radio_clustering_cl,
)
from cosmic_dipole.sky import angsep_deg, lb_to_unitvec, unitvec_to_lb  # noqa: E402
from cosmic_dipole.surveys import (  # noqa: E402
    CMB_APEX_VEC, SurveyNull, d_kin_scalar, ecliptic_depth_selection, fiducial_clustering_cl,
    make_geometry, real_counts, reconstruct_catwise_mask,
)
from cosmic_dipole.templates import (  # noqa: E402
    catwise_ebv_template, catwise_w1cov_template, fit_dipole_templated,
    orthogonalize_against_dipole,
)

ROOT = Path(__file__).resolve().parent.parent
LMAX = 3 * 64 - 1
RADIO_ALPHA = 0.75


def build_ir():
    a3 = json.load(open(ROOT / "state/x_alpha_dkin_a3.json"))["catwise"]
    geom, comp = make_geometry(reconstruct_catwise_mask(), None)
    counts = real_counts("catwise", geom)
    pv = geom.pix_vecs
    T = np.column_stack([orthogonalize_against_dipole(catwise_ebv_template(geom), pv),
                         orthogonalize_against_dipole(catwise_w1cov_template(geom), pv)])
    dkv = d_kin_scalar(a3["x_central"], a3["alpha"]["median"]) * CMB_APEX_VEC
    sn = SurveyNull("catwise", geom, comp, int(counts.sum()), dkv)
    return sn, counts, T, fiducial_clustering_cl(LMAX)


def build_radio():
    keep, counts, pdec = build_radio_geometry()
    geom, comp = make_geometry(keep, None)
    T = orthogonalize_against_dipole(declination_template(counts, pdec), geom.pix_vecs).reshape(-1, 1)
    dkv = d_kin_scalar(0.9098, RADIO_ALPHA) * CMB_APEX_VEC
    sn = SurveyNull("nvss", geom, comp, int(counts.sum()), dkv)
    return sn, counts, T, fiducial_radio_clustering_cl(LMAX)


def _mock(sn, dvec, cl, rng):
    np.random.seed(int(rng.integers(0, 2**31 - 1)))
    dg = hp.synfast(cl, sn.geom.nside, lmax=len(cl) - 1)[sn.geom.keep]
    return rng.poisson(np.clip(sn.nbar * sn.completeness * (1 + dg) * (1 + sn.geom.pix_vecs @ dvec), 0, None))


def measure(sn, counts, T, cl, seed):
    """Fit the real dipole; significance vs clustering-aware nulls; apex error by injecting the
    measured vector into mocks and taking the apex-scatter."""
    R = fit_dipole_templated(counts, sn.geom.pix_vecs, sn.completeness, T)
    vec, amp = R["vec"], R["amp_raw"]
    Tobs = float(np.linalg.norm(vec - sn.dkin_central))
    rng = np.random.default_rng(seed)
    Tn = np.array([np.linalg.norm(fit_dipole_templated(_mock(sn, sn.dkin_central, cl, rng),
                  sn.geom.pix_vecs, sn.completeness, T)["vec"] - sn.dkin_central) for _ in range(N_MOCKS_FLOOR)])
    frac = (Tn >= Tobs).mean()
    sig = float(stats.norm.isf(max(frac, 1.0 / (10 * N_MOCKS_FLOOR))))
    # apex error: inject the measured vector, refit, apex scatter (68th pct)
    rng2 = np.random.default_rng(seed + 1)
    seps = np.array([angsep_deg(fit_dipole_templated(_mock(sn, vec, cl, rng2),
                    sn.geom.pix_vecs, sn.completeness, T)["vec"], vec) for _ in range(400)])
    apex_err = float(np.percentile(seps, 68))
    return {"vec": vec, "amp": amp, "lb": unitvec_to_lb(vec), "excess_T": Tobs,
            "sigma": sig, "frac_ge": float(frac), "apex_err_stat": apex_err,
            "Dkin": float(np.linalg.norm(sn.dkin_central))}


def main():
    leak = json.load(open(ROOT / "state/s13_leakage.json"))
    L = leak["leakage_L"]; Lvec = L * lb_to_unitvec(*leak["leakage_dir_lb"])

    print("=== STEP 1: RADIO (NVSS) dipole ===")
    rs, rc, rT, rcl = build_radio()
    R = measure(rs, rc, rT, rcl, 700001)
    print(f"  D_radio={R['amp']:.5f} apex(l,b)=({R['lb'][0]:.1f},{R['lb'][1]:.1f}) "
          f"D_kin={R['Dkin']:.5f} excess={R['excess_T']:.5f} sigma={R['sigma']:.2f} "
          f"apex_err={R['apex_err_stat']:.1f}deg")

    print("=== STEP 2: IR (CatWISE) dipole ===")
    isn, ic, iT, icl = build_ir()
    I = measure(isn, ic, iT, icl, 800001)
    vec_corr = I["vec"] - Lvec                       # A9 leakage-corrected IR dipole
    lb_raw = I["lb"]; lb_corr = unitvec_to_lb(vec_corr)
    apex_shift = angsep_deg(I["vec"], vec_corr)
    # IR apex error: statistical + leakage-uncertainty + irreducible 6% ell=1 (S10)
    ell1_6pct = 0.06 * I["Dkin"]
    err_L = np.degrees(0.09 * L / I["amp"])          # ~9% basis uncertainty on |L|, projected
    err_ell1 = np.degrees(ell1_6pct / I["amp"])      # 6% D_kin direct-ell=1 tilt bound
    apex_err_ir = float(np.sqrt(I["apex_err_stat"]**2 + err_L**2 + err_ell1**2))
    print(f"  D_IR={I['amp']:.5f} raw apex=({lb_raw[0]:.1f},{lb_raw[1]:.1f}) "
          f"D_kin={I['Dkin']:.5f} excess={I['excess_T']:.5f} sigma={I['sigma']:.2f}")
    print(f"  leakage-corrected apex=({lb_corr[0]:.1f},{lb_corr[1]:.1f}) (shift {apex_shift:.1f}deg)")
    print(f"  IR apex err: stat={I['apex_err_stat']:.1f} + L={err_L:.1f} + ell1_6pct={err_ell1:.1f} "
          f"-> {apex_err_ir:.1f}deg")

    print("=== STEP 3: FROZEN CROSS-CHECK (A9: leakage-corrected IR apex vs radio apex) ===")
    sep = angsep_deg(vec_corr, R["vec"])
    comb_err = float(np.sqrt(apex_err_ir**2 + R["apex_err_stat"]**2))
    sep_raw = angsep_deg(I["vec"], R["vec"])
    print(f"  sep(IR_corrected, radio) = {sep:.1f}deg  (raw IR vs radio = {sep_raw:.1f}deg)")
    print(f"  combined apex error = {comb_err:.1f}deg ; tolerance Dtheta = 15deg")

    print("=== STEP 4: FROZEN VERDICT ===")
    if sep - comb_err <= 15.0 and sep <= 15.0 + comb_err:
        if sep <= 15.0:
            verdict = "APEXES AGREE within 15deg -> shared-systematic REJECTED -> IR excess consistent with a real cosmic dipole (ceiling PRELIM: radio weak-power + CatWISE single-survey UNCLASSIFIED)"
        else:
            verdict = "BORDERLINE (sep>15 but within combined error) -> UNCLASSIFIED (do not force)"
    elif sep - comb_err > 15.0:
        verdict = "APEXES DISAGREE beyond 15deg (+ error) -> SYSTEMATIC-DOMINATED: IR excess is a frame-specific systematic, not cosmic"
    else:
        verdict = "BORDERLINE -> UNCLASSIFIED"
    print(" ", verdict)

    out = {"leakage_L": L, "leakage_dir": leak["leakage_dir_lb"],
           "radio": {k: (list(v) if isinstance(v, (tuple,)) else v) for k, v in R.items() if k != "vec"},
           "ir": {k: (list(v) if isinstance(v, (tuple,)) else v) for k, v in I.items() if k != "vec"},
           "ir_apex_raw": list(lb_raw), "ir_apex_leakage_corrected": list(lb_corr),
           "ir_apex_shift_deg": apex_shift, "ir_apex_err_total_deg": apex_err_ir,
           "radio_apex_err_deg": R["apex_err_stat"],
           "sep_corrected_vs_radio_deg": sep, "sep_raw_vs_radio_deg": sep_raw,
           "combined_apex_err_deg": comb_err, "Dtheta_tol": 15.0, "verdict": verdict}
    (ROOT / "state/joint_unblind_results.json").write_text(json.dumps(out, indent=2, default=float))
    print("\nwrote state/joint_unblind_results.json")


if __name__ == "__main__":
    main()
