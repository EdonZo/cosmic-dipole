#!/usr/bin/env python
"""Session 10: A5 extinction deprojection -> injection-recovery (signal-safe gate) -> re-fitness
-> dipole. CatWISE only (Quaia has no ebv template). Modes: injrec | fitness | dipole."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.constants import (  # noqa: E402
    INJECTION_AMP_FACTORS, INJECTION_DIRECTIONS_LB, N_MOCKS_FLOOR,
    RECOVERY_APEX_ERR_MAX_DEG, RECOVERY_BIAS_MAX,
)
from cosmic_dipole.fitness import FITNESS_NSIGMA, _overdensity, _p2, pixel_lat_regressors  # noqa: E402
from cosmic_dipole.sky import angsep_deg, lb_to_unitvec  # noqa: E402
from cosmic_dipole.surveys import (  # noqa: E402
    CMB_APEX_VEC, SurveyNull, d_kin_scalar, ecliptic_depth_selection, fiducial_clustering_cl,
    make_geometry, real_counts, reconstruct_catwise_mask,
)
from cosmic_dipole.templates import (  # noqa: E402
    catwise_ebv_template, fit_dipole_templated, residual_slopes_templated,
)

ROOT = Path(__file__).resolve().parent.parent
LMAX = 3 * 64 - 1
ECL_POLE_VEC = lb_to_unitvec(96.38, 29.81)


def build():
    a3 = json.load(open(ROOT / "state/x_alpha_dkin_a3.json"))["catwise"]
    geom0, comp0 = make_geometry(reconstruct_catwise_mask(), None)
    counts0 = real_counts("catwise", geom0)
    c_eff = ecliptic_depth_selection(counts0, geom0, comp0)
    cfull = np.zeros(hp.nside2npix(geom0.nside)); cfull[geom0.keep] = c_eff
    geom, comp = make_geometry(geom0.keep, cfull)
    dkv = d_kin_scalar(a3["x_central"], a3["alpha"]["median"]) * CMB_APEX_VEC
    sn = SurveyNull("catwise", geom, comp, int(counts0.sum()), dkv)
    ext = catwise_ebv_template(geom).reshape(-1, 1)
    return sn, counts0, ext, a3


def _clustered_mock(sn, dvec, cl, rng):
    np.random.seed(int(rng.integers(0, 2**31 - 1)))
    dg = hp.synfast(cl, sn.geom.nside, lmax=len(cl) - 1)[sn.geom.keep]
    mean = sn.nbar * sn.completeness * (1.0 + dg) * (1.0 + sn.geom.pix_vecs @ dvec)
    return rng.poisson(np.clip(mean, 0.0, None))


def run_injrec():
    sn, _, ext, a3 = build()
    cl = fiducial_clustering_cl(LMAX)
    dkin = float(np.linalg.norm(sn.dkin_central))
    rng = np.random.default_rng(100001)
    rows = []; worst_bias = 0.0; worst_apex = 0.0
    for di, (l, b) in enumerate(INJECTION_DIRECTIONS_LB):
        u = lb_to_unitvec(l, b)
        for af in INJECTION_AMP_FACTORS:
            dtrue = af * dkin
            amps = []; vecs = []
            for _ in range(200):
                c = _clustered_mock(sn, dtrue * u, cl, rng)
                r = fit_dipole_templated(c, sn.geom.pix_vecs, sn.completeness, ext)
                amps.append(r["amp_debiased"]); vecs.append(r["vec"])
            med = float(np.median(amps))
            apex = angsep_deg(np.mean(vecs, axis=0), u) if dtrue > 0 else float("nan")
            fb = (med - dtrue) / dtrue if dtrue > 0 else float("nan")
            if af >= 1.0:
                worst_bias = max(worst_bias, abs(fb)); worst_apex = max(worst_apex, apex)
            rows.append({"dir": di, "amp_factor": af, "D_true": dtrue, "med": med,
                         "frac_bias": fb, "apex": apex})
    passed = worst_bias <= RECOVERY_BIAS_MAX and worst_apex <= RECOVERY_APEX_ERR_MAX_DEG
    out = {"worst_bias": worst_bias, "worst_apex": worst_apex, "PASS": passed, "rows": rows}
    (ROOT / "state/s10_injrec.json").write_text(json.dumps(out, indent=2, default=float))
    print("=== A5 injection-recovery (extinction deprojection in pipeline) ===")
    for r in rows:
        if r["amp_factor"] in (0.0, 1.0, 2.0, 3.0):
            fb = "   nan " if np.isnan(r["frac_bias"]) else f"{r['frac_bias']:+.4f}"
            print(f"  dir{r['dir']} amp{r['amp_factor']:.1f} bias={fb}")
    print(f"worst |bias|(amp>=Dkin)={worst_bias:.4f} (thr {RECOVERY_BIAS_MAX}); "
          f"worst apex={worst_apex:.2f} (thr {RECOVERY_APEX_ERR_MAX_DEG})")
    print(f"SIGNAL-SAFE: {'PASS' if passed else 'FAIL -> A5 too aggressive, STOP'}")
    return passed


def run_fitness():
    sn, counts, ext, a3 = build()
    cl = fiducial_clustering_cl(LMAX)
    sin_ecl, sin_gal = pixel_lat_regressors(sn)
    p2e, p2g = _p2(sin_ecl), _p2(sin_gal)
    se, sg = residual_slopes_templated(_overdensity(sn, counts), sn.geom.pix_vecs, ext, p2e, p2g)
    rng = np.random.default_rng(100200)
    base = sn.nbar * sn.completeness
    ne = np.empty(3000); ng = np.empty(3000)
    for i in range(3000):
        np.random.seed(int(rng.integers(0, 2**31 - 1)))
        dg = hp.synfast(cl, sn.geom.nside, lmax=len(cl) - 1)[sn.geom.keep]
        c = rng.poisson(np.clip(base * (1 + dg) * (1 + sn.geom.pix_vecs @ sn.dkin_central), 0, None))
        ne[i], ng[i] = residual_slopes_templated(_overdensity(sn, c), sn.geom.pix_vecs, ext, p2e, p2g)
    ze, zg = abs(se) / ne.std(), abs(sg) / ng.std()
    passed = bool(ze <= FITNESS_NSIGMA and zg <= FITNESS_NSIGMA)
    out = {"z_ecl": float(ze), "z_gal": float(zg), "s9_z_ecl": 0.34, "s9_z_gal": 19.53,
           "PASS": passed, "ext_coeff_note": "extinction deprojected"}
    (ROOT / "state/s10_fitness.json").write_text(json.dumps(out, indent=2))
    print("=== A5 re-fitness (CatWISE, extinction-deprojected) ===")
    print(f"  ecliptic P2: z={ze:.2f} (S9 was 0.34)  {'ok' if ze<=3 else 'EXCEEDS'}")
    print(f"  galactic P2: z={zg:.2f} (S9 was 19.53) {'ok' if zg<=3 else 'EXCEEDS 3sigma'}")
    print(f"  -> {'PASS' if passed else 'FAIL -> UNCLASSIFIED-by-unfitness'}")
    return passed


def run_dipole():
    fitres = json.load(open(ROOT / "state/s10_fitness.json"))
    if not fitres["PASS"]:
        print("CatWISE failed A5 fitness -> UNCLASSIFIED. No dipole."); return
    sn, counts, ext, a3 = build()
    cl = fiducial_clustering_cl(LMAX)
    r = fit_dipole_templated(counts, sn.geom.pix_vecs, sn.completeness, ext)
    T = float(np.linalg.norm(r["vec"] - sn.dkin_central))
    rng = np.random.default_rng(100300)
    Tnull = np.array([np.linalg.norm(fit_dipole_templated(
        _clustered_mock(sn, sn.dkin_central, cl, rng), sn.geom.pix_vecs, sn.completeness, ext)["vec"]
        - sn.dkin_central) for _ in range(N_MOCKS_FLOOR)])
    frac = (Tnull >= T).mean()
    sig = float(stats.norm.isf(max(frac, 1e-300)))
    out = {"D_raw": r["amp_raw"], "D_deb": r["amp_debiased"], "apex_l": r["l"], "apex_b": r["b"],
           "D_kin": float(np.linalg.norm(sn.dkin_central)), "excess_T": T, "sigma": sig,
           "Tnull_max": float(Tnull.max()), "frac_ge": float(frac),
           "apex_sep_CMB": angsep_deg(r["vec"], CMB_APEX_VEC),
           "apex_sep_ecl_pole": angsep_deg(r["vec"], ECL_POLE_VEC)}
    (ROOT / "state/s10_dipole.json").write_text(json.dumps(out, indent=2, default=float))
    print(f"=== CatWISE UNBLINDED (A5) === D={r['amp_raw']:.5f} apex=({r['l']:.1f},{r['b']:.1f})")
    print(f"  D_kin={out['D_kin']:.5f} excess={T:.5f} sigma={sig:.2f} (frac>=T {frac:.2e})")
    print(f"  apex sep CMB={out['apex_sep_CMB']:.1f} ecl-pole={out['apex_sep_ecl_pole']:.1f}")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=["injrec", "fitness", "dipole"])
    {"injrec": run_injrec, "fitness": run_fitness, "dipole": run_dipole}[ap.parse_args().mode]()


if __name__ == "__main__":
    main()
