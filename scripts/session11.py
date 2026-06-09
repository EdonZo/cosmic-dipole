#!/usr/bin/env python
"""Session 11: A6 dipole-protected (ell>=2-only) extinction deprojection -> injection-recovery
-> re-fitness -> measure the IR dipole with an explicit ell=1 systematic budget. CatWISE only.
Modes: injrec | fitness | dipole."""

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
from cosmic_dipole.sky import angsep_deg, lb_to_unitvec, unitvec_to_lb  # noqa: E402
from cosmic_dipole.surveys import (  # noqa: E402
    CMB_APEX_VEC, SurveyNull, d_kin_scalar, ecliptic_depth_selection, fiducial_clustering_cl,
    make_geometry, real_counts, reconstruct_catwise_mask,
)
from cosmic_dipole.templates import (  # noqa: E402
    catwise_ebv_template, dipole_of_template, fit_dipole_templated,
    orthogonalize_against_dipole, residual_slopes_templated,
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
    ext = catwise_ebv_template(geom)
    ext_orth = orthogonalize_against_dipole(ext, geom.pix_vecs).reshape(-1, 1)  # A6: ell>=2 only
    ext_full = ext.reshape(-1, 1)
    return sn, counts0, ext_orth, ext_full, ext, a3


def _mock(sn, dvec, cl, rng):
    np.random.seed(int(rng.integers(0, 2**31 - 1)))
    dg = hp.synfast(cl, sn.geom.nside, lmax=len(cl) - 1)[sn.geom.keep]
    return rng.poisson(np.clip(sn.nbar * sn.completeness * (1 + dg) * (1 + sn.geom.pix_vecs @ dvec), 0, None))


def run_injrec():
    sn, _, ext_orth, _, _, _ = build()
    cl = fiducial_clustering_cl(LMAX); dkin = float(np.linalg.norm(sn.dkin_central))
    rng = np.random.default_rng(110001)
    wb = wa = 0.0; rows = []
    for di, (l, b) in enumerate(INJECTION_DIRECTIONS_LB):
        u = lb_to_unitvec(l, b)
        for af in INJECTION_AMP_FACTORS:
            dt = af * dkin; amps = []; vecs = []
            for _ in range(200):
                r = fit_dipole_templated(_mock(sn, dt * u, cl, rng), sn.geom.pix_vecs, sn.completeness, ext_orth)
                amps.append(r["amp_debiased"]); vecs.append(r["vec"])
            fb = (np.median(amps) - dt) / dt if dt > 0 else np.nan
            ap = angsep_deg(np.mean(vecs, 0), u) if dt > 0 else np.nan
            if af >= 1.0:
                wb = max(wb, abs(fb)); wa = max(wa, ap)
            rows.append({"dir": di, "amp": af, "bias": fb, "apex": ap})
    passed = wb <= RECOVERY_BIAS_MAX and wa <= RECOVERY_APEX_ERR_MAX_DEG
    (ROOT / "state/s11_injrec.json").write_text(json.dumps({"worst_bias": wb, "worst_apex": wa, "PASS": passed, "rows": rows}, indent=2, default=float))
    print("=== A6 injection-recovery (dipole-protected, ell>=2-only deprojection) ===")
    for r in rows:
        if r["amp"] in (1.0, 2.0):
            print(f"  dir{r['dir']} amp{r['amp']:.1f} bias={r['bias']:+.4f} apex={r['apex']:.2f}")
    print(f"worst |bias|(amp>=Dkin)={wb:.4f} (thr {RECOVERY_BIAS_MAX}); worst apex={wa:.2f}")
    print(f"SIGNAL-SAFE: {'PASS' if passed else 'FAIL -> STOP'}")
    return passed


def run_fitness():
    sn, counts, ext_orth, _, _, _ = build()
    cl = fiducial_clustering_cl(LMAX)
    se_lat, sg_lat = pixel_lat_regressors(sn); p2e, p2g = _p2(se_lat), _p2(sg_lat)
    se, sg = residual_slopes_templated(_overdensity(sn, counts), sn.geom.pix_vecs, ext_orth, p2e, p2g)
    rng = np.random.default_rng(110200); base = sn.nbar * sn.completeness
    ne = np.empty(3000); ng = np.empty(3000)
    for i in range(3000):
        np.random.seed(int(rng.integers(0, 2**31 - 1)))
        dg = hp.synfast(cl, sn.geom.nside, lmax=len(cl) - 1)[sn.geom.keep]
        c = rng.poisson(np.clip(base * (1 + dg) * (1 + sn.geom.pix_vecs @ sn.dkin_central), 0, None))
        ne[i], ng[i] = residual_slopes_templated(_overdensity(sn, c), sn.geom.pix_vecs, ext_orth, p2e, p2g)
    ze, zg = abs(se) / ne.std(), abs(sg) / ng.std()
    passed = bool(ze <= FITNESS_NSIGMA and zg <= FITNESS_NSIGMA)
    (ROOT / "state/s11_fitness.json").write_text(json.dumps({"z_ecl": float(ze), "z_gal": float(zg), "s9_z_gal": 19.53, "PASS": passed}, indent=2))
    print("=== A6 re-fitness (CatWISE, ell>=2 extinction-deprojected) ===")
    print(f"  ecliptic P2: z={ze:.2f}  {'ok' if ze<=3 else 'EXCEEDS'}")
    print(f"  galactic P2: z={zg:.2f} (S9 no-template was 19.53)  {'ok' if zg<=3 else 'EXCEEDS 3sigma'}")
    print(f"  -> {'PASS (cleanable ell>=2 modes)' if passed else 'FAIL -> UNCLASSIFIED-by-unfitness'}")
    return passed


def run_dipole():
    if not json.load(open(ROOT / "state/s11_fitness.json"))["PASS"]:
        print("A6 fitness FAIL -> UNCLASSIFIED, no dipole."); return
    sn, counts, ext_orth, ext_full, ext, a3 = build()
    cl = fiducial_clustering_cl(LMAX)
    pv, c = sn.geom.pix_vecs, sn.completeness
    R = fit_dipole_templated(counts, pv, c, ext_orth)          # A6 (ell=1 contamination LEFT IN)
    Rfull = fit_dipole_templated(counts, pv, c, ext_full)      # full deproj (ell=1 removed; unsafe)
    d_syst = float(np.linalg.norm(R["vec"] - Rfull["vec"]))    # irreducible ell=1 extinction systematic
    dkv = sn.dkin_central; dkin = float(np.linalg.norm(dkv))
    T = float(np.linalg.norm(R["vec"] - dkv))
    rng = np.random.default_rng(110300)
    Tn = np.array([np.linalg.norm(fit_dipole_templated(_mock(sn, dkv, cl, rng), pv, c, ext_orth)["vec"] - dkv)
                   for _ in range(N_MOCKS_FLOOR)])
    frac = (Tn >= T).mean(); sig = float(stats.norm.isf(max(frac, 1e-300)))
    # sigma vs x curve (real dipole)
    amed = a3["alpha"]["median"]
    curve = [{"x": float(x), "excess": float(np.linalg.norm(R["vec"] - d_kin_scalar(float(x), amed) * CMB_APEX_VEC)),
              "sigma": float(stats.norm.isf(max((Tn >= np.linalg.norm(R["vec"] - d_kin_scalar(float(x), amed) * CMB_APEX_VEC)).mean(), 1e-300)))}
             for x in np.round(np.arange(1.5, 2.001, 0.1), 2)]
    dust_l1 = dipole_of_template(ext, pv); dust_l, dust_b = unitvec_to_lb(dust_l1)
    out = {"D_raw": R["amp_raw"], "D_deb": R["amp_debiased"], "apex_l": R["l"], "apex_b": R["b"],
           "D_kin": dkin, "excess_T": T, "sigma_stat": sig, "frac_ge": float(frac), "Tnull_max": float(Tn.max()),
           "ell1_extinction_systematic_on_D": d_syst, "D_full_deproj": Rfull["amp_raw"],
           "apex_sep_CMB": angsep_deg(R["vec"], CMB_APEX_VEC), "apex_sep_ecl_pole": angsep_deg(R["vec"], ECL_POLE_VEC),
           "apex_sep_dust_l1": angsep_deg(R["vec"], dust_l1), "dust_l1_dir": [dust_l, dust_b],
           "sigma_vs_x": curve}
    (ROOT / "state/s11_dipole.json").write_text(json.dumps(out, indent=2, default=float))
    print("=== CatWISE IR DIPOLE (A6; 'cosmic + irreducible ell=1 systematic') ===")
    print(f"  D(raw)={R['amp_raw']:.5f}  apex=(l,b)=({R['l']:.1f},{R['b']:.1f})")
    print(f"  D_kin={dkin:.5f}  excess|D-Dkin|={T:.5f}")
    print(f"  sigma_stat (clustering-aware null) = {sig:.2f}  (frac>=T = {frac:.3e}, Nnull={N_MOCKS_FLOOR})")
    print(f"  IRREDUCIBLE ell=1 extinction systematic on D = +/-{d_syst:.5f} ({100*d_syst/R['amp_raw']:.1f}% of D)")
    print(f"  apex sep: CMB={out['apex_sep_CMB']:.1f}  ecl-pole={out['apex_sep_ecl_pole']:.1f}  dust-l1={out['apex_sep_dust_l1']:.1f} deg")
    print("  sigma-vs-x:", " ".join(f"{r['x']}:{r['sigma']:.2f}" for r in curve))


def main():
    m = argparse.ArgumentParser(); m.add_argument("mode", choices=["injrec", "fitness", "dipole"])
    {"injrec": run_injrec, "fitness": run_fitness, "dipole": run_dipole}[m.parse_args().mode]()


if __name__ == "__main__":
    main()
