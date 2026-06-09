#!/usr/bin/env python
"""Session 12: A6+A7 dipole-protected deprojection (ebv_orth + w1cov_orth) -> injection-recovery
-> re-fitness -> MEASURE the CatWISE IR dipole with its combined ell=1 systematic budget.
Modes: injrec | fitness | dipole."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np
from scipy import stats
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.constants import (  # noqa: E402
    INJECTION_AMP_FACTORS, INJECTION_DIRECTIONS_LB, N_MOCKS_FLOOR,
    RECOVERY_APEX_ERR_MAX_DEG, RECOVERY_BIAS_MAX,
)
from cosmic_dipole.fitness import FITNESS_NSIGMA, _overdensity, _p2, pixel_lat_regressors  # noqa: E402
from cosmic_dipole.sky import angsep_deg, lb_to_unitvec, unitvec_to_lb  # noqa: E402
from cosmic_dipole.surveys import (  # noqa: E402
    CMB_APEX_VEC, SurveyNull, d_kin_scalar, fiducial_clustering_cl, make_geometry,
    real_counts, reconstruct_catwise_mask,
)
from cosmic_dipole.templates import (  # noqa: E402
    catwise_ebv_template, catwise_w1cov_template, dipole_of_template, fit_dipole_templated,
    orthogonalize_against_dipole, residual_slopes_templated,
)

ROOT = Path(__file__).resolve().parent.parent
LMAX = 3 * 64 - 1
ECL_POLE_VEC = lb_to_unitvec(96.38, 29.81)


def build():
    a3 = json.load(open(ROOT / "state/x_alpha_dkin_a3.json"))["catwise"]
    geom, comp = make_geometry(reconstruct_catwise_mask(), None)  # A7: uniform c=1 (no flattening)
    counts = real_counts("catwise", geom)
    pv = geom.pix_vecs
    ebv = catwise_ebv_template(geom); w1c = catwise_w1cov_template(geom)
    T_orth = np.column_stack([orthogonalize_against_dipole(ebv, pv),
                              orthogonalize_against_dipole(w1c, pv)])     # A6+A7 (ell>=2)
    T_full = np.column_stack([ebv, w1c])                                  # un-protected (removes ell=1)
    dkv = d_kin_scalar(a3["x_central"], a3["alpha"]["median"]) * CMB_APEX_VEC
    sn = SurveyNull("catwise", geom, comp, int(counts.sum()), dkv)
    return sn, counts, T_orth, T_full, ebv, w1c, a3


def _mock(sn, dvec, cl, rng):
    np.random.seed(int(rng.integers(0, 2**31 - 1)))
    dg = hp.synfast(cl, sn.geom.nside, lmax=len(cl) - 1)[sn.geom.keep]
    return rng.poisson(np.clip(sn.nbar * sn.completeness * (1 + dg) * (1 + sn.geom.pix_vecs @ dvec), 0, None))


def run_injrec(n_real=500):
    """Frozen A1-amended D7: VECTOR gate (max|z|<=4, all amps) + MAGNITUDE gate (<=5%, amp>=D_kin)
    + APEX (<=5deg). The vector gate is the primary signal-safety test (A1 44c663e2)."""
    sn, _, T_orth, _, _, _, _ = build()
    cl = fiducial_clustering_cl(LMAX); dkin = float(np.linalg.norm(sn.dkin_central))
    rng = np.random.default_rng(120001)
    worst_z = wb = wa = 0.0; rows = []
    for di, (l, b) in enumerate(INJECTION_DIRECTIONS_LB):
        u = lb_to_unitvec(l, b)
        for af in INJECTION_AMP_FACTORS:
            dt = af * dkin; amps = []; vecs = []
            for _ in range(n_real):
                r = fit_dipole_templated(_mock(sn, dt * u, cl, rng), sn.geom.pix_vecs, sn.completeness, T_orth)
                amps.append(r["amp_debiased"]); vecs.append(r["vec"])
            vecs = np.array(vecs); true_vec = dt * u
            sem = vecs.std(0, ddof=1) / np.sqrt(n_real)
            zmax = float(np.max(np.abs((vecs.mean(0) - true_vec) / sem)))
            worst_z = max(worst_z, zmax)
            fb = (np.median(amps) - dt) / dt if dt > 0 else np.nan
            ap = angsep_deg(vecs.mean(0), u) if dt > 0 else np.nan
            if af >= 1.0:
                wb = max(wb, abs(fb)); wa = max(wa, ap)
            rows.append({"dir": di, "amp": af, "zmax": zmax, "bias": fb, "apex": ap})
    vector_pass = worst_z <= 4.0
    passed = vector_pass and wb <= RECOVERY_BIAS_MAX and wa <= RECOVERY_APEX_ERR_MAX_DEG
    (ROOT / "state/s12_injrec.json").write_text(json.dumps(
        {"worst_vector_z": worst_z, "worst_bias": wb, "worst_apex": wa,
         "vector_PASS": vector_pass, "PASS": passed, "n_real": n_real, "rows": rows}, indent=2, default=float))
    print(f"=== A6+A7 injection-recovery (A1-amended D7; {n_real} mocks/point) ===")
    for r in rows:
        if r["amp"] in (1.0, 2.0):
            print(f"  dir{r['dir']} amp{r['amp']:.1f} vec|z|={r['zmax']:.2f} bias={r['bias']:+.4f} apex={r['apex']:.2f}")
    print(f"VECTOR gate worst |z| = {worst_z:.2f} (thr 4.0) -> {'PASS' if vector_pass else 'FAIL'}")
    print(f"magnitude worst |bias|(amp>=Dkin) = {wb:.4f} (thr {RECOVERY_BIAS_MAX}); worst apex = {wa:.2f}")
    print(f"SIGNAL-SAFE (A1 D7): {'PASS' if passed else 'FAIL -> STOP'}")
    return passed


def run_fitness():
    sn, counts, T_orth, _, _, _, _ = build()
    cl = fiducial_clustering_cl(LMAX)
    se_lat, sg_lat = pixel_lat_regressors(sn); p2e, p2g = _p2(se_lat), _p2(sg_lat)
    se, sg = residual_slopes_templated(_overdensity(sn, counts), sn.geom.pix_vecs, T_orth, p2e, p2g)
    rng = np.random.default_rng(120200); base = sn.nbar * sn.completeness
    ne = np.empty(3000); ng = np.empty(3000)
    for i in range(3000):
        np.random.seed(int(rng.integers(0, 2**31 - 1)))
        dg = hp.synfast(cl, sn.geom.nside, lmax=len(cl) - 1)[sn.geom.keep]
        c = rng.poisson(np.clip(base * (1 + dg) * (1 + sn.geom.pix_vecs @ sn.dkin_central), 0, None))
        ne[i], ng[i] = residual_slopes_templated(_overdensity(sn, c), sn.geom.pix_vecs, T_orth, p2e, p2g)
    ze, zg = abs(se) / ne.std(), abs(sg) / ng.std()
    passed = bool(ze <= FITNESS_NSIGMA and zg <= FITNESS_NSIGMA)
    (ROOT / "state/s12_fitness.json").write_text(json.dumps({"z_ecl": float(ze), "z_gal": float(zg), "PASS": passed, "quaia": "UNCLASSIFIED-no-external-templates"}, indent=2))
    print("=== A6+A7 re-fitness (CatWISE; ebv_orth + w1cov_orth deprojected) ===")
    print(f"  ecliptic P2: z={ze:.2f} (S7b Poisson 19.5; S9 0.34)  {'ok' if ze<=3 else 'EXCEEDS'}")
    print(f"  galactic P2: z={zg:.2f} (S9 19.53)  {'ok' if zg<=3 else 'EXCEEDS 3sigma'}")
    print(f"  CatWISE -> {'PASS (cleanable ell>=2)' if passed else 'FAIL -> UNCLASSIFIED'}")
    print("  Quaia -> UNCLASSIFIED (no external ebv/coverage templates; needs SFD+Gaia acquisition)")
    return passed


def poisson_ml(counts, sn, T_orth):
    """D1 cross-check: Poisson-ML with the same template deprojection."""
    pv, c = sn.geom.pix_vecs, sn.completeness
    X = np.column_stack([pv, T_orth])  # dipole + templates (monopole via lnA)

    def negll(th):
        lnA, rest = th[0], th[1:]
        lam = np.clip(np.exp(lnA) * c * (1 + X @ rest), 1e-9, None)
        return np.sum(lam - counts * np.log(lam))
    th0 = np.concatenate([[np.log(sn.nbar)], sn.dkin_central, np.zeros(T_orth.shape[1])])
    res = minimize(negll, th0, method="Nelder-Mead", options={"maxiter": 20000, "xatol": 1e-9, "fatol": 1e-6})
    return res.x[1:4]


def run_dipole():
    if not json.load(open(ROOT / "state/s12_fitness.json"))["PASS"]:
        print("CatWISE failed fitness -> UNCLASSIFIED, no dipole."); return
    sn, counts, T_orth, T_full, ebv, w1c, a3 = build()
    cl = fiducial_clustering_cl(LMAX); pv, comp = sn.geom.pix_vecs, sn.completeness
    R = fit_dipole_templated(counts, pv, comp, T_orth)        # A6+A7 (ell=1 systematics LEFT IN)
    Rf = fit_dipole_templated(counts, pv, comp, T_full)       # full deproj (removes ell=1; unsafe)
    d_syst = float(np.linalg.norm(R["vec"] - Rf["vec"]))      # combined ecliptic+galactic ell=1 systematic
    dkv = sn.dkin_central; dkin = float(np.linalg.norm(dkv)); T = float(np.linalg.norm(R["vec"] - dkv))
    rng = np.random.default_rng(120300)
    Tn = np.array([np.linalg.norm(fit_dipole_templated(_mock(sn, dkv, cl, rng), pv, comp, T_orth)["vec"] - dkv)
                   for _ in range(N_MOCKS_FLOOR)])
    frac = (Tn >= T).mean(); sig = float(stats.norm.isf(max(frac, 1e-300)))
    Dml = poisson_ml(counts, sn, T_orth); d1 = float(np.linalg.norm(R["vec"] - Dml))
    amed = a3["alpha"]["median"]
    curve = [{"x": float(x), "excess": float(e), "sigma": float(stats.norm.isf(max((Tn >= e).mean(), 1e-300)))}
             for x in np.round(np.arange(1.5, 2.001, 0.1), 2)
             for e in [np.linalg.norm(R["vec"] - d_kin_scalar(float(x), amed) * CMB_APEX_VEC)]]
    ebv_l1 = dipole_of_template(ebv, pv); w1c_l1 = dipole_of_template(w1c, pv)
    out = {"D_raw": R["amp_raw"], "D_deb": R["amp_debiased"], "apex_l": R["l"], "apex_b": R["b"],
           "D_kin": dkin, "excess_T": T, "sigma_stat": sig, "frac_ge": float(frac), "Tnull_max": float(Tn.max()),
           "ell1_combined_systematic_on_D": d_syst, "ell1_syst_pct_of_D": 100 * d_syst / R["amp_raw"],
           "D1_poisson_ml_amp": float(np.linalg.norm(Dml)), "D1_vec_diff": d1, "D1_tol": max(0.15 * R["amp_raw"], float(np.sqrt(np.sum(Tn**2) / len(Tn)))),
           "apex_sep_CMB": angsep_deg(R["vec"], CMB_APEX_VEC), "apex_sep_ecl_pole": angsep_deg(R["vec"], ECL_POLE_VEC),
           "apex_sep_dust_l1": angsep_deg(R["vec"], ebv_l1), "apex_sep_w1cov_l1": angsep_deg(R["vec"], w1c_l1),
           "dust_l1_dir": list(unitvec_to_lb(ebv_l1)), "w1cov_l1_dir": list(unitvec_to_lb(w1c_l1)),
           "sigma_vs_x": curve}
    (ROOT / "state/s12_dipole.json").write_text(json.dumps(out, indent=2, default=float))
    print("\n=== CatWISE IR DIPOLE MEASURED (A6+A7) -- 'cosmic + irreducible ell=1 systematics' ===")
    print(f"  D(raw)={R['amp_raw']:.5f}  D(debiased)={R['amp_debiased']:.5f}  apex=(l,b)=({R['l']:.1f},{R['b']:.1f})")
    print(f"  D_kin={dkin:.5f}  excess|D-Dkin|={T:.5f}")
    print(f"  sigma_stat(clustering-aware null,N={N_MOCKS_FLOOR}) = {sig:.2f}  (frac>=T={frac:.2e}, Tnull_max={Tn.max():.5f})")
    print(f"  COMBINED ell=1 systematic on D = +/-{d_syst:.5f} ({out['ell1_syst_pct_of_D']:.1f}% of D, ecliptic+galactic)")
    print(f"  D1 Poisson-ML |D|={np.linalg.norm(Dml):.5f} vec-diff={d1:.5f} (tol {out['D1_tol']:.5f}) -> {'AGREE' if d1<=out['D1_tol'] else 'DISAGREE'}")
    print(f"  apex sep: CMB={out['apex_sep_CMB']:.1f}  ecl-pole={out['apex_sep_ecl_pole']:.1f}  "
          f"dust={out['apex_sep_dust_l1']:.1f}  w1cov={out['apex_sep_w1cov_l1']:.1f} deg")
    print("  sigma-vs-x:", " ".join(f"{r['x']}:{r['sigma']:.2f}" for r in curve))


def main():
    m = argparse.ArgumentParser(); m.add_argument("mode", choices=["injrec", "fitness", "dipole"])
    {"injrec": run_injrec, "fitness": run_fitness, "dipole": run_dipole}[m.parse_args().mode]()


if __name__ == "__main__":
    main()
