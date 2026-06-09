#!/usr/bin/env python
"""Session 9: implement the 3 skipped D3 elements, re-check fitness, unblind if it passes.

mode `fitness` = STEP 1+2 (build depth-corrected/z-cut data + clustering-aware nulls, run A4
fitness, record BEFORE dipole). mode `dipole` = STEP 3-4 for arms that PASS only.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.fitness import FITNESS_NSIGMA, fitness_check_p2_clustered  # noqa: E402
from cosmic_dipole.sky import angsep_deg  # noqa: E402
from cosmic_dipole.surveys import (  # noqa: E402
    CLUST_SOURCE, CMB_APEX_VEC, SurveyNull, d_kin_scalar, ecliptic_depth_selection,
    fiducial_clustering_cl, load_quaia_completeness, make_geometry, real_counts,
    reconstruct_catwise_mask, run_null_T_clustered,
)
from cosmic_dipole.estimator import fit_dipole  # noqa: E402
from cosmic_dipole.constants import N_MOCKS_FLOOR  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
LMAX = 3 * 64 - 1
ECL_POLE_VEC = __import__("cosmic_dipole.sky", fromlist=["lb_to_unitvec"]).lb_to_unitvec(96.38, 29.81)


def build_corrected_sn(name, meta):
    a3 = json.load(open(ROOT / "state/x_alpha_dkin_a3.json"))[name]
    dkv = d_kin_scalar(a3["x_central"], a3["alpha"]["median"]) * CMB_APEX_VEC
    if name == "catwise":
        geom0, comp0 = make_geometry(reconstruct_catwise_mask(), None)
        counts0 = real_counts("catwise", geom0)
        c_eff = ecliptic_depth_selection(counts0, geom0, comp0)   # D3 depth correction
        cfull = np.zeros(hp.nside2npix(geom0.nside)); cfull[geom0.keep] = c_eff
        geom, comp = make_geometry(geom0.keep, cfull)
        counts = counts0
    else:
        sf, keep = load_quaia_completeness()
        geom, comp = make_geometry(keep, sf)                       # selection function
        counts = real_counts("quaia", geom)                        # z>1.0 applied inside
    return SurveyNull(name, geom, comp, int(counts.sum()), dkv), counts


def run_fitness(meta):
    cl = fiducial_clustering_cl(LMAX)
    s7b = {"catwise": {"ecl": 19.48, "gal": 22.70}, "quaia": {"ecl": 61.42, "gal": 328.00}}
    out = {"clustering_source": CLUST_SOURCE}
    for name in ["catwise", "quaia"]:
        sn, counts = build_corrected_sn(name, meta)
        fr = fitness_check_p2_clustered(sn, counts, cl)
        out[name] = {"z_ecl": fr.z_ecl, "z_gal": fr.z_gal, "slope_ecl": fr.slope_ecl,
                     "slope_gal": fr.slope_gal, "sigma_ecl_null": fr.sigma_ecl_null,
                     "sigma_gal_null": fr.sigma_gal_null, "n_sources": sn.n_sources,
                     "f_sky": sn.geom.f_sky, "PASS": fr.passes,
                     "s7b_z_ecl": s7b[name]["ecl"], "s7b_z_gal": s7b[name]["gal"]}
        print(f"=== {name.upper()} A4 fitness (D3-corrected + clustering-aware null) ===")
        print(f"  ecliptic P2: z={fr.z_ecl:.2f}  (S7b Poisson-only was {s7b[name]['ecl']:.1f})  "
              f"{'ok' if fr.z_ecl<=FITNESS_NSIGMA else 'EXCEEDS 3sigma'}")
        print(f"  galactic P2: z={fr.z_gal:.2f}  (S7b was {s7b[name]['gal']:.1f})  "
              f"{'ok' if fr.z_gal<=FITNESS_NSIGMA else 'EXCEEDS 3sigma'}")
        print(f"  N(corrected)={sn.n_sources}  -> {'PASS' if fr.passes else 'FAIL -> UNCLASSIFIED-by-unfitness'}")
    (ROOT / "state/fitness_s9.json").write_text(json.dumps(out, indent=2))
    print("\nwrote state/fitness_s9.json")


def run_dipole(meta):
    fit = json.load(open(ROOT / "state/fitness_s9.json"))
    a3 = json.load(open(ROOT / "state/x_alpha_dkin_a3.json"))
    cl = fiducial_clustering_cl(LMAX)
    out = {}
    apex = {}
    for name in ["catwise", "quaia"]:
        if not fit[name]["PASS"]:
            out[name] = {"status": "UNCLASSIFIED-by-unfitness"}
            print(f"{name}: SKIP (failed fitness)"); continue
        sn, counts = build_corrected_sn(name, meta)
        f = fit_dipole(counts, sn.geom)
        T = float(np.linalg.norm(f.vec - sn.dkin_central))
        # clustering-aware significance nulls (fixed + marginalized)
        Tfix = run_null_T_clustered(sn, N_MOCKS_FLOOR, 90001, cl)
        frac = (Tfix >= T).mean()
        sig = float(stats.norm.isf(max(frac, 1e-300))) if frac > 0 else float("inf")
        out[name] = {"status": "PASS", "D_raw": f.amp_raw, "D_deb": f.amp_debiased,
                     "apex_l": f.l_deg, "apex_b": f.b_deg, "D_kin": float(np.linalg.norm(sn.dkin_central)),
                     "excess_T": T, "sigma_clustering_aware": sig, "Tnull_max": float(Tfix.max()),
                     "apex_sep_CMB": angsep_deg(f.vec, CMB_APEX_VEC),
                     "apex_sep_ecl_pole": angsep_deg(f.vec, ECL_POLE_VEC)}
        apex[name] = f.vec
        print(f"\n=== {name.upper()} UNBLINDED === D={f.amp_raw:.5f} apex=({f.l_deg:.1f},{f.b_deg:.1f}) "
              f"excess={T:.5f} sigma(clustering-aware)={sig:.2f}")
    if len(apex) == 2:
        out["D6_apex_sep"] = float(angsep_deg(apex["catwise"], apex["quaia"]))
    (ROOT / "state/session9_results.json").write_text(json.dumps(out, indent=2, default=float))
    print("\nwrote state/session9_results.json")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=["fitness", "dipole"])
    a = ap.parse_args()
    meta = json.load(open(ROOT / "state/survey_meta.json"))
    (run_fitness if a.mode == "fitness" else run_dipole)(meta)


if __name__ == "__main__":
    main()
