#!/usr/bin/env python
"""Blind diagnostic (ADDITIVE; NO dipole): is the RACS declination-frame P2 unfitness
cut-reducible? Recompute the two-frame A4 P2 fitness (dec + galactic) at flux cuts {15,12,10}
mJy with the full declination/tile/rms template family. Informs the A8 impact/adversarial-review
session whether a deeper cut removes the residual declination systematic. P2 quadrupole only.
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import healpy as hp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from cosmic_dipole.racs import (build_racs_geometry, declination_template, rms_template,
                                 tile_template)
from cosmic_dipole.radio import fiducial_radio_clustering_cl
from cosmic_dipole.surveys import CMB_APEX_VEC, SurveyNull, d_kin_scalar, make_geometry
from cosmic_dipole.templates import orthogonalize_against_dipole
import scripts.session_R3 as R3

ROOT = Path(__file__).resolve().parent.parent
N_NULLS = 1500          # cf session_R3 step5 uses 3000 nulls; the z_dec difference at 15 mJy
                        # (4.898 here vs 4.917 in sR3_results.json) is pure MC null-batch scatter,
                        # not a discrepancy (A10 close-out review nit 2). Both are FAIL (>3).
X_CENTRAL = 0.8647


def fitness_at(cut):
    g = build_racs_geometry(flux_min=cut)
    keep, counts, pdec, prms, ptile, pb = (g["keep"], g["counts"], g["pdec"], g["prms"],
                                           g["ptile"], g["pb"])
    geom, comp = make_geometry(keep, None)
    dkv = d_kin_scalar(X_CENTRAL, 0.75) * CMB_APEX_VEC
    sn = SurveyNull("racs", geom, comp, int(counts.sum()), dkv)
    T = np.column_stack([
        orthogonalize_against_dipole(declination_template(counts, pdec), geom.pix_vecs),
        orthogonalize_against_dipole(tile_template(counts, ptile), geom.pix_vecs),
        orthogonalize_against_dipole(rms_template(counts, prms), geom.pix_vecs)])
    sin_dec = np.sin(np.radians(pdec)); sin_gal = np.sin(np.radians(pb))
    p2d = 0.5 * (3 * sin_dec**2 - 1); p2g = 0.5 * (3 * sin_gal**2 - 1)

    def slopes(cmap):
        delta = cmap / sn.nbar - 1.0
        Xf = np.column_stack([np.ones(len(delta)), geom.pix_vecs, T])
        th, *_ = np.linalg.lstsq(Xf, delta, rcond=None)
        rr = delta - Xf @ th
        return float(np.polyfit(p2d, rr, 1)[0]), float(np.polyfit(p2g, rr, 1)[0])

    sd, sg = slopes(counts)
    cl = fiducial_radio_clustering_cl(R3.LMAX)
    rng = np.random.default_rng(700003 + int(cut))
    nd = np.empty(N_NULLS); ng = np.empty(N_NULLS)
    for i in range(N_NULLS):
        np.random.seed(int(rng.integers(0, 2**31 - 1)))
        dg = hp.synfast(cl, geom.nside, lmax=R3.LMAX)[keep]
        c = rng.poisson(np.clip(sn.nbar * (1 + dg) * (1 + geom.pix_vecs @ dkv), 0, None))
        nd[i], ng[i] = slopes(c)
    return {"cut_mJy": cut, "N": int(counts.sum()), "z_dec_P2": abs(sd) / nd.std(),
            "z_gal_P2": abs(sg) / ng.std()}


def main():
    res = [fitness_at(c) for c in (15.0, 12.0, 10.0)]
    for r in res:
        print(f"  cut {r['cut_mJy']:>4} mJy  N={r['N']:>7}  z_dec_P2={r['z_dec_P2']:.2f}  "
              f"z_gal_P2={r['z_gal_P2']:.2f}  -> {'PASS' if max(r['z_dec_P2'],r['z_gal_P2'])<=3 else 'FAIL(dec)'}")
    (ROOT / "state/racs_fitness_vs_cut.json").write_text(json.dumps(res, indent=2, default=float))
    print("wrote state/racs_fitness_vs_cut.json -- NO dipole (blind).")


if __name__ == "__main__":
    main()
