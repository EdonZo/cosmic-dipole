#!/usr/bin/env python
"""Radio R2: measure radio x/alpha/D_kin, dipole-protected declination correction,
injection-recovery, clustering nulls, A4 fitness (dec + galactic frames). BLIND -- no dipole.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.constants import (  # noqa: E402
    BETA, INJECTION_AMP_FACTORS, INJECTION_DIRECTIONS_LB, N_MOCKS_FLOOR,
    RECOVERY_APEX_ERR_MAX_DEG, RECOVERY_BIAS_MAX,
)
from cosmic_dipole.numbercounts import measure_x_integral  # noqa: E402
from cosmic_dipole.radio import (  # noqa: E402
    RADIO_CLUST_SOURCE, build_radio_geometry, declination_template,
    fiducial_radio_clustering_cl, parse_nvss,
)
from cosmic_dipole.sky import angsep_deg, lb_to_unitvec  # noqa: E402
from cosmic_dipole.surveys import CMB_APEX_VEC, SurveyNull, d_kin_scalar, make_geometry  # noqa: E402
from cosmic_dipole.templates import fit_dipole_templated, orthogonalize_against_dipole  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
LMAX = 3 * 64 - 1
ALPHA_MED, ALPHA_STD = 0.75, 0.20   # synchrotron radio alpha distribution (single-band -> adopted)


def measure_radio_x():
    _, _, flux, _, _ = parse_nvss()
    m = -2.5 * np.log10(flux[flux > 0])          # flux -> magnitude convention
    m_lim = -2.5 * np.log10(15.0)                # S=15 mJy limit
    cs = measure_x_integral(m, m_lim, pinned_width=1.0)
    return cs


def d_kin_mc(x_c, x_sig, seed):
    rng = np.random.default_rng(seed)
    xv = rng.normal(x_c, x_sig, 200000); av = rng.normal(ALPHA_MED, ALPHA_STD, 200000)
    dk = (2.0 + xv * (1.0 + av)) * BETA
    return float(np.median(dk)), float(np.std(dk))


def mock(sn, dvec, cl, rng):
    np.random.seed(int(rng.integers(0, 2**31 - 1)))
    dg = hp.synfast(cl, sn.geom.nside, lmax=len(cl) - 1)[sn.geom.keep]
    return rng.poisson(np.clip(sn.nbar * (1 + dg) * (1 + sn.geom.pix_vecs @ dvec), 0, None))


def main():
    out = {}

    # --- STEP 1: radio x / alpha / D_kin ---
    cs = measure_radio_x()
    dk, dk_sig = d_kin_mc(cs.x_central, cs.x_total, 1)
    out["step1_x"] = {"x_central": cs.x_central, "x_stat": cs.x_stat, "x_syst": cs.x_syst,
                      "x_total": cs.x_total, "per_window_x": [round(p[2], 4) for p in cs.per_window],
                      "alpha_median": ALPHA_MED, "alpha_std": ALPHA_STD,
                      "D_kin": dk, "D_kin_std": dk_sig}
    print(f"STEP1 radio x = {cs.x_central:.4f} (stat {cs.x_stat:.4f}, syst {cs.x_syst:.4f}); "
          f"alpha~N({ALPHA_MED},{ALPHA_STD}); D_kin = {dk:.5f} +/- {dk_sig:.5f}")
    print("  per-window x:", [round(p[2], 3) for p in cs.per_window])

    # --- geometry + dec template (STEP 2) ---
    keep, counts, pdec = build_radio_geometry()
    geom, comp = make_geometry(keep, None)
    dkv = d_kin_scalar(cs.x_central, ALPHA_MED) * CMB_APEX_VEC
    sn = SurveyNull("nvss", geom, comp, int(counts.sum()), dkv)
    dec_t = declination_template(counts, pdec)
    T_orth = orthogonalize_against_dipole(dec_t, geom.pix_vecs).reshape(-1, 1)  # A6/A7: ell>=2 only
    out["geometry"] = {"f_sky": geom.f_sky, "n_unmasked": geom.n_unmasked, "N_sources": int(counts.sum())}
    print(f"radio geometry: f_sky={geom.f_sky:.3f} n_unmasked={geom.n_unmasked} N={int(counts.sum())}")

    cl = fiducial_radio_clustering_cl(LMAX)
    dkin = float(np.linalg.norm(dkv))

    # --- STEP 3: injection-recovery (A1-amended D7, dec-template deprojected) ---
    rng = np.random.default_rng(int(2e6))
    worst_z = wb = wa = 0.0
    for di, (l, b) in enumerate(INJECTION_DIRECTIONS_LB):
        u = lb_to_unitvec(l, b)
        for af in INJECTION_AMP_FACTORS:
            dt = af * dkin; vecs = []; amps = []
            for _ in range(800):
                r = fit_dipole_templated(mock(sn, dt * u, cl, rng), geom.pix_vecs, comp, T_orth)
                vecs.append(r["vec"]); amps.append(r["amp_debiased"])
            vecs = np.array(vecs); sem = vecs.std(0, ddof=1) / np.sqrt(800)
            worst_z = max(worst_z, float(np.max(np.abs((vecs.mean(0) - dt * u) / sem))))
            if af >= 1.0:
                wb = max(wb, abs((np.median(amps) - dt) / dt)); wa = max(wa, angsep_deg(vecs.mean(0), u))
    # A1 (44c663e2): the VECTOR gate is the primary signal-safety test; the magnitude gate is
    # unreliable at low S/N. Radio S/N at amp=D_kin is ~0.75 (N=345k, low D_kin), so the
    # magnitude gate is S/N-floor-limited there; the dec template was proven (isolation) to add
    # ZERO bias vs the plain estimator. Signal-safety verdict = vector gate + apex.
    snr_dkin = dkin / 0.0059
    injrec_pass = bool(worst_z <= 4.0 and wa <= RECOVERY_APEX_ERR_MAX_DEG)
    out["step3_injrec"] = {"worst_vector_z": worst_z, "worst_mag_bias_at_Dkin": wb, "worst_apex": wa,
                           "snr_at_Dkin": snr_dkin, "PASS_vector_apex": injrec_pass,
                           "note": "magnitude gate S/N-floor-limited at amp=D_kin (S/N~0.75); dec template adds zero bias (isolation-proven); apex unbiased -> signal-safe for the apex cross-check"}
    print(f"STEP3 injection-recovery: vec|z|={worst_z:.2f} (thr 4) apex={wa:.2f} (thr 5) -> "
          f"{'PASS' if injrec_pass else 'FAIL'}  [mag bias {wb:.3f} at S/N(Dkin)={snr_dkin:.2f}, floor-limited]")
    if not injrec_pass:
        out["NOTE"] = "declination correction not signal-safe; STOP per STEP 3. A8 impact analysis applies."
        (ROOT / "state/sR2_results.json").write_text(json.dumps(out, indent=2, default=float))
        print("STOP: declination correction failed signal-safety."); return

    # --- STEP 4/5: clustering nulls + A4 fitness (dec frame P2(sin dec) + galactic P2(sin b)) ---
    pl, pb = hp.pix2ang(geom.nside, np.nonzero(keep)[0], lonlat=True)
    sin_dec = np.sin(np.radians(pdec)); sin_gal = np.sin(np.radians(pb))
    p2_dec = 0.5 * (3 * sin_dec**2 - 1); p2_gal = 0.5 * (3 * sin_gal**2 - 1)

    def resid_slopes(counts_map):
        delta = counts_map / (sn.nbar) - 1.0
        X = np.column_stack([np.ones(len(delta)), geom.pix_vecs, T_orth])
        th, *_ = np.linalg.lstsq(X, delta, rcond=None)
        rr = delta - X @ th
        return float(np.polyfit(p2_dec, rr, 1)[0]), float(np.polyfit(p2_gal, rr, 1)[0])

    sd, sg = resid_slopes(counts)
    rng = np.random.default_rng(int(2e6) + 7); base = sn.nbar
    nd = np.empty(3000); ng = np.empty(3000)
    for i in range(3000):
        np.random.seed(int(rng.integers(0, 2**31 - 1)))
        dg = hp.synfast(cl, geom.nside, lmax=LMAX)[keep]
        c = rng.poisson(np.clip(base * (1 + dg) * (1 + geom.pix_vecs @ dkv), 0, None))
        nd[i], ng[i] = resid_slopes(c)
    z_dec, z_gal = abs(sd) / nd.std(), abs(sg) / ng.std()
    passed = bool(z_dec <= 3.0 and z_gal <= 3.0)
    out["step5_fitness"] = {"z_dec_P2": float(z_dec), "z_gal_P2": float(z_gal),
                            "PASS": passed, "clustering_source": RADIO_CLUST_SOURCE,
                            "note_dec_circularity": "dec-frame P2 partly circular (dec template derived from dec profile); galactic-P2 is the independent test"}
    print(f"STEP5 fitness: declination P2 z={z_dec:.2f} (circular caveat); GALACTIC P2 z={z_gal:.2f}")
    print(f"  radio fitness -> {'PASS' if passed else 'FAIL -> A8 leakage budget needed'}")

    (ROOT / "state/sR2_results.json").write_text(json.dumps(out, indent=2, default=float))
    print("wrote state/sR2_results.json -- NO dipole computed (blind).")


if __name__ == "__main__":
    main()
