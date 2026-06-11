#!/usr/bin/env python
"""INDEPENDENT AUDIT (review-only; writes ONLY under review/).

Tests the builder's claim that the GATE (c) magnitude/apex failure at amp~D_kin is
the documented Rician/sqrt-clipping noise floor (shot noise alone, S/N<1.3 at D_kin),
NOT a directional/systematic/estimator defect.

Three independent characterizations, all at the CMB-apex direction (dir 0):

  A. CORRECTED pipeline (mirrors scripts/desi_gate_injrec.py exactly): clustering
     synfast(C_ell)+Poisson on the real footprint, A6/A7-orthogonalized templates,
     fixed projector. amp grid {1,2,3,3.65,4,5} x D_kin. Reports debiased-magnitude
     bias, apex error, AND the per-component VECTOR mean (the S/N-independent test).

  B. PURE-SHOT-NOISE CONTROL (the KEY test): NO clustering, NO templates -- plain
     fit_dipole on Poisson counts = nbar*comp*(1+D.rhat). This is a pure Rician
     noise-floor experiment. If the debiased-magnitude bias here QUANTITATIVELY
     matches the corrected pipeline's bias at the same S/N, the bias is shot noise
     alone (no systematic/directional component).

  C. ANALYTIC Rician prediction: from the analytic per-vector sigma_D (sqrt(trace Cov)),
     compute the expected debiased-magnitude bias of sqrt(max(0,|Dvec|^2 - trace Cov))
     by a closed Monte-Carlo over a 3-D Gaussian centered at the true vector with the
     analytic covariance (NO map sampling at all -- a pure statistics check of the
     transform). If A, B, C all agree, the chain {estimator -> transform -> shot noise}
     is closed with no room for a systematic.

S/N is defined per the builder: S/N = (amp * D_kin) / sigma_D, sigma_D = sqrt(trace Cov_vec).

BLIND: dipoles fit on MOCKS only. No real DESI dipole / Gate-D / joint. The real
DESI counts are NEVER fed to any dipole fit here.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import healpy as hp
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cosmic_dipole.estimator import fit_dipole  # noqa: E402
from cosmic_dipole.finalize import fixed_projector, templated_dipole_cov  # noqa: E402
from cosmic_dipole.templates import orthogonalize_against_dipole  # noqa: E402
from cosmic_dipole.surveys import CMB_APEX_VEC, SurveyNull, analytic_cov  # noqa: E402
from cosmic_dipole.sky import lb_to_unitvec, unitvec_to_lb, angsep_deg  # noqa: E402
from cosmic_dipole import desi  # noqa: E402

N_MOCK = int(sys.argv[1]) if len(sys.argv) > 1 else 400
SEED = 770011
SYNFAST_LMAX = 191
SYS_TEMPLATE_COLS = ["EBV", "PSFDEPTH_W1", "STARDENS", "PSFDEPTH_R", "GALDEPTH_G"]
# amp grid: includes the prompt's 3.65 (S/N>=~1.85 claim) bracketing D_kin and the excess
AMP_GRID = [1.0, 2.0, 3.0, 3.65, 4.0, 5.0]


def debias(vec, cov):
    return np.sqrt(max(0.0, vec @ vec - np.trace(cov)))


def main():
    dg = desi.build_desi_geometry()
    geom = dg.geom
    pv = geom.pix_vecs
    comp = dg.completeness
    nbar = dg.n_eff / comp.sum()
    base = nbar * comp

    xa = json.loads((ROOT / "state" / "desi_xalpha_dkin.json").read_text())
    d_kin = xa["D_kin_central"]["D_kin"]

    # --- independent sigma_D / D_kin re-derivation -------------------------------
    # analytic_cov uses the frozen [1,x,y,z] design on n_sources Poisson level.
    dk_vec = d_kin * CMB_APEX_VEC
    sn = SurveyNull("desi", geom, comp, dg.n_sources, dk_vec)
    C_plain = analytic_cov(sn)
    sigma_D_plain = float(np.sqrt(np.trace(C_plain)))

    # templated analytic cov (corrected pipeline) at central D_kin
    T = np.column_stack([orthogonalize_against_dipole(
        desi.load_hpmap_template(c, dg.keep, comp), pv) for c in SYS_TEMPLATE_COLS])
    C_tmpl = templated_dipole_cov(geom, comp, T, dk_vec, nbar)
    sigma_D_tmpl = float(np.sqrt(np.trace(C_tmpl)))

    u_cmb = CMB_APEX_VEC
    P = fixed_projector(geom, comp, T)
    cl = desi.fiducial_desi_clustering_cl(SYNFAST_LMAX)

    rng = np.random.default_rng(SEED)
    out = {
        "audit": "recovery_vs_snr + pure_shot_noise_control",
        "blind": True, "n_mock": N_MOCK,
        "d_kin_desi_rederived": d_kin,
        "nbar_per_pix": float(nbar), "n_eff": float(dg.n_eff),
        "n_sources_footprint": int(dg.n_sources),
        "sigma_D_plain_analytic": sigma_D_plain,
        "sigma_D_templated_analytic": sigma_D_tmpl,
        "snr_at_dkin_plain": d_kin / sigma_D_plain,
        "snr_at_dkin_templated": d_kin / sigma_D_tmpl,
        "grid": [],
    }

    t0 = time.time()
    for amp in AMP_GRID:
        dvec = amp * d_kin * u_cmb
        d_true = float(np.linalg.norm(dvec))
        snr_plain = d_true / sigma_D_plain
        snr_tmpl = d_true / sigma_D_tmpl

        # ---- A. corrected (clustering + templates + fixed projector) ----
        recA = np.empty((N_MOCK, 3)); ampA = np.empty(N_MOCK); lbA = np.empty((N_MOCK, 2))
        # ---- B. pure shot noise (no clustering, plain fit_dipole) ----
        recB = np.empty((N_MOCK, 3)); ampB = np.empty(N_MOCK); lbB = np.empty((N_MOCK, 2))
        cov_tmpl = templated_dipole_cov(geom, comp, T, dvec, nbar)
        for i in range(N_MOCK):
            # A: clustering + Poisson + corrected estimator
            np.random.seed(int(rng.integers(0, 2**31 - 1)))
            dgr = hp.synfast(cl, geom.nside, lmax=SYNFAST_LMAX)[dg.keep]
            meanA = base * (1.0 + dgr) * (1.0 + pv @ dvec)
            cA = rng.poisson(np.clip(meanA, 0.0, None)).astype(float)
            th = P @ cA
            vA = th[1:4] / th[0]
            recA[i] = vA
            ampA[i] = debias(vA, cov_tmpl)
            lbA[i] = unitvec_to_lb(vA)

            # B: pure shot noise (NO clustering), plain estimator + its own Poisson cov
            meanB = base * (1.0 + pv @ dvec)
            cB = rng.poisson(np.clip(meanB, 0.0, None)).astype(float)
            fitB = fit_dipole(cB, geom)
            recB[i] = fitB.vec
            ampB[i] = fitB.amp_debiased
            lbB[i] = (fitB.l_deg, fitB.b_deg)

        def summarize(rec, amps, lbs, snr):
            mean_vec = rec.mean(0)
            sem = rec.std(0, ddof=1) / np.sqrt(N_MOCK)
            z = (mean_vec - dvec) / sem
            med_amp = float(np.median(amps))
            frac_bias = (med_amp - d_true) / d_true
            u_inj = dvec / d_true
            uvecs = np.array([lb_to_unitvec(l, b) for l, b in lbs])
            apex = float(angsep_deg(uvecs.mean(0), u_inj))
            return {
                "snr": float(snr),
                "max_abs_z": float(np.max(np.abs(z))),
                "vector_pass": bool(np.max(np.abs(z)) <= 4.0),
                "median_debiased_amp": med_amp,
                "frac_bias": float(frac_bias),
                "apex_err_deg": apex,
                "mag_pass": bool(abs(frac_bias) <= 0.05),
                "apex_pass": bool(apex <= 5.0),
                "mean_vec_minus_true": list(map(float, mean_vec - dvec)),
            }

        gp = {
            "amp_factor": amp, "d_true": d_true,
            "A_corrected": summarize(recA, ampA, lbA, snr_tmpl),
            "B_pure_shot_noise": summarize(recB, ampB, lbB, snr_plain),
        }
        # bias agreement A vs B at matched amp (different S/N because different sigma_D)
        gp["bias_A_minus_B"] = gp["A_corrected"]["frac_bias"] - gp["B_pure_shot_noise"]["frac_bias"]
        out["grid"].append(gp)
        print(f"amp {amp:>4}x  S/N(plain)={snr_plain:5.2f}  "
              f"A bias={gp['A_corrected']['frac_bias']:+.3f} apex={gp['A_corrected']['apex_err_deg']:5.2f}  |  "
              f"B(shot) bias={gp['B_pure_shot_noise']['frac_bias']:+.3f} apex={gp['B_pure_shot_noise']['apex_err_deg']:5.2f}  "
              f"vecZ A={gp['A_corrected']['max_abs_z']:.2f} B={gp['B_pure_shot_noise']['max_abs_z']:.2f}")

    # ---- C. analytic Rician transform check (NO maps) ----
    # Draw Dvec ~ N(true, C_plain), apply the debias transform, compare bias to B.
    print("\n--- C: analytic Rician transform (pure-statistics, no map sampling) ---")
    cgrid = []
    L = np.linalg.cholesky(C_plain)
    rngC = np.random.default_rng(SEED + 99)
    for amp in AMP_GRID:
        dvec = amp * d_kin * u_cmb
        d_true = float(np.linalg.norm(dvec))
        NC = 200000
        draws = dvec + (rngC.standard_normal((NC, 3)) @ L.T)
        amps = np.sqrt(np.clip(np.einsum("ij,ij->i", draws, draws) - np.trace(C_plain), 0, None))
        med = float(np.median(amps))
        fb = (med - d_true) / d_true
        cgrid.append({"amp_factor": amp, "snr_plain": d_true / sigma_D_plain,
                      "analytic_frac_bias": fb})
        print(f"amp {amp:>4}x  S/N={d_true/sigma_D_plain:5.2f}  analytic Rician bias={fb:+.3f}")
    out["C_analytic_rician_transform"] = cgrid

    out["elapsed_sec"] = time.time() - t0
    (ROOT / "review" / "desi_recovery_vs_snr_audit.json").write_text(json.dumps(out, indent=2))
    print(f"\n[done {out['elapsed_sec']:.0f}s] sigma_D(plain)={sigma_D_plain:.5f} "
          f"sigma_D(tmpl)={sigma_D_tmpl:.5f} D_kin={d_kin:.5f} "
          f"-> S/N@D_kin(plain)={d_kin/sigma_D_plain:.2f}")


if __name__ == "__main__":
    main()
