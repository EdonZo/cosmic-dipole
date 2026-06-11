#!/usr/bin/env python
"""D2 STEP 3 GATE (a): the c_WISE transfer bound (FROZEN A11 decision 2/8 + confirm-item 6).

Measures BLIND how much the CatWISE/unWISE selection systematic transfers into the DESI density,
expressed as the FPR-model coefficient c of  y_DESI = c * y_IR + kappa_DESI * S + eps.

Procedure (frozen A11 sec.4 c_max; dipole-protected, regress ell>=2 ONLY):
  regressors = unWISE W1-depth (hpmap PSFDEPTH_W1) + the CatWISE A6/A7 family (ebv, w1cov)
               reprojected onto the DESI footprint, each orthogonalized vs [1,x,y,z];
  beta_t = completeness-weighted regression of the selection-corrected DESI overdensity on the
           orthogonalized (ell>=2) templates WITH [1,x,y,z] in the design (so the DESI ell=1 is
           PROJECTED OUT -- beta_t depends only on the DESI ell>=2 structure);
  induced ell=1 = the estimator's dipole of (1 + sum_t beta_t * T_t_UNorthogonalized);
  c_hat = |induced ell=1| / 0.0115016        (0.0115016 = locked |y_IR_raw|, finalize_obs.json).

DECISION (frozen): c_hat <= 0.1 -> projected Gate-D headline; (0.1, 0.25] -> full-vector Gate-D;
c_hat > 0.25 -> HARD FAIL (DESI never unblinded, arc closes at the locked PRELIM).

BLIND-SAFE: the DESI data dipole is NEVER computed; the gate's induced ell=1 is a systematic-
transfer quantity (beta from ell>=2 only) and is used solely to select the Gate-D form, then
discarded. Writes state/desi_gate_cwise.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.templates import orthogonalize_against_dipole  # noqa: E402
from cosmic_dipole.sky import unitvec_to_lb  # noqa: E402
from cosmic_dipole import desi  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent

# Frozen denominator = locked raw IR excess amplitude |y_IR_raw| (finalize_obs.json T_obs_raw).
C_DENOM = 0.0115016
C_GATE_PROJECTED = 0.10     # c_hat <= this -> projected Gate-D headline
C_GATE_FULLVEC = 0.25       # (0.10, 0.25] -> full-vector Gate-D; > 0.25 -> HARD FAIL


def overdensity(counts_w, completeness):
    nbar_w = counts_w.sum() / completeness.sum()
    with np.errstate(invalid="ignore", divide="ignore"):
        d = counts_w / (nbar_w * completeness) - 1.0
    d[~np.isfinite(d)] = 0.0
    return d


def induced_dipole(delta_sys, completeness, geom):
    """Estimator dipole vector of a systematic overdensity field delta_sys: feed the model COUNTS
    counts_i = c_i * (1 + delta_sys_i) (nbar cancels in the ratio) through the frozen estimator's
    completeness-weighted projector, D_vec = theta[1:]/theta[0]. (For delta_sys=0 -> D=0; for
    delta_sys = D.r_hat -> D_vec = D, exactly mirroring fit_dipole.)"""
    counts = completeness * (1.0 + delta_sys)
    theta = geom.proj @ counts
    return theta[1:] / theta[0]


def run_gate(weighted: bool = True):
    dg = desi.build_desi_geometry()
    geom = dg.geom
    pv = geom.pix_vecs
    counts = dg.counts_w if weighted else dg.counts_raw
    delta = overdensity(counts, dg.completeness)

    # regressors on the DESI footprint
    regs_unorth = {
        "unWISE_W1depth": desi.load_hpmap_template("PSFDEPTH_W1", dg.keep, dg.completeness),
        "catwise_ebv":    desi.catwise_phys_template_on_desi("ebv", dg.keep),
        "catwise_w1cov":  desi.catwise_phys_template_on_desi("w1cov", dg.keep),
    }
    names = list(regs_unorth)
    T_un = np.column_stack([regs_unorth[n] for n in names])              # (npix, k) un-orthogonalized
    T_orth = np.column_stack([orthogonalize_against_dipole(regs_unorth[n], pv) for n in names])

    # completeness-weighted regression: delta ~ [1, x, y, z, T_orth...]; beta_t = template coeffs.
    # [1,x,y,z] absorb the DESI ell=1 -> beta_t reflects ell>=2 coupling ONLY (dipole-protected).
    X = np.column_stack([np.ones(len(delta)), pv, T_orth])
    w = dg.completeness
    Xw = X * np.sqrt(w)[:, None]
    yw = delta * np.sqrt(w)
    beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    beta_t = beta[4:]                                                     # (k,)

    # induced ell=1 = estimator dipole of the systematic overdensity sum_t beta_t T_t_unorth
    delta_sys = T_un @ beta_t
    dvec_induced = induced_dipole(delta_sys, dg.completeness, geom)
    c_amp = float(np.linalg.norm(dvec_induced))
    c_hat = c_amp / C_DENOM

    # per-template breakdown (each template's own induced ell=1 contribution)
    per = {}
    for j, n in enumerate(names):
        dvj = induced_dipole(beta_t[j] * T_un[:, j], dg.completeness, geom)
        per[n] = {"beta": float(beta_t[j]), "induced_ell1_amp": float(np.linalg.norm(dvj)),
                  "induced_c": float(np.linalg.norm(dvj) / C_DENOM)}

    if c_hat <= C_GATE_PROJECTED:
        decision = "PASS-projected-GateD-headline"
        gateD_form = "projected"
        hard_fail = False
    elif c_hat <= C_GATE_FULLVEC:
        decision = "PASS-fallback-full-vector-GateD"
        gateD_form = "full-vector"
        hard_fail = False
    else:
        decision = "HARD-FAIL-DESI-never-unblinded"
        gateD_form = "none"
        hard_fail = True

    return {
        "weighted": weighted,
        "c_hat": c_hat,
        "induced_ell1_amp": c_amp,
        "induced_ell1_lb": list(unitvec_to_lb(dvec_induced)) if c_amp > 0 else None,
        "denominator_yIRraw": C_DENOM,
        "regressors": names,
        "per_template": per,
        "gate_thresholds": {"projected_le": C_GATE_PROJECTED, "fullvec_le": C_GATE_FULLVEC},
        "decision": decision,
        "gateD_form_in_force": gateD_form,
        "hard_fail": hard_fail,
    }


def main():
    primary = run_gate(weighted=True)       # WEIGHT_SYS-corrected residuals (frozen "selection-corrected")
    sens = run_gate(weighted=False)         # raw (pre-correction) sensitivity -- conservative upper bound
    out = {"gate": "a-c_WISE", "blind": True, "primary_weighted": primary,
           "sensitivity_raw_unweighted": sens,
           "note": "blind WISE-transfer bound; DESI dipole NOT computed; selects the Gate-D form for D3"}
    (ROOT / "state" / "desi_gate_cwise.json").write_text(json.dumps(out, indent=2))
    print(f"[GATE a c_WISE]  c_hat (weighted/selection-corrected) = {primary['c_hat']:.4f}")
    print(f"  per-template c: " + ", ".join(f"{k}={v['induced_c']:.4f}(beta {v['beta']:+.4f})"
                                            for k, v in primary['per_template'].items()))
    print(f"  raw-unweighted sensitivity c_hat = {sens['c_hat']:.4f}")
    print(f"  DECISION: {primary['decision']}  -> Gate-D form = {primary['gateD_form_in_force'].upper()}")
    print(f"  thresholds: <=0.10 projected | (0.10,0.25] full-vector | >0.25 HARD FAIL")


if __name__ == "__main__":
    main()
