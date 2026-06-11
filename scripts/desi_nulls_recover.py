#!/usr/bin/env python
"""D2 STEP 2: recover the DESI clustering-aware null tail from the kill-and-recover logs.

Reads state/logs/desi_nulls/*.csv, computes the empirical dipole covariance + sigma_D, fits and
validates the frozen gen-chi tail (lam from the DESI analytic covariance) + the POT cross-check,
and writes state/desi_nulls_results.json. Blind-safe (mock nulls only). NO real DESI dipole.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.surveys import SurveyNull, analytic_cov, CMB_APEX_VEC  # noqa: E402
from cosmic_dipole.tail import (genchi_sf, t5_genchi, fit_pot, t5_pot, GOF_P_MIN, P_RESULT)  # noqa: E402
from cosmic_dipole import desi  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
LOGDIR = ROOT / "state" / "logs" / "desi_nulls"


def load_logs():
    T, V = [], []
    for p in sorted(LOGDIR.glob("nulls_*.csv")):
        for line in p.read_text().splitlines():
            if line.startswith("#") or line.startswith("key"):
                continue
            parts = line.split(",")
            if len(parts) != 5:
                continue
            T.append(float(parts[1])); V.append([float(parts[2]), float(parts[3]), float(parts[4])])
    return np.array(T), np.array(V)


def main():
    T, V = load_logs()
    if len(T) == 0:
        print("no nulls yet"); return
    xa = json.loads((ROOT / "state" / "desi_xalpha_dkin.json").read_text())
    dkc = xa["D_kin_central"]["D_kin"]
    dg = desi.build_desi_geometry()
    sn = SurveyNull("desi", dg.geom, dg.completeness, dg.n_sources, dkc * CMB_APEX_VEC)

    cov_emp = np.cov(V.T)
    cov_an = analytic_cov(sn)
    lam_emp = np.clip(np.linalg.eigvalsh(cov_emp), 1e-30, None)
    lam_an = np.clip(np.linalg.eigvalsh(cov_an), 1e-30, None)
    sigma_D_emp = float(np.sqrt(np.trace(cov_emp)))
    sigma_D_an = float(np.sqrt(np.trace(cov_an)))

    # gen-chi GoF: 2-sample KS of T vs |Normal(0, cov_emp)| reference (blind-safe)
    rng = np.random.default_rng(99)
    ref = np.linalg.norm(rng.multivariate_normal(np.zeros(3), cov_emp, size=300_000), axis=1)
    ks = stats.ks_2samp(T, ref)
    # POT cross-check
    pot = fit_pot(T)
    t5_gc = t5_genchi(lam_emp)
    t5_p = t5_pot(pot)

    out = {
        "n_nulls": int(len(T)),
        "sigma_D_empirical": sigma_D_emp,
        "sigma_D_analytic": sigma_D_an,
        "powercalc_geomA_forecast_sigma_D_vec": 0.004528205815345585,
        "sqrt_eigs_empirical": [float(np.sqrt(x)) for x in lam_emp],
        "T_mean": float(T.mean()), "T_max": float(T.max()),
        "genchi_KS": [float(ks.statistic), float(ks.pvalue)],
        "genchi_pass": bool(ks.pvalue >= GOF_P_MIN),
        "pot": {k: pot[k] for k in ("u", "c", "scale", "n_exc", "frac")},
        "t5_genchi": float(t5_gc), "t5_pot": float(t5_p), "t5_spread": float(abs(t5_gc - t5_p)),
        "D_kin_DESI": dkc,
        "note": "DESI clustering-aware null tail; sigma_D for the leakage-gate threshold L<sigma_D; blind (mocks only)",
    }
    (ROOT / "state" / "desi_nulls_results.json").write_text(json.dumps(out, indent=2))
    print(f"n_nulls={out['n_nulls']}  sigma_D_emp={sigma_D_emp:.6f} (analytic {sigma_D_an:.6f}, "
          f"forecast 0.004528)")
    print(f"gen-chi KS p={ks.pvalue:.3f} ({'PASS' if out['genchi_pass'] else 'FAIL'})  "
          f"t5_genchi={t5_gc:.5f} t5_pot={t5_p:.5f}")


if __name__ == "__main__":
    main()
