#!/usr/bin/env python
"""Session 7 STEP 1: D5 fitness pre-check on the REAL catalogs. RUN + RECORD BEFORE the dipole.

Outputs ONLY the latitude-slope fitness statistics + PASS/FAIL per arm -- NOT the science
dipole (computed internally only to remove it from the residual).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmic_dipole.fitness import FITNESS_NSIGMA, fitness_check  # noqa: E402
from cosmic_dipole.surveys import (  # noqa: E402
    SurveyNull, d_kin_vec, load_quaia_completeness, make_geometry,
    real_counts, reconstruct_catwise_mask,
)

ROOT = Path(__file__).resolve().parent.parent


def build_sn(name, meta):
    if name == "catwise":
        geom, comp = make_geometry(reconstruct_catwise_mask(), None)
    else:
        sf, keep = load_quaia_completeness(); geom, comp = make_geometry(keep, sf)
    m = meta[name]
    return SurveyNull(name, geom, comp, m["n_sources"], np.array(m["dkin_central"]))


def main():
    meta = json.load(open(ROOT / "state/survey_meta.json"))
    out = {}
    for name in ["catwise", "quaia"]:
        sn = build_sn(name, meta)
        counts = real_counts(name, sn.geom)
        fr = fitness_check(sn, counts)
        out[name] = {"slope_ecl": fr.slope_ecl, "slope_gal": fr.slope_gal,
                     "sigma_ecl_null": fr.sigma_ecl_null, "sigma_gal_null": fr.sigma_gal_null,
                     "z_ecl": fr.z_ecl, "z_gal": fr.z_gal, "threshold_nsigma": FITNESS_NSIGMA,
                     "PASS": fr.passes}
        print(f"=== {name.upper()} D5 fitness ===")
        print(f"  ecliptic: slope={fr.slope_ecl:+.4e}  sigma_null={fr.sigma_ecl_null:.4e}  "
              f"z={fr.z_ecl:.2f}  ({'ok' if fr.z_ecl<=FITNESS_NSIGMA else 'EXCEEDS'})")
        print(f"  galactic: slope={fr.slope_gal:+.4e}  sigma_null={fr.sigma_gal_null:.4e}  "
              f"z={fr.z_gal:.2f}  ({'ok' if fr.z_gal<=FITNESS_NSIGMA else 'EXCEEDS'})")
        print(f"  -> {'PASS' if fr.passes else 'FAIL -> UNCLASSIFIED-by-unfitness'}")
    (ROOT / "state/fitness.json").write_text(json.dumps(out, indent=2))
    print("\nwrote", ROOT / "state/fitness.json")


if __name__ == "__main__":
    main()
