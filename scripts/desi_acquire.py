#!/usr/bin/env python
"""D2 STEP 1: DESI DR1 QSO LSS acquisition integrity (ADDITIVE; touches NO frozen file).

BLIND-SAFE / NON-DIRECTIONAL ONLY: SHA256 verification, row counts, z-histogram counts,
effective-area / footprint sanity, weight/random/template column validation. NO dipole, no
ell=1 moment, no Gate-D, no joint. Pins the frozen A11 sample (0d7db6a7 / state/A11_...md
decision 1): DESI DR1 QSO LSS, 0.8 < z < 3.0, N ~ 1,176,570.

Records everything to state/desi_acquire_integrity.json.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u

ROOT = Path(__file__).resolve().parent.parent
DESI = ROOT / "data" / "desi"
NSIDE = 64  # frozen estimator pixelization (constants.NSIDE)

# DESI DR1 clustering randoms are generated at this angular surface density per random file
# (DESI 2024 II / standard LSS pipeline). One numbered random file (here index 0) = 2500/deg^2.
RANDOM_DENSITY_PER_DEG2 = 2500.0

# Published integrity targets (frozen prompt + proposal 745da718 / arXiv:2606.00551 + DESI 2024 II)
PUB_N_Z21 = 856_652      # 0.8<z<2.1, DESI 2024 II arXiv:2411.12020
PUB_N_Z30 = 1_176_570    # 0.8<z<3.0, arXiv:2606.00551 (the frozen A11 sample)
PUB_AREA_DEG2 = 7249.0
PUB_FSKY = 0.17572

FILES_OFFICIAL = [
    "QSO_full_HPmapcut.dat.fits", "QSO_NGC_clustering.dat.fits", "QSO_SGC_clustering.dat.fits",
    "QSO_NGC_0_clustering.ran.fits", "QSO_SGC_0_clustering.ran.fits",
    "QSO_NGC_nz.txt", "QSO_SGC_nz.txt",
]
FILES_HPMAPS = ["QSO_mapprops_healpix_nested_nside256_N.fits",
                "QSO_mapprops_healpix_nested_nside256_S.fits"]

REQUIRED_DATA_WEIGHTS = ["WEIGHT", "WEIGHT_SYS", "WEIGHT_COMP", "WEIGHT_ZFAIL", "WEIGHT_RF",
                         "WEIGHT_FKP"]
REQUIRED_RAN_COLS = ["RA", "DEC", "Z", "WEIGHT", "WEIGHT_SYS", "WEIGHT_COMP", "PHOTSYS"]
CWISE_REGRESSOR_TEMPLATE = "PSFDEPTH_W1"  # unWISE W1-depth regressor for the frozen c_max gate


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_official_sums() -> dict:
    sums = {}
    for fn in ["dr1_LSScats_v1.5.sha256sum", "hpmaps_sha.txt"]:
        p = DESI / fn
        if not p.exists():
            continue
        for line in p.read_text().splitlines():
            parts = line.split()
            if len(parts) == 2:
                sums[parts[1]] = parts[0]
    return sums


def verify_sha(out):
    official = load_official_sums()
    rec = {}
    all_ok = True
    for fn in FILES_OFFICIAL + FILES_HPMAPS:
        p = DESI / fn
        got = sha256(p)
        exp = official.get(fn)
        ok = (exp is not None and got == exp)
        all_ok &= ok
        rec[fn] = {"sha256": got, "official": exp, "bytes": p.stat().st_size, "match": bool(ok)}
    out["sha256"] = rec
    out["sha256_all_match_official"] = bool(all_ok)


def counts(out):
    rec = {}
    # clustering catalogs (canonical LSS-weighted sample)
    clus = {}
    for cap, fn in [("NGC", "QSO_NGC_clustering.dat.fits"), ("SGC", "QSO_SGC_clustering.dat.fits")]:
        with fits.open(DESI / fn, memmap=True) as h:
            z = np.asarray(h[1].data["Z"], float)
            clus[cap] = {
                "nrows": int(len(z)), "zmin": float(z.min()), "zmax": float(z.max()),
                "n_0.8_2.1": int(((z > 0.8) & (z < 2.1)).sum()),
                "n_0.8_3.0": int(((z > 0.8) & (z < 3.0)).sum()),
            }
    clus["TOTAL_0.8_2.1"] = clus["NGC"]["n_0.8_2.1"] + clus["SGC"]["n_0.8_2.1"]
    clus["TOTAL_0.8_3.0"] = clus["NGC"]["n_0.8_3.0"] + clus["SGC"]["n_0.8_3.0"]
    rec["clustering"] = clus
    # full_HPmapcut catalog via Z_not4clus (the LSS redshift)
    with fits.open(DESI / "QSO_full_HPmapcut.dat.fits", memmap=True) as h:
        d = h[1].data
        znc = np.asarray(d["Z_not4clus"], float)
        ps = np.asarray(d["PHOTSYS"])
        vals, cnts = np.unique(ps, return_counts=True)
    rec["full_HPmapcut"] = {
        "nrows": int(len(znc)),
        "n_0.8_2.1_Znot4clus": int(((znc > 0.8) & (znc < 2.1)).sum()),
        "n_0.8_3.0_Znot4clus": int(((znc > 0.8) & (znc < 3.0)).sum()),
        "PHOTSYS": {str(v): int(c) for v, c in zip(vals, cnts)},
    }
    rec["published"] = {"N_0.8_2.1": PUB_N_Z21, "N_0.8_3.0": PUB_N_Z30}
    rec["diff_clustering_vs_published"] = {
        "0.8_2.1": clus["TOTAL_0.8_2.1"] - PUB_N_Z21,
        "0.8_3.0": clus["TOTAL_0.8_3.0"] - PUB_N_Z30,
    }
    out["counts"] = rec


def footprint(out):
    npix = hp.nside2npix(NSIDE)
    cap_area = {}
    ran_count_map = np.zeros(npix, float)
    for cap, fn in [("NGC", "QSO_NGC_0_clustering.ran.fits"),
                    ("SGC", "QSO_SGC_0_clustering.ran.fits")]:
        with fits.open(DESI / fn, memmap=True) as h:
            d = h[1].data
            n_tot = len(d)
            ra = np.asarray(d["RA"], float)
            dec = np.asarray(d["DEC"], float)
        gl = SkyCoord(ra * u.deg, dec * u.deg).galactic
        pix = hp.ang2pix(NSIDE, gl.l.deg, gl.b.deg, lonlat=True)
        ran_count_map += np.bincount(pix, minlength=npix).astype(float)
        cap_area[cap] = {"n_random": int(n_tot),
                         "eff_area_deg2": float(n_tot) / RANDOM_DENSITY_PER_DEG2}
    eff_area = sum(c["eff_area_deg2"] for c in cap_area.values())
    occ = ran_count_map > 0
    # boundary-inflated pixel-touch area (documented as an over-estimate)
    pix_area = hp.nside2pixarea(NSIDE, degrees=True)
    out["footprint"] = {
        "random_density_per_deg2": RANDOM_DENSITY_PER_DEG2,
        "per_cap": cap_area,
        "eff_area_deg2_from_randoms": eff_area,
        "eff_fsky_from_randoms": eff_area / (npix * pix_area),
        "published_area_deg2": PUB_AREA_DEG2,
        "published_fsky": PUB_FSKY,
        "area_diff_deg2": eff_area - PUB_AREA_DEG2,
        "n_nside64_pix_touched": int(occ.sum()),
        "n_nside64_pix_touched_note": "boundary-inflated over-estimate; effective area uses N_random/2500",
        "median_randoms_per_touched_pix": float(np.median(ran_count_map[occ])),
    }
    # cache the random-count coverage map for the build geometry (gitignored state)
    np.save(ROOT / "state" / "desi_random_coverage_nside64.npy", ran_count_map)


def columns(out):
    rec = {}
    with fits.open(DESI / "QSO_NGC_clustering.dat.fits", memmap=True) as h:
        dcols = [c.name for c in h[1].data.columns]
    rec["clustering_data_cols"] = dcols
    rec["data_weights_present"] = {w: (w in dcols) for w in REQUIRED_DATA_WEIGHTS}
    with fits.open(DESI / "QSO_NGC_0_clustering.ran.fits", memmap=True) as h:
        rcols = [c.name for c in h[1].data.columns]
    rec["random_cols"] = rcols
    rec["random_required_present"] = {c: (c in rcols) for c in REQUIRED_RAN_COLS}
    with fits.open(DESI / "QSO_full_HPmapcut.dat.fits", memmap=True) as h:
        fcols = [c.name for c in h[1].data.columns]
    rec["full_imaging_present"] = {c: (c in fcols) for c in
                                   ["EBV", "FLUX_W1", "FLUX_R", "FLUX_G", "FLUX_Z",
                                    "PSFDEPTH_R", "GALDEPTH_G"]}
    with fits.open(DESI / FILES_HPMAPS[0], memmap=True) as h:
        hcols = [c.name for c in h[1].data.columns]
    rec["hpmap_cols"] = hcols
    rec["hpmap_cwise_regressor_present"] = {CWISE_REGRESSOR_TEMPLATE: (CWISE_REGRESSOR_TEMPLATE in hcols),
                                            "EBV": ("EBV" in hcols)}
    out["columns"] = rec


def main():
    out = {"step": "D2-STEP1-acquire-integrity", "blind": True,
           "sample_frozen": "DESI DR1 QSO LSS, 0.8<z<3.0 (A11 decision 1)"}
    verify_sha(out)
    counts(out)
    footprint(out)
    columns(out)
    (ROOT / "state" / "desi_acquire_integrity.json").write_text(json.dumps(out, indent=2))
    # concise stdout summary
    c = out["counts"]
    f = out["footprint"]
    print("SHA256 all match official:", out["sha256_all_match_official"])
    print(f"clustering 0.8<z<3.0 = {c['clustering']['TOTAL_0.8_3.0']} (published {PUB_N_Z30}, "
          f"diff {c['diff_clustering_vs_published']['0.8_3.0']})")
    print(f"clustering 0.8<z<2.1 = {c['clustering']['TOTAL_0.8_2.1']} (published {PUB_N_Z21}, "
          f"diff {c['diff_clustering_vs_published']['0.8_2.1']})")
    print(f"full Z_not4clus 0.8<z<3.0 = {c['full_HPmapcut']['n_0.8_3.0_Znot4clus']}")
    print(f"eff area = {f['eff_area_deg2_from_randoms']:.1f} deg2 (published {PUB_AREA_DEG2}); "
          f"f_sky = {f['eff_fsky_from_randoms']:.5f}")
    print("data weights present:", out["columns"]["data_weights_present"])
    print("random cols present:", out["columns"]["random_required_present"])
    print("hpmap c_WISE regressor present:", out["columns"]["hpmap_cwise_regressor_present"])


if __name__ == "__main__":
    main()
