#!/usr/bin/env python
"""RACS-low DR1 acquisition / parse / integrity (ADDITIVE; touches NO frozen file).

Parses the pinned VizieR pipe-delimited source catalogue galcut.dat.gz
(J/other/PASA/38.58, Hale et al. 2021, PASA 38 e58 -- RACS-low DR1 Stokes-I source
catalogue, |b|>5deg, -80<dec<+30) into a clean working parquet, and runs BLIND integrity
checks only (count vs published, southern-sky coverage, flux scan, local-rms distribution).

HARD BLINDING: NO dipole, no ell=1 moment, no joint statistic. Counts / ranges / histograms
only. RACS is the unblinded-last arm (A10 frozen df1e02eb).

Column map: the .dat is '|'-delimited with 33 fields (the VizieR TAP schema minus the
service-added 'recno'). Field order verified against the TAP FIELD definitions for
J/other/PASA/38.58/galcut. Key science columns: RAJ2000, DEJ2000 (deg), Ftot (mJy, total
flux density -- the dipole flux), Fpk (mJy/beam), Noise (mJy/beam, per-source LOCAL rms ->
the frozen rms-uniformity gate), Tile/SBID (per-tile systematic template), GLON/GLAT (deg),
Mult/Flag (quality), Ng (number of Gaussian components per source).

Usage: PYTHONPATH=. .venv/bin/python scripts/racs_acquire.py
"""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RACS = ROOT / "data" / "racs"
DAT = RACS / "galcut.dat.gz"
OUT_NPZ = ROOT / "state" / "racs_parsed.npz"          # matches radio.py NVSS_CACHE convention
OUT_JSON = ROOT / "state" / "racs_acquire_integrity.json"

# .dat field index -> column name (33 fields; VizieR 'recno' is NOT in the file).
COLS = [
    "RACS-DR1", "ID", "Tile", "SBID", "MJD", "Ng", "RAJ2000", "DEJ2000",
    "e_RAJ2000", "e_DEJ2000", "Ftot", "e_Ftot", "s_Ftot", "Fpk", "e_Fpk",
    "amaj", "e_amaj", "bmin", "e_bmin", "PA", "e_PA", "amaj0", "e_amaj0",
    "bmin0", "e_bmin0", "PA0", "e_PA0", "Mult", "Sep", "Noise", "GLON", "GLAT", "Flag",
]
N_FIELDS = len(COLS)
PUBLISHED_N = 2_123_638          # Hale+2021 RACS-low DR1 source catalogue (|b|>5, -80<dec<+30)
FLUX_SCAN_MJY = [10.0, 12.0, 15.0, 20.0, 25.0]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse() -> dict:
    """Stream the pipe-delimited .dat.gz into typed arrays for the science columns."""
    idx = {c: i for i, c in enumerate(COLS)}
    fcols = ["RAJ2000", "DEJ2000", "Ftot", "Fpk", "Noise", "GLON", "GLAT"]
    icols = ["SBID", "Ng"]
    scols = ["Tile", "Mult", "Flag"]
    buf: dict[str, list] = {c: [] for c in fcols + icols + scols}
    n_bad = 0
    with gzip.open(DAT, "rt", encoding="latin-1") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("|")
            if len(parts) != N_FIELDS:
                n_bad += 1
                continue
            for c in fcols:
                v = parts[idx[c]].strip()
                buf[c].append(float(v) if v else np.nan)
            for c in icols:
                v = parts[idx[c]].strip()
                buf[c].append(int(v) if v else -1)
            for c in scols:
                buf[c].append(parts[idx[c]].strip())
    if n_bad:
        print(f"WARNING: {n_bad} malformed lines skipped")
    out = {
        "ra": np.asarray(buf["RAJ2000"], float),
        "dec": np.asarray(buf["DEJ2000"], float),
        "ftot": np.asarray(buf["Ftot"], float),          # mJy, total flux (the dipole flux)
        "fpk": np.asarray(buf["Fpk"], float),            # mJy/beam
        "noise": np.asarray(buf["Noise"], float),        # mJy/beam, per-source local rms
        "l": np.asarray(buf["GLON"], float),
        "b": np.asarray(buf["GLAT"], float),
        "tile": np.asarray(buf["Tile"], dtype="<U16"),
        "sbid": np.asarray(buf["SBID"], int),
        "ng": np.asarray(buf["Ng"], int),
        "mult": np.asarray(buf["Mult"], dtype="<U2"),
        "flag": np.asarray(buf["Flag"], dtype="<U8"),
    }
    out["_n_bad"] = n_bad
    return out


def main() -> None:
    digest = sha256(DAT)
    print(f"SHA256({DAT.name}) = {digest}")
    d = parse()
    n = len(d["ra"])

    # Cross-check the file's GLON/GLAT against astropy on a random sample (no dipole).
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    rng = np.random.default_rng(0)
    s = rng.choice(n, size=2000, replace=False)
    gc = SkyCoord(ra=d["ra"][s] * u.deg, dec=d["dec"][s] * u.deg).galactic
    db = np.abs(gc.b.deg - d["b"][s])
    dl = np.minimum(np.abs(gc.l.deg - d["l"][s]), 360 - np.abs(gc.l.deg - d["l"][s]))
    glat_max_resid = float(np.nanmax(db))
    glon_max_resid = float(np.nanmax(dl))

    flux_counts = {f"n_Ftot_gt_{int(c)}mJy": int((d["ftot"] > c).sum())
                   for c in FLUX_SCAN_MJY}
    b10 = np.abs(d["b"]) > 10.0                                 # project galactic mask, BLIND counts
    flux_counts_b10 = {f"n_Ftot_gt_{int(c)}mJy_b10": int(((d["ftot"] > c) & b10).sum())
                       for c in FLUX_SCAN_MJY}

    integ = {
        "file": DAT.name,
        "sha256": digest,
        "bytes": DAT.stat().st_size,
        "n_total": n,
        "published_hale2021_galcut": PUBLISHED_N,
        "count_match": n == PUBLISHED_N,
        "n_malformed_skipped": int(d["_n_bad"]),
        "dec_min_deg": float(np.nanmin(d["dec"])),
        "dec_max_deg": float(np.nanmax(d["dec"])),
        "glat_abs_min_deg": float(np.nanmin(np.abs(d["b"]))),   # expect ~5 (galcut)
        "glat_abs_max_deg": float(np.nanmax(np.abs(d["b"]))),
        "glat_astropy_max_resid_deg": glat_max_resid,           # file vs astropy sanity
        "glon_astropy_max_resid_deg": glon_max_resid,
        "Ftot_median_mJy": float(np.nanmedian(d["ftot"])),
        "Ftot_min_mJy": float(np.nanmin(d["ftot"])),
        "noise_median_mJybeam": float(np.nanmedian(d["noise"])),
        "noise_p05_mJybeam": float(np.nanpercentile(d["noise"], 5)),
        "noise_p95_mJybeam": float(np.nanpercentile(d["noise"], 95)),
        "n_unique_tiles": int(np.unique(d["tile"]).size),
        "dipole_computed": False,
        **flux_counts,
        **flux_counts_b10,
    }
    OUT_JSON.write_text(json.dumps(integ, indent=2))
    OUT_NPZ.parent.mkdir(parents=True, exist_ok=True)
    np.savez(OUT_NPZ, ra=d["ra"], dec=d["dec"], ftot=d["ftot"], fpk=d["fpk"],
             noise=d["noise"], l=d["l"], b=d["b"], tile=d["tile"], sbid=d["sbid"],
             ng=d["ng"], mult=d["mult"], flag=d["flag"])
    print(json.dumps(integ, indent=2))
    print(f"\nworking cache -> {OUT_NPZ} ({OUT_NPZ.stat().st_size/1e6:.1f} MB)")
    print(f"integrity -> {OUT_JSON}")


if __name__ == "__main__":
    main()
