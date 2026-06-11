#!/usr/bin/env python
"""REVIEWER B independent re-derivation (shared check 1 + claim-2 anchors).

Own code throughout for: geometry, templates, templated dipole fits, e_lock GLS,
Gate-D Mahalanobis, angles. The frozen GLS joint recipe is DRIVEN from this harness
(allowed); only genchi_sf/fit_pot are imported from cosmic_dipole.tail (the frozen
tail). Reads ONLY primary on-disk inputs: state/desi_parsed.npz, the two hpmaps FITS,
state/finalize_obs.json, review/fable5_nulls.npz, state/joint_unblind_results.json,
state/logs/desi_nulls/nulls_220001_10000.csv, and the raw randoms FITS (weight checks).

Writes review/d3_dispB_rederive_out.json. NO files outside review/ touched.
"""
import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np
from astropy.io import fits
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from cosmic_dipole.tail import genchi_sf, fit_pot  # frozen tail recipe only  # noqa: E402

NSIDE = 64
NPIX = hp.nside2npix(NSIDE)
TEMPLATES = ["EBV", "PSFDEPTH_W1", "STARDENS", "PSFDEPTH_R", "GALDEPTH_G"]
WSYS_CLIP = (0.5, 2.0)
# frozen pins (transcribed from A11/A12/D2 -- marked TRANSCRIBED in the report)
KAPPA_IR, KAPPA_DESI = 0.35, 0.05
SIGMA_S_PRIMARY, SIGMA_S_ROBUST = 1.0e-3, 2.0e-3
F_OD_NVSS, RHO_CENTRAL, F_TEMP_ROBUST = 1.69, 0.10, 1.69
D_KIN_DESI = 0.0029065033373535873
D_KIN_DESI_X_ENV = {0.4: 0.003261950815577212, 0.65: 0.003758686654235712,
                    0.9: 0.004255422492894212}
L_DESI_AMP, L_DESI_LB = 0.0011925914874407679, (133.6392665257825, 36.91051511601457)
CMB_LB = (264.021, 48.253)
E_LOCK_AMP_FROZEN = 0.010570300076160067
RNG_MASTER = 230301
N_JOINT_MOCKS = 10_000


def lb2v(l, b):
    lr, br = np.radians(l), np.radians(b)
    return np.array([np.cos(br) * np.cos(lr), np.cos(br) * np.sin(lr), np.sin(br)])


def v2lb(v):
    v = np.asarray(v, float)
    n = np.linalg.norm(v)
    l = np.degrees(np.arctan2(v[1], v[0])) % 360.0
    b = np.degrees(np.arcsin(v[2] / n))
    return [float(l), float(b)]


def ang(u, v):
    u = np.asarray(u, float); v = np.asarray(v, float)
    c = (u @ v) / (np.linalg.norm(u) * np.linalg.norm(v))
    return float(np.degrees(np.arccos(np.clip(c, -1, 1))))


CMB_VEC = lb2v(*CMB_LB)
L_DESI_VEC = L_DESI_AMP * lb2v(*L_DESI_LB)

# ---------------------------------------------------------------- geometry (own code)
d = np.load(ROOT / "state/desi_parsed.npz")
rpix = hp.ang2pix(NSIDE, d["ran_l"], d["ran_b"], lonlat=True)
ran_map = np.bincount(rpix, weights=d["ran_w"], minlength=NPIX)
in_foot = ran_map > 0
full_level = np.percentile(ran_map[in_foot], 95.0)
frac = ran_map / full_level
keep = frac > 0.5
comp = np.minimum(frac[keep], 1.0)
ipix = np.nonzero(keep)[0]
th, ph = hp.pix2ang(NSIDE, ipix)
pv = np.column_stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])

dpix = hp.ang2pix(NSIDE, d["l"], d["b"], lonlat=True)
w_src = np.asarray(d["w"], float)
wsys_src = np.asarray(d["w_sys"], float)
counts_w = np.bincount(dpix, weights=w_src, minlength=NPIX)[keep]
counts_nosys = np.bincount(dpix, weights=w_src / wsys_src, minlength=NPIX)[keep]
counts_raw = np.bincount(dpix, minlength=NPIX).astype(float)[keep]
in_keep = keep[dpix]
n_eff = float(w_src[in_keep].sum() ** 2 / np.sum(w_src[in_keep] ** 2))
n_src_foot = int(in_keep.sum())

# ---------------------------------------------------------------- templates (own code)
def load_template(col):
    full = np.full(hp.nside2npix(256), np.nan)
    for cap in ["N", "S"]:
        with fits.open(ROOT / f"data/desi/QSO_mapprops_healpix_nested_nside256_{cap}.fits",
                       memmap=True) as h:
            c = np.asarray(h[1].data[col], float)
        m = np.isfinite(c)
        take = m & ~np.isfinite(full)
        full[take] = c[take]
        both = m & np.isfinite(full) & ~take
        full[both] = 0.5 * (full[both] + c[both])
    ring = hp.reorder(full, n2r=True)
    deg = hp.ud_grade(ring, NSIDE, order_in="RING", order_out="RING")
    t = deg[keep].copy()
    good = np.isfinite(t)
    t[~good] = np.nanmean(t[good])
    return (t - t.mean()) / t.std()


Tmat = np.column_stack([load_template(c) for c in TEMPLATES])
X1 = np.column_stack([np.ones(len(comp)), pv])           # [1, x, y, z] on footprint


def ell1_coeffs(field, weights=None):
    """OLS (optionally weighted) ell<=1 coefficients of a field on the footprint."""
    if weights is None:
        beta, *_ = np.linalg.lstsq(X1, field, rcond=None)
    else:
        sw = np.sqrt(weights)
        beta, *_ = np.linalg.lstsq(X1 * sw[:, None], field * sw, rcond=None)
    return beta  # [mono, dx, dy, dz]


def orth_dipole(t):
    return t - X1 @ ell1_coeffs(t)


T_orth = np.column_stack([orth_dipole(Tmat[:, j]) for j in range(Tmat.shape[1])])


def fit_dipole_templated(counts):
    X = comp[:, None] * np.column_stack([np.ones(len(comp)), pv, T_orth])
    theta, *_ = np.linalg.lstsq(X, counts, rcond=None)
    return theta[1:4] / theta[0]


def derive_wsys(counts, protect):
    nbar = counts.sum() / comp.sum()
    delta = counts / (nbar * comp) - 1.0
    delta[~np.isfinite(delta)] = 0.0
    T = T_orth if protect else Tmat
    X = np.column_stack([np.ones(len(comp)), T])
    sw = np.sqrt(comp)
    coef, *_ = np.linalg.lstsq(X * sw[:, None], delta * sw, rcond=None)
    return np.clip(1.0 / (1.0 + X @ coef), *WSYS_CLIP)


# ---------------------------------------------------------------- dipole matrix (own)
have = counts_nosys > 0
ratio = np.ones_like(counts_w)
ratio[have] = counts_w[have] / counts_nosys[have]
a_ratio = ell1_coeffs(ratio)                      # unweighted OLS ell=1 of the multiplier
ratio_prot = ratio - pv @ a_ratio[1:4]
a_ratio_cw = ell1_coeffs(ratio, weights=comp)     # comp-weighted variant
ratio_prot_cw = ratio - pv @ a_ratio_cw[1:4]

w_linprot = derive_wsys(counts_nosys, protect=True)
w_linunprot = derive_wsys(counts_nosys, protect=False)
a_linw = ell1_coeffs(w_linunprot)                 # ell=1 of the linear-derived weight

D = {
    "headline_unprotected_SYSNet": fit_dipole_templated(counts_w),
    "PROTECTED_stripL1": fit_dipole_templated(counts_nosys * ratio_prot),
    "protected_stripL1_compweighted": fit_dipole_templated(counts_nosys * ratio_prot_cw),
    "protected_linear": fit_dipole_templated(counts_nosys * w_linprot),
    "linear_unprotected_anchor": fit_dipole_templated(counts_nosys * w_linunprot),
    "no_imaging_weight": fit_dipole_templated(counts_nosys),
    "raw_weights_off_doublecorr": fit_dipole_templated(counts_raw),
}

# ---------------------------------------------------------------- e_lock (own GLS)
fin = json.load(open(ROOT / "state/finalize_obs.json"))
jur = json.load(open(ROOT / "state/joint_unblind_results.json"))
npz = np.load(ROOT / "review/fable5_nulls.npz")
y_ir_carried = np.array(fin["vec"]) - np.array(fin["leakage_vec"]) - np.array(fin["dkin_vec"])
y_ir_raw = np.array(fin["vec"]) - np.array(fin["dkin_vec"])
y_nvss = np.array(npz["radio_vec"]) - np.array(npz["radio_dkin"])
D_KIN_NVSS, D_KIN_IR = float(jur["radio"]["Dkin"]), float(jur["ir"]["Dkin"])
C_IR = np.cov((npz["ir_null_vecs"] - npz["ir_null_vecs"].mean(0)).T)
C_NVSS = np.cov((npz["radio_null_vecs"] - npz["radio_null_vecs"].mean(0)).T)


def gls(y, X, Sm):
    Si = np.linalg.inv(Sm)
    A = np.linalg.inv(X.T @ Si @ X)
    return A @ X.T @ Si @ y, A


def assemble2(kappa_ir, ss_ax, f_od):
    X = np.kron(np.array([1.0, 1.0])[:, None], np.eye(3))
    W = np.kron(np.array([kappa_ir, 1.0])[:, None], np.eye(3))
    Sig = np.zeros((6, 6))
    Sig[:3, :3] = C_IR
    Sig[3:, 3:] = C_NVSS * f_od
    return X, Sig + ss_ax ** 2 * (W @ W.T)


X2, Sm2 = assemble2(KAPPA_IR, SIGMA_S_PRIMARY / np.sqrt(3.0), F_OD_NVSS)
E_LOCK_VEC, _ = gls(np.concatenate([y_ir_carried, y_nvss]), X2, Sm2)
e_lock_amp = float(np.linalg.norm(E_LOCK_VEC))

X2r, Sm2r = assemble2(KAPPA_IR, 0.0, 1.0)
Eh_r, A_r = gls(np.concatenate([y_ir_raw, y_nvss]), X2r, Sm2r)
sig_2arm_raw = float(stats.norm.isf(max(genchi_sf(float(Eh_r @ Eh_r), np.linalg.eigvalsh(A_r)), 1e-300)))

# ---------------------------------------------------------------- C_DESI + Gate-D (own)
V = np.array([[float(p) for p in ln.split(",")[2:5]]
              for ln in (ROOT / "state/logs/desi_nulls/nulls_220001_10000.csv").read_text().splitlines()
              if ln and not ln.startswith("#") and not ln.startswith("key")])
C_DESI = np.cov(V.T)
Ci = np.linalg.inv(C_DESI)
lam_D = np.linalg.eigvalsh(C_DESI)
sigma_D = float(np.sqrt(np.trace(C_DESI)))


def gateD(Dv):
    y_d = Dv - D_KIN_DESI * CMB_VEC - L_DESI_VEC
    sig = float(stats.norm.isf(max(genchi_sf(float(y_d @ y_d), lam_D), 1e-300)))
    dd = y_d - E_LOCK_VEC
    m2 = float(dd @ Ci @ dd)
    return {"y_excess_amp": float(np.linalg.norm(y_d)), "DESI_sector_sigma": sig,
            "maha_chi2_3": m2, "maha_p": float(stats.chi2.sf(m2, 3)),
            "refuted": bool(stats.chi2.sf(m2, 3) < 0.0027)}


# ---------------------------------------------------------------- joint (frozen recipe, own harness)
def assemble9(C_D, ss_ax, f_od, rho, dkin_desi):
    X = np.kron(np.ones((3, 1)), np.eye(3))
    W = np.kron(np.array([KAPPA_IR, 1.0, KAPPA_DESI])[:, None], np.eye(3))
    Sig = np.zeros((9, 9))
    Sig[0:3, 0:3] = C_IR
    Sig[3:6, 3:6] = C_NVSS * f_od
    Sig[6:9, 6:9] = C_D
    cross = rho * np.sqrt(np.diag(C_IR)[:, None] * np.diag(C_D)[None, :]) * np.eye(3)
    Sig[0:3, 6:9] = cross
    Sig[6:9, 0:3] = cross.T
    return X, Sig + ss_ax ** 2 * (W @ W.T)


def joint_stat(D_on, C_D, dkin_desi, sigma_s, f_od, rho, seed, D_off=None, which="on"):
    X, Sm = assemble9(C_D, sigma_s / np.sqrt(3.0), f_od, rho, dkin_desi)
    D_use = D_on if which == "on" else D_off
    y = np.concatenate([y_ir_carried, y_nvss, D_use - dkin_desi * CMB_VEC - L_DESI_VEC])
    Eh, A = gls(y, X, Sm)
    T = float(np.linalg.norm(Eh))
    lam_A = np.linalg.eigvalsh(A)
    sg = float(stats.norm.isf(max(genchi_sf(T ** 2, lam_A), 1e-300)))
    Si = np.linalg.inv(Sm)
    P = A @ X.T @ Si
    Lch = np.linalg.cholesky(Sm + 1e-20 * np.eye(9))
    rng = np.random.default_rng(seed)
    yk = rng.standard_normal((N_JOINT_MOCKS, 9)) @ Lch.T
    Ehk = yk @ P.T
    Tn = np.sqrt(np.einsum("ij,ij->i", Ehk, Ehk))
    pot = fit_pot(Tn)
    if T > pot["u"]:
        p_pot = pot["frac"] * float(stats.genpareto.sf(T - pot["u"], pot["c"], 0.0, pot["scale"]))
    else:
        p_pot = float((Tn >= T).mean())
    sp = float(stats.norm.isf(max(p_pot, 1e-300)))
    return {"T_A11": T, "apex": v2lb(Eh), "sigma_genchi": sg, "sigma_pot": sp,
            "lower_edge": float(min(sg, sp))}


def downstream(D_on, D_off):
    head = joint_stat(D_on, C_DESI, D_KIN_DESI, SIGMA_S_PRIMARY, F_OD_NVSS, RHO_CENTRAL, RNG_MASTER)
    rob = {
        "sigma_S=2e-3": joint_stat(D_on, C_DESI, D_KIN_DESI, SIGMA_S_ROBUST, F_OD_NVSS, RHO_CENTRAL, RNG_MASTER + 11),
        "f_temp=1.69": joint_stat(D_on, C_DESI * F_TEMP_ROBUST, D_KIN_DESI, SIGMA_S_PRIMARY, F_OD_NVSS, RHO_CENTRAL, RNG_MASTER + 12),
        "rho->0_deoverlap": joint_stat(D_on, C_DESI, D_KIN_DESI, SIGMA_S_PRIMARY, F_OD_NVSS, 0.0, RNG_MASTER + 13),
        "rho=0.2": joint_stat(D_on, C_DESI, D_KIN_DESI, SIGMA_S_PRIMARY, F_OD_NVSS, 0.20, RNG_MASTER + 14),
    }
    for xk, dkk in D_KIN_DESI_X_ENV.items():
        rob[f"x={xk}"] = joint_stat(D_on, C_DESI, dkk, SIGMA_S_PRIMARY, F_OD_NVSS, RHO_CENTRAL,
                                    RNG_MASTER + int(xk * 100))
    rob["weights-off"] = joint_stat(D_on, C_DESI, D_KIN_DESI, SIGMA_S_PRIMARY, F_OD_NVSS, RHO_CENTRAL,
                                    RNG_MASTER + 20, D_off=D_off, which="off")
    rmin = min(rob.items(), key=lambda kv: kv[1]["lower_edge"])
    return {"joint": head, "gateD": gateD(D_on),
            "robustness": {k: v["lower_edge"] for k, v in rob.items()},
            "robustness_min": {"at": rmin[0], "lower_edge": rmin[1]["lower_edge"]}}


OUTROWS = {}
for k in ["headline_unprotected_SYSNet", "PROTECTED_stripL1", "protected_linear", "no_imaging_weight"]:
    OUTROWS[k] = downstream(D[k], D["raw_weights_off_doublecorr"])

# ---------------------------------------------------------------- claim-2 anchors (own)
removed_by_sysnet = D["PROTECTED_stripL1"] - D["headline_unprotected_SYSNet"]
removed_by_linear = D["no_imaging_weight"] - D["linear_unprotected_anchor"]
# cap axis (per-pixel N-fraction indicator, comp-weighted ell=1) -- own code
ncap = np.bincount(dpix, weights=d["photsys"].astype(float), minlength=NPIX)[keep]
with np.errstate(invalid="ignore", divide="ignore"):
    capfrac = np.where(counts_raw > 0, ncap / counts_raw, 0.0)
beta_cap, *_ = np.linalg.lstsq(X1 * comp[:, None], capfrac * comp, rcond=None)
cap_axis = beta_cap[1:4] / np.linalg.norm(beta_cap[1:4])
# mean random-weight per pixel: angular structure of the randoms' WEIGHT column
ranw_sum = np.bincount(rpix, weights=d["ran_w"], minlength=NPIX)[keep]
ranw_cnt = np.bincount(rpix, minlength=NPIX)[keep]
mean_ranw = ranw_sum / np.maximum(ranw_cnt, 1)
a_ranw = ell1_coeffs(mean_ranw / mean_ranw.mean())
ncap_pix = capfrac > 0.5
mean_ranw_N, mean_ranw_S = float(mean_ranw[ncap_pix].mean()), float(mean_ranw[~ncap_pix].mean())
# per-pixel mean WEIGHT_SYS of the data (the actual catalog field)
wsys_sum = np.bincount(dpix, weights=wsys_src, minlength=NPIX)[keep]
mean_wsys = wsys_sum / np.maximum(counts_raw, 1)
a_wsys = ell1_coeffs(np.where(counts_raw > 0, mean_wsys, 1.0))
mean_wsys_N = float(wsys_src[in_keep & (d["photsys"] == 1)].mean())
mean_wsys_S = float(wsys_src[in_keep & (d["photsys"] == 0)].mean())

# randoms WEIGHT_SYS column check (raw FITS, subsampled)
ran_checks = {}
for cap in ["NGC", "SGC"]:
    with fits.open(ROOT / f"data/desi/QSO_{cap}_0_clustering.ran.fits", memmap=True) as h:
        t = h[1].data
        cols = t.columns.names
        sl = slice(None, None, 37)
        row = {"cols": list(cols)}
        for c in ["WEIGHT", "WEIGHT_SYS", "WEIGHT_COMP"]:
            if c in cols:
                v = np.asarray(t[c][sl], float)
                row[c] = {"mean": float(v.mean()), "min": float(v.min()), "max": float(v.max()),
                          "frac_eq_1": float(np.mean(np.isclose(v, 1.0)))}
        ran_checks[cap] = row

OUT = {
    "geometry": {"n_pix": int(keep.sum()), "n_sources_foot": n_src_foot, "n_eff": n_eff},
    "anchors": {"e_lock_amp": e_lock_amp, "e_lock_apex": v2lb(E_LOCK_VEC),
                "e_lock_absdiff_vs_frozen": abs(e_lock_amp - E_LOCK_AMP_FROZEN),
                "joint2_raw_sigmaS0": sig_2arm_raw},
    "dipoles": {k: {"vec": list(map(float, v)), "amp": float(np.linalg.norm(v)),
                    "apex": v2lb(v), "amp_over_Dkin": float(np.linalg.norm(v) / D_KIN_DESI),
                    "ang_to_Elock": ang(v, E_LOCK_VEC), "ang_to_CMB": ang(v, CMB_VEC)}
                for k, v in D.items()},
    "downstream": OUTROWS,
    "sigma_D": sigma_D,
    "claim2": {
        "ratio_ell1_coeffs": list(map(float, a_ratio[1:4])),
        "ratio_ell1_amp": float(np.linalg.norm(a_ratio[1:4])),
        "ratio_ell1_apex": v2lb(a_ratio[1:4]),
        "removed_by_sysnet_vec": list(map(float, removed_by_sysnet)),
        "removed_by_sysnet_amp": float(np.linalg.norm(removed_by_sysnet)),
        "removed_by_sysnet_apex": v2lb(removed_by_sysnet),
        "linear_weight_ell1_amp": float(np.linalg.norm(a_linw[1:4])),
        "linear_weight_ell1_apex": v2lb(a_linw[1:4]),
        "removed_by_linear_amp": float(np.linalg.norm(removed_by_linear)),
        "removed_by_linear_apex": v2lb(removed_by_linear),
        "sysnet_over_linear_removal": float(np.linalg.norm(removed_by_sysnet) / np.linalg.norm(removed_by_linear)),
        "anchor_vs_headline_deg": ang(D["linear_unprotected_anchor"], D["headline_unprotected_SYSNet"]),
        "anchor_over_headline_amp": float(np.linalg.norm(D["linear_unprotected_anchor"]) / np.linalg.norm(D["headline_unprotected_SYSNet"])),
        "removed_sysnet_ang_to_minus_y": ang(removed_by_sysnet, lb2v(270.0, 0.0)),
        "removed_sysnet_ang_to_cap_axis": ang(removed_by_sysnet, cap_axis),
        "cap_axis_apex": v2lb(cap_axis),
        "mean_wsys_N": mean_wsys_N, "mean_wsys_S": mean_wsys_S,
        "data_mean_wsys_map_ell1_amp": float(np.linalg.norm(a_wsys[1:4])),
        "data_mean_wsys_map_ell1_apex": v2lb(a_wsys[1:4]),
        "mean_ranw_ell1_amp": float(np.linalg.norm(a_ranw[1:4])),
        "mean_ranw_ell1_apex": v2lb(a_ranw[1:4]),
        "mean_ranw_Ncap": mean_ranw_N, "mean_ranw_Scap": mean_ranw_S,
        "randoms_weight_cols": ran_checks,
    },
}
out_path = ROOT / "review/d3_dispB_rederive_out.json"
out_path.write_text(json.dumps(OUT, indent=1, default=float))

print(f"npix={OUT['geometry']['n_pix']} nsrc={n_src_foot} n_eff={n_eff:.1f}")
print(f"e_lock |E|={e_lock_amp:.18f} absdiff={OUT['anchors']['e_lock_absdiff_vs_frozen']:.2e} "
      f"apex={OUT['anchors']['e_lock_apex']} 2arm_raw={sig_2arm_raw:.4f}")
for k, v in OUT["dipoles"].items():
    print(f"{k:>34}: |D|={v['amp']:.6f} apex=({v['apex'][0]:.2f},{v['apex'][1]:.2f}) "
          f"angE={v['ang_to_Elock']:.2f}")
for k, v in OUTROWS.items():
    print(f"{k:>34}: joint={v['joint']['lower_edge']:.3f} (gc {v['joint']['sigma_genchi']:.3f}/pot "
          f"{v['joint']['sigma_pot']:.3f}) mahaP={v['gateD']['maha_p']:.3g} "
          f"robmin={v['robustness_min']['lower_edge']:.3f}@{v['robustness_min']['at']}")
print("CLAIM2:", json.dumps({k: v for k, v in OUT['claim2'].items() if k != 'randoms_weight_cols'},
                            indent=1, default=str)[:1600])
print("RANDOMS:", json.dumps(ran_checks, indent=1)[:900])
