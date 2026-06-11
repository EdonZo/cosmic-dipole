#!/usr/bin/env python
"""REVIEWER A independent re-derivation (dual review of the D3 disposition).

Re-derives, FROM PRIMARY ON-DISK INPUTS (state/desi_parsed.npz + data/desi hpmaps fits +
state/finalize_obs.json + review/fable5_nulls.npz + state/logs/desi_nulls/*.csv), with the
reviewer's OWN code for the dipole fits / Mahalanobis / angles:

  un-protected (SYSNet headline) vs protected (strip-ell1 / linear-protected / no-imaging):
  |D|, apex (l,b), angle to e_lock, Gate-D Mahalanobis p, joint sigma lower-edge, robustness min.

Plus the reviewer-mandate computations: required-systematic vectors under e_lock-true,
template ell=1 geometry, critical isotropic systematic inflation to un-fire Gate-D,
projections on e_lock, P2 fitness slopes of the non-SYSNet maps, and the
raw-data-vs-unweighted-randoms double-correction check.

Only genchi_sf/fit_pot (the frozen tail functions) are imported from the project; the GLS
assemble, the estimator, the geometry build, and all angle/Mahalanobis algebra are re-written
here. Writes review/d3_dispA_rederive.json. READ-ONLY outside review/.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import healpy as hp
import numpy as np
from astropy.io import fits
from scipy import stats
from scipy.optimize import minimize, brentq

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from cosmic_dipole.tail import genchi_sf, fit_pot  # frozen tail machinery (allowed)  # noqa: E402

OUT = ROOT / "review" / "d3_dispA_rederive.json"
t0 = time.time()
R: dict = {}


def flush():
    OUT.write_text(json.dumps(R, indent=2, default=float))


# ---------------------------------------------------------------- my own sky helpers
def lb2vec(l, b):
    l, b = np.radians(l), np.radians(b)
    return np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])


def vec2lb(v):
    v = np.asarray(v, float)
    n = np.linalg.norm(v)
    if n == 0:
        return (np.nan, np.nan)
    x, y, z = v / n
    return (float(np.degrees(np.arctan2(y, x)) % 360.0), float(np.degrees(np.arcsin(np.clip(z, -1, 1)))))


def ang(u, v):
    u = np.asarray(u, float) / np.linalg.norm(u)
    v = np.asarray(v, float) / np.linalg.norm(v)
    return float(np.degrees(np.arccos(np.clip(u @ v, -1.0, 1.0))))


CMB_LB = (264.021, 48.253)
CMB = lb2vec(*CMB_LB)

# ---------------------------------------------------------------- frozen pins (transcribed, sources cited in report)
D_KIN_DESI = 0.0029065033373535873          # state/desi_xalpha_dkin.json D_kin_central
D_KIN_X_ENV = {0.4: 0.003261950815577212, 0.65: 0.003758686654235712, 0.9: 0.004255422492894212}
L_AMP, L_LB = 0.0011925914874407679, (133.6392665257825, 36.91051511601457)  # desi_gate_leakage.json
L_VEC = L_AMP * lb2vec(*L_LB)
E_LOCK_AMP_FROZEN = 0.010570300076160067    # A11 pin
KAPPA_IR, KAPPA_DESI = 0.35, 0.05
SIGMA_S_PRI, SIGMA_S_ROB = 1.0e-3, 2.0e-3
F_OD_NVSS, RHO_CEN, F_TEMP = 1.69, 0.10, 1.69
SEED_MASTER = 230301
NSIDE = 64
TEMPLATE_COLS = ["EBV", "PSFDEPTH_W1", "STARDENS", "PSFDEPTH_R", "GALDEPTH_G"]

# ---------------------------------------------------------------- STEP A: my own geometry build
print("[A] geometry + counts from state/desi_parsed.npz (my own build)")
d = np.load(ROOT / "state/desi_parsed.npz")
npix = hp.nside2npix(NSIDE)
rpix = hp.ang2pix(NSIDE, np.asarray(d["ran_l"], float), np.asarray(d["ran_b"], float), lonlat=True)
ran_w_map = np.bincount(rpix, weights=np.asarray(d["ran_w"], float), minlength=npix)
ran_raw_map = np.bincount(rpix, minlength=npix).astype(float)
in_foot = ran_w_map > 0
full_level = np.percentile(ran_w_map[in_foot], 95.0)
frac = ran_w_map / full_level
keep = frac > 0.5
comp = np.minimum(frac[keep], 1.0)
ipix = np.nonzero(keep)[0]
plon, plat = hp.pix2ang(NSIDE, ipix, lonlat=True)
pv = np.column_stack([np.cos(np.radians(plat)) * np.cos(np.radians(plon)),
                      np.cos(np.radians(plat)) * np.sin(np.radians(plon)),
                      np.sin(np.radians(plat))])
dpix = hp.ang2pix(NSIDE, np.asarray(d["l"], float), np.asarray(d["b"], float), lonlat=True)
w_src = np.asarray(d["w"], float)
wsys_src = np.asarray(d["w_sys"], float)
counts_w = np.bincount(dpix, weights=w_src, minlength=npix)[keep]
counts_nosys = np.bincount(dpix, weights=w_src / wsys_src, minlength=npix)[keep]
counts_raw = np.bincount(dpix, minlength=npix).astype(float)[keep]
n_pix = int(keep.sum())
n_sources = int(counts_raw.sum())
print(f"   n_pix={n_pix} (claim 8930)  n_sources={n_sources} (claim 1015248)")
R["geometry"] = {"n_pix": n_pix, "n_sources": n_sources,
                 "claim_n_pix": 8930, "claim_n_sources": 1015248}

# unweighted-randoms completeness (for the double-correction check)
full_level_u = np.percentile(ran_raw_map[ran_raw_map > 0], 95.0)
frac_u = ran_raw_map / full_level_u
keep_u = frac_u > 0.5
comp_u_on_keep = np.minimum(frac_u, 1.0)[keep]   # evaluated on the SAME kept pixels

# ---------------------------------------------------------------- STEP B: my own templates
print("[B] imaging templates from data/desi hpmaps (my own loader)")


def load_template(col):
    full = np.full(hp.nside2npix(256), np.nan)
    for cap in ["N", "S"]:
        with fits.open(ROOT / f"data/desi/QSO_mapprops_healpix_nested_nside256_{cap}.fits",
                       memmap=True) as h:
            v = np.asarray(h[1].data[col], float)
        m = np.isfinite(v)
        take = m & ~np.isfinite(full)
        full[take] = v[take]
        both = m & np.isfinite(full) & ~take
        full[both] = 0.5 * (full[both] + v[both])
    ring = hp.reorder(full, n2r=True)
    deg = hp.ud_grade(ring, NSIDE, order_in="RING", order_out="RING")
    t = deg[keep]
    good = np.isfinite(t)
    if not good.all():
        t = t.copy()
        t[~good] = np.nanmean(t[good])
    return (t - t.mean()) / t.std()


Tmat = np.column_stack([load_template(c) for c in TEMPLATE_COLS])


def remove_ell01(f):
    """my own monopole+dipole removal (unweighted lstsq on [1,x,y,z])"""
    X = np.column_stack([np.ones(len(f)), pv])
    beta, *_ = np.linalg.lstsq(X, f, rcond=None)
    return f - X @ beta, beta[1:4]


T_orth = np.column_stack([remove_ell01(Tmat[:, j])[0] for j in range(Tmat.shape[1])])
tmpl_ell1 = {}
for j, c in enumerate(TEMPLATE_COLS):
    _, b1 = remove_ell01(Tmat[:, j])
    tmpl_ell1[c] = {"amp": float(np.linalg.norm(b1)), "apex_lb": list(vec2lb(b1))}
R["template_ell1"] = tmpl_ell1

# ---------------------------------------------------------------- STEP C: my own estimator + variants
print("[C] my own templated WLS estimator; all weight-treatment variants")


def my_dipole(counts):
    X = comp[:, None] * np.column_stack([np.ones(n_pix), pv, T_orth])
    th, *_ = np.linalg.lstsq(X, np.asarray(counts, float), rcond=None)
    return th[1:4] / th[0]


def my_weight_sys(counts, protect):
    nbar = counts.sum() / comp.sum()
    delta = counts / (nbar * comp) - 1.0
    delta[~np.isfinite(delta)] = 0.0
    T = T_orth if protect else Tmat
    X = np.column_stack([np.ones(n_pix), T])
    sw = np.sqrt(comp)
    coef, *_ = np.linalg.lstsq(X * sw[:, None], delta * sw, rcond=None)
    return np.clip(1.0 / (1.0 + X @ coef), 0.5, 2.0)


# headline / no-imaging / raw
D_head = my_dipole(counts_w)
D_nosys = my_dipole(counts_nosys)
D_raw = my_dipole(counts_raw)
# strip-ell1 protected (primary): remove ell=1 of the SYSNet effective multiplier
have = counts_nosys > 0
ratio = np.ones_like(counts_w)
ratio[have] = counts_w[have] / counts_nosys[have]
ratio_prot, ratio_ell1 = remove_ell01(ratio)
ratio_prot = ratio_prot + ratio.mean() - ratio_prot.mean()  # keep monopole: re-add removed mean
# NB: remove_ell01 removes monopole+dipole; spec keeps monopole. Reconstruct exactly:
Xmd = np.column_stack([np.ones(n_pix), pv])
beta_md, *_ = np.linalg.lstsq(Xmd, ratio, rcond=None)
ratio_prot = ratio - pv @ beta_md[1:4]          # subtract ONLY the dipole part (keep monopole)
D_prot = my_dipole(counts_nosys * ratio_prot)
# linear protected / unprotected
D_linprot = my_dipole(counts_nosys * my_weight_sys(counts_nosys, True))
D_linunprot = my_dipole(counts_nosys * my_weight_sys(counts_nosys, False))
# raw vs UNWEIGHTED-randoms completeness (consistent pairing; double-correction check)
X_u = comp_u_on_keep[:, None] * np.column_stack([np.ones(n_pix), pv, T_orth])
th_u, *_ = np.linalg.lstsq(X_u, counts_raw, rcond=None)
D_raw_uran = th_u[1:4] / th_u[0]

# ---------------------------------------------------------------- STEP D: e_lock + C_DESI + Gate-D (my own)
print("[D] e_lock recompute + C_DESI + my own Gate-D Mahalanobis")
fin = json.load(open(ROOT / "state/finalize_obs.json"))
jur = json.load(open(ROOT / "state/joint_unblind_results.json"))
npz = np.load(ROOT / "review/fable5_nulls.npz")
y_ir_carried = np.array(fin["vec"]) - np.array(fin["leakage_vec"]) - np.array(fin["dkin_vec"])
y_ir_raw = np.array(fin["vec"]) - np.array(fin["dkin_vec"])
y_nvss = np.array(npz["radio_vec"]) - np.array(npz["radio_dkin"])
D_KIN_NVSS = float(jur["radio"]["Dkin"])
D_KIN_IR = float(jur["ir"]["Dkin"])
C_IR = np.cov((npz["ir_null_vecs"] - npz["ir_null_vecs"].mean(0)).T)
C_NVSS = np.cov((npz["radio_null_vecs"] - npz["radio_null_vecs"].mean(0)).T)

# my own 2-arm GLS for e_lock
def gls2(y, B, w, Cs, ss_ax):
    X = np.kron(np.asarray(B, float)[:, None], np.eye(3))
    W = np.kron(np.asarray(w, float)[:, None], np.eye(3))
    Sig = np.zeros((6, 6))
    Sig[0:3, 0:3] = Cs[0]
    Sig[3:6, 3:6] = Cs[1]
    Sm = Sig + ss_ax ** 2 * (W @ W.T)
    Si = np.linalg.inv(Sm)
    A = np.linalg.inv(X.T @ Si @ X)
    return A @ X.T @ Si @ y, A


E_lock, _ = gls2(np.concatenate([y_ir_carried, y_nvss]), [1, 1], [KAPPA_IR, 1],
                 [C_IR, C_NVSS * F_OD_NVSS], SIGMA_S_PRI / np.sqrt(3))
e_amp = float(np.linalg.norm(E_lock))
print(f"   e_lock |E| = {e_amp:.18f} (frozen {E_LOCK_AMP_FROZEN:.18f}) "
      f"absdiff={abs(e_amp - E_LOCK_AMP_FROZEN):.2e}; apex={vec2lb(E_lock)}")
R["e_lock"] = {"amp_rederived": e_amp, "amp_frozen": E_LOCK_AMP_FROZEN,
               "absdiff": abs(e_amp - E_LOCK_AMP_FROZEN), "apex_lb": list(vec2lb(E_lock))}

# C_DESI from the committed null cloud
lines = (ROOT / "state/logs/desi_nulls/nulls_220001_10000.csv").read_text().splitlines()
V = np.array([[float(p) for p in ln.split(",")[2:5]] for ln in lines
              if ln and not ln.startswith("#") and not ln.startswith("key")])
C_DESI = np.cov(V.T)
Ci = np.linalg.inv(C_DESI)
lam_DESI = np.linalg.eigvalsh(C_DESI)
sigma_D = float(np.sqrt(np.trace(C_DESI)))
print(f"   C_DESI from {len(V)} nulls; sigma_D={sigma_D:.6f}")


def gate_d(Dvec, dkin=D_KIN_DESI):
    y = np.asarray(Dvec, float) - dkin * CMB - L_VEC
    dm = y - E_lock
    m2 = float(dm @ Ci @ dm)
    p = float(stats.chi2.sf(m2, 3))
    sec_sig = float(stats.norm.isf(max(genchi_sf(float(y @ y), lam_DESI), 1e-300)))
    return y, m2, p, sec_sig


# ---------------------------------------------------------------- STEP E: my own joint harness (frozen GLS recipe)
def assemble3(C_D, ss_ax, f_od, rho, dkin):
    B = np.array([1.0, 1.0, 1.0])
    w = np.array([KAPPA_IR, 1.0, KAPPA_DESI])
    Sig = np.zeros((9, 9))
    Sig[0:3, 0:3] = C_IR
    Sig[3:6, 3:6] = C_NVSS * f_od
    Sig[6:9, 6:9] = C_D
    cross = rho * np.sqrt(np.diag(C_IR)[:, None] * np.diag(C_D)[None, :]) * np.eye(3)
    Sig[0:3, 6:9] = cross
    Sig[6:9, 0:3] = cross.T
    X = np.kron(B[:, None], np.eye(3))
    W = np.kron(w[:, None], np.eye(3))
    return X, Sig + ss_ax ** 2 * (W @ W.T)


def joint_sigma(D_on, D_off, C_D, dkin, sigma_s, f_od, rho, seed, which="on", n_mocks=10000):
    X, Sm = assemble3(C_D, sigma_s / np.sqrt(3), f_od, rho, dkin)
    Duse = D_on if which == "on" else D_off
    y = np.concatenate([y_ir_carried, y_nvss, Duse - dkin * CMB - L_VEC])
    Si = np.linalg.inv(Sm)
    A = np.linalg.inv(X.T @ Si @ X)
    Eh = A @ X.T @ Si @ y
    T = float(np.linalg.norm(Eh))
    lamA = np.linalg.eigvalsh(A)
    sg = float(stats.norm.isf(max(genchi_sf(T ** 2, lamA), 1e-300)))
    P = A @ X.T @ Si
    Lc = np.linalg.cholesky(Sm + 1e-20 * np.eye(9))
    rng = np.random.default_rng(seed)
    yk = rng.standard_normal((n_mocks, 9)) @ Lc.T
    Em = yk @ P.T
    Tn = np.sqrt(np.einsum("ij,ij->i", Em, Em))
    pot = fit_pot(Tn)
    if T > pot["u"]:
        pp = pot["frac"] * float(stats.genpareto.sf(T - pot["u"], pot["c"], 0.0, pot["scale"]))
    else:
        pp = float((Tn >= T).mean())
    sp = float(stats.norm.isf(max(pp, 1e-300)))
    return {"T_A11": T, "apex_lb": list(vec2lb(Eh)), "sigma_genchi": sg, "sigma_pot": sp,
            "lower_edge": float(min(sg, sp))}


def robustness(D_on, D_off):
    rows = {}
    rows["sigma_S=2e-3"] = joint_sigma(D_on, D_off, C_DESI, D_KIN_DESI, SIGMA_S_ROB, F_OD_NVSS, RHO_CEN, SEED_MASTER + 11)
    rows["f_temp=1.69"] = joint_sigma(D_on, D_off, C_DESI * F_TEMP, D_KIN_DESI, SIGMA_S_PRI, F_OD_NVSS, RHO_CEN, SEED_MASTER + 12)
    rows["rho->0_deoverlap"] = joint_sigma(D_on, D_off, C_DESI, D_KIN_DESI, SIGMA_S_PRI, F_OD_NVSS, 0.0, SEED_MASTER + 13)
    rows["rho=0.2"] = joint_sigma(D_on, D_off, C_DESI, D_KIN_DESI, SIGMA_S_PRI, F_OD_NVSS, 0.20, SEED_MASTER + 14)
    for xk, dkk in D_KIN_X_ENV.items():
        rows[f"x={xk}"] = joint_sigma(D_on, D_off, C_DESI, dkk, SIGMA_S_PRI, F_OD_NVSS, RHO_CEN, SEED_MASTER + int(xk * 100))
    rows["weights-off"] = joint_sigma(D_on, D_off, C_DESI, D_KIN_DESI, SIGMA_S_PRI, F_OD_NVSS, RHO_CEN, SEED_MASTER + 20, which="off")
    kmin = min(rows, key=lambda k: rows[k]["lower_edge"])
    return rows, kmin, rows[kmin]["lower_edge"]


# ---------------------------------------------------------------- STEP F: my own plain Poisson-ML D1
def poisson_ml_plain(counts):
    n = np.asarray(counts, float)
    nbar0 = n.sum() / comp.sum()

    def negll_grad(th):
        lnA, D = th[0], th[1:]
        lam = np.clip(np.exp(lnA) * comp * (1.0 + pv @ D), 1e-12, None)
        f = np.sum(lam - n * np.log(lam))
        cmn = 1.0 - n / lam
        g = np.empty(4)
        g[0] = np.sum(cmn * lam)
        for k in range(3):
            g[k + 1] = np.sum(cmn * np.exp(lnA) * comp * pv[:, k])
        return f, g

    res = minimize(negll_grad, np.array([np.log(nbar0), *(D_KIN_DESI * CMB)]),
                   jac=True, method="L-BFGS-B")
    return res.x[1:]


def my_plain_dipole(counts):
    X = comp[:, None] * np.column_stack([np.ones(n_pix), pv])
    th, *_ = np.linalg.lstsq(X, np.asarray(counts, float), rcond=None)
    return th[1:4] / th[0]


# ---------------------------------------------------------------- STEP G: assemble the side-by-side
print("[G] side-by-side re-derivation")
CLAIMS = {  # transcribed from the two committed JSONs for comparison
    "headline_unprotected_SYSNet": {"amp": 0.0036818661460613694, "apex": (289.0520947401483, -30.295647025971476), "angE": 79.16098727742734, "maha_p": 2.223170828536072e-10, "joint": 2.684251565177854, "robmin": 2.463831960159575},
    "PROTECTED_stripL1": {"amp": 0.02163611808487659, "apex": (291.966730367697, -18.358862310430737), "angE": 75.89089922252433, "maha_p": 3.026048393315212e-10, "joint": 4.46689387373094, "robmin": 3.886140748913119},
    "protected_linear": {"amp": 0.01746561915954358, "apex": (294.0946279818773, -16.543915529098356), "angE": 76.94273252259444, "maha_p": 4.499869605377414e-09, "joint": 3.9169428422171975, "robmin": 3.486148549454405},
    "no_imaging_weight": {"amp": 0.01748767362737924, "apex": (294.41006931894367, -16.574230821368758), "angE": 77.22991164397129, "maha_p": 3.6936546664139064e-09, "joint": 3.8948199373121084, "robmin": 3.4689435911973714},
    "linear_unprotected_anchor": {"amp": 0.016893272379537708, "apex": (291.34708115880403, -14.45430446692832), "angE": 73.65831950856428, "maha_p": None, "joint": None, "robmin": None},
    "raw_weights_off_doublecorr": {"amp": 0.010526341954984628, "apex": (216.95253285008556, 4.639769821674548), "angE": 16.3963362696692, "maha_p": None, "joint": None, "robmin": None},
}
variants = {
    "headline_unprotected_SYSNet": D_head,
    "PROTECTED_stripL1": D_prot,
    "protected_linear": D_linprot,
    "no_imaging_weight": D_nosys,
    "linear_unprotected_anchor": D_linunprot,
    "raw_weights_off_doublecorr": D_raw,
}
side = {}
for name, D in variants.items():
    y, m2, p, sec = gate_d(D)
    row = {"amp": float(np.linalg.norm(D)), "apex_lb": list(vec2lb(D)),
           "ang_to_Elock": ang(D, E_lock), "y_vec": list(y),
           "y_amp": float(np.linalg.norm(y)), "maha_chi2": m2, "maha_p": p,
           "DESI_sector_sigma": sec, "y_proj_on_elock": float(y @ (E_lock / e_amp))}
    side[name] = row
    cl = CLAIMS.get(name, {})
    print(f"   {name:>32}: |D|={row['amp']:.6f} (claim {cl.get('amp')}) apex=({row['apex_lb'][0]:.2f},{row['apex_lb'][1]:.2f}) "
          f"angE={row['ang_to_Elock']:.2f} maha_p={p:.3e}")
R["side_by_side_rederived"] = side
R["claims_transcribed"] = {k: {kk: vv for kk, vv in v.items()} for k, v in CLAIMS.items()}
flush()

# joints + robustness for the three key arms (exact seeds)
print("[G2] joint sigma + robustness (exact seeds; my harness)")
joints = {}
for name, D in [("headline_unprotected_SYSNet", D_head), ("PROTECTED_stripL1", D_prot),
                ("protected_linear", D_linprot), ("no_imaging_weight", D_nosys)]:
    jh = joint_sigma(D, D_raw, C_DESI, D_KIN_DESI, SIGMA_S_PRI, F_OD_NVSS, RHO_CEN, SEED_MASTER)
    rows, kmin, rmin = robustness(D, D_raw)
    joints[name] = {"headline": jh, "robust_rows": {k: v["lower_edge"] for k, v in rows.items()},
                    "rob_min_at": kmin, "rob_min": rmin}
    print(f"   {name:>32}: joint lower-edge={jh['lower_edge']:.4f}  rob-min={rmin:.4f} @ {kmin}")
R["joints_rederived"] = joints
flush()

# seed-robustness of the joint (different seed)
js_alt = joint_sigma(D_head, D_raw, C_DESI, D_KIN_DESI, SIGMA_S_PRI, F_OD_NVSS, RHO_CEN, 777001)
jp_alt = joint_sigma(D_prot, D_raw, C_DESI, D_KIN_DESI, SIGMA_S_PRI, F_OD_NVSS, RHO_CEN, 777001)
R["seed_robustness"] = {"headline_seed777001": js_alt, "protected_seed777001": jp_alt}

# D1 cross-estimator (my own)
q_head = my_plain_dipole(counts_w)
ml_head = poisson_ml_plain(counts_w)
q_prot = my_plain_dipole(counts_nosys * ratio_prot)
ml_prot = poisson_ml_plain(counts_nosys * ratio_prot)
R["D1"] = {"headline": {"quad_plain": list(q_head), "ml": list(ml_head), "apex_sep": ang(q_head, ml_head)},
           "protected": {"quad_plain": list(q_prot), "ml": list(ml_prot), "apex_sep": ang(q_prot, ml_prot)}}
print(f"   D1 headline apex-sep={ang(q_head, ml_head):.2f}deg (claim 2.0); protected {ang(q_prot, ml_prot):.2f}deg (claim 0.92)")

# ---------------------------------------------------------------- STEP H: reviewer-mandate computations
print("[H] mandate computations")
# H1: SYSNet-removed ell=1 (restored by protection) + the imaging multiplier's own dipole
restored = D_prot - D_head
removed_by_sysnet = D_nosys - D_head        # what the full imaging weight removes vs no-imaging
R["sysnet_geometry"] = {
    "ell1_restored_by_protection": {"amp": float(np.linalg.norm(restored)), "apex_lb": list(vec2lb(restored)),
                                    "ang_to_Elock": ang(restored, E_lock)},
    "imaging_weight_removes_vs_noimaging": {"amp": float(np.linalg.norm(removed_by_sysnet)),
                                            "apex_lb": list(vec2lb(removed_by_sysnet)),
                                            "ang_to_Elock": ang(removed_by_sysnet, E_lock)},
    "ratio_ell1_coeff": {"amp": float(np.linalg.norm(beta_md[1:4])), "apex_lb": list(vec2lb(beta_md[1:4]))},
    "linear_templates_remove": {"amp": float(np.linalg.norm(D_nosys - D_linunprot)),
                                "apex_lb": list(vec2lb(D_nosys - D_linunprot))},
}

# H2: required systematic vector under e_lock-true, per treatment
# e_lock-true expectation for the DESI dipole: D_expect = D_kin*CMB + B*E_lock + L
D_expect = D_KIN_DESI * CMB + E_lock + L_VEC
req = {}
for name, D in variants.items():
    S = np.asarray(D, float) - D_expect
    req[name] = {"S_amp": float(np.linalg.norm(S)), "S_apex_lb": list(vec2lb(S)),
                 "S_over_Dkin": float(np.linalg.norm(S) / D_KIN_DESI),
                 "S_over_Elock": float(np.linalg.norm(S) / e_amp),
                 "S_ang_to_sysnet_removed": ang(S, removed_by_sysnet),
                 "S_ang_to_D": ang(S, D)}
# and the no-e_lock systematic (what the systematic must be if E=0)
req_noE = {}
for name, D in variants.items():
    S0 = np.asarray(D, float) - (D_KIN_DESI * CMB + L_VEC)
    req_noE[name] = {"S_amp": float(np.linalg.norm(S0)), "S_apex_lb": list(vec2lb(S0))}
R["required_systematic_elock_true"] = req
R["required_systematic_no_elock"] = req_noE
R["D_expect_elock_true"] = {"vec": list(D_expect), "amp": float(np.linalg.norm(D_expect)),
                            "apex_lb": list(vec2lb(D_expect))}
for name in ["headline_unprotected_SYSNet", "PROTECTED_stripL1", "no_imaging_weight"]:
    r = req[name]
    r0 = req_noE[name]
    print(f"   {name:>32}: S_req(e_lock-true) {r['S_amp']:.5f} @ ({r['S_apex_lb'][0]:.1f},{r['S_apex_lb'][1]:.1f}) "
          f"[{r['S_over_Dkin']:.1f}x Dkin]  vs S(no-e_lock) {r0['S_amp']:.5f} @ ({r0['S_apex_lb'][0]:.1f},{r0['S_apex_lb'][1]:.1f})")

# angle between the two posited systematics (the parsimony question)
R["systematic_story_separation_deg"] = {
    name: ang(np.array(variants[name]) - D_expect, np.array(variants[name]) - (D_KIN_DESI * CMB + L_VEC))
    for name in variants}

# H3: critical isotropic systematic inflation to un-fire Gate-D (p back above 0.0027)
eigval, eigvec = np.linalg.eigh(C_DESI)


def maha_p_inflated(Dvec, s_iso):
    y = np.asarray(Dvec, float) - D_KIN_DESI * CMB - L_VEC
    dm = y - E_lock
    dme = eigvec.T @ dm
    m2 = float(np.sum(dme ** 2 / (eigval + s_iso ** 2 / 3.0)))
    return float(stats.chi2.sf(m2, 3))


crit = {}
for name, D in variants.items():
    if maha_p_inflated(D, 0.0) >= 0.0027:
        crit[name] = 0.0
        continue
    crit[name] = float(brentq(lambda s: maha_p_inflated(D, s) - 0.0027, 1e-6, 0.2))
R["critical_iso_systematic_to_unfire_gateD"] = crit
print(f"   critical sigma_sys(iso) to un-fire Gate-D: " +
      ", ".join(f"{k}={v:.5f}" for k, v in crit.items() if CLAIMS.get(k, {}).get('maha_p')))

# H4: P2 fitness slopes (three frames) of each map vs the committed D2 null sigmas
from astropy.coordinates import SkyCoord  # noqa: E402
import astropy.units as u  # noqa: E402
sc = SkyCoord(plon * u.deg, plat * u.deg, frame="galactic")
sin_ecl = np.sin(sc.barycentricmeanecliptic.lat.rad)
sin_dec = np.sin(sc.icrs.dec.rad)
sin_gal = np.sin(np.radians(plat))
P2 = {"ecliptic": 0.5 * (3 * sin_ecl ** 2 - 1), "equatorial_cap": 0.5 * (3 * sin_dec ** 2 - 1),
      "galactic": 0.5 * (3 * sin_gal ** 2 - 1)}
fit_null_sigma = {"ecliptic": 0.0022048756121467302, "equatorial_cap": 0.0019789096722446385,
                  "galactic": 0.0029362435183210413}  # state/desi_gate_fitness.json (D2, weighted-map null)


def p2_slopes(counts):
    nbar = counts.sum() / comp.sum()
    delta = counts / (nbar * comp) - 1.0
    delta[~np.isfinite(delta)] = 0.0
    X = np.column_stack([np.ones(n_pix), pv])
    th, *_ = np.linalg.lstsq(X, delta, rcond=None)
    resid = delta - X @ th
    return {f: float(np.polyfit(P2[f], resid, 1)[0]) for f in P2}


fitness = {}
for name, counts in [("headline_weighted", counts_w), ("no_imaging_weight", counts_nosys),
                     ("protected_stripL1", counts_nosys * ratio_prot)]:
    sl = p2_slopes(counts)
    fitness[name] = {f: {"slope": sl[f], "z_vs_D2_null": abs(sl[f]) / fit_null_sigma[f]} for f in sl}
R["fitness_p2_three_frame"] = fitness
for name, fr in fitness.items():
    print(f"   fitness {name:>22}: " + ", ".join(f"{f} z={fr[f]['z_vs_D2_null']:.2f}" for f in fr))

# H5: double-correction check
R["double_correction_check"] = {
    "raw_vs_WEIGHTEDrandoms_comp": {"amp": float(np.linalg.norm(D_raw)), "apex_lb": list(vec2lb(D_raw)),
                                    "ang_to_Elock": ang(D_raw, E_lock)},
    "raw_vs_UNWEIGHTEDrandoms_comp": {"amp": float(np.linalg.norm(D_raw_uran)), "apex_lb": list(vec2lb(D_raw_uran)),
                                      "ang_to_Elock": ang(D_raw_uran, E_lock)},
}
print(f"   raw|weighted-ran comp: {np.linalg.norm(D_raw):.5f} @ {vec2lb(D_raw)} angE={ang(D_raw, E_lock):.1f}")
print(f"   raw|UNweighted-ran comp: {np.linalg.norm(D_raw_uran):.5f} @ {vec2lb(D_raw_uran)} angE={ang(D_raw_uran, E_lock):.1f}")

# H6: angles of the (292,-18) family to the template ell=1 cluster
clu = {}
for name in ["PROTECTED_stripL1", "no_imaging_weight"]:
    D = variants[name]
    clu[name] = {c: ang(D, lb2vec(*[tmpl_ell1[c]["apex_lb"][0], tmpl_ell1[c]["apex_lb"][1]]))
                 for c in TEMPLATE_COLS}
R["protected_vs_template_dirs_deg"] = clu

# H7: 2-arm anchors
def sig_of(y, B, w, Cs, ss_ax):
    Eh, A = gls2(y, B, w, Cs, ss_ax)
    lamA = np.linalg.eigvalsh(A)
    return float(stats.norm.isf(max(genchi_sf(float(Eh @ Eh), lamA), 1e-300)))


R["anchors"] = {
    "joint2_raw_sigmaS0": sig_of(np.concatenate([y_ir_raw, y_nvss]), [1, 1], [KAPPA_IR, 1], [C_IR, C_NVSS], 0.0),
    "joint2_carried": sig_of(np.concatenate([y_ir_carried, y_nvss]), [1, 1], [KAPPA_IR, 1], [C_IR, C_NVSS * F_OD_NVSS], SIGMA_S_PRI / np.sqrt(3)),
}
print(f"   anchors: 2-arm raw={R['anchors']['joint2_raw_sigmaS0']:.4f} (claim 6.0263), carried={R['anchors']['joint2_carried']:.4f} (claim 5.1729)")

R["runtime_s"] = time.time() - t0
flush()
print(f"\nDONE -> {OUT}  ({R['runtime_s']:.0f}s)")
