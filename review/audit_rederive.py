import sys; sys.path.insert(0, ".")
import json, numpy as np, healpy as hp
from scipy import stats
from cosmic_dipole.surveys import (make_geometry, reconstruct_catwise_mask, real_counts,
    d_kin_scalar, CMB_APEX_VEC, SurveyNull, fiducial_clustering_cl)
from cosmic_dipole.templates import (catwise_ebv_template, catwise_w1cov_template,
    orthogonalize_against_dipole, fit_dipole_templated)
from cosmic_dipole.tail import t5_genchi, genchi_sf
from cosmic_dipole.sky import lb_to_unitvec, angsep_deg
LMAX=191
res=json.load(open("state/joint_unblind_results.json"))
a3=json.load(open("state/x_alpha_dkin_a3.json"))["catwise"]
geom,comp=make_geometry(reconstruct_catwise_mask(),None); cnt=real_counts("catwise",geom); pv=geom.pix_vecs
T=np.column_stack([orthogonalize_against_dipole(catwise_ebv_template(geom),pv),
                   orthogonalize_against_dipole(catwise_w1cov_template(geom),pv)])
dkv=d_kin_scalar(a3["x_central"],a3["alpha"]["median"])*CMB_APEX_VEC
sn=SurveyNull("catwise",geom,comp,int(cnt.sum()),dkv); cl=fiducial_clustering_cl(LMAX)
# TEMPLATED analytic cov (dipole block of the augmented design)
nbar=cnt.sum()/comp.sum()
X=np.column_stack([np.ones(len(pv)),pv,T]); mean=nbar*comp*(1+pv@dkv)
xtx_inv=np.linalg.inv(X.T@X); cov_th=xtx_inv@(X.T@(mean[:,None]*X))@xtx_inv
cov_d=cov_th[1:4,1:4]/(nbar**2); lam=np.linalg.eigvalsh(cov_d)
t5=t5_genchi(lam); Tobs=res["ir"]["excess_T"]
print("=== DISPUTE 1: IR significance (templated A6/A7 cov, gen-chi tail) ===")
print(f"  T5(5sigma)={t5:.5e}  Tobs={Tobs:.5e}  Tobs/T5={Tobs/t5:.3f}")
p=genchi_sf(Tobs**2,lam); print(f"  gen-chi p={p:.2e} -> sigma_raw={stats.norm.isf(max(p,1e-300)):.2f}")
# leakage-carried: T_corr = |vec - L - dkv|
leak=json.load(open("state/s13_leakage.json")); Lvec=leak["leakage_L"]*lb_to_unitvec(*leak["leakage_dir_lb"])
ivec=np.array(lb_to_unitvec(*res["ir_apex_raw"]))*res["ir"]["amp"]
Tcorr=np.linalg.norm(ivec-Lvec-dkv); pc=genchi_sf(Tcorr**2,lam)
print(f"  leakage-carried Tcorr={Tcorr:.5e} ({Tcorr/t5:.3f}xT5) -> sigma={stats.norm.isf(max(pc,1e-300)):.2f}")
# quick empirical: 3000 templated nulls, max T
rng=np.random.default_rng(424242); mx=0.0
for _ in range(3000):
    np.random.seed(int(rng.integers(0,2**31-1))); dg=hp.synfast(cl,64,lmax=LMAX)[geom.keep]
    c=rng.poisson(np.clip(nbar*comp*(1+dg)*(1+pv@dkv),0,None))
    mx=max(mx,np.linalg.norm(fit_dipole_templated(c,pv,comp,T)["vec"]-dkv))
print(f"  empirical: max of 3000 templated nulls = {mx:.5e}  (Tobs {Tobs:.5e} exceeds it: {Tobs>mx})")

print("\n=== DISPUTE 2: cross-check power (68%-radius vs per-axis sigma) ===")
ir_err=res["ir_apex_err_total_deg"]; rad_err=res["radio_apex_err_deg"]
# 68% containment radius in 2D Gaussian = sqrt(-2 ln 0.32) sigma_axis
factor=np.sqrt(-2*np.log(0.32)); print(f"  68%-radius / per-axis-sigma factor = {factor:.3f}")
sig_ir=np.radians(ir_err)/factor; sig_rad=np.radians(rad_err)/factor
def Pagree_real(n=400000):
    # both apexes scatter about common true apex (tangent-plane gaussian), count sep<15
    a=np.random.default_rng(1)
    th_ir=a.normal(0,sig_ir,(n,2)); th_rad=a.normal(0,sig_rad,(n,2))
    sep=np.degrees(np.sqrt(np.sum((th_ir-th_rad)**2,axis=1)))  # small-angle tangent approx
    return (sep<=15).mean()
def Pagree_sys(n=400000):
    # H_sys: IR full apex = kinematic + random-excess; radio = kinematic + radio-excess(measured dir)
    a=np.random.default_rng(2)
    dk_ir=res["ir"]["Dkin"]; dk_r=res["radio"]["Dkin"]
    exc_ir=res["ir"]["excess_T"]; ivec_k=dk_ir*CMB_APEX_VEC
    rvec=np.array(lb_to_unitvec(*res["radio"]["lb"]))*res["radio"]["amp"]
    # random excess directions for IR; radio fixed at measured
    u=a.normal(size=(n,3)); u/=np.linalg.norm(u,axis=1,keepdims=True)
    ir_full=ivec_k+exc_ir*u
    seps=np.degrees(np.arccos(np.clip((ir_full@rvec)/(np.linalg.norm(ir_full,axis=1)*np.linalg.norm(rvec)),-1,1)))
    return (seps<=15).mean()
pr=Pagree_real(); ps=Pagree_sys()
print(f"  P(sep<=15 | real, CORRECT per-axis sigma) = {pr:.3f}   (joint review said 0.22)")
print(f"  P(sep<=15 | systematic, full apex incl kinematic) = {ps:.3f}")
print(f"  direction-only LR = {pr/ps:.1f}   (joint review said ~6, Fable5 said ~11.5)")

print("\n=== DISPUTE 4: post-hoc joint sigma (Stouffer) ===")
p_ir=p; p_rad=res["radio"]["frac_ge"]  # 0.0119
z=(stats.norm.isf(p_ir)+stats.norm.isf(p_rad))/np.sqrt(2)
print(f"  IR p={p_ir:.2e}, radio p={p_rad}; Stouffer Z = {z:.2f} sigma (ASSUMES INDEPENDENCE; POST-HOC, NOT pre-registered)")
