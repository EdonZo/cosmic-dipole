# A11 — FROZEN PRE-REGISTRATION (DESI-QSO arc; signed-off DESI amendment)

**Status:** FROZEN. HYPOTHESIS [PRE-REGISTERED AMENDMENT], cite-forward from the DESI Phase-0
design proposal `745da718`, the A11-freeze-stopped gap memory `c24a46da` (its verified chain,
draft pins, and confirm-items carry over verbatim), the locked PRELIM finding `f3ad0dc8`, the
A10 close-out `3e40f2a2`, the frozen pre-registration `0ac4f578` + amendments A1–A10
(`44c663e2`/`0f98af8d`/`7e3ce420`/`b44caf7c`/`0074e6bf`/`da351464`/`70fef592`/`b6a4d03b`/
`301af494`/`b6330667`/`df1e02eb`), and the radio cross-check pre-reg `fda03001`.
**Mode:** ANALYZE (pre-registration freeze). **Blind:** no DESI data acquired, no dipole
computed, RACS remains blind (never-computed across the whole arc).
**Baseline:** HEAD `00ff745`; estimator core (`cosmic_dipole/estimator.py`) **byte-identical**
(empty diff `c751981..HEAD`); additive-only (all `cosmic_dipole/` change since `c751981` is
insertions, estimator core untouched; 29/29 tests pass). This document is a clean commit of the
user-approved design — it makes NO new design choices. The ONLY ambiguity (the decision-10
verdict-table overlap surfaced in `c24a46da`) is resolved by **explicit user decision (reading
β, the conservative partition)**; the six confirm-items are confirmed as stated in `c24a46da`.

This amendment does NOT mutate any prior memory or any frozen constant. **"A11" reuses A10's
never-fired LoTSS-DR2 escalation slot for the DESI amendment** (per `745da718`'s own naming).
The next (fresh) session = D2: acquire DESI DR1, kept **unblinded-last**, and build under these
frozen hard gates.

---

## 0. WHY DESI (carried from `745da718`)

The arc established: IR carries irreducible ℓ=1 systematics + leakage (single-survey
UNCLASSIFIED-by-unfitness); NVSS is clean-but-weak (2.26σ); RACS is disqualified (declination
leakage 1.69× D_kin, 98% NVSS-frame-shared); and the **one unkilled alternative is a shared
local-LSS dipole** (frame-independent — the cross-wavelength logic structurally cannot reject
it). DESI DR1 spectroscopic QSOs attack exactly that: z>0.8 by construction excises local
structure, and spectroscopic-optical is a genuinely fresh arm class.

---

## 1. ESTIMATOR — GLS common-excess 3-vector joint statistic {IR, NVSS, DESI}

Identical machinery to A10 (`df1e02eb`), with RACS replaced by DESI as the third arm. Per arm
`i ∈ {CatWISE-IR, NVSS, DESI}`:

    y_i = D_i − D_kin,i·ĉ_CMB − L_i

Linear model `y = (B ⊗ I3) E + (w ⊗ I3) S + ε`, with **E** the common cosmic excess (signal),
**S** the shared local-LSS dipole (nuisance), response `w = (κ_IR, 1, κ_DESI) = (0.35, 1, 0.05)`,
prior `S ~ N(0, σ_S²/3 · I3)`. GLS: `Σ_m = Σ_noise + (σ_S²/3)(w wᵀ ⊗ I3)`,
`Ê = (Xᵀ Σ_m⁻¹ X)⁻¹ Xᵀ Σ_m⁻¹ y`, `T_A11 = |Ê|`. Leakage L carried symmetrically into apex AND
significance (M2). Joint Poisson-ML cross-estimator at unblinding (M5/D1). Calibration ≥10⁴
single-sky joint mocks + FROZEN gen-χ tail (D4 byte-identical, 3-dof, LEE by construction);
escalation ≥10⁶ direct mocks if within 0.5σ of the bar (M1). **The IR↔DESI noise covariance
carries `ρ_IR-DESI ∈ {0, 0.1, 0.2}`** (WISE photometry is inside the DESI QSO RF selection —
Chaussidon+2023 — so the arms are correlated, NOT independent) plus the explicit WISE-artifact
transfer coefficient `c_WISE` (decision 2).

---

## 2. THE TWELVE FROZEN SIGN-OFF DECISIONS

*(Faithful structuring of proposal `745da718` as-proposed — all 12 decisions as proposed, no
new design choices. Confirm-item anchors from `c24a46da` noted in brackets. ONLY decision 10 is
resolved, by user reading β.)*

1. **Sample + z-cut.** DESI DR1 QSO LSS catalogue, **0.8 < z < 3.0** LSS-weighted
   (N ≈ 1,176,570; arXiv:2606.00551), f_sky ≈ 0.176 over 7,249 deg². The z<3.0 cut defines the
   sample. [confirm-item 5: the tomographic 4th shell truncates here.]
2. **c_WISE empirical bound (`c_max`).** A WISE-artifact transfer coefficient measured **blind
   at build** (decision-6/D2). FROZEN requirement **`ĉ ≤ 0.1` for the projected-gate headline**;
   **fallback band (0.1, 0.25]** → full-vector gate; **`ĉ > 0.25` → hard fail, DESI never
   unblinded.** [confirm-item 1: band (0.1, 0.25]; the prompt's "(0.1,0.2]" was a character-drop
   garble. confirm-item 2: composed c-gate, see decision 8.]
3. **Gate-D form.** At unblinding, **projected ≥2.5σ along the frozen `e_lock`** AND **2-dof
   perpendicular consistency p ≥ 0.05**. Projected-gate headline when `ĉ ≤ 0.1`; full-vector
   Gate-D when `ĉ ∈ (0.1, 0.25]`. [composes with 2 + 8.]
4. **Joint statistic + arms/weights/flavor.** GLS {IR, NVSS, DESI}, `w = (0.35, 1, 0.05)`.
   **Intrinsic flavor `B = (1,1,1)` PRIMARY** (locked debiased amplitude ratio 1.07 ≈ intrinsic
   1); velocity `B_i = D_kin,i/D_kin,IR` SECONDARY (reported, not headline).
5. **Tail + escalation + cross-estimator.** ≥10⁴ single-sky mocks + frozen gen-χ tail; ≥10⁶
   direct mocks if within 0.5σ of the bar; Poisson-ML D1 cross-estimator at unblinding (must
   agree within the frozen D1 tolerance).
6. **NGC/SGC cap-offset prior (`σ_cap`).** Prior-bounded **`σ_cap = 5×10⁻³`** (0.5% 1σ on the
   residual fractional N/S offset along `b_cap`). Published-number provenance pinned NOW (see §4
   draft pins). [decision-6: "pin value + source now" — inherited the STOP, fetched this session.]
7. **Robustness floor set (β-floor).** **{σ_S = 2×10⁻³, f_temp = 1.69, de-overlap (CatWISE-
   matched objects removed, ρ→0), x envelope, weights on/off}**. **Tomography is EXCLUDED from
   the floor.** [confirm-item 3.]
8. **Pre-unblind hard gates + disqualification policy.** Three-frame fitness (ecliptic +
   equatorial/cap + galactic, vs clustering-aware nulls) + injection-recovery-with-corrections +
   overdispersion + S13-style leakage budget (PRIMARY L<σ_D disqualifying; SECONDARY L<0.1 D_kin
   triggers carried-leakage M2 treatment + review, not auto-disqualification). **ANY hard gate
   fail pre-unblind → DESI-DISQUALIFIED, never unblinded, arc closes at the locked PRELIM** (the
   RACS protocol). `ĉ > 0.25` (decision 2) is one such hard fail. [composes the c-gate: 2+3+8.]
9. **Tomographic 4-shell consistency diagnostic.** Shells 0.8–1.3 / 1.3–1.8 / 1.8–2.6 /
   2.6–3.5 (4th truncated at the decision-1 z<3.0 sample), common-E χ². **FROZEN DIAGNOSTIC
   ONLY — excluded from the robustness floor.** [confirm-item 3 + 5; composes with 10.]
10. **VERDICT TABLE (resolved — user reading β, the conservative partition).** See §3.
11. **Escalation / DR2 continuation.** At 4.5–5σ → ≥10⁶ direct mocks (wired) → **DR2
    same-estimator extension** (public ~early 2027), pre-registered NOW as the ONLY allowed
    continuation; **no retuning**. PRELIM-STRONG triggers this DR2 extension.
12. **Mandatory disclosure (on any RESULT).** "Two of three arms (IR, NVSS) were pre-seen;
    everything was frozen before DESI acquisition; arXiv:2606.00551 (the DR1 QSO redshift-boost
    dipole, 3.45σ y-component residual) was pre-seen at the field level."

---

## 3. FROZEN VERDICT TABLE (decision 10 — reading β, the conservative partition)

The decision-10 overlap (documented in `c24a46da`): under the A10 floor convention,
DISCOVERY-CANDIDATE and PRELIM-STRONG both claimed the reachable outcome {T≥5, gates PASS, one
variation in [4,5)}. **User resolution: reading β.** The bins now partition; no outcome
satisfies two bins.

- **DISCOVERY-CANDIDATE [RESULT]:**
  `T_A11 ≥ 5σ-global` at the GoF-validated tail-method band lower edge **AND** all pre-unblind
  gates PASS (decision 8: fitness + injrec + c_WISE) **AND** Gate-D PASS (decision 3) **AND
  EVERY pre-registered robustness variation ≥ 5.0σ** (the β floor, decision-7 set).
- **PRELIM-STRONG (no discovery claim; triggers the pre-registered DR2 extension, decision 11):**
  all of the above EXCEPT either Gate-D is marginal (projected < 2.5σ but not refuted, see the
  refutation branch) **OR** the **minimum** robustness variation falls in **[4.0σ, 5.0σ)**.
- **PRELIM:** `T_A11 ∈ [3σ, 5σ)`, **OR** ANY robustness variation < 4.0σ (this kills both
  strong bins).
- **NOT-CONFIRMED / SYSTEMATIC-FAVORED (refutation branch — pre-registered with equal dignity):**
  DESI fitness-clean but **inconsistent with the locked excess `E_lock` at ≥3σ**:
  Mahalanobis `d = y_DESI − B_DESI·E_lock` vs **χ²₃, p < 0.0027**. [confirm-item 4.]
- **SYSTEMATIC-DOMINATED:** a pre-unblind hard gate fails (decision 8) → DESI never unblinded;
  arc closes at the locked PRELIM.
- **UNCLASSIFIED:** the mandatory escape hatch — surface honestly, never invent a category.

**MANDATORY DISCLOSURE on any RESULT** (decision 12, verbatim): "Two of three arms (IR, NVSS)
were pre-seen; everything was frozen before DESI acquisition; arXiv:2606.00551 was pre-seen at
the field level."

---

## 4. DRAFT PINS (from `c24a46da` — derived BLIND from locked artifacts + proposal/literature
only; now FROZEN)

### `e_lock` — the Gate-D projected axis (decision 3)
Unit GLS E from `concat[y_ir_carried, y_nvss]` (assemble2 intrinsic, κ_IR=0.35, σ_S-axis =
1×10⁻³/√3, f_od_NVSS = 1.69; inputs `state/finalize_obs.json` + `review/fable5_nulls.npz`, the
`scripts/desi_power_calc.py` lines 536–539 recipe):

- **galactic xyz = [−0.670823, −0.664999, 0.328289]** (unit: |xyz| = 1.000)
- **apex (l, b) = (224.750°, 19.165°)**
- **|E_lock| = 0.010570300076160067** — **BIT-MATCHES** the committed
  `state/desi_power_calc.json` `power/carried-central/E_true_amp` (verified on disk this session).
- Geometry: 42.96° from the CMB apex; 71.5° from the geomA cap-bias direction (confirms the
  proposal's "≈perpendicular" claim, which protects Gate-D from the N/S cap systematic).

### `κ_DESI = 0.05` (central; grid 0–0.1) — DESI shared-LSS response (decision 4)
The redshift-kill residual: magnification `|5s−2|·κ_local ≤ 1×10⁻⁴` density-equivalent
(s = 0.24–0.36 dex/mag) ≈ ≤0.05 of the radio response, + catastrophic-z interlopers <2% of a
small low-z parent ≈ ≤0.02. **Pinned 0.05 conservative central.** Power flat across the grid
(P5 = 0.9735 / 0.9729 / 0.9696).

### `σ_cap = 5×10⁻³` — NGC/SGC cap-offset prior (decision 6; published source pinned this session)
0.5% 1σ prior on the residual fractional N/S offset along `b_cap`. Derivation: Legacy imaging
N-vs-S calibration residuals ~0.01 mag worst-case (BASS/MzLS-north vs DECaLS-south) × ln10 ×
slope(0.24–0.36 dex/mag) = 0.55–0.83% worst-case uncorrected; per-region RF tuning
(Chaussidon+2023) + region randoms/weights (DESI 2024 II) absorb the mean → **0.5% conservative
residual prior**. Power cost pinned (DESI projected 4.86 → 4.33 at 5×10⁻³; gateD-proj 0.944 →
0.924); empirical warning arXiv:2606.00551 (3.45σ y-component).

  **PUBLISHED SOURCE (fetched this session, per decision 6):** Dey et al. 2019, "Overview of
  the DESI Legacy Imaging Surveys", AJ 157, 168 (arXiv:1804.08657), **§7.2 Photometric
  Calibration (pp. 7–8)**: the Legacy Surveys are calibrated to **Pan-STARRS1 DR1** via the
  color-transformation **Eqs. 1–6**, with an anticipated photometric precision of **6–8 mmag for
  bright stars** (cf. the DECam Plane Survey, Schlafly et al. 2018). The overview paper does NOT
  print an explicit North-vs-South system zero-point offset; the ~0.01 mag (≈10 mmag) worst-case
  N–S residual used above is the **quadrature bound of two independently PS1-tied systems**:
  √2 × (6–8 mmag) ≈ 8.5–11.3 mmag ≈ 0.009–0.011 mag — consistent with, and slightly conservative
  relative to, the per-system published precision. σ_cap = 5×10⁻³ is therefore backed by the
  published per-system calibration precision; the explicit N–S offset would have to EXCEED the
  quadrature of two 6–8 mmag PS1 ties to break the prior.

### `c_max` measurement procedure (decisions 2 + 8; regressors = confirm-item 6)
At D2 build, **dipole-protected** (all templates orthogonalized vs [1,x,y,z], deproject/regress
**ℓ≥2 only**), regress DESI density residuals on the regressor set, then

    ĉ = | Σ_t β_t · (ℓ=1 projection of the UN-orthogonalized template t on the DESI footprint) |
        / 0.0115016

where the **denominator 0.0115016 = locked |y_IR_raw|** (the raw IR excess; verified on disk:
`state/finalize_obs.json` `T_obs_raw = 0.01150155…`). This is exactly the `c` of the FPR model
`y_DESI = c · y_IR + κ_DESI · S + ε`.
**Regressors (confirm-item 6):** unWISE W1-depth + the CatWISE A6/A7 template family
(`ebv_orth`, `w1cov_orth`) on weighted / selection-corrected residuals.

---

## 5. CONFIRM-ITEMS (confirmed as stated in `c24a46da`)

1. `c_WISE` fallback band = **(0.1, 0.25]** (the prompt's 0.2 was a character-drop garble) per
   the proposal + the committed FPR grid {0, 0.1, 0.25, 0.5, 1.0}.
2. **Composed c-gate:** ĉ ≤ 0.1 → projected Gate-D headline; (0.1, 0.25] → full-vector Gate-D;
   > 0.25 → hard fail, DESI never unblinded (composes decisions 2 + 3 + 8).
3. **Tomography EXCLUDED from the robustness floor**; floor = {σ_S=2×10⁻³, f_temp=1.69,
   de-overlap (CatWISE-matched removed, ρ→0), x envelope, weights on/off} (decisions 9 + 10).
4. **Refutation statistic:** Mahalanobis `d = y_DESI − B_DESI·E_lock` vs **χ²₃, p < 0.0027**.
5. The 2.6–3.5 tomographic 4th shell **truncates at the decision-1 z<3.0 sample cut**.
6. `c_max` regressors = **unWISE W1-depth + the CatWISE A6/A7 template family** (`ebv_orth`,
   `w1cov_orth`) on weighted / selection-corrected residuals.

---

## 6. STOP

A11 is FROZEN. **No DESI data acquired, no dipole computed this session; RACS remains blind.**
Verified this session: HEAD `00ff745`; estimator core byte-identical (empty diff
`c751981..HEAD`); additive-only; 29/29 tests pass; `e_lock` amplitude bit-matches
`desi_power_calc.json`; the `c_max` denominator bit-matches `finalize_obs.json`; the σ_cap
published source pinned (Dey+2019 §7.2). The next (fresh) session = **D2: acquire DESI DR1**
(data.desi.lbl.gov; pin SHA256 + VERSION), kept **unblinded-last**, and build the DESI arm under
these frozen hard gates — any pre-unblind hard-gate failure closes the arc at the locked PRELIM.
