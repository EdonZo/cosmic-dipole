# A10 — FROZEN PRE-REGISTRATION (signed-off joint-statistic amendment)

**Status:** FROZEN. HYPOTHESIS [PRE-REGISTERED AMENDMENT], cite-forward from the A10 design
draft `c45eb278`, the locked PRELIM finding `f3ad0dc8`, the frozen pre-registration `0ac4f578`
+ amendments A1–A9, the radio cross-check pre-reg `fda03001`, R2 `c1c207a5`, the state audit
`review/state_audit.md`, and the Fable-5 verification `review/fable5_june_9.md §7`.
**Mode:** ANALYZE (pre-registration freeze). **Blind:** no RACS acquired, no dipole computed.
**Baseline:** HEAD `2513d52`; estimator core byte-identical; additive-only. This document is a
clean commit of the user-approved design — it makes NO new design choices.

This amendment does NOT mutate any prior memory or any frozen constant. The next (fresh)
session acquires RACS — kept unblinded-last — and builds the radio arm under this frozen
discipline.

---

## 1. ESTIMATOR — GLS common-excess 3-vector joint statistic

Per arm `i ∈ {CatWISE-IR, NVSS, RACS}`, the per-arm residual is

    y_i = D_i − D_kin,i·ĉ_CMB − L_i

where `L_i` is the frozen leakage vector (IR only; M2: L carried **symmetrically** into apex
AND significance). Linear model:

    y = (B ⊗ I3) E + (w ⊗ I3) S + ε

- **E** = common cosmic excess 3-vector (the signal).
- **S** = shared local-LSS dipole 3-vector (nuisance), marginalized with response
  `w = (κ_IR, 1, 1)` and prior `S ~ N(0, σ_S²/3 · I3)`.
- **B** = excess response per flavor (§ Flavor below).
- **Σ_noise**: `C_IR` = the empirical templated-null covariance (locked machinery); the radio
  6×6 from SINGLE-SKY joint mocks (one clustering realization + shared sources in the overlap,
  binomial-thinned at the MEASURED cross-match fraction + survey-specific masks/selections →
  overlap covariance by construction, structurally killing naive independence), inflated by the
  MEASURED per-arm overdispersion factor.

GLS solution and statistic:

    Σ_m   = Σ_noise + (σ_S²/3)·(w wᵀ ⊗ I3)
    Ê     = (Xᵀ Σ_m⁻¹ X)⁻¹ Xᵀ Σ_m⁻¹ y
    T_A10 = |Ê|

**Calibration:** ≥10⁴ single-sky joint MC nulls (encoding the NVSS–RACS ρ≈0.5 shared-sky
correlation) + the FROZEN gen-χ tail (D4, byte-identical, 3-dof, LEE captured by construction).
**Escalation clause WIRED IN** (M1 lesson): ≥10⁶ direct mocks if T_A10 lands within 0.5σ of the
bar. **D1 cross-estimator** (M5 lesson): the joint Poisson-ML cross-estimator is run at
unblinding and must agree within the frozen D1 tolerance.

---

## 2. FROZEN SIGN-OFF DECISIONS

1. **RACS flux cut = deep-cut rule.** Adopt the deepest of {15, 12, 10} mJy that passes a
   pre-set rms-uniformity gate (density-vs-local-rms residual-slope bound; the DR1 rms map ships
   with the catalogue), decided **blind at build time**. Fallback 15 mJy (literature-anchored).
2. **Gate R** = 2.0σ radio-sector-only (NVSS+RACS, post-excision, overdispersion-corrected,
   shared-sky covariance) common excess AND Mahalanobis vector-consistency (direction +
   amplitude) p ≥ 0.05 vs the IR-predicted excess.
3. **Flavor** = intrinsic-dipole `B = (1,1,1)` PRIMARY (the locked debiased amplitude ratio
   1.07 matches the intrinsic prediction ≈1); velocity `B_i = D_kin,i/D_kin,IR` SECONDARY
   (reported, not headline).
4. **Lower-edge protocol** = tail-METHOD band lower edge (empirical-cov gen-χ vs POT spread)
   + a **4.0σ robustness floor** across the pre-registered variations — NOT the
   worst-everything stack.
5. **LoTSS-DR2 deferred to an A11 escalation** (only if the result lands at 4.5–5σ).
6. **Shared-LSS prior σ_S = 1×10⁻³ PRIMARY** (Cheng+ post-excision residual) AND
   **σ_S = 2×10⁻³ as a MANDATORY robustness variation** the RESULT must also survive at the 4σ
   floor (guard against prior cherry-picking).

---

## 3. DERIVED + PINNED NOW (blind — literature + IR selection function only)

### κ_IR = 0.35 (central; robustness grid 0.2–0.5)
The shared-LSS response of the IR arm relative to the radio arms. The local-LSS dipole is
dominated by z ≲ 0.2 (Cheng+ arXiv:2309.02490, ~80% below z~0.2). The CatWISE W1−W2>0.8 AGN
selection has median z~1.4 with negligible z<0.2 population, so its response to the LOCAL dipole
is suppressed relative to radio. Quantified by the clustering-C₁ ratio: IR C₁=0.91×10⁻⁶
(Tiwari+2024 arXiv:2510.23769) vs NVSS-class radio C₁≈1×10⁻⁵ ⇒ dipole-RMS ratio
√(0.91×10⁻⁶ / 1×10⁻⁵) = 0.30. **Pinned κ_IR = 0.35** (conservative round-up — assigns the IR
arm slightly MORE local-LSS response, making E/S separation harder). Power is robust across the
[0.2, 0.5] grid (0.94–0.98), but κ_IR is **load-bearing**: radio-only cannot separate E from S
(degenerate (1,1) response) — the IR arm's response asymmetry anchors the separation.

### σ_S = 1.0×10⁻³ PRIMARY (and 2.0×10⁻³ mandatory robustness)
The ΛCDM (kinematic-independent) clustering dipole for an NVSS-class radio sample is
2.0–4.3×10⁻³ (Cheng+ arXiv:2309.02490), of which ~80% originates at z<0.05–0.2. The frozen
2MRS+NED 5″ local-source excision removes the dominant low-z contribution (~80%) ⇒ residual
≈ 0.2 × (2.0–4.3×10⁻³) ≈ 0.4–0.86×10⁻³. **Pinned σ_S = 1.0×10⁻³** as the (slightly
conservative) post-excision residual RMS prior on |S|, pinned BEFORE RACS unblinding. The
mandatory robustness value **σ_S = 2.0×10⁻³** doubles the prior; the RESULT must survive the 4σ
floor under it (power 0.74 — survives). WITHOUT excision (σ_S=4.3×10⁻³ fiducial) power → 0:
**local-source excision is mandatory, proven quantitatively** (power calc `2513d52`).

---

## 4. FROZEN VERDICT TABLE

- **CP-TENSION [RESULT]:** T_A10 (carried, intrinsic) ≥ 5σ-global at the GoF-validated
  tail-METHOD-band lower edge **AND** Gate R (§2.2) **AND** RACS fitness + injection-recovery
  PASS **AND** the **4.0σ robustness floor**: no pre-registered variation
  (x ∈ [1.45, 2.0]; σ_S doubled to 2×10⁻³; overdispersion grouping-vs-inflation; supergalactic
  excision) drops T_A10 below 4.0σ.
- **PRELIM (joint-significant but radio-underpowered):** T_A10 ≥ 5σ at the band lower edge but
  Gate R fails (radio sector underpowered) → stays PRELIM (the pre-defined most-likely
  shallow-cut outcome).
- **KINEMATIC-CONSISTENT [NULL] / SYSTEMATIC-DOMINATED / INVALID:** per the frozen `0ac4f578`
  table (fitness fail, estimator disagreement, or systematic-variation movement).
- **UNCLASSIFIED:** the mandatory escape hatch — surface honestly, never invent a category.

**MANDATORY DISCLOSURE on any RESULT:** "Two of three arms (IR, NVSS) were pre-seen; the
combined statistic was frozen before the third arm (RACS) was acquired."

---

## 5. FROZEN SYSTEMATICS HANDLING (pre-unblinding, both NVSS and RACS)

- **Local-source excision:** cross-match BOTH NVSS and RACS against 2MRS + NED at 5″
  (Oayda-proven), + flux cap S<1000 mJy + 0.3° exclusion around >2.5 Jy sources (Wagenveld
  convention). The excision list is frozen **pre-unblinding**.
- **Component overdispersion:** measure per-pixel count dispersion vs Poisson (negative-binomial
  r-fit) on BOTH radio arms, blind to direction; inflate the covariances by the measured factor.
  Robustness variation: component grouping within ~1′ before counting.
- **RACS instrument systematics:** per-tile/scan template (ASKAP tiling analog of the NVSS dec
  template) + dec-dependent rms template, orthogonalized vs [1,x,y,z], deproject ℓ≥2 only (A6/A7
  byte-identical); injection-recovery WITH corrections in the loop (A1-amended D7); fitness in
  DEC + GALACTIC frames vs clustering-aware nulls (A4).

---

## 6. STOP

A10 is FROZEN. No RACS acquired, no dipole computed this session. The next (fresh) session
acquires RACS-low DR1 (kept unblinded-last), pins its SHA256 + VERSION, and builds the radio arm
under this frozen discipline.
