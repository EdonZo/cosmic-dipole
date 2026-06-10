# State Audit — cosmic-dipole arc (§3.10 mechanical + adjudication of the three reviews)

**Auditor:** independent, fresh context (NOT the Fable 5 reviewer — its claims are audited here too), 2026-06-09.
**Isolation:** Brain read-only (recall only, **zero `brain_remember`**). No edits to `cosmic_dipole/`, `scripts/`,
`data/`, or any frozen artifact. Writes = this file + `review/audit_rederive.py` (throwaway). Advisory only.
**Audited at HEAD `87f3cf1`** (19 commits). All numbers below independently re-derived; I trust no review's arithmetic.

---

## PART A — §3.10 mechanical verification

| Check | Result |
|---|---|
| **Dataset SHA256 vs MANIFEST** (5 files: CatWISE catalog+mask, Quaia catalog+selfunc, NVSS) | **ALL 5 MATCH** exactly |
| **Frozen core byte-identical** S2 `c751981` → HEAD: `estimator.py`, `constants.py`, `sky.py`, `nulls.py` | **git-diff = 0 lines all four** ✓ |
| **Test suite** | **29/29 pass** ✓ |
| **Every `constants.py` symbol invoked** | ✓ (C_KMS/V_CMB_KMS/FIDUCIAL_ALPHA are used *inside* `constants.py` to derive BETA/D_KIN_FIDUCIAL — not dead) |
| **Headline numbers reproduce** | IR/radio dipoles, apexes, separations all bit-reproduce from `state/joint_unblind_results.json` |

**Two genuine §3.10 findings (declared-but-uninvoked code, the exact failure mode §3.10 exists to catch):**

1. **`nulls.py:195 escalation_n_mocks` and `nulls.py:181 classify_sigma` have ZERO call sites** anywhere in
   `cosmic_dipole/` or `scripts/`. The constants they consume (`N_MOCKS_ESCALATION`, `SIGMA_GLOBAL_PRELIM_LOW`)
   are therefore dead at every real measurement. This is **Dispute 1 / Fable 5's M1** — see below.
2. **Bookkeeping (non-material):** `a5dcab16` says radio "EXCESS=0.01173 (~3.5× D_kin)" — correct is
   0.01173/0.00443 = **2.65×** (3.45× is D/D_kin); propagated nowhere. Brain dates for S7b–S13 say 2026-06-08
   while git timestamps are 2026-06-09; bookkeeping drift only.

**Verdict A: the record is bit-reproducible and the frozen core never moved. Discipline on reproducibility/freezing is real.**

---

## PART B — adjudication of the three reviews' numerical disputes (each re-derived independently)

### Dispute 1 — Is "IR 4.26σ" a clip floor? **RULING: YES (Fable 5 correct). The honest value is ~5.3–5.6σ raw / ~4.7–5.0σ leakage-carried.**

`joint_unblind.py:73`: `sig = norm.isf(max(frac, 1/(10·N_MOCKS_FLOOR)))`. Recorded IR `frac_ge = 0.0`
(excess beyond all 10⁴ nulls) ⇒ `sig = norm.isf(1e-5) = 4.2649` — **a clip floor, not a measurement.** The
frozen D4 tail machinery (`tail.py:t5_genchi`, validated gen-χ saddlepoint) and the escalation policy
(`nulls.py:195`) were **never invoked here**, despite the trigger condition occurring.

My re-derivation on the **actual A6/A7 templated pipeline** (analytic templated dipole covariance → gen-χ tail;
`review/audit_rederive.py`):

| Quantity | My value | Fable 5 | Joint review |
|---|---|---|---|
| T5 (5σ-global, gen-χ) | 1.044×10⁻² | 1.10×10⁻² | (took 4.26 at face value) |
| Tobs / T5 | **1.10** | 1.045 | — |
| IR σ **raw** | **5.59** (p=1.1×10⁻⁸) | 5.26 | repeated 4.26 |
| IR σ **leakage-carried** | **4.98** | 4.68 | — |
| empirical (3000 templated nulls) | max null 8.6×10⁻³ < Tobs 1.15×10⁻² ✓ | 0/3×10⁵ exceed | — |

The raw/leakage-carried spread (5.26–5.59 / 4.68–4.98) is **covariance-method dependent** (analytic templated cov
vs empirical regenerated-null cov); both methods agree the central raw value is **>5σ** and the leakage-carried
value **straddles 5σ from below**. **M1 is a real defect and it is CONSERVATIVE** (the floor *understated* IR).
**The PRELIM bin survives** — under the frozen "≥5σ at the *lower edge*" rule, the leakage-carried lower edge
(~4.7–5.0σ) does not clear 5σ. *Both prior reviews repeated "4.26" uncritically; neither noticed the project
understating its own result.*

### Dispute 2 — Cross-check power: joint review (P=0.22, LR≈6) vs Fable 5 (P≈0.42, LR≈11.5)? **RULING: Fable 5 correct; the joint review mis-calibrated.**

The apex errors (`np.percentile(seps,68)`) are **2-D 68%-containment radii**. For a symmetric 2-D Gaussian the
68% radius = **√(−2 ln 0.32) σ_axis = 1.510 σ_axis** (I verified the factor). The joint review's `power_lr.py`
fed those radii as **per-axis σ**, making its simulated scatter ~1.51× too wide. Correcting (`audit_rederive.py`):

| | Joint review (as enacted in `17213e5d`) | **My re-derivation** | Fable 5 |
|---|---|---|---|
| 68%-radius / per-axis-σ factor | (implicitly 1.0) | **1.510** | 1.515 |
| P(sep≤15° \| real common dipole) | 0.22 | **0.40** | 0.42 |
| P(sep≤15° \| systematic, full apex) | 0.036 | **0.036** ✓ | 0.036 |
| direction-only LR | ~6 | **11.1** | 11.5 |

So the enacted record **understates the cross-check power**: corrected P(agree\|real) ≈ 0.40 (not 0.22) and
direction-only LR ≈ 11 (not 6). **Caveat that keeps this honest:** this LR uses a *uniform-random* systematic
null. Against the *identified* IR systematic axes (all 57–108° from the radio apex) the test is far more
decisive; against an *unidentified* axis near the radio apex, or **shared LSS** (Dispute 3, frame-independent),
the LR is uncapped from below. So "LR ≈ 11 direction-only, realistically capped by the un-modeled radio
clustering budget" is the honest statement — better than "≲6, possibly ~1," but not a confirmation.

### Dispute 3 — Does the radio null omit local-source excision and overdispersion? **RULING: CONFIRMED (Fable 5 correct). This is the leading un-killed alternative.**

`radio.py`: `build_radio_geometry` selects S>15 mJy, |b|>10, dec>−40 — **no z-cut, no local-source cross-match,
no bright-source mask** (and NVSS has no redshifts, so excision would need an *external* 2MRS/RC3 cross-match,
never done). The clustering term (`RADIO_CLUST_C1=1e-5`, `synfast`) injects clustering **variance with a random
direction per mock** — it **cannot** represent the **fixed local-structure dipole expectation**, which physically
points toward the actual local overdensity (broadly **CMB-ward**, since our peculiar velocity is *caused* by it).

- **Impact (local clustering):** Tiwari & Nusser 2016 attribute ~60% of the NVSS clustering dipole to z<0.1.
  This is a **frame-independent, shared** contribution the cross-wavelength logic **structurally cannot reject**,
  and it is the single largest residual-systematic risk to both the radio excess and any joint number. The IR
  arms are far less exposed (W1−W2 color z~1.4, Quaia z>1, pinned C₁=0.91×10⁻⁶).
- **Impact (overdispersion):** the pinned 1,773,484 is the NVSS **component** count; multi-component sources
  inflate dipole significance (arXiv:2509.16732 negative-binomial: amplitude uncertainty up to ~+60%). So
  **radio σ=2.26 is modestly overstated**, and any joint statistic inherits it.

### Dispute 4 — Post-hoc joint σ (~6.0 raw / 5.6 corrected)? **RULING: the number is ~5.5σ (Stouffer) but is NOT claimable.**

Stouffer on the honest p-values (IR p=1.1×10⁻⁸, radio p=0.0119): **Z = 5.55σ** (my re-derivation), matching
Fable 5's 5.32–5.51 (Stouffer/Fisher) and ~5.6–6.0 (GLS). **But two disqualifiers, both decisive:**

1. **Post-hoc.** No combined estimator was ever pre-registered (`fda03001` framed radio as a *cross-check*, not a
   combination). Adopting a joint statistic *after seeing both arms* is exactly the move the discipline forbids;
   it can only be legitimized by a **new pre-registered amendment, ideally validated on new data.**
2. **Independence is violated by the very alternative that matters.** Stouffer/Fisher assume IR ⟂ radio. A
   **shared LSS / local-clustering dipole** (Dispute 3) correlates the two arms — propagating that correlation
   *reduces* the joint σ, and it is precisely the unmodeled term on the radio side. So the independence
   assumption *inflates* the post-hoc number.

**Honest post-hoc joint σ ≈ 5.5σ, NOT claimable** (post-hoc + independence-violating + radio-null-incomplete).

---

## Reconciled headline table (verified values)

| Quantity | Verified value | Note |
|---|---|---|
| IR dipole D / apex (raw) | 0.01689 / (243.3°, 26.7°) | 4.9° from Secrest-2021, +8.7% amplitude |
| IR apex (leakage-corrected) | (237.0°, 31.2°) | shift 7.1°, *toward* radio (leakage frozen pre-radio ✓) |
| IR excess T / D_kin | 0.01150 / 0.00647 | excess ≈ 1.78 D_kin |
| **IR significance** | **clip floor 4.26σ → honest ~5.3–5.6σ raw / ~4.7–5.0σ leakage-carried** | M1: tail machinery uninvoked |
| Radio D / apex | 0.01530 / (227.7°, 32.8°) | excess 2.65× D_kin (a5dcab16 "3.5×" typo) |
| Radio significance | 2.26σ (p=0.0119, real) | likely overstated (no overdispersion) |
| Radio apex error | 20.5° (68% radius) | ≥ 15° tolerance → underpowered |
| sep(IR-corr, radio) full / excess | 8.0° / 9.3° (raw excess 19.7°) | |
| **P(agree\|real)** | **~0.40** (not 0.22) | joint review mis-calibrated by 1.51× |
| **direction-only LR** | **~11** (not ~6) | uniform-random null; capped lower by shared-LSS |
| Post-hoc joint σ | ~5.5σ | NOT claimable (post-hoc + independence) |

---

## FINAL STATEMENT — is the current PRELIM record correctly stated?

**The PRELIM *classification* is CORRECT. The mechanical record is clean (SHA256s, frozen core, 29/29).** But the
*enacted prose* (`17213e5d`, `583c8db`) now **under-states the result in three verified ways**, and these should
be corrected before any writeup:

1. **IR significance** is recorded as "4.26σ" — a `norm.isf(1e-5)` clip floor. The honest value via the project's
   *own frozen, validated* gen-χ tail is **~5.3–5.6σ raw / ~4.7–5.0σ leakage-carried** (excess beyond all 10⁴
   terminal + Fable 5's 3×10⁵ nulls). Quote the band + direct-MC floor; **run the escalated 10⁶-mock direct MC**
   the escalation clause specifies. *(This is the §3.10 finding: frozen significance machinery declared but never
   invoked at the one real measurement — and it was conservative.)*
2. **Cross-check power** is recorded as "P(agree\|real)=0.22, LR≲6 possibly ~1." Corrected: **P≈0.40, LR≈11
   direction-only** (the joint review fed a 68%-radius as a per-axis σ). Still PRELIM-grade and still capped from
   below by the shared-LSS/local-clustering escape, but materially stronger than enacted.
3. **Amplitude** "mildly anti-kinematic (1.46 vs 1.0)" uses raw (noise-inflated) magnitudes; debiased it is
   ~1.10 — uninformative between velocity/intrinsic flavors, weakly *for* a common origin, not against.

**Why PRELIM nonetheless holds (all verified):** (a) the leakage-carried IR lower edge ≤5σ under the frozen
lower-edge rule; (b) CatWISE single-survey **UNCLASSIFIED-by-unfitness** (A8-reject, correctly enacted); (c) the
radio null is **missing local-source excision + overdispersion** (Dispute 3) — the one alternative the
cross-wavelength logic cannot reject; (d) the only path to ≥5σ is a **joint statistic that is post-hoc and
independence-violating** here, hence not claimable; (e) the cross-check, even corrected, is an *underpowered
consistency test* the result passed in its favorable ~22nd–40th percentile — not a systematic rejection.

**Required before writeup:** (1) requote IR per-arm as a band with the escalated direct-MC floor; (2) apply
leakage consistently to apex **and** significance (M2 — currently asymmetric); (3) run D1 Poisson-ML on the real
dipoles (M5 — never exercised); (4) correct the power/LR and amplitude prose per Disputes 2/4; (5) add the radio
local-source/overdispersion budget (or re-measure radio after excision); (6) fix the `3.5×` typo and the memory
date drift. **Net adjudication:** the two prior reviews were correct in *direction* (A8-reject; downgrade the
"REJECTED"/"CP-tension" overclaim) but the joint review over-corrected into an *under-claim* on power/amplitude,
and **both missed that the headline IR σ is a clip floor.** The honest one-line result:

> **PRELIM — the IR excess sits at ~5.3σ-raw / ~4.7σ-leakage-carried (lower edge <5σ), it is cross-wavelength
> CONSISTENT with NVSS at a corrected-but-still-underpowered level (P(agree\|real)≈0.40, LR≈11 direction-only),
> the systematic hypothesis is neither rejected nor confirmed, and a defensible ≥5σ requires a *pre-registered*
> joint analysis with a powered second radio arm (RACS-low) and the radio local-clustering/overdispersion budget
> closed.** Advisory only; nothing changed.
