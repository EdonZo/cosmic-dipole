# A10 close-out — capture for the eventual write-up (NOT a paper draft)

Status: A10 (the pre-registered ≥5σ three-arm joint-statistic attempt) **CLOSED at PRELIM** before
unblinding. RACS-low DR1 disqualified by independent adversarial review
(`review/racs_disqualification_review.md`). The matter-dipole result of the project stands as the
locked IR+NVSS PRELIM (`f3ad0dc8`). The joint statistic was **never computed**; the RACS dipole was
**never computed** (third arm remains blind).

This file holds, verbatim, the reviewer's quotable publication paragraph and the mandatory
disclosures, so the eventual PUBLISH session can lift them without re-deriving. Sources:
`review/racs_disqualification_review.md` §4; frozen A10 `df1e02eb`; close-out finding (Brain).

---

## Verbatim publication paragraph (reviewer, `racs_disqualification_review.md` §4)

> A pre-registered attempt to upgrade the result to a ≥5σ three-arm joint statistic (CatWISE-IR
> + NVSS + RACS-low DR1, statistic and verdict table frozen before the third arm was acquired)
> was **terminated before unblinding**: RACS-low DR1 failed its pre-registered declination-frame
> fitness gate (P2 z = 4.9, threshold 3.0, after the full frozen dec/tile/rms dipole-protected
> template treatment; the failure persists at all pre-registered flux cuts, 3.7–4.9), and the
> pre-registered impact analysis bounded the residual declination ℓ≥2→ℓ=1 leakage at
> L = 7.3×10⁻³ toward (l,b) = (302.8°, −25.3°) — 1.9° from the south celestial pole — i.e.
> **1.25× the dipole's statistical error and 1.69× the kinematic expectation D_kin**, failing
> both frozen acceptance thresholds (the corresponding IR-arm leakage, at 0.75 σ_D and
> 0.36 D_kin, had already been ruled disqualifying by independent review). Because the leakage
> is 98% co-linear with the NVSS declination-systematic axis (separation 11.1°; the
> NVSS-independent component is 0.24 σ_D), RACS cannot serve as an independent radio-sector
> confirmation. The pre-registered RESULT condition (Gate R) was therefore unreachable; the
> joint statistic and the RACS dipole were never computed (the third arm remains blind); and the
> result stands at the previously locked preliminary level [IR excess 5.30σ raw / 4.71σ
> leakage-carried at the validated band lower edge; cross-wavelength consistent with NVSS at an
> underpowered level; the shared-systematic hypothesis neither rejected nor confirmed].
> Disclosure: two of the three arms (IR, NVSS) were pre-seen; the joint statistic was frozen
> before RACS acquisition; the RACS disqualification was decided blind under pre-registered
> gates and upheld by an independent adversarial review.

## Verbatim methodological-finding paragraph (reviewer, §4)

> A declination-bounded southern radio survey cannot certify dipole fitness under template
> deprojection — its footprint makes the dec-frame quadrupole maximally degenerate with the
> polar ℓ=1 (leak/β ≈ 0.75 here vs ~0.1 for a dec-symmetric mask), and the ASKAP local-rms
> field is itself nearly a pure polar gradient. Closing the radio sector requires
> selection-function-level modeling, a more uniform data release, a northern complement, or a
> redshift-resolved tracer.

---

## Mandatory disclosures (must appear on any A10-related claim)

1. **Two of three arms (IR, NVSS) were pre-seen**; the combined statistic was frozen before the
   third arm (RACS) was acquired (frozen A10 `df1e02eb` mandatory-disclosure clause).
2. **The RACS disqualification was decided blind** under pre-registered gates (A4 fitness +
   A8-style impact thresholds, both frozen before RACS acquisition) and **upheld by an
   independent adversarial review** (self-review forbidden, CLAUDE.md §3.9).
3. **The joint statistic T_A10 was never computed.** Its frozen calibration (≥10⁴ single-sky
   joint mocks, Σ_noise, the 6×6 radio covariance) contains no model of a coherent 1.69×D_kin
   polar systematic in the RACS block, so any computed value would be uninterpretable;
   re-calibrating now would be an unregistered statistic.
4. **The pre-defined PRELIM-bin ("joint ≥5σ but Gate R fails") is NOT claimed** — it presupposes
   a computed joint, which does not exist.
5. **The RACS dipole was never computed** (the third arm remains blind), deliberately preserving
   a clean slate for any future pre-registered rehabilitation arc.
6. **NED augmentation was deferred** (nit 3): the frozen excision spec names "2MRS+NED"; only the
   2MRS 5″ cross-match was applied in-arc (full NED cross-match of 2.1M positions infeasible
   in-session). 2MRS removes the dominant z<0.1 local population; the residual is bounded by the
   radio systematics budget. Moot under disqualification, but disclosed (documented in
   `4b946ed1` and `data/racs/MANIFEST.yaml`).

## Precise leakage numbers (nit 4 — superseding the rounded values in `97546feb`)

- RACS polar-axis fraction = **0.9995** (`97546feb` rounded to 1.00).
- NVSS-independent perpendicular component = 1.4046×10⁻³ = **0.240 σ_D = 0.324 D_kin**
  (`97546feb` quoted ~0.32 D_kin / ~0.24 σ_D).
- L_RACS = 7.311022×10⁻³ toward (l,b) = (302.83, −25.25); β_dec = +9.415486×10⁻³;
  σ_D = 5.843×10⁻³; L/σ_D = 1.251; L/D_kin = 1.687; L/(0.1 D_kin) = 16.9; angle to NCP = 178.12°;
  angle to CMB apex = 81.32°; angle(L_RACS, L_NVSS) = 11.08° (cos 0.9814).
  All re-derived exactly by the reviewer with independent code and seed
  (`review/racs_disq_rederive.py`, seed 424242).

---

## What stands (the project's terminal verdict)

The locked IR+NVSS PRELIM (`f3ad0dc8`, reclassifying `a5dcab16`): cross-wavelength **CONSISTENT
but UNDERPOWERED**; the shared-systematic hypothesis is **neither rejected nor confirmed**; apex
consistency mildly favors a real dipole; the amplitude ratio does not support the kinematic-boost
interpretation. RACS was acquired to power the radio sector (Gate R) and tighten the radio apex;
it cannot, under this methodology and data release, so the PRELIM ceiling is unchanged.

Future rehabilitation paths (all inherit a still-blind RACS dipole): selection-function-level
modeling (per-source detection probability from the local-rms map, Wagenveld-2023-style); RACS
DR2+ (improved rms uniformity); the pre-named A11 LoTSS-DR2 escalation; or a redshift-resolved
tracer (DESI QSOs).
