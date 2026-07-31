<!--
  paper/draft.md — cosmic-dipole v0.2 DRAFT (PUBLISH session, 2026-06-10)
  v0.2 = v0.1 (commit d65b3e8) + the FULL 13-item fix list of the independent adversarial
  AI draft review (review/draft_review_v01.md): 6 required + 7 recommended, all closed.
  STATUS: LOCAL DRAFT ONLY. NOT submitted. Publication is the user's separate decision.
  Verdict governed by the frozen verdict table (0ac4f578 / A10 df1e02eb): PRELIM, never
  "discovery"; "consistent with", never "confirms".

  PROVENANCE CONVENTION: every quantitative claim carries an inline <!-- src: ... --> comment
  pointing at the Brain memory id (8-char) and/or the on-disk artifact / git SHA it came from.
  Frozen pre-registration chain: 0ac4f578 (root) + A1 44c663e2 + A2 0f98af8d + A2' 358fc596
  + A3 7e3ce420 + A4 (fitness) + A5 0074e6bf + A6 da351464 + A7 70fef592 + A8 b6a4d03b
  + A9 b6330667 + A10 df1e02eb. Locked terminal finding: f3ad0dc8 (reclassifying a5dcab16
  via 17213e5d). RACS: build 4b946ed1, leakage 97546feb, disqualification close-out 3e40f2a2.
  Quaia arm disposition: S9 55e431c6 / S12 a0c26117 (+ state/fitness_s9.json, s12_fitness.json).
  Reviews: review/adversarial_review_A8.md, review/adversarial_review_joint.md,
  review/racs_disqualification_review.md, review/state_audit.md, review/fable5_june_9.md,
  review/draft_review_v01.md (the v0.1->v0.2 fix list).
  Analysis code at git 6801ebb (last analysis commit); estimator core byte-identical
  S2 c751981 -> d65b3e8 (git diff = 0 lines, re-verified by the draft review); 29/29 tests.
-->

# A pre-registered, blind, cross-wavelength test of the cosmic matter dipole

### Preliminary result from CatWISE2020 (IR), NVSS and RACS-low (radio), under a frozen verdict table

**Draft v0.2 — preliminary, not for distribution.** Working paper of the `cosmic-dipole`
project. The headline classification is **PRELIM** throughout; this work neither claims a
detection of cosmological-principle violation nor a null. It reports what a disciplined,
pre-registered, blind re-analysis can and cannot establish with current data.

### Review provenance

Every review and audit of this work to date — the adversarial reviews, the verification
review, the state audits, and the draft review collected under `review/` — was performed by
an AI agent (Claude) under the author's direction. Each was an independent adversarial AI
review — a Claude agent given an attack-only brief, run in a separate session from the
analysis — or, for the state audits, an AI agent with a mechanical re-derivation brief, in
every case with self-review forbidden (`CLAUDE.md` §3.9–§3.10). No human domain expert has
yet reviewed this work. Throughout this draft, "independent" refers to that session and
context isolation between AI agents, not to human peer review. Frozen documents and
verbatim-quoted passages that predate this note (the pre-registrations under `state/`, the
close-out notes, and the quoted reviewer paragraphs below) use the unqualified phrase
"independent adversarial review"; they are to be read the same way.

---

## Abstract

The Ellis–Baldwin test compares the dipole anisotropy in the number counts of distant
radio/IR sources to the kinematic expectation set by the CMB-inferred solar velocity. Over
two decades the test has produced a persistent tension: several analyses of CatWISE2020 mid-IR
quasars report a count dipole roughly twice the kinematic prediction at ~5σ, while analyses of
the Quaia quasar sample are consistent with kinematic expectation. The dispute hinges not on
the dipole estimator — groups agree on the measured amplitude — but on two nuisance numbers,
the count slope `x` and spectral index `α`, which set the kinematic baseline `D_kin`, and on
the treatment of selection systematics. We carried out a pre-registered, blind, Monte-Carlo
calibrated re-analysis with a verdict table frozen *before* any dipole was computed, measuring
`x` per survey at the true flux/magnitude limit with incompleteness correction, and validating
every correction by injection-recovery on isotropic mocks. On CatWISE we recover a dipole
`D = 0.0169` with an excess over `D_kin` of `~1.78 D_kin`, significant at **~5.3σ raw /
~4.7σ leakage-carried** (lower edge of a goodness-of-fit-validated empirical generalized-χ
tail, corroborated by 10⁶ direct mocks). The single-survey IR arm is nonetheless held
**UNCLASSIFIED-by-unfitness**: its dominant systematics (ecliptic scan-depth, galactic
extinction) are ℓ=1-degenerate with the signal, so any template-based cleaning strong enough to
remove them also removes a real dipole. The Quaia arm — the field's strongest contrary IR
dataset — fails its fitness gate outright against the published selection function (galactic
residual z ≈ 286, no external templates available) and was never unblinded. A cross-wavelength
check against NVSS radio finds apexes consistent
(separation 8.0°, tolerance 15°) but the test is **underpowered** — the radio apex error
(20.5°) exceeds the tolerance, so the shared-systematic hypothesis is neither rejected nor
confirmed [P(agree | real common dipole) ≈ 0.40, direction-only likelihood ratio ≈ 11 against a
uniform-random null]; a frame-independent shared local-structure dipole is, in addition,
structurally outside the reach of the cross-wavelength logic. A pre-registered attempt to
upgrade to a ≥5σ three-arm joint statistic
using RACS-low DR1 — frozen with two of the three arms (IR, NVSS) already seen, before the
third was acquired — was terminated before unblinding: RACS failed its declination-frame fitness
gate and carries a declination leakage of 1.69× `D_kin`, 98% co-linear with the NVSS axis, so
it cannot serve as independent radio confirmation. The result stands at PRELIM. We discuss why
the radio surveys examined here (NVSS, RACS-low DR1) cannot deliver an independent dipole
confirmation, and identify
redshift-resolved tracers (e.g. DESI quasars) as the clean discriminator, with LoTSS-DR2 the
pre-named, untested radio path.

---

## 1. Introduction

### 1.1 The Ellis–Baldwin test

The Cosmological Principle (CP) asserts that the Universe is statistically homogeneous and
isotropic on large scales. A sharp, observational test was proposed by Ellis & Baldwin (1984):
an observer moving with velocity `v` relative to the cosmic rest frame sees a dipole in the
number counts of distant sources, of amplitude
<!-- src: 0ac4f578 ANCHORS; constants.py BETA/CMB_APEX -->

```
    D_kin = [2 + x(1 + α)] · β,      β = v/c,
```

where `x ≡ −d log N(>S)/d log S` is the integral source-count slope at the survey flux limit
and `α` is the spectral index (`S ∝ ν^−α`). If the dipole inferred from the CMB temperature
(`v ≈ 370 km/s` toward `(l, b) ≈ (264°, 48°)`) is purely kinematic, then the *matter* dipole
measured from a sufficiently distant, high-redshift source population must agree in both
amplitude and direction. A matter dipole significantly *larger* than `D_kin` — yet still
pointing toward the CMB apex — would be difficult to reconcile with a purely kinematic origin
and would constitute evidence against the CP.
<!-- src: CLAUDE.md §9.7; 0ac4f578 -->

### 1.2 The dispute

The radio literature has long been split. Blake & Wall (2002, *Nature* 416:150) measured the
NVSS dipole consistent with the kinematic expectation after removing local sources; Singal
(2011, arXiv:1110.6260) found a radio dipole ~4× the CMB velocity (~3σ), in the CMB direction.
The modern tension is driven by mid-IR quasars: Secrest et al. (2021, arXiv:2009.14826)
reported a CatWISE2020 AGN dipole ~2× kinematic, rejecting the kinematic-only hypothesis at
~4.9σ; their 2022 follow-up (arXiv:2206.05624) combined CatWISE quasars with NVSS radio
galaxies to ~5.1σ. Crucially, Dam, Lewis & Brewer (2023, arXiv:2212.07733) re-analyzed CatWISE
under a full Bayesian Poisson dipole+density framework and *confirmed* the anomaly at ~5.7σ,
explicitly independent of the statistical methodology — establishing that the estimator is not
the crux. The estimator-agnostic confirmation is important: it locates the dispute in the
*inputs*, not the *machinery*.
<!-- src: CLAUDE.md §9.3 / §9.7 (prior-art lock 2f1669b0) -->

The opposing evidence comes from a different catalog. Mittal, Oayda & Lewis (2024,
arXiv:2311.14938, with a June-2024 erratum correcting the spectral-index distribution) found
the Quaia quasar dipole *consistent* with kinematic expectation in both amplitude and
direction. So the IR catalogs **split against themselves** — CatWISE shows a ~5σ excess, Quaia
does not — and the difference is driven by the nuisance treatment (`x`, `α`) and the
selection-function/clustering handling, not by which dipole estimator is used. As of 2026 the
excess remains one of the most-cited live tensions with the CP, and the literature has not
converged.
<!-- src: CLAUDE.md §9.3 / §9.7 -->

### 1.3 What a pre-registered, blind re-analysis adds

When a result's significance turns on choices an analyst makes *after seeing the data* — which
`x`-measurement window, which mask, which systematic to deproject — the field's usual tools
(independent re-analysis, estimator cross-checks) do not by themselves rule out a subtle,
shared analysis bias. The discipline that does is *pre-registration*: freezing the estimator,
the masks, the cuts, the nuisance-measurement rules, and the entire verdict table *before*
looking at the real excess, and committing in advance to a Monte-Carlo significance whose null
includes the real mask and real selection. This paper applies exactly that discipline to the
matter dipole. Our contribution is not a new estimator and not a new catalog; it is a
**method**: measure `x` honestly at the true flux limit with incompleteness correction,
pre-register its tolerance, calibrate significance against clustering-aware nulls, gate every
correction by injection-recovery, require a cross-*wavelength* arm as the shared-systematic
rejector, and let a frozen verdict table — not the authors — assign the classification.
<!-- src: CLAUDE.md §3 gate; 0ac4f578 -->

The honest endpoint of that discipline, reported here, is a **PRELIM**: the CatWISE excess
is measured at ~5σ-class raw significance but cannot be certified
clean single-survey, the Quaia IR cross-check is blocked by its selection function and was
never unblinded (§3.1), and the cross-wavelength confirmation that would promote the excess to
a CP-tension
result is — with the radio data examined here — underpowered, while a third radio arm (RACS) is
disqualified by an instrumental systematic. We regard both the measured excess and the
demonstrated *limits* of present data as the publishable results.

---

## 2. Methods

### 2.1 The frozen pre-registration and its amendment chain

The analysis was governed by a pre-registration frozen at the project's first session
(`0ac4f578`), which fixed: the two estimators (§2.2); the nuisance-measurement rule (§2.3); the
masks and cuts; the significance definition and tail method; the fitness pre-check; the
injection-recovery acceptance gate; and the verdict table (§2.7). The kinematic anchor is
`β = 369.82/299792.458 = 0.0012336` (Planck-2018 solar CMB-dipole speed) toward
`(l, b) = (264.021°, 48.253°)`; all source maps are HEALPix `Nside = 64` (the dipole is ℓ=1, so
degree-scale resolution is irrelevant).
<!-- src: constants.py V_CMB_KMS/C_KMS/BETA/CMB_APEX_*/NSIDE; frozen 0ac4f578 -->

A central methodological point, stated plainly: **amendments A1–A10 were authored after a
gate failed, and were applied under cite-forward discipline.** Each amendment is a *new*
pre-registered memory that supersedes only the specific arm it names, never mutating the root
pre-registration or any frozen constant; the estimator core remained byte-identical from
session 2 (`c751981`) to HEAD. This ordering — "the gate failed, so we changed the rule" — is
exactly the pattern p-hacking takes, and we treat it as suspect by construction. The protection
is threefold: (i) every amendment is justified on an independent principle, not on whether it
makes the result pass; (ii) amendments that reformulate a *verdict* (A8) are not
self-certifying and were gated on independent adversarial AI review; and (iii) thresholds are tied
to blind-safe reference sets (nulls, `D_kin`) that never reference the blind excess. The full
chain:
<!-- src: 0ac4f578 reproducibility clause; b6a4d03b A8 self-critical framing; state_audit.md PART A (git-diff=0 on estimator.py/constants.py/sky.py/nulls.py) -->

- **A1** (`44c663e2`) — split the injection-recovery acceptance into a vector-unbiasedness gate
  (all amplitudes, |z| ≤ 4) and a magnitude gate (only above `D_kin`, ≤ 5% bias), because the
  noise-debiased amplitude is Rician-biased low at S/N ≲ 2–3 but the vector is unbiased
  everywhere; the bias cancels in the MC tail fraction.
- **A2 / A2′** (`0f98af8d` / `358fc596`) — replaced the single-scale χ₃ tail with a
  generalized-eigenvalue χ (anisotropic mask coupling) as PRIMARY, validated by goodness-of-fit
  on the body and a peaks-over-threshold (POT) EVT cross-check assessed by threshold stability
  on a fresh independently-seeded null draw.
- **A3** (`7e3ce420`) — the integral-count-slope rule: measure `x` in a window *below* the
  incompleteness turnover so the slope is read where counts are complete (§2.3).
- **A4** — the fitness pre-check: regress density on `sin(ecliptic lat)` and `sin(galactic
  lat)`, residual P₂ slope vs clustering-aware nulls; > 3σ → UNCLASSIFIED-by-unfitness.
- **A5–A7** (`0074e6bf` / `da351464` / `70fef592`) — the signal-safety machinery: external
  systematic templates (extinction `E(B−V)`, scan-depth coverage) orthogonalized against
  `[1, x, y, z]` so deprojection removes only ℓ≥2 structure and *cannot* bias the ℓ=1 dipole
  (§2.4).
- **A8** (`b6a4d03b`) — the impact/leakage reformulation of the fitness verdict (§2.5),
  explicitly gated on adversarial AI review.
- **A9** (`b6330667`) — leakage-corrected the IR apex entering the cross-check, with the
  leakage uncertainty propagated into the apex error.
- **A10** (`df1e02eb`) — the signed-off ≥5σ three-arm joint statistic, frozen *before* RACS was
  acquired (§5).

### 2.2 The estimators

The PRIMARY estimator is the masked, monopole-marginalized **quadratic count-dipole** estimator
(Crawford 2009; Secrest et al. 2021): a linear least-squares solve for the dipole vector
`(x, y, z)` against the design `[1, x, y, z]` on the unmasked `Nside = 64` density map, with the
Crawford noise-debiased magnitude `√(max(0, |D|² − tr Cov))`. The CROSS-CHECK estimator is the
Poisson maximum-likelihood / Bayesian dipole+density model (Dam, Lewis & Brewer 2023). The
frozen agreement gate (D1) for any verdict above PRELIM is
`|D_prim − D_cross| ≤ max(0.15 D_prim, 1 σ_MC)` **and** apex separation ≤ 10°; disagreement
beyond this is itself read as a systematic.
<!-- src: 0ac4f578 D1; constants.py; reuse-the-methodology-not-the-code per CLAUDE.md §7 -->

### 2.3 Measuring `x` and `α` per survey — where the dispute lives

Because the entire 5σ-vs-not dispute hinges on `D_kin = [2 + x(1+α)]β`, we measure `x` per
survey at the *actual* flux/magnitude limit and adopt `α` as a *distribution*, propagating both
into `D_kin`'s uncertainty. The operative values (A3 integral-count-slope rule, measured in a
window below the incompleteness turnover):
<!-- src: x_alpha_dkin_a3.json; survey_meta.json x_pin; sR2_results.json (NVSS); 4b946ed1 (RACS) -->

| Survey | `x` (±stat ±syst) | `α` (median; dist) | `D_kin` |
|---|---|---|---|
| CatWISE2020 (IR) | 1.529 ± 0.0013 ± 0.025 | 1.122 (mean 1.23, σ 0.59) | 0.00646 ± 0.0011 |
| NVSS (radio) | 0.910 ± 0.002 ± 0.023 | ~N(0.75, 0.20) | 0.00443 ± 0.0002 |
| RACS-low (radio) | 0.865 ± 0.002 ± 0.017 | ~N(0.75, 0.20) | 0.00433 ± 0.0002 |
| Quaia (IR, cross) | 1.496 ± 0.002 ± 0.064 | 1.36 | 0.00682 ± 0.0011 |

<!-- src: x_alpha_dkin_a3.json catwise/quaia; sR2_results.json step1_x; 4b946ed1 RACS x=0.8647/D_kin=0.00433 -->

Two notes on `x`. First, an earlier measurement window touching the turnover gave a steeper
`x ≈ 1.76` for CatWISE; the A3 rule, fitting where counts are complete, gives `x = 1.53` — the
operative pin — illustrating that the turnover region biases `x` high. Second, the
anti-p-hacking guard freezes `x` against post-unblinding movement of more than ±0.05, but this
is *separate* from the measured uncertainty (≈0.025 syst), which legitimately propagates into
`D_kin` and therefore the significance. Lowering `x` lowers both `D_kin` *and* the tail
threshold, which is why the significance forecast is nearly flat across the plausible `x` range
(Fig. 1).
<!-- src: x_alpha_dkin.json (pre-A3 x=1.755) vs x_alpha_dkin_a3.json (x=1.529); 0ac4f578 N1 freeze-guard ±0.05 -->

One note on `α`. `D_kin` is linear in `α`, so the population-effective boost wants a
(flux-weighted) **mean**, while the pinned central is the per-survey **median** (CatWISE 1.122
vs mean 1.230 — both in the table's distribution column). Adopting the mean would raise the
CatWISE `D_kin` by ~3.2% and lower the excess significance by ≲ 0.1σ; the pinned median is
therefore mildly *anti-conservative*. It was frozen before unblinding and is kept — re-pinning
a nuisance after unblinding is precisely what the anti-nudging discipline forbids — but the
direction and size of the sensitivity are stated here so the reader can apply it.
<!-- src: review/fable5_june_9.md §1 (mean-vs-median α, +3.2% D_kin, ≲0.1σ); x_alpha_dkin_a3.json catwise.alpha (median 1.122, mean 1.2301); draft_review_v01.md C3 -->

### 2.4 Signal-safety machinery — dipole-protected corrections

A systematic-correction template that has a non-zero ℓ=1 projection cannot remove the
systematic's dipole without also eating part of a real cosmic dipole. We proved this is not a
tuning artifact but a structural degeneracy: full deprojection of the `E(B−V)` extinction
template biased the recovered amplitude by −6.0% at `D_kin` (failing the 5% gate), worst toward
the CMB apex, because extinction's ℓ=1 component overlaps the cosmic-dipole direction
(`6227378d`). The frozen resolution (A6/A7) is **dipole-protected deprojection**: orthogonalize
each external template against `[1, x, y, z]` before adding it to the design, so deprojection
removes only ℓ≥2 structure and is *mathematically incapable* of biasing ℓ=1. Injection-recovery
confirms the orthogonalized templates add exactly zero vector/magnitude bias relative to the
plain estimator (`a0c26117`).
<!-- src: 6227378d (S10 A5 −6.0% fail); a0c26117 (S12 A6/A7 signal-safe injrec PASS) -->

### 2.5 The ℓ=2→ℓ=1 leakage budget (impact analysis)

Orthogonalized deprojection protects ℓ=1 but leaves the systematic's *own* ℓ=1 component in the
data, and any residual ℓ≥2 structure can still couple into ℓ=1 through the cut-sky mask's
mode-mixing. A4 fitness flags *any* detectable ℓ≥2 structure (CatWISE trips it at 15–17σ —
a real ~%-level gradient), but a detectability gate over-reads: the decision-relevant quantity
for an ℓ=1 dipole is the ℓ≥2→ℓ=1 *leakage*, not ℓ≥2 detectability. A8 makes this precise: form
the coherent residual ℓ=2 systematic map from the post-cleaning fitness residual, propagate it
through the masked estimator's mode-coupling, and measure the spurious ℓ=1 amplitude `L` with
its direction. The frozen thresholds — `L < σ_D` (PRIMARY; `σ_D` from clustering-aware nulls)
and `L` vs `0.1 D_kin` (SECONDARY) — are blind-safe (neither references the excess). A8 is *not*
self-certifying: it was authored after the raw fitness gate failed, so it was handed to
independent adversarial AI review with the explicit mandate to argue it is rationalization (§5,
§7).
<!-- src: b6a4d03b A8 pre-specified metric+threshold; afc0a426/racs_leakage.json frozen_A8_thresholds -->

### 2.6 Nulls, the GoF-validated tail, and significance

The headline statistic is the **excess** `T = |D_fit − D_kin|`, the magnitude of the
3-component residual after subtracting the kinematic dipole. The null is an isotropic sky *plus*
the kinematic dipole at `D_kin` toward the CMB apex *plus* Poisson shot noise *plus* the real
mask *plus* the real selection/exposure, clustering-aware (fiducial published `C_ℓ`), Poisson-
sampled. Because the dipole fit is a single linear solve returning one 3-vector — not a maximum
over a scan grid — the look-elsewhere factor is exactly the 3 dipole degrees of freedom, and
the MC tail captures it by construction; 5σ-global ≈ 5σ-local here. The PRIMARY tail is the
generalized-eigenvalue χ validated by goodness-of-fit on ≥10⁴ real-mask nulls (CatWISE KS
p = 0.62; Quaia p = 0.57), with a POT EVT cross-check; an escalation clause replaces
extrapolation with ≥10⁶ direct mocks if the statistic lands within 0.5σ of the bar.
<!-- src: 0ac4f578 D4; 0f98af8d/358fc596 A2/A2'; 7b1add21 (S6 real-mask nulls, KS p 0.622/0.568) -->

### 2.7 The verdict table and the fitness/blinding protocol

The frozen verdict table assigns, mechanically: **CP-TENSION [RESULT]** iff
`σ_global(excess) ≥ 5` at the tail-band *lower edge* on CatWISE **and** the cross-estimator
agrees (D1) **and** apex consistency across ≥2 surveys within `Δθ = 15°` **and** ≥1 independent
*wavelength* (radio) agrees in direction and amplitude **and** fitness passes on all
contributing arms **and** robustness holds. **PRELIM** for `3 ≤ σ < 5`, or CatWISE-significant
but cross-wavelength not yet confirming. **KINEMATIC-CONSISTENT [NULL]**, **SYSTEMATIC-
DOMINATED / INVALID**, and **UNCLASSIFIED** (the mandatory escape hatch — never invent a
category at classification time) complete the table. Blinding was hard: no dipole was computed
on any arm until that arm passed fitness (or its A8 impact analysis cleared review), and RACS
was kept unblinded-last by construction. (In the event, the "≥2 surveys" cross-check rests on
CatWISE + NVSS alone: Quaia and RACS are both held UNCLASSIFIED with their dipoles never
computed — §3.1, §5.)
<!-- src: 0ac4f578 FROZEN VERDICT TABLE; CLAUDE.md §3.3/§3.7; draft_review_v01.md C1 -->

**Figure 1** (`state/figures/fig_significance_vs_x.png`) shows the blind significance-vs-`x`
forecast (flat at 4.4–4.9σ across `x ∈ [1.5, 2.0]`) and the measured IR band at the operative
pin.

---

## 3. The ℓ=1 degeneracy result — why a single survey cannot certify the matter dipole

A central, and we believe genuinely useful, output of this arc is a clean demonstration of a
*structural* limitation, established blind, before any dipole was seen. The dominant CatWISE
systematics — the ecliptic scan-depth / W1 depth-of-coverage gradient and galactic extinction —
are **ℓ=1-degenerate with the cosmic dipole within a single survey**. We proved both directions
of the trap:
<!-- src: 5aaf6434 (CatWISE caveat); 6227378d; a0c26117 -->

1. **Correct aggressively and you eat the signal.** Full `E(B−V)` deprojection removes
   extinction's ℓ=1 contamination but biases a real `D_kin`-amplitude dipole low by 6%, worst
   toward the CMB apex — the signal-safety gate fails, and the analysis stops (`6227378d`).
2. **Correct gently and you leave the contamination.** Dipole-protected (orthogonalized)
   deprojection cannot bias ℓ=1, and is signal-safe by injection-recovery — but it leaves the
   systematic's own ℓ=1 component in the data, and the residual ℓ≥2 structure still trips the
   raw fitness gate at 15–17σ (`a0c26117`). The independent A8 AI review further found the
   residual field to be multi-mode coherent beyond the gate's P₂ basis (P₄(galactic) z = 19.1),
   while the leakage budget itself is basis-robust (`L` = 0.30–0.36 `D_kin` under P₂→P₂+P₄).
   Using the *data-derived* ecliptic profile as the
   template would make fitness trivially circular (deproject exactly what fitness measures) and
   was rejected on principle.

The consequence was reached before unblinding: **a clean single-survey IR cosmic-dipole
certification is not achievable by template-based cleaning** under honest, non-circular
systematic handling — full deprojection eats signal, dipole-protected deprojection leaves the
contamination, and data-derived templates are circular. One method class remains untested here:
a *forward model* of the selection function (per-source detection probability built from
external depth/extinction maps and the measured flux distribution, Wagenveld-2023-style — the
same path §6.4 prescribes for the radio sector). Whether it can pin the IR systematic's ℓ=1
amplitude without circularity — the Eddington-bias residual the external templates do not trace
is the hard part — is an open question, not a demonstrated impossibility.
This degeneracy is not a defect of our pipeline; it is the physical reason the field's
single-survey IR
results are contestable. Within this arc the operative escapes are: (i) a cross-*wavelength*
arm, where
an optical/IR selection systematic physically cannot reproduce in radio (§4); and (ii) the
ℓ≥2→ℓ=1 **leakage-budget** method (A8/S13), which asks not "is there ℓ≥2 structure?" but "how
much of it leaks into the dipole?" For CatWISE the leakage is `L = 2.31×10⁻³` toward
`(l, b) = (284.5°, −14.9°)`, i.e. `0.75 σ_D` and `0.36 D_kin` — sub-statistical, but coherent
and fixed-direction, hence carried as an explicit systematic (the "leakage-carried" significance
of §4) rather than ignored.
<!-- src: afc0a426 (S13 IR leakage L=2.31e-3, L/σ_D=0.75, L/0.1D_kin=3.57); adversarial_review_A8.md (A8 REJECTED -> IR stays UNCLASSIFIED single-survey) -->

The independent adversarial AI review of A8 ruled that even a sub-`σ_D` coherent leakage cannot
*rescue* the single-survey IR arm to a clean classification — a ~1`σ_D`, fixed-direction shift
can move a marginal excess by ~1σ — so **CatWISE remains UNCLASSIFIED-by-unfitness as a single
survey** (`301af494`). The IR excess is real and large, but the single-survey verdict is, and
remains, withheld. Promotion requires the cross-wavelength arm.
<!-- src: adversarial_review_A8.md / 301af494 A8-REJECT outcome; C4 numbers: adversarial_review_A8.md (P4(gal) z=19.1; basis range L=0.30–0.36 D_kin) -->

### 3.1 The Quaia arm — UNCLASSIFIED-by-unfitness; never unblinded

The same structural lesson disposed of the IR cross-check arm, in harsher form. Quaia (§1.2)
was pinned, its `x` and `α` measured (§2.3), and its real-mask, selection-function-weighted
nulls built and GoF-validated (§2.6) — and it never got further. Against the published
selection function, with the frozen `z > 1.0` cut applied (361,552 sources) and the
clustering-aware nulls of Session 9, the fitness pre-check fails catastrophically in *both*
frames: residual P₂ slopes at `z_ecl = 52.5` and `z_gal = 286` (uncorrected: 61 / 328) — one to
two orders of magnitude over the 3σ threshold. The frozen plan's depth correction is specified
for CatWISE's ecliptic profile only, and no external templates exist for the dominant Gaia
scanning-law footprint (the analog of WISE's `w1cov` or `E(B−V)` maps), so the A6/A7
dipole-protected machinery cannot even be attempted, and the data-derived alternative is
circular (item 2 above). Quaia is therefore **UNCLASSIFIED-by-unfitness**, and — symmetrically
with RACS (§5) — **its dipole was never computed**: the arm remains blind for any future
pre-registered selection-function-nuisance (forward-model) re-engagement.
<!-- src: fitness_s9.json quaia (z_ecl 52.47, z_gal 286.27, n_sources 361552); fitness_a4.json quaia (61.42/328.00); s12_fitness.json ("UNCLASSIFIED-no-external-templates"); 55e431c6 (S9) / a0c26117 (S12); draft_review_v01.md C1 -->

The consequence for §1.2's framing must be stated plainly: **this analysis does not arbitrate
the CatWISE-vs-Quaia split.** The published Quaia-consistent-with-kinematic results (Mittal,
Oayda & Lewis 2024) rest on a Bayesian selection-function treatment of exactly the kind this
arc's hard fitness gate does not admit; the field's strongest contrary IR dataset is left
unexamined here, and the cross-check of §4 rests on CatWISE + NVSS alone.
<!-- src: 55e431c6 honest-interpretation block; review/fable5_june_9.md §6.4 (Quaia "abandoned rather than resolved") -->

---

## 4. The result — CatWISE-IR excess and the NVSS cross-wavelength check

All dipoles in this section were computed in a single joint-unblinding step that froze the
A8-reject and A9 leakage handling *before* any dipole was surfaced (`a5dcab16`), then
finalized with the full significance machinery (`f3ad0dc8`).
<!-- src: a5dcab16 joint unblinding; 17213e5d reclassification; f3ad0dc8 finalize/lock -->

### 4.1 The IR dipole and its significance

CatWISE2020 yields a dipole `D = 0.01689` with raw apex `(l, b) = (243.3°, 26.7°)` — 5.0° from
the Secrest-2021 apex `(238.2°, 28.8°)` and 8.7% larger than the Secrest-2021 literature
amplitude `D_ref ≈ 0.01554` — and excess `T = 0.01150 ≈ 1.78 D_kin`. The
<!-- src: joint_unblind_results.json ir_apex_raw; Secrest apex (238.2,28.8) frozen INJECTION_DIRECTIONS_LB / a5dcab16; literature D_ref=0.01554 recorded in 7b1add21 (0.01689/0.01554=1.087) -->
A9 leakage-corrected apex is `(237.0°, 31.2°)` (a 7.1° shift *toward* the radio apex; the
leakage was frozen pre-radio, so this could not be tuned to the answer).
<!-- src: joint_unblind_results.json ir/ir_apex_raw/ir_apex_leakage_corrected; f3ad0dc8 STEP3 -->

The terminal unblinding originally floored the IR significance at 4.26σ — a `norm.isf(10⁻⁵)`
**clip floor**, not a measurement, because the excess beat all 10⁴ nulls. The AI state audit
(§7) flagged that the frozen tail machinery and escalation clause had never been invoked at the
one real measurement. The finalization wired them in (`f3ad0dc8`): with the escalation triggered
(lower-edge ≈ 4.98σ, within 0.5σ of the bar), **10⁶ direct clustering-aware templated nulls**
were run. The honest significance band, via the project's own frozen, GoF-validated tail:
<!-- src: state_audit.md Dispute 1 (clip floor); finalize_results.json STEP1; f3ad0dc8 STEP1 -->

| Tail method | GoF | σ (raw) | σ (leakage-carried) |
|---|---|---|---|
| Empirical-cov gen-χ (clustering-inflated) | KS p = 0.65 **PASS — PRIMARY** | **5.30** | **4.71** |
| POT (generalized-Pareto EVT) | cross-check | 5.82 | 4.89 |
| Analytic shot-noise gen-χ | KS p = 0.0 **FAIL (optimistic)** | 5.59 | 4.98 |
| Direct-MC, 10⁶ mocks (model-free) | raw 0/10⁶, carried 2/10⁶ | ≥ 4.53 (95% CL) | 4.33 (95% CL) |

<!-- src: finalize_results.json STEP1 tail_band {empirical_cov,pot_crosscheck,analytic_cov} + direct_mc; gof.ks_p_empirical_genchi=0.65, ks_p_analytic=0.0 -->

The band is **raw [5.30 .. 5.82]σ, leakage-carried [4.71 .. 4.98]σ**. The analytic shot-noise
tail (5.59σ) fails goodness-of-fit because clustering inflates the null variance, so the honest
central is the slightly lower, GoF-validated empirical value. Under the frozen "5σ **at the
lower edge**" rule, the leakage-carried lower edge of **4.71σ does not clear 5σ → PRELIM**. The
clip floor understated the result; the corrected value is ~5σ-class but, carried honestly with
the leakage and at the lower edge, sits just below the bar (Fig. 4). The two estimators **agree**
(D1): IR quadratic `0.01689` vs Poisson-ML `0.01691` (vector difference `2.0×10⁻⁴`, tolerance
`2.9×10⁻³`; apex separation 0.67°), so the excess is not flagged as an estimator-disagreement
systematic.
<!-- src: finalize_results.json STEP3_D1_poisson_ml.ir (PASS); STEP1 summary lower-edge=4.71 PRELIM; STEP2 M2 carried -->

### 4.2 The NVSS radio cross-check

NVSS (`S₁.₄ > 15 mJy`, `|b| > 10°`, dipole-protected declination correction,
fitness-PASSED in both declination and galactic frames, `z_dec = 0.21`, `z_gal = 0.37` — the
declination-frame statistic is partly circular, the dec template being derived from the dec
profile, so the galactic frame is the independent test) yields
`D = 0.01530` at apex `(227.7°, 32.8°)`, with `D_kin = 0.00443`, excess `0.01173 ≈ 2.65 D_kin`,
significant at only **2.26σ** (`p = 0.012`) — the radio arm is weak-power (`N ≈ 345k`), and its
apex error is **20.5°** (68% containment radius). The Poisson-ML cross-estimator agrees
(`0.01530` vs `0.01533`, apex 0.26°). By construction the dipole-protected design leaves NVSS's
*direct* declination ℓ=1 in the data; a model-free AI-reviewer estimate puts it at ~0.3 `D_kin`
(~1.3×10⁻³ — a ≤ 5° apex pull at the measured amplitude, within the 20.5° error, and carried
inside the §6.2 radio systematics budget).
<!-- src: joint_unblind_results.json radio; sR2_results.json step5_fitness (z_dec 0.214, z_gal 0.371 + note_dec_circularity); finalize_results.json STEP3.radio PASS; racs_disqualification_review.md §2 (NVSS direct dec-profile ℓ=1 ~0.3 D_kin, model-free) -->

The cross-wavelength comparison:
<!-- src: joint_unblind_results.json sep_*; finalize_results.json STEP5 -->

- **Apex separation** (IR leakage-corrected vs NVSS): **8.0°** (raw IR-vs-NVSS 14.8°), inside
  the frozen 15° tolerance. The excess-direction-only separation is 19.7° raw / 9.3°
  leakage-corrected — so the agreement *leans on* the A9 correction of the (incompletely
  removable) IR systematic.
- **The test is UNDERPOWERED.** The combined apex error is 22.4° (radio-dominated): the test
  could only return DISAGREE if the apexes were > 37.4° apart. It therefore *cannot reject* the
  shared-systematic hypothesis. Quantitatively, `P(sep ≤ 15° | real common dipole) = 0.40` and
  `P(sep ≤ 15° | systematic, full apex incl. kinematic pull) = 0.034`, a direction-only
  **likelihood ratio ≈ 11.7** — but against a *uniform-random* systematic null, and capped from
  below by the unmodeled radio shared-LSS budget (§6). The agreement is a consistency, not a
  confirmation.
<!-- src: finalize_results.json STEP5_crosscheck_power (P_agree_given_real=0.3996, LR=11.73, radius68_to_axis_factor=1.510); state_audit.md Dispute 2 (joint review's 0.22/LR~6 mis-calibrated) -->

- **Amplitude.** The debiased excess amplitudes are IR `0.01113` vs radio `0.01043`, ratio
  **1.07** (raw 0.98). A pure kinematic boost predicts `D_kin,IR/D_kin,radio = 1.46`; an
  intrinsic common dipole predicts ≈ 1. The debiased ratio is consistent with a **common
  origin** and is *uninformative* between the velocity and intrinsic flavors — correcting an
  earlier "mildly anti-kinematic" reading that used noise-inflated raw magnitudes.
<!-- src: finalize_results.json STEP5_amplitude (ratio_debiased=1.07, kinematic_pred=1.46); state_audit.md Dispute 4/§3 -->

**Figure 2** (`fig_apex_map.png`) shows the apexes and error circles; **Figure 4**
(`fig_null_tail.png`) the IR null/tail.

### 4.3 The verdict: PRELIM

The mechanical verdict is **PRELIM**, locked (`f3ad0dc8`). In one line: *the IR excess sits at
~5.3σ-raw / ~4.7σ-leakage-carried (GoF-validated, direct-MC corroborated, lower edge < 5σ); it
is cross-wavelength consistent with NVSS at a corrected-but-still-underpowered level
(P(agree | real) ≈ 0.40, direction-only LR ≈ 11); the two estimators agree; the amplitudes
match to ~7% debiased (common origin); and the systematic hypothesis is neither rejected nor
confirmed.* CatWISE single-survey remains UNCLASSIFIED-by-unfitness. No combined cross-survey σ
is claimable: a post-hoc Stouffer combination (~5.5σ) is both post-hoc and independence-
violating (the shared local-structure dipole correlates the arms), and was not pre-registered.
A defensible ≥5σ requires a *pre-registered* joint statistic with a powered second radio arm and
the radio local-clustering/overdispersion budget closed — which motivated the A10 / RACS arc.
<!-- src: f3ad0dc8 LOCKED VERDICT; state_audit.md Dispute 4 (Stouffer 5.5σ NOT claimable) -->

---

## 5. The radio-arm finding — RACS-low DR1 is disqualified as an independent third arm

To power the radio sector, we pre-registered (A10, `df1e02eb`) a ≥5σ three-arm **joint
statistic** — a GLS common-excess 3-vector over CatWISE+NVSS+RACS, marginalizing a shared
local-LSS dipole — with the statistic, the shared-sky covariance, the local-source excision, and
the entire verdict table frozen **before RACS-low DR1 was acquired**. RACS (ASKAP 887.5 MHz,
southern sky, the complement to NVSS) was kept unblinded-last.
<!-- src: df1e02eb A10 frozen estimator/verdict; state/A10_PREREGISTRATION_FROZEN.md; data/racs/MANIFEST.yaml (unblinded-last) -->

The arm was built and validated blind (`4b946ed1`): `x = 0.865`, `D_kin = 0.00433`,
overdispersion mild (var/mean = 1.08), signal-safe by injection-recovery (vector |z| = 2.21,
apex 2.97°), and **galactic-frame fitness clean** (`z_gal = 0.90`). But it **failed its
declination-frame fitness gate**: `P₂(sin dec) z = 4.92` (threshold 3.0), after the full frozen
declination/tile/local-rms dipole-protected template treatment, and the failure persists at all
pre-registered flux cuts (z = 4.90 / 4.51 / 3.74 at 15 / 12 / 10 mJy) — irreducible by flux cut.
This is the ASKAP elevation/beam/sensitivity gradient across RACS's huge −84° < dec < +29°
footprint.
<!-- src: 4b946ed1 STEP5 (z_gal 0.90, z_dec 4.92, cut-dependence 4.90/4.51/3.74) -->

The pre-registered A8-style impact analysis then **bounded the declination leakage**
(`97546feb`): `L_RACS = 7.31×10⁻³` toward `(l, b) = (302.8°, −25.3°)` — 1.9° from the south
celestial pole — which is **1.25× the dipole's statistical error `σ_D` and 1.69× the kinematic
expectation `D_kin`**, failing *both* frozen thresholds (the IR arm, at 0.75 `σ_D` / 0.36
`D_kin`, had already been ruled disqualifying). The leakage is `≈ 98%` co-linear with the NVSS
declination-systematic axis (separation 11.1°; polar-axis fraction 0.9995); the
NVSS-independent component is only `1.40×10⁻³` (0.24 `σ_D` / 0.32 `D_kin`). Physically, a
declination systematic in a declination-bounded survey is the structural worst case: the
asymmetric footprint makes `P₂(sin dec)` couple into ℓ=1 maximally through the cut-sky mask
(leak/β ≈ 0.78 here vs ~0.06–0.11 for a dec-symmetric mask like the IR `|b|>30` cut). `L` is
moreover a *lower bound* on the polar contamination: the dipole-protected design deliberately
leaves the declination family's *direct* ℓ=1 in the data (the disqualification review's
model-dependent diagnostic puts the in-data polar term at order 6.5 `D_kin`).
<!-- src: 97546feb; racs_leakage.json (L=7.311e-3 / beta_dec 9.415e-3 = 0.776; L/σ_D=1.251, L/D_kin=1.687, angle_to_NCP=178.1, angle_to_NVSS=11.08, indep_perp=1.405e-3); racs_disqualification_review.md §1b (lower bound; direct-ℓ=1 ~6.5 D_kin model-dependent; IR leak/β 0.06–0.11); A10_closeout_note.md "precise leakage numbers" -->

**Figure 3** (`fig_leakage_budget.png`) compares the IR and RACS leakages against the frozen A8
thresholds and shows the RACS shared-with-NVSS decomposition.

### 5.1 Gate R unreachable; the joint statistic deliberately NOT computed

Because RACS's dipole vector is dominated by a frame-shared declination systematic exceeding
both its statistical error and `D_kin`, it cannot serve as an independent radio-sector
confirmation. An **independent adversarial AI review** (`review/racs_disqualification_review.md`)
upheld the disqualification, decided blind under the pre-registered gates. The pre-registered
RESULT condition (Gate R) was therefore **unreachable**, and we made the deliberate, calibration-
integrity decision **not to compute the joint statistic and not to compute the RACS dipole** —
the third arm remains blind. The joint statistic's frozen calibration contains no model of a
coherent 1.69×`D_kin` polar systematic in the RACS block, so any value computed from it would be
uninterpretable; re-calibrating after the fact would be an *unregistered* statistic. The locked
IR+NVSS PRELIM stands.
<!-- src: 3e40f2a2 / A10_closeout_note.md §"What stands"; racs_disqualification_review.md §4; df1e02eb (calibration has no polar-systematic model) -->

> **Verbatim publication paragraph** (independent AI reviewer, `racs_disqualification_review.md`
> §4):
>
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

### 5.2 The methodological finding

> **Verbatim methodological-finding paragraph** (AI reviewer, §4):
>
> A declination-bounded southern radio survey cannot certify dipole fitness under template
> deprojection — its footprint makes the dec-frame quadrupole maximally degenerate with the
> polar ℓ=1 (leak/β ≈ 0.75 here vs ~0.1 for a dec-symmetric mask), and the ASKAP local-rms
> field is itself nearly a pure polar gradient. Closing the radio sector requires
> selection-function-level modeling, a more uniform data release, a northern complement, or a
> redshift-resolved tracer.

In plain terms: **the wide-area radio surveys examined here — NVSS and RACS-low DR1 — cannot
deliver an independent dipole
confirmation of the IR excess.** NVSS is too shallow to power the apex test; RACS-low DR1 is
deep enough but its instrumental declination systematic is, by footprint geometry, maximally
degenerate with the very ℓ=1 mode the test measures and is frame-shared with NVSS. LoTSS-DR2 —
the project's pre-named A11 escalation (§6.4) — remains untested by this pipeline; a published
joint radio dipole using it exists (arXiv:2509.16732). This is a
substantive, reusable result about the *data examined*, independent of whether the matter
dipole is real.

---

## 6. Discussion

### 6.1 What this does and does not establish

**Does:** CatWISE2020 carries a count dipole roughly 1.8× kinematic, at ~5σ-class raw
significance, reproduced here under a *pre-registered, blind* pipeline with `x` measured at the
true limit and a GoF-validated tail — a **methodologically independent re-analysis**
corroborating the Secrest / Dam-Lewis-Brewer excess camp (same catalog and mask, independent
pre-registered pipeline), at the disciplined level. The two estimators agree; the excess survives
10⁶ direct mocks; the NVSS apex is consistent to 8°; the debiased amplitudes match to ~7%.

**Does not:** establish a violation of the Cosmological Principle. The single-survey IR arm is
UNCLASSIFIED-by-unfitness; the cross-wavelength check is underpowered and *cannot reject* a
shared systematic; and the leakage-carried lower edge is below 5σ. We report a **PRELIM**, not a
detection. The frozen verdict table's language governs: "consistent with," never "confirms."

### 6.2 The shared-systematic / shared-LSS hypothesis is explicitly NOT rejected

The cross-*wavelength* logic rejects *frame-specific instrument* systematics — an IR
ecliptic/galactic or a radio declination artifact cannot reproduce across frames. It does
**not** reject a **shared large-scale-structure / local-clustering** dipole, which is
frame-independent and points (broadly CMB-ward) toward the actual local overdensity. The radio
null as implemented omits local-source excision and component overdispersion: Tiwari & Nusser
(2016) attribute ~60% of the NVSS clustering dipole to `z < 0.1`, a fixed contribution shared
with IR that the cross-wavelength check structurally cannot reject; and the pinned NVSS count is
the *component* count, so multi-component sources inflate the radio significance (the radio σ is
carried as a band 1.41–2.26 under overdispersion; arXiv:2509.16732). This is the single largest
un-killed
alternative to a kinematic-excess interpretation, and we state it as such rather than absorbing
it.
<!-- src: state_audit.md Dispute 3; finalize_results.json STEP4_radio_budget (sigma band 1.41-2.26 per arXiv:2509.16732 neg-binomial; Tiwari&Nusser 60%) -->

A related, IR-side sensitivity must be stated with the headline band. The IR null pins the
clustering term at a fixed Gaussian `C₁ = 0.91×10⁻⁶` (Tiwari et al. 2024) with a random
orientation per mock; neither the `C₁` uncertainty nor an intrinsic clustering-dipole
*orientation* nuisance is marginalized. A published fuller CatWISE error budget
(arXiv:2511.00822) pulls ~4.9σ-class results to 3–4σ under realistic scenarios; the independent
AI verification review estimated that the same widening applied to this pipeline would move the
5.30σ raw central toward ~4.3–4.8σ. This does not change the verdict — the leakage-carried
lower edge is already below 5σ and PRELIM already governs — but the headline band should be
read with this known, published sensitivity attached.
<!-- src: review/fable5_june_9.md §5b (2511.00822-grade budget → ~4.3–4.8σ); 55e431c6 (pinned C₁=0.91e-6, Tiwari+2024); draft_review_v01.md C2 -->

### 6.3 Disclosure: two of three arms were pre-seen

A mandatory disclosure (carried from A10): **two of the three arms (IR, NVSS) were pre-seen**;
the combined statistic was frozen before the third arm (RACS) was acquired. The IR and NVSS
results entered the cross-check after both were individually examined; only RACS was a true
out-of-sample arm, and it was disqualified. This is exactly why the IR+NVSS consistency is held
at PRELIM and not promoted: the only genuinely blind, out-of-sample test we could run did not
return usable evidence.
<!-- src: df1e02eb mandatory disclosure clause; A10_closeout_note.md disclosure 1 -->

### 6.4 The path forward

The diagnosis points the way. The leading un-rejected alternative is a *frame-independent*
shared-structure dipole, and the radio arms are systematics-limited, not statistics-limited. The
clean discriminator is therefore a **redshift-resolved tracer**, which can excise the low-`z`
local-structure contribution directly and break the ℓ=1 degeneracy physically rather than
statistically. DESI quasars (spectroscopic redshifts, large sky, high `z`) are the obvious
candidate; a more uniform radio release (RACS DR2+), a northern ASKAP-class complement, or
selection-function-level modeling of the RACS local-rms field (Wagenveld-2023-style per-source
detection probability) would rehabilitate the radio sector. The project pre-named an A11
LoTSS-DR2 escalation for the 4.5–5σ regime. On the IR side, a pre-registered
selection-function-nuisance (Bayesian) amendment could re-engage the Quaia arm — the field's
strongest contrary IR dataset, held UNCLASSIFIED here (§3.1) — and finally arbitrate the
CatWISE-vs-Quaia split under a shared discipline. All such paths inherit still-blind Quaia and
RACS dipoles, deliberately preserved.
<!-- src: A10_closeout_note.md "Future rehabilitation paths"; df1e02eb sign-off #5 (LoTSS A11); review/fable5_june_9.md §7.3 (Quaia re-engagement); draft_review_v01.md C1 -->

---

## 7. Reproducibility and audit trail

### 7.1 Dataset pins (release + SHA256)

<!-- src: data/*/MANIFEST.yaml + VERSION (all 5 files SHA-verified by state_audit.md PART A) -->

| Survey | Release | File | SHA256 (prefix) | N (selection) |
|---|---|---|---|---|
| CatWISE2020 AGN | Zenodo 8303800 (v3); DOI 10.5281/zenodo.4431089 | `catwise_agns_masked_final_w1lt16p5_alpha.fits` | `1fc8bcfc…14605d` | 1,355,352 (W1<16.4); 1,351,499 masked, f_sky 0.493 |
| Quaia G<20.0 | Zenodo 10403370 (v1.0.0) | `quaia_G20.0.fits` | `efeda9ae…2acb0` | 755,850; 493,549 (sel-fn masked); 361,552 (z>1), f_sky 0.685 |
| NVSS | VizieR VIII/65 (Condon+ 1998) | `nvss.dat.gz` | `360e2c7e…29fe5d3` | 1,773,484 comp.; 345,187 (S>15 mJy, \|b\|>10) |
| RACS-low DR1 | VizieR J/other/PASA/38.58 (Hale+ 2021) | `galcut.dat.gz` | `1764a934…df4173` | 2,123,638; 435,048 (S>15, \|b\|>10); 424,733 excised |

The CatWISE mask is reconstructed bit-for-bit from the 292-row exclusion table
(`MASKS_exclude_master_final.fits`, SHA `fcacb23a…`); Quaia uses the published `Nside=64`
selection function (SHA `f6668499…`) as the per-pixel completeness. Checksum provenance: the
AI state audit (run before RACS existed) independently re-verified the five pre-RACS files
(CatWISE catalog + mask, Quaia catalog + selection function, NVSS) against their manifests; the
RACS checksum was recorded at acquisition (`state/racs_acquire_integrity.json`) and re-verified
against its manifest at this revision (v0.2).
<!-- src: data/*/MANIFEST.yaml; state_audit.md PART A "ALL 5 MATCH" (pre-RACS, HEAD 87f3cf1); racs_acquire_integrity.json sha256 1764a934…; re-hash at v0.2 (shasum match); draft_review_v01.md F2 -->

### 7.2 Frozen-constant provenance, code, seeds

The estimator core (`cosmic_dipole/estimator.py`, `constants.py`, `sky.py`, `nulls.py`) is
**byte-identical from session 2 (`c751981`) through the last analysis commit (`6801ebb`) and
the v0.1 draft commit (`d65b3e8`)** — verified by `git diff`
returning 0 lines on all four files (the state audit through `87f3cf1`; the draft review
through `d65b3e8`) — and the test suite passes **29/29**. Every constant in
`constants.py` is invoked by the code path that produces a reported number (checked by the state
audit). Frozen anchors: `BETA = 0.0012336`, CMB apex `(264.021°, 48.253°)`, `Nside = 64`,
5σ-global RESULT bar. Seeds: real-mask nulls 60001/60002/60003; joint unblinding 700001 (radio)
/ 800001 (IR); finalization master-seed 900001 (10⁶ mocks; the 23 MB per-mock logs are
gitignored but regenerable from seed); RACS independent re-derivation 424242. Mock catalogs are
regenerable from seed + fiducial dipole + the real mask.
<!-- src: state_audit.md PART A (git-diff=0, 29/29); constants.py; finalize_obs.json master_seed 900001; a5dcab16 seeds; racs_disq_rederive.py seed 424242 -->

### 7.3 The review and audit trail

The result passed **four independent adversarial AI reviews**, one **independent AI
verification review**, and one **AI state audit** —
each performed by a Claude agent in a fresh, isolated, read-only session (self-review
forbidden; no human reviewer was involved — see "Review provenance"):
<!-- src: review/ directory; CLAUDE.md §3.9/§3.10; ordering per file dates -->

1. `review/adversarial_review_A8.md` (2026-06-08) — ruled the A8 impact analysis cannot rescue
   the single-survey IR arm; CatWISE stays UNCLASSIFIED-by-unfitness.
2. `review/adversarial_review_joint.md` (2026-06-09) — downgraded the joint unblinding's
   overclaims ("shared-systematic REJECTED", "genuine CP-tension") to "underpowered
   consistency" (`17213e5d`).
3. `review/fable5_june_9.md` (2026-06-09) — independent verification of the entire arc:
   bit-reproduced every terminal number, and found the clip-floor significance (M1), the
   asymmetric leakage treatment (M2), and the cross-check power mis-calibration (M3).
4. `review/state_audit.md` (2026-06-09) — §3.10 mechanical re-derivation, adjudicating the
   prior reviews' disputes: the five pre-RACS SHA256s match, the frozen core never moved, 29/29
   tests, every headline number bit-reproduces; it independently confirmed the two
   declared-but-uninvoked code paths (the clip-floor significance) that the finalization then
   wired in.
5. `review/racs_disqualification_review.md` (2026-06-10) — upheld the RACS disqualification
   (§5).
6. `review/draft_review_v01.md` (2026-06-10) — adversarial AI review of the v0.1 paper draft
   itself: verified 40+ numbers exact against the record and the figures bit-reproducible; its
   13-item fix list produced this revision (v0.2).

The AI state audit's net finding bears repeating because it is the kind of error this discipline
exists to catch: the project was **understating its own result** — the headline IR σ was a
`norm.isf(10⁻⁵)` clip floor, the cross-check power had been mis-calibrated low (P(agree)
recorded as 0.22 vs the correct 0.40; LR ~6 vs ~11), and the amplitude ratio had been read as
"anti-kinematic" using noise-inflated magnitudes. All three were corrected upward in
finalization (`f3ad0dc8`), and the PRELIM classification survived every correction.
<!-- src: state_audit.md FINAL STATEMENT; f3ad0dc8 STEP1/STEP5 -->

### 7.4 The arc

Twenty-plus sessions, **retraction-free**, additive-only (no frozen path mutated through any
amendment), with every dipole computed only after its arm passed fitness or cleared adversarial
AI review. Analysis code at git `6801ebb` (subsequent commits are paper-only). The terminal locked
finding is Brain memory `f3ad0dc8`,
reclassifying `a5dcab16` via `17213e5d`, with the RACS close-out at `3e40f2a2`.

---

## Mandatory disclosures

Carried verbatim from the frozen A10 close-out (`paper/A10_closeout_note.md`); all must appear
on any A10-related claim. (The "independent adversarial review" cited in disclosure 2 is the
AI review `review/racs_disqualification_review.md`; the frozen wording is preserved verbatim —
see "Review provenance".)
<!-- src: A10_closeout_note.md "Mandatory disclosures" 1-6 -->

1. **Two of three arms (IR, NVSS) were pre-seen**; the combined statistic was frozen before the
   third arm (RACS) was acquired.
2. **The RACS disqualification was decided blind** under pre-registered gates (A4 fitness +
   A8-style impact thresholds, both frozen before RACS acquisition) and **upheld by an
   independent adversarial review**.
3. **The joint statistic `T_A10` was never computed.** Its frozen calibration (≥10⁴ single-sky
   joint mocks, `Σ_noise`, the 6×6 radio covariance) contains no model of a coherent 1.69×`D_kin`
   polar systematic in the RACS block, so any computed value would be uninterpretable;
   re-calibrating now would be an unregistered statistic.
4. **The pre-defined PRELIM-bin ("joint ≥5σ but Gate R fails") is NOT claimed** — it presupposes
   a computed joint, which does not exist.
5. **The RACS dipole was never computed** (the third arm remains blind), deliberately preserving
   a clean slate for any future pre-registered rehabilitation arc.
6. **NED augmentation was deferred:** the frozen excision spec names "2MRS+NED"; only the 2MRS 5″
   cross-match was applied in-arc (full NED cross-match of 2.1M positions infeasible in-session).
   2MRS removes the dominant `z < 0.1` local population; the residual is bounded by the radio
   systematics budget. Moot under disqualification, but disclosed.

---

## Figures

1. `state/figures/fig_significance_vs_x.png` — blind significance-vs-`x` forecast (flat at
   4.4–4.9σ across the plausible `x` range) and the measured IR band at the operative pin.
   Script: `scripts/render_significance_vs_x.py`.
2. `state/figures/fig_apex_map.png` — Galactic apex map: IR raw + IR leakage-corrected + NVSS,
   with 68% error circles, CMB and Secrest apexes, and the IR leakage axis; separation 8.0° vs
   the 15° tolerance. Script: `scripts/render_apex_map.py`.
3. `state/figures/fig_leakage_budget.png` — IR vs RACS ℓ≥2→ℓ=1 leakage against the frozen A8
   thresholds, and the RACS shared-with-NVSS decomposition (98% co-linear). Script:
   `scripts/render_leakage_budget.py`.
4. `state/figures/fig_null_tail.png` — the GoF-validated empirical generalized-χ IR null with
   the observed raw / leakage-carried statistics, the 5σ threshold, and the 10⁶-mock direct-MC
   floor. Script: `scripts/render_null_tail.py`.
5. (supplementary) `state/figures/injection_recovery.png` — D7 injection-recovery: amplitude
   bias and apex error vs injected amplitude, with the frozen acceptance bands. Script:
   `scripts/render_injection.py`.

Reproducibility note: `state/figures/` is not tracked in git, so the repository ships the
render scripts, not the PNGs. Figures 1–4 regenerate **bit-identically** from the committed
state JSONs alone (verified by SHA256 comparison in `review/draft_review_v01.md` §5); Figure 5
additionally reads the injection logs under `state/logs/` (untracked) — from a clean checkout
those are first regenerable from the recorded seeds via `scripts/injection_run.py`, then
rendered.
<!-- src: .gitignore (state/figures/); draft_review_v01.md §5 (bit-identical hashes; Fig-5 log dependence) -->

---

## References

- Ellis, G. F. R. & Baldwin, J. E. 1984, MNRAS 206, 377.
- Blake, C. & Wall, J. 2002, *Nature* 416, 150.
- Condon, J. J., et al. 1998, AJ 115, 1693 (NVSS).
- Singal, A. 2011, ApJL 742, L23 (arXiv:1110.6260).
- Crawford, F. 2009, ApJ 692, 887 (count-dipole estimator).
- Tiwari, P. & Nusser, A. 2016, JCAP 03, 062.
- Secrest, N. J., et al. 2021, ApJL 908, L51 (arXiv:2009.14826).
- Hale, C. L., et al. 2021, PASA 38, e058 (arXiv:2109.00956; RACS-low DR1).
- Secrest, N. J., et al. 2022, ApJL 937, L31 (arXiv:2206.05624).
- Dam, L., Lewis, G. F. & Brewer, B. J. 2023, MNRAS 525, 231 (arXiv:2212.07733).
- Wagenveld, J. D., et al. 2023, A&A 675, A72.
- Storey-Fisher, K., et al. 2024, ApJ 964, 69 (arXiv:2306.17749; Quaia).
- Mittal, V., Oayda, O. T. & Lewis, G. F. 2024, MNRAS (arXiv:2311.14938; + Jun-2024 erratum).
- Cheng, Y.-T., et al. 2023 (arXiv:2309.02490).
- Tiwari, P., et al. 2024 (arXiv:2510.23769).
- arXiv:2509.16732, 2025 (PRL; negative-binomial overdispersion treatment of radio catalog
  dipoles; NVSS + RACS-low + LoTSS-DR2 joint dipole).
- arXiv:2511.00822, 2025 (extended CatWISE dipole error budget: clustering-dipole
  orientation / cosmic-variance nuisances).

---

*Draft v0.2, `cosmic-dipole` project, 2026-06-10. Local working document; not submitted.
v0.2 closes the full 13-item fix list (6 required + 7 recommended) of the independent
adversarial AI draft review (`review/draft_review_v01.md`); no number, verdict, or claim was
strengthened in the process. Provenance for every quantitative claim is recorded in the source
comments of this file and in
the Brain memory chain rooted at `0ac4f578` (frozen pre-registration) and `f3ad0dc8` (locked
terminal finding). Publication is a separate decision.*
