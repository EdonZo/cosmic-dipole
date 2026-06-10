# Adversarial Review — RACS declination-leakage disqualification (Gate R eligibility)

**Reviewer role:** independent adversarial auditor, fresh context, per CLAUDE.md §3.9 and the
frozen A10 rule (`df1e02eb`) that an arm failing A4 fitness may contribute to a verdict only if
an A8-style impact analysis survives independent adversarial review. I did not build this
pipeline. My mandate: (1) independently re-derive L_RACS and its ratios; (2) independently verify
the shared-with-NVSS decomposition; (3) rule whether RACS can provide independent Gate-R
confirmation or is disqualified; (4) advise on the joint unblinding and state what a publication
must say.

**Isolation held:** Brain read-only (`brain_recall`/`brain_recall_by_tags`/`brain_stats` only; no
writes). No edits to `cosmic_dipole/`, `scripts/`, `data/`, `state/`, or any frozen artifact. My
only writes are this file plus reviewer throwaways under `review/` (`racs_disq_rederive.py`,
`racs_disq_followup.py`, and their two `*_out.json` dumps).

**Blinding held throughout.** No real RACS, NVSS, IR, or joint dipole was computed, surfaced, or
inferred. My scripts fit the internal dipole only to form residuals and discard it immediately
(same convention as `scripts/racs_leakage.py`). I audited the session artifacts for blinding
(§7). All quantities below are systematic-budget numbers, null statistics, or projections onto
**locked/literature** fiducials explicitly labelled as such.

**Artifacts audited at HEAD `0841aec`:** frozen A10 `df1e02eb` (+ `state/A10_PREREGISTRATION_FROZEN.md`,
`state/a10_frozen.json`); RACS leakage finding `97546feb` (+ `state/racs_leakage.json`,
`scripts/racs_leakage.py`); RACS arm finding `4b946ed1` (+ `state/sR3_results.json`,
`scripts/session_R3.py`, `state/racs_deepcut_gate.json`, `state/racs_fitness_vs_cut.json`,
`cosmic_dipole/racs.py`); IR S13 leakage `afc0a426` + the A8 REJECT precedent
(`review/adversarial_review_A8.md`, `b6a4d03b`, `301af494` via citations); NVSS arm `c1c207a5`
(+ `cosmic_dipole/radio.py`); locked PRELIM `f3ad0dc8`; RACS pin `286ed1ae`; radio pre-reg
`fda03001`. **All six mandated memory IDs confirmed by recall** (`df1e02eb`, `97546feb`,
`4b946ed1`, `afc0a426`, `c1c207a5`, `f3ad0dc8`). 29/29 tests pass at HEAD (estimator core
untouched, corroborating the additive-only claim).

---

## 1. Independent re-derivation of L_RACS (mandate item 1)

I did **not** trust `state/racs_leakage.json` or re-run the project's script. I re-implemented
the full chain from `state/racs_parsed.npz` in reviewer-owned code with a reviewer-owned seed
(`review/racs_disq_rederive.py`, seed 424242): excision (own KDTree implementation), footprint,
the three dec/tile/rms templates, dipole-protection orthogonalization, the augmented-design
solve, the joint residual-P2 regression, the leakage propagation, and σ_D from my own 400
clustering-aware nulls.

| Quantity | Recorded (`97546feb` / json) | My re-derivation | Match |
|---|---|---|---|
| Excision counts (2MRS/cap/halo/kept) | 11431 / 2928 / 6349 / 2103059 | identical | exact |
| Footprint, N | 30296 px, 424733 | identical | exact |
| β_dec (residual P2, joint) | +9.415486×10⁻³ | +9.415486×10⁻³ | exact |
| β_gal (residual P2, joint) | −2.099053×10⁻³ | −2.099053×10⁻³ | exact |
| **L_RACS = \|D_leak\|** | **7.311022×10⁻³** | **7.311022×10⁻³** | **exact** |
| Leak direction (l,b) | (302.83, −25.25) | (302.83, −25.25) | exact |
| σ_D (clustering-aware, √trace) | 5.84309×10⁻³ | 5.84323×10⁻³ (indep. seed) | ✓ |
| **L/σ_D** | **1.251** | **1.251** | **✓ (claimed 1.25)** |
| **L/D_kin** | **1.687** | **1.687** | **✓ (claimed 1.69)** |
| L/(0.1·D_kin) | 16.87 | 16.9 | ✓ |
| Fitness z_dec(P2), univariate | 4.92 (3000 nulls) | 4.90 (400 nulls) | ✓ within MC |
| Fitness z_gal(P2) | 0.90 | 0.91 | ✓ |
| RACS x → D_kin | 0.8647 → 4.334×10⁻³ | window scan 0.854–0.885 → same D_kin | ✓ |
| Deep-cut gate (15/12/10 mJy swing) | 0.0896 / 0.0783 / 0.0662 | identical under the gate's median-rms convention | exact |

Supplementary reviewer numbers (same script):

- **Decomposition by term:** the leakage is overwhelmingly the declination term — dec-term
  L = 7.034×10⁻³, galactic-term 3.8×10⁻⁴. This is a declination systematic, full stop.
- **Per-axis coherent bias:** L/(σ_D/√3) = **2.17**. The IR case the project already REJECTED
  stood at 1.30 on this metric.
- **Uncertainty on L** (propagating the null scatter of the residual βs, L linear in β):
  σ_L = 1.71×10⁻³ (±23%). Even at the most favorable 2σ downward fluctuation,
  **L − 2σ_L = 3.90×10⁻³ = 0.90 D_kin = 0.67 σ_D** — i.e., still at the level of the IR leakage
  (0.75 σ_D / 0.36 D_kin) that was already rejected. There is no statistically plausible reading
  of this measurement under which RACS is cleaner than the rejected IR case on the
  physically-anchored bar.
- Joint-vs-univariate P2 convention: the leakage βs use a joint [1, P2_dec, P2_gal] fit, the A4
  fitness a univariate slope. Under the joint convention z_dec = 4.52 — the FAIL is
  convention-independent.

**Conclusion of item 1: every number is real, exact, and reproducible from raw artifacts with
independent code and an independent seed.** As in the IR review, my attack is not "the
computation is wrong" — it is that the computation is right and the number is disqualifying.

### 1b. What L physically does (projections onto locked/literature fiducials only)

- L points **1.9° from the south celestial pole** (angle to NCP 178.12°) — a textbook ASKAP
  elevation/sensitivity declination systematic, not a sky-random direction.
- CMB-parallel component **+1.10×10⁻³ = +0.25 D_kin** — a coherent CMB-ward inflation *larger
  in D_kin units* than the +0.147 D_kin that the IR A8 review weighed when rejecting.
- Projected onto the **locked** NVSS radio dipole (0.01530 toward (227.7, 32.8), `f3ad0dc8`),
  the leakage by itself would tilt a RACS measurement of the same sky by **25.9°** (excess-scale:
  **32.5°**) — versus the project's 15° apex tolerance and the 10° D1 cross-estimator bar. The
  IR case was rejected at 8.6–15.8°.
- **L is a lower bound on the polar contamination.** The dipole-protected design (correctly)
  deprojects only ℓ≥2, deliberately leaving the dec-family's *direct* ℓ=1 in the data. A
  reviewer-side diagnostic (`racs_disq_followup.py`): the ASKAP local-rms map is itself almost a
  pure polar gradient (standardized ℓ=1 magnitude 1.04 — most of its variance *is* a polar
  dipole), and the fitted template amplitudes imply an in-data direct-ℓ=1 of order
  ~2.8×10⁻² ≈ **6.5 D_kin** along the polar axis (model-dependent: assumes density responds
  proportionally to the fitted rms/tile/dec profiles; treat as order-of-magnitude). Even the
  model-free per-dec-bin density profile carries a direct ℓ=1 of 0.12 D_kin. Whatever the exact
  value, the ℓ≥2→ℓ=1 leakage L = 1.69 D_kin is the *floor*, not the ceiling, of the declination
  contamination a RACS dipole would carry.
- **Not cut-reducible:** z_dec(P2) = 4.90 / 4.51 / 3.74 at 15/12/10 mJy — FAIL (>3) at every
  pre-registered cut; the pre-committed rms-uniformity gate also fails at every cut (density
  swing 9.0%/7.8%/6.6% vs the 5% bound). The unfitness is a property of RACS-low DR1 under this
  methodology, not of the chosen depth.

Physical root cause (verified, and correctly identified in `97546feb`): RACS's footprint is a
declination-bounded southern cap (dec ≲ +30). On such a footprint P2(sin dec) is strongly
non-orthogonal to the equatorial-z dipole through the cut-sky coupling, so a dec-frame residual
aliases into ℓ=1 with ~maximal efficiency (leak/β ≈ 0.75, versus ~0.06–0.11 for CatWISE's far
more dec-symmetric mask — which is why IR's *larger* βs gave a *smaller* L). A declination
systematic in a declination-bounded survey is the structural worst case.

---

## 2. Shared-with-NVSS decomposition (mandate item 2)

All recorded numbers verified exactly from my independently re-derived vectors:

| Quantity | Recorded | Mine | Match |
|---|---|---|---|
| L_NVSS | 3.9951×10⁻⁴ toward (302.97, −14.18) | identical | exact |
| **angle(L_RACS, L_NVSS)** | **11.08°** | **11.08°** | **✓ (claimed 11.1°)** |
| cos(L_RACS, L_NVSS) | 0.98137 | 0.98137 | ✓ (~98% co-linear) |
| RACS polar-axis fraction | 0.99946 | 0.9995 | ✓ |
| NVSS polar-axis fraction | 0.97456 | 0.9746 | ✓ |
| Shared component on NVSS dir | 7.1748×10⁻³ | 7.1748×10⁻³ | ✓ |
| **Independent perpendicular** | **1.4046×10⁻³ = 0.240 σ_D** | **1.4046×10⁻³ = 0.240 σ_D** | **✓ (claimed ~1.4×10⁻³ / ~0.24 σ_D)** |

**Is RACS's leakage genuinely ~98% co-linear with NVSS's axis? YES — empirically exact, and
structurally expected.** Both leakage vectors live on the celestial polar axis because the
declination-systematic family is an equatorial-frame effect both surveys share (RACS 99.9%
polar; NVSS 97.5% polar). Two sharpenings the closing memo should carry:

1. **The co-linearity is not a coincidence to be re-tested — it is the geometry of the shared
   frame.** That is precisely why it is disqualifying for *independence*: RACS's dominant error
   mode is a vector on the axis it shares with NVSS. Its genuinely NVSS-independent information
   content, on this decomposition, is a 1.4×10⁻³ perpendicular component = **0.24 σ_D** —
   statistically negligible.
2. **NVSS itself is clean on this channel** (L_NVSS = 0.066 σ_D, because NVSS *passed* its dec
   fitness, z = 0.21) — the danger is not NVSS's leakage but that RACS's large leakage lives on
   the shared axis, so an NVSS+RACS "radio-sector common excess" (Gate R) would mix a
   sky-measurement with a polar artifact 1.7× the kinematic signal, in a covariance model
   (`Σ_noise`, single-sky mocks) that contains no such term. A Gate-R outcome computed that way
   is uninterpretable in either direction. (Contextual note: even NVSS's *direct* in-data
   dec-profile ℓ=1 — left in by design and absorbed into the carried radio systematics band —
   is ~0.3 D_kin by my model-free estimate, so the polar axis is the least trustworthy direction
   in the radio sector generally.)

---

## 3. RULING (mandate item 3): RACS is DISQUALIFIED — Gate R cannot be met

**The mechanical chain, all frozen before the fact:**

1. A4 fitness (frozen, `fda03001` §5, inherited by A10 §5): dec-frame P2 z = 4.92 > 3 → RACS is
   **UNCLASSIFIED-by-unfitness** *unless* an A8-style impact analysis + adversarial review
   clears it.
2. The A8-style impact analysis (this hand-off, `97546feb`) **fails both frozen thresholds**:
   L/σ_D = 1.25 (primary, L < σ_D: FAIL) and L/(0.1·D_kin) = 16.9 (secondary: FAIL by ~17×).
3. The governing precedent (`review/adversarial_review_A8.md`, enacted as A8-REJECT `301af494`):
   the IR arm **passed** the primary (0.75) and failed the secondary 3.6× — and was **rejected**,
   with the review explicitly ruling that L < σ_D is the *wrong* bar (it loosens with survey
   power) and the physically-anchored 0.1·D_kin bar governs. RACS is worse than that rejected
   case on **every** metric:

| Metric | IR (REJECTED) | RACS | Worse by |
|---|---|---|---|
| L/σ_D (primary) | 0.75 (passed) | **1.25 (fails outright)** | 1.7× |
| L/(0.1·D_kin) (endorsed bar) | 3.57 | **16.87** | 4.7× |
| L/D_kin | 0.36 | **1.69** — exceeds the entire kinematic signal | 4.7× |
| Per-axis coherent bias | 1.30 | **2.17** | 1.7× |
| CMB-parallel inflation | +0.147 D_kin | **+0.25 D_kin** | 1.7× |
| Apex tilt on fiducial | 8.6–15.8° | **25.9–32.5°** | ~2× |
| Frame independence | ecliptic/galactic vs radio (orthogonal frames) | **98% co-linear with the NVSS systematic axis** | categorical |

   A fortiori, this review **cannot clear** the arm. If 0.75 σ_D / 0.36 D_kin was disqualifying
   for a single-survey IR measurement, 1.25 σ_D / 1.69 D_kin — super-statistical, polar,
   98%-shared with the other radio arm, and a *lower bound* (§1b) — is disqualifying for the
   role RACS was acquired for: independent out-of-sample confirmation.
4. Therefore the frozen A10 RESULT conjunct "**RACS fitness + injection-recovery PASS**" is
   false (fitness FAIL, un-cleared), and **Gate R** — defined on the NVSS+RACS radio sector — is
   unreachable as pre-registered. **The CP-TENSION [RESULT] condition of A10 cannot be met. A10
   closes without a RESULT; the project verdict remains the locked PRELIM (`f3ad0dc8`).**

**RACS arm classification: UNCLASSIFIED-by-unfitness (declination frame), disqualification
upheld.** Per the frozen escape-hatch discipline this is the honest bin — no new category is
invented, and the systematic is carried as a quantified, published diagnostic (exactly as the IR
leakage was), not a clearance.

**Steelmen considered and rejected:**

- *"Carry L as an A9-style correction and proceed."* The A9 precedent does not transfer. IR's
  correction was sub-statistical (0.75 σ_D, 0.36 D_kin, ±9% magnitude basis-range) feeding an
  apex-only comparison; RACS's would be the **largest single term in the arm's measurement**
  (1.25 σ_D, 1.69 D_kin, ±23% from the residual-β uncertainty alone, plus the unbounded direct-ℓ=1
  channel of §1b), feeding a vector amplitude+direction test (Mahalanobis). "Measuring RACS"
  would then mean measuring the correction model. And the corrected arm's covariance would have
  to carry σ_L ≈ 0.3 σ_D extra — on an arm whose Gate-R power was already marginal
  (P(Gate R | real) = 0.38 at the adopted 15 mJy, `df1e02eb`).
- *"Use only the NVSS-perpendicular component."* Post-hoc (no such statistic exists in A10), the
  perp is 0.24 σ_D (no power), and the decomposition axis is itself data-derived (the NVSS
  leakage direction, with its own uncertainty). `97546feb` floated this as "contributes at most
  its ~1.4×10⁻³ independent component" — I rule it out entirely.
- *"Adopt a deeper cut."* Fails at every pre-registered cut (fitness AND rms gate; §1b).
- *"Add more templates."* The family is already dec+tile+rms; adding the dec template moved
  z_dec by +0.06 (4.86→4.92, `4b946ed1`) — the residual is genuine. Post-hoc template escalation
  after a seen failure is the A5→A8 drift pattern this project already adjudicated against.
- *"The leakage is ~perpendicular to the CMB apex, so it cannot fake IR–radio agreement."* True
  as far as it goes (and correctly stated in `97546feb`), but insufficient: the +0.25 D_kin
  CMB-parallel component exceeds what the IR REJECT weighed, and a 26–33° tilt destroys the
  arm's vector consistency value in either direction. An arm that cannot deliver a trustworthy
  vector cannot confirm — and a "confirmation" that *did* emerge could be manufactured by the
  shared polar axis. Both failure modes disqualify.

---

## 4. ADVICE (mandate item 4): do NOT run the joint unblinding — close A10 at PRELIM

**Running the full three-arm unblinding adds nothing and costs the only remaining asset.**

1. **No reachable verdict changes.** RESULT is mechanically false (§3). The pre-defined
   PRELIM-bin ("joint ≥5σ but Gate R fails") is *also* unreachable **as defined**, because the
   frozen T_A10 cannot be honestly computed at all: its calibration (≥10⁴ single-sky joint mocks,
   Σ_noise, the 6×6 radio covariance) contains no model of a coherent 1.69×D_kin polar systematic
   in the RACS block, so any computed T_A10 is uninterpretable; adding L_RACS to y_RACS or
   inflating the RACS block now would be an unregistered statistic. A 2-arm (IR+NVSS) GLS is
   equally post-hoc and numerically adds nothing beyond the locked record (the power calc already
   showed IR+NVSS carries essentially all the joint information; RACS added ~+0.1σ).
2. **Unblinding burns the blind.** The RACS dipole has never been computed — 20 sessions of
   discipline preserved that. It is the one asset that keeps a *future* pre-registered
   rehabilitation arc clean: (a) a selection-function-level treatment (per-source detection
   probability from the local-rms map, Wagenveld-2023-style, replacing template deprojection),
   (b) RACS DR2+ (improved calibration/rms uniformity), or (c) the pre-named A11 escalation
   (LoTSS-DR2) or, terminally, a redshift-resolved tracer (DESI QSOs). Unblind today and every
   one of those inherits a peeked third arm.
3. **Closure protocol** (for the user to enact; nothing here is self-applied): write the A10
   closure FINDING citing this review — "A10 RESULT-path blocked pre-unblinding: RACS arm
   UNCLASSIFIED-by-unfitness (dec-frame z=4.92 at all cuts; A8-style leakage L=1.25 σ_D=1.69 D_kin,
   98% co-linear with the NVSS dec axis; disqualification upheld by independent adversarial
   review). Gate R unreachable; T_A10 never computed; RACS dipole never computed (blind
   preserved). Project verdict unchanged: locked PRELIM `f3ad0dc8`." Tag the RACS arm finding
   chain accordingly; do **not** claim the A10 PRELIM-bin (that bin presupposes a computed
   joint).

### What a publication MUST say about the A10 outcome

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

And as a methodological finding worth a paragraph of its own: **a declination-bounded southern
radio survey cannot certify dipole fitness under template deprojection** — its footprint makes
the dec-frame quadrupole maximally degenerate with the polar ℓ=1 (leak/β ≈ 0.75 here vs ~0.1 for
a dec-symmetric mask), and the ASKAP local-rms field is itself nearly a pure polar gradient.
Closing the radio sector requires selection-function-level modeling, a more uniform data
release, a northern complement, or a redshift-resolved tracer.

---

## 5. Fair credit and nits

**Credit (genuine):** the gates worked exactly as designed, in the right order, blind. The
deep-cut gate's pre-committed 5% bound (pinned before any dipole) selected the *conservative*
fallback cut — the opposite of p-hacking. The fitness gate caught a real systematic the
literature also sees (flux-cut-dependent, pole-ward RACS dipole behavior). The leakage budget
was computed blind, mirrors the frozen IR method exactly, and its self-critical reading in
`97546feb` is accurate — every number in it reproduced to all printed digits under independent
code and seed. The A10 freeze correctly pre-registered "RACS fitness+injrec PASS" as a RESULT
conjunct and pre-declared PRELIM as the most likely outcome. Twenty sessions, retraction-free,
and the third arm dies *before* unblinding rather than after — this is the discipline doing its
job.

**Nits (none affect the verdict):**
1. `cosmic_dipole/racs.py` `build_racs_geometry` computes the per-pixel rms proxy as the **mean**
   of source Noise (its comment says "median"); the deep-cut gate script uses the **median** (as
   its docstring says). Each consumer is internally consistent (data and nulls share the
   convention), and both fail/flag identically, but the comment should match the code.
2. `state/sR3_results.json` step5 z_dec = 4.917 vs `racs_fitness_vs_cut.json` 4.898 at the same
   cut — different null batches (3000 vs 1500), pure MC scatter.
3. The frozen excision spec is "2MRS+NED"; only 2MRS was applied (NED deferred, documented in
   `4b946ed1`). Moot under disqualification, but a closure memo should restate it.
4. `97546feb` rounds the polar fraction to 1.00 (it is 0.9995) and quotes the perp as
   ~0.32 D_kin (it is 0.324 D_kin = 0.240 σ_D) — both fine at stated precision.

---

## 6. VERDICT

**DISQUALIFIED.** RACS-low DR1, under the frozen A10 treatment, cannot contribute independent
out-of-sample confirmation:

1. Its declination-frame fitness fails at every pre-registered cut (z = 3.7–4.9), and the
   pre-registered escape hatch — A8-style impact analysis under adversarial review — **fails
   here**: L = 7.311×10⁻³ = **1.25 σ_D** = **1.69 D_kin** (re-derived exactly, independent code
   and seed), worse on every metric than the IR leakage this project already rejected at
   0.75 σ_D / 0.36 D_kin, and a lower bound on the polar contamination besides.
2. Its leakage is **98% co-linear with the NVSS declination axis** (11.08°, perp 0.24 σ_D) —
   verified exactly — so it is not independent of the only other radio arm even in its failure
   mode.
3. Therefore **Gate R cannot be met, the frozen RESULT condition is unreachable, and A10 closes
   at PRELIM** on this disqualification plus the locked IR+NVSS result (`f3ad0dc8`), which
   stands unchanged.
4. **Do not run the joint unblinding.** It cannot change the verdict, the frozen T_A10 is not
   honestly computable with a disqualified arm, and unblinding would spend the preserved RACS
   blind that any future rehabilitation arc (selection-function modeling, RACS DR2, LoTSS-DR2,
   DESI) depends on.

This verdict is advisory. No memory was written, no artifact modified; the joint stays gated and
the RACS dipole stays blind until the user acts.

---

### Appendix — reproduction

```
# from repo root, venv active
.venv/bin/python review/racs_disq_rederive.py    # full independent chain: betas, L, direction,
                                                 # sigma_D (seed 424242), ratios, sigma_L, fitness z,
                                                 # x/D_kin check, NVSS leak, shared-axis geometry,
                                                 # fiducial tilt/inflation, gate spot-check
.venv/bin/python review/racs_disq_followup.py    # gate median-convention exact reproduction,
                                                 # direct-l1 per-template breakdown, model-free
                                                 # dec-profile l1 (RACS vs NVSS)
# outputs: review/racs_disq_rederive_out.json, review/racs_disq_followup_out.json
```

Key independently-verified numbers (all blind-safe): β_dec = +9.415486×10⁻³ (exact);
L = 7.311022×10⁻³ toward (302.83, −25.25) (exact); σ_D = 5.843×10⁻³ (independent seed);
L/σ_D = 1.251; L/D_kin = 1.687; L/(0.1 D_kin) = 16.9; per-axis 2.17; σ_L = 1.71×10⁻³;
L−2σ_L = 0.90 D_kin; angle(L_RACS, L_NVSS) = 11.08°, cos = 0.9814; polar fractions
0.9995/0.9746; angle to NCP 178.12°; angle to CMB apex 81.32°; perp = 1.4046×10⁻³ = 0.240 σ_D;
CMB-parallel +0.25 D_kin; fiducial apex tilt 25.9°/32.5°; gate swings 0.0896/0.0783/0.0662
(exact); fitness z_dec 4.90 (uni) / 4.52 (joint), z_gal 0.91; direct-ℓ=1 (model-dependent
diagnostic) ~6.5 D_kin polar, model-free dec-profile ℓ=1 0.12 D_kin (RACS) / 0.31 D_kin (NVSS).
