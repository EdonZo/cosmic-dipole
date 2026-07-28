# Verbatim: the cosmic-dipole session's decision on "the weights"

Extracted read-only from the Claude Code transcript for project `~/Projects/cosmic-dipole`.

**Source session file:** `f6eec203-ae04-4c00-bac2-77f00d49c1c3.jsonl` (most recently active analysis session, last modified Jun 11 13:27 local).

All passages below are from that one session. There was no single message that
presented "the weights" as one of 7 numbered design decisions; the weighting
decision instead runs as a thread across the D3 arc. The frozen pre-registration's
**decision 1 froze "LSS-weighted"** (stated verbatim in MSG 365 below), and the
weighting choice then became the decisive fork of the whole arc. Every assistant
passage that substantively discusses the weights decision is reproduced verbatim,
in chronological order, each labeled with its transcript index and UTC timestamp.


---


## [2026-06-11T02:18:38.673Z] — transcript msg #233

_Weights-ON vs weights-OFF — the decisive fork first surfaces_


> ---

The full JSON reveals the decisive issue, and it is not a clean refutation. Look at the DESI dipole under weights-on vs weights-off:

- **Weights-ON (headline):** D_DESI = 0.00368 toward (289°, −30°) — small, pointing away from everything.
- **Weights-OFF (raw):** D_DESI = [−0.00838, −0.00631, 0.00085] = **amp 0.0105 toward ~(217°, 5°)** — which is almost exactly E_lock (0.0106 toward 224.75°, 19°) and almost exactly y_nvss.

So the raw DESI dipole **confirms** the IR+NVSS excess (right amplitude, right direction), and the DESI LSS imaging-systematics weights **remove** that aligned dipole, leaving a small residual that refutes it. The verdict flips entirely on whether WEIGHT_SYS is dipole-safe — and the imaging-weights-eat-the-dipole problem is exactly the §9.3 crux. Plus two corroborating instabilities: the D1 Poisson-ML disagrees (77° apex), and the tomographic shells are wildly inconsistent.

Before I record a terminal verdict, I must forensically characterize *why* weighted and raw disagree, and confirm the D1 disagreement isn't a non-converged optimizer. The blind is already spent, so this is legitimate post-unblinding diagnostic. Let me write it.


> ---


## [2026-06-11T02:20:42.771Z] — transcript msg #262

_Pause: the weighting interpretive fork (handed to user)_


> ---

Paused. State is saved durably — nothing committed, nothing recorded to Brain yet, blind already spent (legitimately, at D3).

## Where D3 stands

The terminal computation ran. Mechanical verdict is written to `state/desi_d3_joint_unblind.json`, but I stopped before recording/committing because the result has a genuine interpretive fork that I think is yours to call.

**Headline numbers (frozen config, all anchors verified exact — 2-arm raw = 6.03 matching locked, e_lock bit-matches frozen):**
- **DESI dipole** (blind spend): 0.00368 toward (289°, −30°); joint **T_A11 = 2.68σ lower-edge** (gen-chi 2.70 / POT 2.68) — *down* from the locked 2-arm 5.17σ. Adding DESI collapsed the joint.
- **Gate-D**: FAIL — DESI Mahalanobis vs E_lock χ²₃=47.9 → p=2×10⁻¹⁰ → refuted.
- **Robustness min** = 2.46σ; **tomography** χ²₉ p≈0 (diagnostic).
- **Mechanical verdict: NOT-CONFIRMED / SYSTEMATIC-FAVORED** (refutation branch).

**The unresolved fork (why I paused before recording):** the verdict flips entirely on the DESI imaging weight. The *raw* DESI dipole is **0.0105 toward (217°, 5°) ≈ E_lock** — it *confirms* the IR+NVSS excess in both amplitude and direction. The catalog WEIGHT_SYS (applied pre-estimator, not dipole-protected) removes exactly that aligned dipole, leaving the small residual that refutes. Plus the D1 quad-vs-ML estimators disagree by 77°. So "DESI refutes the cosmic dipole" is not clean — it may be the §9.3 "cleaning eats the signal" crux, in which case the honest verdict is UNCLASSIFIED rather than a refutation.

## To resume (saved in `state/D3_RESUME.md`, deletable when done)
1. Run `scripts/desi_d3_diagnostic.py` (written, not yet run) — decomposes the weights, confirms whether the 77° D1 split is just optimizer non-convergence.
2. Independent adversarial verification (fresh context).
3. Settle NOT-CONFIRMED vs UNCLASSIFIED — likely a fork for you.
4. `brain_remember` the finding; commit local (no push, no paper).

The todo is in the resume note and reflected in task #4. Whenever you're ready, just say resume.


> ---


## [2026-06-11T12:03:59.316Z] — transcript msg #287

_"The weighting fork is real and decisive" (post-diagnostic)_


> ---

The diagnostic is decisive and clarifies the picture substantially:

**1. The D1 "disagreement" is an optimizer artifact, not a systematic.** The plain quadratic vs Poisson-ML (L-BFGS) **agree to 2°** (both ≈(289°,−31°)). The 77° split was the *templated* Poisson-ML under Nelder-Mead in 9-D — the known `scipy-nelder-mead-high-dim-unreliable` pattern. So the DESI dipole is consistently estimated by both estimators *given a weighting*. One flag cleared.

**2. The weighting fork is real and decisive.** The dipole stability matrix:
- **raw (unweighted):** 0.0101 @ (214°, 6°) — **16° from E_lock**, same amplitude → confirms.
- **frozen headline (LSS-weighted):** 0.0037 @ (289°, −30°) — **79° from E_lock** → refutes.
- The full LSS WEIGHT removes a 0.0104 dipole pointing ~25° from E_lock — i.e. it strips out almost exactly the E_lock-aligned component.

So the verdict turns entirely on whether the DESI LSS weights (not ℓ=1-protected at the catalog level) are legitimately removing an imaging systematic or eating a real cosmic dipole — a genuine §9.3 nuisance crux the frozen pipeline can't settle.

Before I record a terminal verdict, I'll get an independent adversarial audit (fresh context, per the RACS/gate-c precedent) on both the implementation correctness and the weighting interpretation.


> ---


## [2026-06-11T12:20:30.362Z] — transcript msg #365

_D3 terminal verdict (weighted estimator) + decision-1 = "LSS-weighted"_


> ---

D3 is complete. Here is the terminal result, in plain English.

## The verdict: NOT-CONFIRMED / SYSTEMATIC-FAVORED

The 20-year CatWISE/NVSS "matter-dipole excess" — a claimed tension with the Cosmological Principle — **does not survive** the addition of the clean, redshift-resolved DESI arm under disciplined treatment. The arc lands on the frozen β-table's refutation branch.

## What the numbers say
- **DESI dipole** (the blind spend, first time computed): 0.00368 toward (l,b)=(289°, −30°) — pointing nowhere near the IR+NVSS excess.
- **Joint statistic T_A11 = 2.68σ** (lower-edge; gen-chi 2.70 / POT 2.68). **No detection** — and notably it *collapsed* from the locked 2-arm IR+NVSS 5.17σ. Adding the clean arm pulled the common signal **down**, not up.
- **Gate-D: FAIL.** The DESI dipole is formally inconsistent with the locked excess direction — Mahalanobis χ²₃ = 47.9, **p = 2×10⁻¹⁰** (a >6σ contradiction).
- **Robustness floor min = 2.46σ** (every variation < 5σ).
- **D1 cross-estimator: AGREE** (2.0°). **Tomography:** diagnostic only (thin-shell noise).

## The key clarification (independent audit)
When I paused, I flagged that the *raw* DESI dipole seemed to confirm the excess (16° from it). The independent adversarial audit (fresh context) showed that was a **double-correction artifact**: the raw version pairs unweighted data with *weighted* randoms. With data and randoms weighted **consistently**, the DESI dipole is **75–79° away from the excess for every weight choice**. So the refutation is methodologically sound — this is *not* a "the weights ate the signal" situation. The audit also confirmed the GLS machinery is byte-faithful, e_lock bit-matches the frozen pin, and every number reproduces.

## What it means
DESI quasars (z>0.8, immune to the local-structure systematic that the cross-wavelength logic alone couldn't kill) were the decisive test. They **actively contradict** the IR+NVSS excess rather than failing to find it. The honest reading: under a pre-registered, cross-wavelength + redshift-resolved validation triad, the dipole excess **does not hold up** — the data favor a systematic over a real cosmic dipole. That is itself the publishable result of the whole arc, and it's the opposite of a hype outcome — the discipline did its job.

## Caveats on the record (all in the finding + JSON)
1. The refutation rests on the weighted estimator — sound, but the weights-headline choice wasn't *explicitly* designated in the pre-reg (decision 1 did freeze "LSS-weighted").
2. DESI is a low-power arm (σ_D > D_kin), so this is a **vector-consistency** refutation, not a standalone-amplitude claim.
3. The NOT-CONFIRMED-over-PRELIM precedence was under-specified in the frozen table (both fired; I gave the specific refutation precedence and flagged it rather than silently resolving).

## State
- **Committed locally as `f5d039e`** (NOT pushed). **No paper written.**
- Finding recorded to Brain (`76062485`, importance 0.95).
- `state/D3_RESUME.md` can be deleted now — the computation is done.

## Your call (the disposition fork)
The mechanical verdict is recorded, but the audit recommends — per the gate-c/RACS routing precedent — that **you** decide the final disposition:

- **(A) Accept NOT-CONFIRMED as terminal** and move to a PUBLISH session for the methodology paper.
- **(B) Commission a second independent review** before treating it as final (the arc's dual-review standard for high-stakes calls).
- **(C) Something else** — e.g., probe the WEIGHT_SYS dipole-protection gap the audit flagged as a follow-up.

I'd lean (A) with the caveats intact — the refutation is robust and the audit already served as one independent review — but this is the terminal verdict of your arc, so it's yours to set.


> ---


## [2026-06-11T17:17:24.285Z] — transcript msg #393

_DESI imaging templates carry large l=1 components_


> ---

The template geometry is damning for signal-safety: all five DESI imaging templates carry **large ℓ=1 components** (amplitudes 0.72–1.10) clustered around (255°–287°, 3°–13°). Five ℓ=1 vectors span the full 3-D dipole space — so an un-protected regression *can* fit, and therefore absorb, a dipole in any direction. This is exactly the S10/A5 degeneracy (`6227378d`): a full template deprojection cannot both clean the systematic and preserve the dipole. DESI's WEIGHT_SYS is precisely an un-protected template regression. Let me measure the absorption with injection-recovery in the loop.


> ---


## [2026-06-11T17:20:57.595Z] — transcript msg #424

_WEIGHT_SYS is NOT signal-safe (injection-recovery)_


> ---

The result is decisive and confirms the S10/A5 degeneracy now operates through DESI's catalog weights:

**WEIGHT_SYS is NOT signal-safe.**
- **Un-protected (the real DESI procedure):** retains only **69% of an excess-amplitude dipole toward e_lock** (31% absorbed), 75–79% toward the CMB direction, with 10–20° apex bias. It eats ℓ=1 most where the templates have ℓ=1 power.
- **Dipole-protected (ℓ≥2-only) version of the same regression:** retains **97–103%**, apex bias ≤6°. Signal-safe.
- **No-weight baseline:** ~100% (the A6/A7 estimator alone is unbiased, as expected).

This is exactly what the injection-recovery is built to catch and what consistency/fitness checks (the D3 audit) structurally cannot: the five imaging templates each carry ℓ=1 amplitude ~1, spanning the dipole space, so the un-protected regression absorbs a real dipole — 31% of it toward e_lock — while the dipole-protected version does not.

Let me make the figure, then record and commit.


> ---


## [2026-06-11T17:23:59.431Z] — transcript msg #455

_Final: WEIGHT_SYS not signal-safe -> D3 downgraded to UNCLASSIFIED_


> ---

Signal-safety test complete. The verdict changes the D3 disposition.

## Verdict: WEIGHT_SYS is NOT signal-safe

DESI's imaging weights demonstrably **eat the ℓ=1 dipole** — and the dipole-protected version does not:

| injected dipole | un-protected (real DESI) retains | dipole-protected retains |
|---|---|---|
| at D_kin | 91% (9% absorbed), 15° apex bias | 104% |
| at the excess (0.0106) | 85% (15% absorbed), 13° apex bias | 100% |
| **toward e_lock, at excess** | **69% (31% absorbed)**, 13° apex bias | 98% |

The frozen signal-safety bar is ≤5%. Un-protected absorption runs 9–31% — it fails by 3–6×. **Root cause:** all five DESI imaging templates carry ℓ=1 amplitude ~1, clustered around (270°, 8°); five vectors span the 3-D dipole space, so an un-protected regression can fit — and therefore subtract — a real dipole in any direction. This is the S10/A5 single-survey ℓ=1 degeneracy (`6227378d`), now operating through the *catalog* weight rather than the estimator.

Critically, this is exactly what the D3 audit's consistency check **structurally could not see** — it's a fitness-class test, and the whole S9–S11 lesson is that consistency/fitness can pass *by eating the signal*. Only injection-recovery with the correction in the loop detects it. It did.

## What this does to the D3 refutation
The D3 weighted DESI dipole was computed through this non-signal-safe weight, so the refutation (Mahalanobis p=2×10⁻¹⁰) is built on a **corrupted ℓ=1 measurement** and cannot be certified.

**Honest nuance (not overstated):** the absorption (31% / 13°) is *too small* to turn a true e_lock dipole into the measured one 79° away — so this does **not** prove DESI secretly agrees with the excess. It means the DESI tool cannot cleanly separate a real ℓ=1 dipole from a template-correlated systematic. Neither "refutes" nor "confirms" is certifiable from the weighted dipole.

## Disposition
The D3 terminal verdict **downgrades from clean NOT-CONFIRMED to UNCLASSIFIED** (per the S10/S12 precedent: a dipole computed through a signal-safety-failing correction does not support a verdict). Recorded to Brain (`c2228a52`, cite-forward superseding `76062485`'s caveat-1) and committed locally as **f3e90e5** (no push, no paper). Task done.

**Honest endpoint of the arc:** the matter-dipole question is **not resolved by D3 as it stands** — the clean third arm's measurement tool is itself compromised by the same ℓ=1 degeneracy that blocked the IR arm.

## The one thing I deliberately did *not* do
Your step 3 said "recompute what the D3 numbers would look like under a dipole-protected version of the weights" — but the mode line said "compute nothing new on real data," and a protected re-derivation requires a real-data re-fit (and reconstructing DESI's actual SYSNet weights, not just my linear proxy). I held off rather than silently cross that line. So your call on the next step:

- **(A)** Authorize the **real-data protected-weight recompute** — re-derive a dipole-protected WEIGHT_SYS on the real DESI data, re-fit the dipole, re-run the joint + Gate-D. This is the definitive resolution (refute vs confirm vs genuinely UNCLASSIFIED). Quick to do.
- **(B)** Route to **independent review** first (the gate-c/RACS standard), per your step-3 default, before any real-data recompute.
- **(C)** Stop here — record UNCLASSIFIED as the terminal state and leave the protected recompute for a future session.

I'd lean **(A) then (B)**: get the protected-weight number so the review has the actual impact in front of it. But this is the arc's terminal call, so it's yours.


> ---
