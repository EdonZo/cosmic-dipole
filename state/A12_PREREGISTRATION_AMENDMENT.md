# A12 — FROZEN PRE-REGISTERED AMENDMENT (D7 injection-recovery scope for a low-power arm)

**Status:** FROZEN. HYPOTHESIS [PRE-REGISTERED AMENDMENT], cite-forward. Signed off by **Edo's
explicit ruling (2026-06-11)** on the basis of a **dual independent adversarial review**.
**Mode:** ANALYZE (mid-arc amendment; BLIND — no DESI dipole/Gate-D/joint computed).
**Baseline:** HEAD `da203c0`; estimator core (`cosmic_dipole/estimator.py`) **byte-identical**
(empty diff `c751981..HEAD`); additive-only; 29/29 tests pass.

Cite-forward from: the FROZEN A1-amended D7 gate `44c663e2` (the gate this scopes), the FROZEN
A11 DESI amendment `0d7db6a7`, the GATE-(c) freeze-STOP gap `a4dd05b6`, the dual-review finding
`82c8f82a`, the D2 build/gates finding `a95dfc80`, the two review write-ups
`review/desi_gate_c_review_prosecution.md` + `review/desi_gate_c_review_audit.md`, and the locked
PRELIM `f3ad0dc8`. This amendment **does NOT mutate** any prior memory, any frozen constant, the
estimator core, the β verdict table, or any excess/significance threshold. It supersedes **ONLY**
the D7-acceptance **scope** for a σ_D > D_kin (low-power) arm, and **re-runs only** the DESI
injection-recovery gate (which it already governs).

---

## 1. WHAT IS AMENDED (and what is NOT)

The A1-amended D7 gate (`44c663e2`) requires, at injected amplitude `amp ≥ D_kin`: (i) VECTOR
gate `max|z| ≤ 4` (the S/N-independent unbiasedness test, applied at ALL amplitudes), (ii)
MAGNITUDE bias `≤ 5%`, (iii) APEX `≤ 5°`. Its OWN rationale already excused the magnitude gate
below `D_kin` as the documented sqrt-clipping / Rician noise-floor bias that "DOES NOT bias the
headline significance" (the vector-residual T tail applies the identical debias transform to data
and to every null, so it cancels). A1 **implicitly assumed σ_D < D_kin**, so that `amp ≥ D_kin`
implies S/N ≳ 1 and the magnitude/apex sub-gates are meaningful.

**A12 clarifies the scope for the unanticipated σ_D > D_kin (low-power) regime:** when an arm's
shot-noise σ_D exceeds its own kinematic dipole D_kin, the magnitude and apex sub-gates evaluated
at multiples of D_kin fall in the **local-S/N < ~1.5 Rician-floor regime by construction**, and
their failure there is a pure shot-noise property — **not** an estimator defect or a systematic.
For such an arm the **operative unbiasedness tests are (a) the VECTOR gate and (b) the
signal-safety diagnostic** (corrected-minus-plain mean recovery ≈ 0, i.e. the A6/A7 orthogonalized
corrections cannot eat ℓ=1). The MAGNITUDE and APEX sub-gates remain **reported diagnostics**, but
their failure **confined to local S/N below the Rician floor is NOT disqualifying**.

**Unchanged (explicitly):** the VECTOR-gate bar (`|z| ≤ 4`), the estimator core, the D4
significance machinery (vector-residual T), the β verdict table (`0d7db6a7` §3), every excess
threshold, and every frozen constant (`σ_cap = 5×10⁻³`, `κ_DESI = 0.05`, `ρ_IR-DESI ∈ {0,0.1,0.2}`,
`e_lock`, `c_WISE` bands). A12 changes **no prediction** and enables **no post-hoc tuning** of any
result; it only certifies that the DESI estimator passed its build-validation gate.

---

## 2. JUSTIFICATION (dual independent adversarial review; fresh isolated contexts, blind-preserved)

Both reviewers ruled HIGH-confidence; they converge that DESI's GATE-(c) magnitude/apex failure
is the shot-noise Rician floor, with **no systematic, no estimator defect, no blinding leak, no
material bug**:

- **Reviewer A (prosecution / find-the-systematic** — `review/desi_gate_c_review_prosecution.md`):
  VERDICT ELIGIBLE-TO-PROCEED. Excluded a hidden systematic four independent ways — (1) a
  **pure-shot-noise control** (clustering OFF, no templates, no data) reproduces the negative bias;
  (2) a **closed-form analytic Rician** transform predicts it from S/N alone; (3) the **mean
  recovered vector is unbiased everywhere** (`|z| ≤ 2.95 < 4`), whereas any coherent contamination
  (c_WISE / leakage / mode-coupling) would bias the mean vector and trip the VECTOR gate; (4) the
  corrections are `7×10⁻⁶`, ~10²–10³× smaller than the biases. The directional pattern is **pure
  mask anisotropy** (worst direction sits in the 2×-noisier mask eigen-axis; sorting by **local**
  S/N collapses it — every failing point has local S/N ≤ 3.0, everything above ~3.4 passes).
  **Precedent:** NVSS R2 (`scripts/session_R2.py`) hit the identical σ_D > D_kin regime and applied
  vector-tolerant practice (not mechanical `d7_passes`).

- **Reviewer B (correctness + blinding audit** — `review/desi_gate_c_review_audit.md`): VERDICT
  ESTIMATOR-VALIDATED-FOR-D3. The magnitude/apex failure is **quantitatively shot-noise alone**
  (three independent routes — corrected pipeline, pure-shot control, analytic Rician — give the
  same bias-vs-S/N curve). **No blinding leak** — the real ℓ=1 is **provably projected out** in
  c_WISE (injecting a fake 0.05 x-dipole leaves `beta_t` byte-identical, Δ < 1e-9), and
  fit-and-discarded in fitness + leakage; no T_A11 / Gate-D / excess / joint; RACS never computed.
  Estimator byte-identical; 29/29 tests.

Review-driven fix applied (`cosmic_dipole/desi.py`): `n_eff` is now footprint-only (939,147 vs
1,076,052; the all-source value made the injrec nbar ~6% optimistic). The fix **lowers S/N → the
magnitude/apex bias worsens → it reinforces the shot-noise conclusion**; the gate outcome is
unchanged (D7 mechanically fails, VECTOR passes `|z| = 2.56`, signal-safety `3.6×10⁻⁶`). The
post-hoc "clean at 3.65× D_kin" characterization is **dropped** as a justification per the review;
the disposition rests on the **noise-floor mechanism** + the R2 precedent.

---

## 3. VERDICT + D3 CONFIGURATION (locked by this amendment)

**DESI is ELIGIBLE.** GATE (c) is recorded as **PASS under A12** (VECTOR + signal-safety are the
operative tests for this σ_D > D_kin arm; magnitude/apex fail only below the local-S/N Rician
floor and are non-disqualifying). The other three gates already stand: (a) c_WISE PASS, (b)
three-frame fitness PASS, (d) leakage PRIMARY PASS + carried-M2. DESI proceeds to **D3**.

D3 (the next, fresh session) runs the **single-shot joint unblinding + robustness suite under the
frozen β verdict table** (`0d7db6a7` §3), with:
- **Gate-D form = FULL-VECTOR** (from c_WISE `ĉ = 0.221 ∈ (0.1, 0.25]`; the projected-gate
  headline is unavailable).
- **Carried-leakage M2** (DESI `L = 1.19×10⁻³` toward (134°, 37°), `L/σ_D = 0.256`, carried
  symmetrically into apex AND significance — the IR-arm treatment; secondary `L/(0.1 D_kin) = 4.10`).
- **DESI as a low-power VECTOR arm:** its amplitude enters ONLY as the GLS common-excess vector
  contribution (`Ê`), **never** as a standalone DESI amplitude claim.
- **x carried:** the measured `x = 0.225 ± 0.249` (integral-count slope 0.346 vs boosted-catalog
  0.104; the §9.3 crux — RF-soft faint limit) and `D_kin(DESI) = 0.00291 ± 0.00057` carried into
  the GLS; the frozen robustness-floor "x envelope" {0.4, 0.65, 0.9} still applies, extended on the
  low side by the measured range.
- All other frozen A11 inputs unchanged (`σ_cap`, `κ_DESI`, `ρ_IR-DESI` grid, `e_lock`, tail +
  escalation + Poisson-ML cross-estimator, the mandatory disclosure).

---

## 4. STOP

A12 is FROZEN. **No DESI dipole / Gate-D / joint computed this session; RACS remains blind.** The
next (fresh) session = **D3: the single-shot joint unblinding** under the frozen β table,
full-vector Gate-D, carried-M2, DESI as a low-power vector arm. The blind is spent only there.
