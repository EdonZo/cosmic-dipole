# Adversarial Review — Amendment A8 (impact-leakage fitness verdict) and the Session-13 leakage budget

**Reviewer role:** independent adversarial auditor, fresh context. I did not build this pipeline. My mandate (CLAUDE.md §3.9) is to attack A8 and the S13 leakage budget at maximum effort, steelman the skeptic, and argue — as strongly as the evidence allows — that the IR analysis should be declared **UNCLASSIFIED-by-unfitness** and that A8 is post-hoc rationalization.

**Isolation held:** read-only on Brain (`brain_recall` only; no writes). No edits to `cosmic_dipole/`, `scripts/`, `data/`, or any frozen artifact. My only writes are this file and two throwaway scripts under `review/` (`rederive_leakage.py`, `undercount_test.py`). This verdict is **advisory** — the dipole stays blind until the user acts on it.

**Blinding held throughout this review.** I did not compute, infer, or surface the real dipole excess. All quantities below are either systematic-budget numbers (independent of the real dipole) or literature-fiducial multipliers explicitly labelled as such.

**Artifacts audited at commit `bb3ad6c`:** frozen pre-reg `0ac4f578`; amendments A3 `…(see chain)`, A4 `b44caf7c`, A5 `0074e6bf`, A6/A7 `da351464`/`70fef592`, A8 `b6a4d03b`; findings S10 `6227378d`, S11 `8f3a0500`, S12 `a0c26117`, S13 `afc0a426`; `scripts/session13_leakage.py`, `cosmic_dipole/{templates,fitness,surveys,sky,constants}.py`, `state/s13_leakage.json`, `state/x_alpha_dkin_a3.json`. All memory IDs confirmed by recall.

---

## 1. Independent re-derivation of the leakage (mandate item 1)

I did **not** trust the recorded `L = 2.31×10⁻³`. I rebuilt the residual ℓ≥2 systematic, the mask mode-coupling, and the leakage from scratch in `review/rederive_leakage.py` (imports the project modules read-only; original seed not reused for the stochastic part).

| Quantity | Recorded (S13 / `afc0a426`) | My re-derivation | Match |
|---|---|---|---|
| β_ecl (residual P2) | −2.0972×10⁻² | −2.097226×10⁻² | exact |
| β_gal (residual P2) | +3.7242×10⁻² | +3.724190×10⁻² | exact |
| **L = \|D_leak\|** | **2.30786×10⁻³** | **2.307862×10⁻³** | **exact** |
| Leak direction (l,b) | (284.51, −14.90) | (284.51, −14.90) | exact |
| σ_D (clustering-aware) | 3.07078×10⁻³ | 3.119×10⁻³ (indep. seed, 300 mocks) | within MC noise |
| L/σ_D | 0.752 | 0.740 | ✓ |
| L/D_kin | 0.357 | 0.357 | ✓ |
| L/(0.1·D_kin) | 3.57 | 3.57 | ✓ |

**No discrepancy.** The arithmetic is correct and reproducible. I additionally confirmed that the orthogonalized templates `ebv_orth, w1cov_orth` change L by **+0.000%** (leak direction identical to 3 decimals): because the templates are deprojected against `[1,x,y,z]` on the cut sky, the leakage is **purely the cut-sky aliasing of the P2 systematic into the dipole subspace** — exactly what A8 claims it is. On execution discipline, S13 is clean.

The one trivial bookkeeping note: `state/x_alpha_dkin_a3.json` records `D_kin = 6.464×10⁻³` while the S13 code path recomputes `d_kin_scalar(x_central, α_median) = 6.470×10⁻³` (a 0.09% difference from the alpha-distribution bookkeeping). Immaterial — every ratio below is unchanged to the reported precision.

**Conclusion of item 1:** the number is real. My attack therefore is *not* "the computation is wrong." It is "the computation is correct and the number it produces is disqualifying, and the verdict logic built around it is post-hoc."

---

## 2. What the leakage physically does (the core evidence)

The leakage is **coherent** (a single fixed 3-vector), not stochastic. Decomposing `D_leak` relative to the CMB apex (`review/rederive_leakage.py`):

- **Component parallel to the CMB apex:** `D_leak · ĉ_CMB = +9.48×10⁻⁴ = +0.147 D_kin`. This is a coherent, fixed bias that **adds to a CMB-ward dipole in the direction that fakes a larger excess.** It is not noise; it does not average down.
- **Component perpendicular to the CMB apex:** `2.10×10⁻³ = 0.325 D_kin`. This **tilts** the measured apex.
- **Angular separation of D_leak from the CMB apex: 65.7°** (the S13 memo's "~60°" slightly understates it).

Propagating this onto a **literature-fiducial** observed dipole (Secrest-2021: CatWISE ≈ 2×D_kin toward ≈CMB apex — a *public* multiplier, **our blind dipole is never used**):

| Fiducial target | Apex tilt from leakage | Amplitude inflation |
|---|---|---|
| Observed dipole ≈ 2·D_kin (Secrest) | **8.6°** | **+0.17 D_kin** |
| Excess vector ≈ 1·D_kin | **15.8°** | **+0.19 D_kin** |

These are the numbers that govern the verdict. A coherent systematic that tilts the apex **8.6°–15.8°** and inflates the CMB-ward amplitude **~0.15–0.19 D_kin** is not a benign higher-ℓ nuisance — it directly contaminates both observables (amplitude *and* direction) that the experiment exists to measure.

---

## 3. A8 is post-hoc (mandate item 2)

**Ordering, by the chain's own record:** the A4 fitness gate (`b44caf7c`) FAILED on CatWISE three times — S7b (`1f626609`, galactic P2 z=22.7), S9 (`55e431c6`, z=19.5), S12 (`a0c26117`, z=17.4 after the full signal-safe A6/A7 cleaning). A8 (`b6a4d03b`) was authored **after** the third failure and **reformulates the verdict logic** so the failing statistic no longer governs. A8's own body concedes this: *"A8 is a verdict-criterion reformulation made AFTER the raw A4 fitness gate FAILED … exactly the pattern that p-hacking takes — 'the gate failed, so redefine the gate.' … SUSPECT BY CONSTRUCTION."* The author's honesty here is real and worth crediting — but honesty about a hazard does not neutralize the hazard.

**What is principled vs. what is the lever.** I separate two things:

- **The physics principle is sound.** "The dipole is ℓ=1; ℓ≥2 structure biases it only through mask mode-coupling; on the full sky ℓ≥2 ⊥ ℓ=1." That is correct, standard, and not itself rationalization. The leakage L is a legitimate, useful quantity.
- **The post-hoc lever is the threshold hierarchy.** A8 nominates **two** thresholds — PRIMARY `L < σ_D` and SECONDARY `L < 0.1·D_kin` — and assigns the *decision* to the one the data passes (`L/σ_D = 0.75`, pass) while demoting the one it fails by 3.6× (`L/(0.1 D_kin) = 3.57`, fail) to "report only." The choice of *which* blind-safe reference is PRIMARY is the degree of freedom, and it was resolved in the direction that lets the analysis proceed.

A8 claims the thresholds are "tied to blind-safe references, NOT chosen to pass." That is true of each threshold's *value* (σ_D from nulls, D_kin from x/α — neither references the excess). It is **not** true of the *ranking*. Pre-specifying two bars and then letting the verdict follow the looser one is observationally identical to picking the bar that passes.

---

## 4. `L < σ_D` is the wrong primary bar; the secondary fail is the honest signal (mandate item 2 cont.)

Three independent reasons the PRIMARY threshold is too lenient and the SECONDARY (`L < 0.1·D_kin`, failed 3.6×) should govern:

1. **σ_D is a detectability bar, not a bias bar, and it moves the wrong way with sample size.** σ_D ∝ 1/√N. CatWISE has N≈1.35M, so σ_D is small *because the survey is powerful* — and `L < σ_D` therefore gets **easier to pass the larger and more constraining the survey is.** That is exactly backwards: a 1.35M-source catalogue should be held to *tighter* systematic control, not looser. The `0.1·D_kin` bar is sample-size-invariant and physically anchored to the signal scale; it is the correct fitness criterion, and the data fails it by 3.6×.

2. **A systematic at 0.75× the statistical error is enormous by precision-measurement norms.** Standard practice demands systematics safely below the statistical error (typically ≲1/3 σ). `L = 0.75 σ_D` "passing" the primary bar is an alarm, not a clearance. The bar admits as "fit" a regime any careful analysis would call systematics-limited.

3. **A8's own caveat refutes A8's own primary bar.** It states: *"L < σ_D is NECESSARY-NOT-SUFFICIENT. A coherent … leakage of even ~1 σ_D can shift a ~5-σ excess by ~1 σ."* The author does not believe `L < σ_D` certifies fitness. A criterion whose authoring memo tells you not to trust it is not a criterion that can carry a single-survey claim.

Quantitatively: `L = 0.36 D_kin` is **3.6× over** the physically-motivated bar and **coherent**. The secondary fail is the honest signal.

---

## 5. Fitness-for-claim: this systematic disqualifies a single-survey claim (mandate item 3)

This is the decisive section. The leakage is not just large — it is **coherent and aligned to do maximal damage to both observables**:

- **Direction.** This project's entire promotion logic (CLAUDE.md §3.6; D1 in `0ac4f578`) requires cross-survey apex agreement within a frozen Δθ and cross-estimator apex separation **≤10°**. A systematic that, *by itself*, moves the apex **8.6° (observed) to 15.8° (excess vector)** is comparable to or larger than the tolerance the experiment uses to decide whether two surveys agree. It corrupts the apex as a discriminant before any cross-check is even run.
- **Amplitude.** The +0.147 D_kin CMB-parallel component is a coherent inflation of the CMB-ward dipole — i.e., it pushes the headline excess in the "anomaly" direction by ~15% of D_kin, deterministically.

This is precisely the failure mode the project pre-registered against. S10 (`6227378d`) already **proved** extinction's ℓ=1 is physically degenerate with the cosmic dipole (~6% of D_kin eaten by any aggressive cleaning), and CLAUDE.md §9.3/§9.5 warn that a dipole-aligned selection systematic cannot be separated from a real dipole within a single survey. The A8 leakage is the **ℓ≥2→ℓ=1 image of that same systematic family** (caveat `5aaf6434`; findings `6227378d`, `8f3a0500`), and it is **36% of D_kin** — far larger than the 6% ℓ=1 piece S10 measured. The arc has now demonstrated contamination of the IR single-survey dipole on *both* the direct-ℓ=1 channel (S10/S11) and the ℓ≥2-leakage channel (S13).

**A single survey cannot certify a dipole carrying a coherent, signal-scale, apex-tilting systematic of this size.** That is the definition of systematics-dominated.

---

## 6. The budget is robust but the field is richly multi-modal (mandate item 1, completeness)

I tested whether A8's 2-mode model (P2(ecl)+P2(gal)) under- or over-states the leakage (`review/undercount_test.py`):

- Adding ℓ=4 even modes (P4) to the systematic model **does not inflate** the budget — it redistributes to `L = 1.94×10⁻³` (−16%). So the leakage is **not** secretly much larger; it is **robustly 0.30–0.36 D_kin across bases.** I record this in the pipeline's favour: the headline number is stable, not a fragile artifact of the P2 choice.
- **But** the residual systematic field is demonstrably rich and highly coherent — beyond the two modes the fitness gate even tests: **P4(gal) z = 19.1, P2(ecl) z = 13.2, P4(ecl) z = 6.0** (data vs. null modal scatter). The galactic systematic's *largest* coherent component is P4, which the A4 gate does not measure at all. The systematic is a multi-mode coherent field, not a clean 2-parameter object — reinforcing that this is real, structured contamination, not a tuning residual.

Net: the leakage magnitude is trustworthy (~0.3–0.36 D_kin); the underlying systematic is real, large, and multi-modal. Both cut against fitness.

---

## 7. Amendment-chain drift audit A1–A8 (mandate item 4)

| Amendment | Trigger | Character | Drift flag |
|---|---|---|---|
| A1 (estimator bias) | S2 amplitude bias | Honest additive fix | — |
| A2/A2′ (tail) | S3 tail mis-spec | Honest additive fix | — |
| A3 (x-window) | S5 conflict | **Exemplary** — the principled rule made the drift from fiducial *larger* (1.529 vs 1.7), proving it was not tuned to pass (`…`/`ccd11a0e`) | — (earns trust) |
| A4 (fitness) | S7 degeneracy | Replaced a **vacuous** gate (frozen D5 regressors lay in the ℓ=1 subspace → always passed) with a meaningful ℓ=2 gate | Neutral, but note the *frozen* D5 gate was never real; the operative gate is analyst-authored at S7b |
| A5 (extinction deproj) | A4 fail | Cleaning attempt #1 → FAILED signal-safety (−6%) | "find a way to proceed" #1 |
| A6 (dipole-protected ext.) | A5 fail | Cleaning attempt #2 → FAILED (D3 depth) | #2 |
| A7 (dipole-protected depth) | A6 fail | Cleaning attempt #3 → injrec PASS but fitness FAIL | #3 |
| **A8 (reframe verdict)** | A7 fitness fail | **Moved the gate to the data** after cleaning to the gate failed | **#4 — the inflection** |

**The pattern is unmistakable.** A5→A6→A7→A8 is **four consecutive amendments after A4 became meaningful, all converging on one objective: get a measurable IR dipole past the fitness gate.** When three rounds of cleaning the data failed to clear the gate, A8 reformulated the gate. That is the textbook shape of motivated stopping-rule drift, even though (i) every step was authored before computing, (ii) every failure was honestly recorded, and (iii) blinding held throughout.

**The mitigating fact, stated fairly:** the *target* of the drift is not "declare a detection." Every finding — including S10, S11, S12, and S13 themselves — restates the ceiling as PRELIM, radio required, "single-survey IR cannot be cleanly certified." The drift is toward "measure the IR number carrying a budget," not toward a false CP-tension. That matters. But it does not rescue A8's specific move, because the specific question A8 decides is "is CatWISE FIT for a single-survey dipole?" — and on that question the chain has drifted from a clean mechanical NO (UNCLASSIFIED at A4/S7b/S9/S12) toward a conditional YES that only the looser of two self-nominated thresholds supports.

**Tell:** S12's own NET-ARC statement (`a0c26117`), written *before* A8 existed, already reaches the correct scientific endpoint — "a clean single-survey IR certification is NOT achievable; requires the radio arm + an impact analysis under adversarial review … this is itself the publishable methodological result." A8 was not needed to reach the honest conclusion. It was reached for to upgrade UNCLASSIFIED → FIT.

---

## 8. Blinding confirmation (mandate item 5)

- `scripts/session13_leakage.py` fits the real dipole `theta_full` **internally only** to form the ℓ≥2 residual, then `del theta_full` (line 51) — never stored, never printed. Verified by reading the source.
- `state/s13_leakage.json` contains only β, L, leak-direction, σ_D, D_kin, and thresholds — **no dipole vector, amplitude, apex, or excess.**
- Grep of `state/` and `state/logs/` finds no real CatWISE measured dipole/excess; the `"apex"`/`"vec"` hits are all **mock injection-recovery** artifacts (s10/s11/s12 injrec, revalidation), not the real sky.
- My own re-derivation scripts likewise `del` the internal dipole and print only systematic-budget and literature-fiducial quantities.

**Blinding held. No code path surfaced the dipole excess.**

---

## 9. VERDICT — **REJECT A8 as a fitness-certification criterion**

The honest endpoint is: **the single-survey IR (CatWISE) dipole is NOT certifiable; the radio cross-wavelength arm is required.**

Rationale, in one line each:
1. The computation is correct and blinding held — but the number it produces is disqualifying.
2. A8 is post-hoc by its own admission; the post-hoc lever is ranking `L < σ_D` ahead of `L < 0.1·D_kin`.
3. `L < σ_D` is the wrong bar — it loosens as the survey grows, admits 0.75-σ systematics, and A8's own caveat says not to trust it. The physically-anchored `0.1·D_kin` bar is failed **3.6×**.
4. The leakage is **coherent**, tilts the apex **8.6°–15.8°** (≥ the project's ≤10° cross-check tolerance) and inflates the CMB-ward amplitude **~0.15 D_kin** — it contaminates *both* observables the experiment measures.
5. It is the ℓ≥2 image of the same dipole-degenerate systematic family S10 already proved irreducible single-survey (`6227378d`); the underlying field is multi-modal-coherent (z up to 19).

**This is a REJECT, not a retraction and not nihilism.** Specifically:

- **Do NOT** apply A8's verdict logic (`L < σ_D → FIT`). Classify CatWISE **UNCLASSIFIED-by-unfitness for a single-survey certification.** This is the same mechanical outcome A4/S7b/S9/S12 already produced; A8 does not overturn it.
- **DO** keep the *physics* of A8 as a **diagnostic**: report `L = 2.31×10⁻³ (0.36 D_kin, 0.75 σ_D), direction (284.5,−14.9), 66° off the CMB apex` as the **quantified leakage systematic** the IR arm carries. It is a legitimate, reproducible, publishable number — as a *caveat*, not a *clearance*.
- **The exact systematic that must be carried** (if the user ever proceeds to a number, ceiling PRELIM): a coherent ℓ≥2→ℓ=1 leakage of magnitude **0.30–0.36 D_kin** toward **(l,b)≈(284,−15)**, with a **+0.15 D_kin** CMB-parallel inflation and an **8.6°–15.8° apex tilt**, *plus* the separately-measured ~6%-of-D_kin direct-ℓ=1 extinction degeneracy from S10. Only the cross-wavelength **radio** arm can break it.

**Condition under which A8 could instead be UPHELD (steelman, for fairness):** if its PRIMARY bar were the physically-anchored `0.1·D_kin` rather than `σ_D`. But the data fails *that* bar 3.6×, so a corrected A8 yields the identical verdict — UNCLASSIFIED. Under either an honest threshold or the leakage's coherent apex impact, the answer is the same. There is no version of A8 that both (a) uses a defensible bar and (b) certifies this data.

**The publishable result of the whole arc is the honest one S12 already stated:** the disciplined, pre-registered, signal-safe pipeline demonstrates that a clean single-survey IR matter-dipole certification is impossible because the dominant selection systematics are ℓ=1-degenerate and leave a coherent, signal-scale ℓ≥2→ℓ=1 leakage — and the resolution is the cross-wavelength radio arm, not a reformulated fitness verdict.

This verdict is advisory. The dipole stays blind until the user decides.

---

### Appendix — reproduction

```
# from repo root, venv active
python review/rederive_leakage.py     # exact reproduction of L, β, direction; decomposition; apex tilt; σ_D
python review/undercount_test.py      # P2-vs-P2+P4 basis robustness; modal coherence z-scores
```

Key independently-verified numbers (all blind-safe): L = 2.3079×10⁻³; dir (284.51,−14.90); L/σ_D = 0.74–0.75; L/D_kin = 0.357; L/(0.1 D_kin) = 3.57; CMB-parallel +0.147 D_kin; CMB-perp 0.325 D_kin; sep(D_leak, CMB apex) = 65.7°; apex tilt 8.6°(2 D_kin)/15.8°(1 D_kin); basis range L = 0.30–0.36 D_kin; modal coherence z: P2(ecl)=13.2, P4(ecl)=6.0, P4(gal)=19.1.
