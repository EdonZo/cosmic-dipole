# Adversarial Review — JOINT UNBLINDING (IR-vs-radio cross-check, PRELIM)

**Session role:** dedicated independent adversarial review, fresh context, per CLAUDE.md §3.9.
**Reviewer did NOT build this pipeline.** Isolation honored: Brain read-only (no `brain_remember`);
no edits to `cosmic_dipole/`, `scripts/`, `data/`, or any frozen artifact. Entire output is this
file plus throwaway re-derivation scripts under `review/` (`rederive_joint.py`, `rederive_joint2.py`,
`power_lr.py`). **Advisory only — nothing changes until the user acts.**

**Target of review:** finding `a5dcab16` ("IR+radio APEXES AGREE; shared-systematic REJECTED; the
matter-dipole excess is consistent with a REAL cosmic dipole"), produced by
`scripts/joint_unblind.py @ 9287885`, with state in `state/joint_unblind_results.json`.

**Mandate:** argue as strongly as the evidence allows that the cross-check agreement is NOT
meaningful evidence for a cosmic dipole.

---

## TL;DR VERDICT

**The PRELIM *ceiling* is correct and the analysts were commendably honest in their self-caveats.
But the finding's headline *language* overstates what a low-power consistency check established and
must be downgraded before any external use.**

- "Shared-systematic explanation is **REJECTED**" — **NOT SUPPORTED.** The cross-check is
  underpowered: the radio apex error (20.5°) exceeds the 15° agreement tolerance, so the test could
  only have returned "DISAGREE" if the apexes were **>37.4°** apart. It cannot *reject* anything with
  meaningful confidence.
- "Consistent with a **REAL cosmic dipole (a genuine CP-tension signal)**" — **OVERCLAIM.** Defensible
  form: "consistent with, but not distinguished from, a real cosmic dipole."
- The **amplitude agreement (0.0115 vs 0.0117)** is **not informative** and, read correctly, is mildly
  *against* the clean kinematic interpretation (see §4).
- Every recorded *number* reproduced **exactly** (§1) — the arithmetic is sound; the problem is
  interpretation and language, not computation.

**Recommended reclassification:** from *"PRELIM positive — shared-systematic rejected"* to
**"PRELIM — cross-wavelength CONSISTENT but UNDERPOWERED; the cross-check neither rejects the
systematic hypothesis nor confirms a cosmic dipole; the apexes are consistent at the (weak) level the
radio arm can test."** This is a real, publishable, honest result — it is just not the result the
headline claims.

---

## 0. Unblinding order — verified CORRECT

- `state/s13_leakage.json` (the leakage vector L = 2.308e-3 toward (284.5,−14.9)) was committed at
  `bb3ad6c` (Session 13), **before** `scripts/joint_unblind.py` and its output at `9287885`. The
  leakage used for the A9 apex correction was frozen blind to the dipoles. ✔
- The leakage direction was derived from **IR-internal** ℓ≥2 selection templates (S13), with **no
  knowledge of radio** (radio acquired R1, after S13). So the fact that subtracting L nudges the IR
  apex *toward* radio **cannot be circular w.r.t. radio.** ✔ I credit this; it is the single strongest
  structural point in the pipeline's favor.
- A8-REJECT (`301af494`) and A9 (`b6330667`) are STEP-0 freezes before any dipole. `joint_unblind.py`
  reads the frozen `s13_leakage.json` at the top of `main()` and applies subtraction. ✔
- I also read `review/adversarial_review_A8.md`: A8's "L<σ_D → FIT" logic was correctly rejected; the
  leakage is kept as a *diagnostic/systematic*, not a clearance. That rejection is upheld here. Note
  the A8 review's own flagged error (the "L<σ_D loosens as N grows" sub-argument is backwards) was
  correctly quarantined and does not propagate.

**HARD BLINDING is moot (dipoles are computed), but the ordering that mattered — leakage frozen before
unblinding — held.**

---

## 1. Independent re-derivation — ALL NUMBERS MATCH EXACTLY

Re-deriving from the recorded `(amp, l, b)` point estimates with an *independent* coordinate
implementation (not importing the pipeline; `review/rederive_joint.py`):

| Quantity | Recorded | Re-derived |
|---|---|---|
| radio apex (l,b) | (227.73, 32.81) | (227.73, 32.81) ✔ |
| IR raw apex | (243.26, 26.68) | (243.26, 26.68) ✔ |
| IR leakage-corrected apex | (237.01, 31.21) | (237.01, 31.21) ✔ |
| IR apex shift | 7.105° | 7.105° ✔ |
| sep(raw IR, radio) | 14.796° | 14.796° ✔ |
| **sep(corrected IR, radio)** | **8.026°** | **8.026°** ✔ |
| IR excess \|v−d_kin\| | 0.01150 | 0.01150 ✔ |
| radio excess \|v−d_kin\| | 0.01173 | 0.01173 ✔ |
| combined apex error | 22.358° | 22.358° ✔ |

**No discrepancy.** The implementation faithfully computes what it claims. The dispute is entirely about
*what those numbers mean*. (A full STATE AUDIT — SHA256s, git-diff of frozen constants, 29/29 tests,
"estimator byte-identical" — is a separate required step per §3.10 and is out of scope here.)

---

## 2. The cross-check is UNDERPOWERED (the central attack)

### 2.1 The radio apex error exceeds the agreement tolerance

- Agreement tolerance: Δθ = **15°** (frozen).
- Radio apex error: **20.5°** — *larger* than the tolerance.
- Combined apex error: **22.4°** — also larger than the tolerance.

The verdict logic in `joint_unblind.py` (lines 120–128) only returns **DISAGREE** when
`sep − comb_err > 15`, i.e. **sep > 37.4°**. So:

| sep range | verdict |
|---|---|
| ≤ 15° | AGREE (the "real cosmic dipole" verdict) |
| 15°–37.4° | UNCLASSIFIED |
| > 37.4° | DISAGREE (systematic-dominated) |

**The cross-check could only have *falsified* the cosmic-dipole hypothesis if the two apexes were more
than 37° apart.** The radio arm is too noisy to reject anything short of near-orthogonality. The
finding's own self-caveat ("a disagreeing radio apex up to ~20° would also have been consistent") is
correct and, if anything, understated.

### 2.2 How much sky "agrees"? (the mandate's explicit question)

Fraction of the sphere within angular radius θ of a fixed point = (1−cos θ)/2:

| Bar | sky fraction (pure random direction) |
|---|---|
| sep ≤ 15° (AGREE) | **1.7 %** |
| sep ≤ 22.4° (combined error) | 3.8 % |
| sep ≤ 37.4° ("not flagged as disagreement") | **10.3 %** |

So **~1 in 10 randomly-pointed IR systematics would escape the DISAGREE flag entirely**, and the
positive-AGREE zone admits 1.7 % of random directions.

### 2.3 The shared kinematic dipole DOUBLES the chance of spurious agreement

Critical methodological point: **the cross-check compares FULL-dipole apexes, not EXCESS apexes.** Both
full dipoles contain the *same* kinematic component D_kin·(CMB direction) by construction (both arms
multiply the identical `CMB_APEX_VEC`). The kinematic fraction of each vector is **0.38 (IR)** and
**0.29 (radio)** — a large shared, CMB-ward pull that mechanically draws both apexes together
*regardless of whether the excess is real or systematic.*

Monte-Carlo (`review/rederive_joint.py`, 2×10⁶ draws), null = IR excess points in a uniform-random
direction:

| Bar | FULL apex (shared kinematic incl.) | PURE random direction |
|---|---|---|
| P(sep ≤ 15°) | **3.6 %** | 1.7 % |
| P(sep ≤ 22.4°) | 7.9 % | 3.8 % |
| P(sep ≤ 37.4°) | 20.6 % | 10.3 % |

**The shared kinematic component doubles the false-positive rate of "agreement" (1.7 % → 3.6 %).** Part
of the headline agreement is manufactured by a quantity that is identical-by-construction and proves
nothing about the excess.

### 2.4 The EXCESS directions (the actual science) agree far less impressively

Stripping the shared kinematic component and comparing the **excess** apexes — the physically
meaningful "extra velocity" directions (`review/rederive_joint2.py`):

| Comparison | separation |
|---|---|
| FULL apex, leakage-corrected (the headline) | **8.0°** |
| EXCESS apex, leakage-corrected | 9.3° |
| **EXCESS apex, RAW (no leakage correction)** | **19.7°** |

**Without the leakage correction, the two excess directions are 19.7° apart — outside the 15°
tolerance.** The headline 8.0° benefits from (a) the shared kinematic pull and (b) a ~10° leakage
correction. On the full apex the correction is not load-bearing (raw 14.8° already passes); but **on the
excess apex — arguably the correct comparison — the verdict flips entirely on the leakage correction.**

### 2.5 Effective discriminating power (likelihood ratio)

`review/power_lr.py`, modeling H_real (both arms scatter about a common true apex with their recorded
errors) vs H_sys (uniform-random IR excess + shared kinematic):

- **P(sep ≤ 15° | real common dipole) = 0.22.** Even a genuine shared dipole produces sep ≤ 15° only
  22 % of the time — because the radio apex error (20.5°) is so large that the test is *inconclusive
  by construction most of the time.*
- **P(sep ≤ 15° | uniform-random systematic) = 0.036.**
- **Likelihood ratio ≈ 6** in favor of "real dipole" — i.e. "substantial" on the Jeffreys scale, **but
  this is an OPTIMISTIC UPPER BOUND** because the uniform-random null is too generous: real IR
  selection systematics do not point in random directions — they point along the ecliptic/galactic/
  leakage axes (the entire S10–S13 story; CatWISE is UNCLASSIFIED-by-unfitness *because* its apex is
  systematics-contaminated). Against a realistic axis-aligned systematic the LR is unconstrained by the
  available artifacts and could be anywhere from ~6 down to ~1 (no discrimination), depending on the
  unknowable angle between the radio apex and the true IR systematic axis.

**Effective power statement:** the cross-check supplies **at most ~6:1 ("substantial") and at least
~1:1 (negligible)** evidence for a real dipole. The point estimate (sep = 8°) is real and lands in the
favorable tail, but the test is structurally too weak — driven by the radio arm's 20.5° apex error — to
license "shared-systematic REJECTED."

---

## 3. The A9 leakage correction — defensible direction, under-propagated error

- **Sign/direction:** subtraction `vec − L` is the correct convention (L is additive contamination
  *into* the measured dipole). The direction was frozen blind to radio (§0). I confirm the sign is not
  reverse-engineered: with the sign flipped (`vec + L`), the IR apex moves to (248.3, 22.6),
  sep → radio = **20.8°** (UNCLASSIFIED). So the *sign* matters for the verdict, but the convention is
  principled and was fixed before unblinding. ✔
- **Robustness:** raw 14.8° → corrected 8.0° (full apex). The full-apex verdict does **not** depend on
  the correction (raw already < 15°). The **excess**-apex verdict **does** (raw 19.7° → 9.3°; §2.4).
- **Error under-propagation (spec-vs-code discrepancy):** A9 step 2 specifies propagating *both* |L|
  magnitude uncertainty *and* **L direction uncertainty** into the IR apex error. The code
  (`joint_unblind.py:103`) propagates only the magnitude: `err_L = deg(0.09·L/amp) = 0.70°`. The
  **direction uncertainty of L is omitted.** My estimate (`rederive_joint.py`): a ±20° direction wander
  of L adds ~1.6° to the IR apex error — *not in the budget.* **Materiality: low** (radio's 20.5°
  dominates the combined error), but it is a genuine declared-but-not-fully-invoked discrepancy that a
  state audit should record, and it means the IR apex error (8.8°) is mildly understated.
- **Circularity caveat (deeper):** the leakage L is the ℓ≥2 tail of the *same irreducible systematic
  family* the arc could never remove (A8 was REJECTED for single-survey clearance). The correction
  removes a *model* of that systematic; A8-reject established the model is **incomplete** (external
  templates capture only part of the ℓ≥2 structure; Eddington-bias residual remains). So the corrected
  IR apex carries more direction uncertainty than the 8.8° budget reflects, and the excess-apex
  agreement (§2.4), which leans entirely on this correction, is correspondingly softer.

---

## 4. The amplitude agreement is NOT meaningful evidence

The finding highlights "AMPLITUDES ALSO CONSISTENT: IR excess 0.0115 vs radio excess 0.0117" as
supportive. Three independent reasons this carries ~no weight, and one reason it cuts the *other* way:

**(a) Radio's amplitude error is ±44 %.** Radio excess = 0.01173 at σ = 2.26 ⇒ σ_excess ≈ 0.00519
(44 % of the value). The 1σ band is **[0.0065, 0.0169] = [1.48, 3.82] × D_kin,radio** — essentially
unconstrained. |Δexcess| = 0.00023 ± 0.00585 = **0.04σ.** Almost *any* IR excess would "agree." The
"2 % point-estimate match" is luck, not a constraint.

**(b) Radio's amplitude was never injection-recovery-validated.** `state/sR2_results.json` shows the
radio injrec passed only the **vector/apex** gates; `worst_mag_bias_at_Dkin = 0.077` (7.7 %) with
`snr_at_Dkin = 0.75`, explicitly "magnitude gate S/N-floor-limited… signal-safe **for the apex**." So
the radio *amplitude* carries an unvalidated ~7.7 % bias on top of the 44 % statistical error. Using
radio for an *amplitude* agreement claim goes **beyond what the radio arm validated** (apex only).

**(c) Absolute excess is the wrong cross-survey metric (apples-to-oranges).** Under the kinematic /
CP-tension interpretation the excess is an extra velocity β_excess, and
D_excess = [2 + x(1+α)]·β_excess ∝ D_kin. The boost factors differ:
[2+x(1+α)]_IR / [2+x(1+α)]_radio = D_kin,IR / D_kin,radio = **1.46**. So a *real shared cosmic dipole*
**predicts excess_IR / excess_radio = 1.46, NOT 1.0.**

**(d) … and the data show ~1.0, a 33 % discrepancy from the kinematic prediction.** Observed
excess_IR/excess_radio = 0.98. The dimensionless tension ratios *disagree*:

| arm | D / D_kin | excess / D_kin | inferred β_excess |
|---|---|---|---|
| IR | 2.61 | 1.78 | 1.78 β_CMB |
| radio | 3.45 | 2.65 | 2.65 β_CMB |

**The arms infer different excess velocities (1.78 vs 2.65 β_CMB, ~49 % apart).** The "striking absolute
amplitude agreement" *masks* a central-value disagreement in the physically meaningful quantity. It is
not significant (radio's error swallows it), but it is therefore **not evidence in either direction —
and certainly not "supportive."** Worse, the frozen amplitude gate ("consistent within combined
uncertainties," `fda03001`) is **vacuous**: with radio at ±44 %, nothing in the plausible range could
have failed it.

---

## 5. Language policing — required corrections

The frozen verdict table reserves **CP-TENSION [RESULT] for ≥5σ both-arms-significant**. IR is **4.26σ**
(below the bar); radio is **2.26σ** (far below). CP-TENSION is **unreachable**, and the finding
correctly ceilings at PRELIM. But the prose overstates inside that ceiling. Mandatory edits before any
external artifact:

| Current language | Problem | Required replacement |
|---|---|---|
| "shared-systematic explanation is **REJECTED**" | The test cannot reject (power: DISAGREE only if sep>37°) | "the shared-systematic explanation is **not rejected by, and is weakly consistent with,** the cross-check" |
| "consistent with a **REAL cosmic dipole (a genuine CP-tension signal)**" | "genuine CP-tension" is reserved for 5σ; overclaim | "**consistent with, but not distinguished from,** a real cosmic dipole, at PRELIM" |
| "AMPLITUDES ALSO CONSISTENT … striking" | Vacuous gate; wrong metric; mildly anti-kinematic | "amplitudes are **not in tension, but the comparison is uninformative** (radio ±44 %, amplitude not injrec-validated, and the kinematic prediction is a 1.46× ratio, not 1×)" |
| "resolves the S10–S13 degeneracy deadlock **empirically**" | Resolves nothing decisively; underpowered consistency | "**weakly informs** the degeneracy question; does not resolve it" |
| "8° … **well within** the combined error" | True but the combined error (22.4°) is *larger than the tolerance* — a sign of weakness, not strength | state the radio apex error (20.5°) **exceeds** the 15° tolerance and frame the consistency as low-power |

**Caveats any publication MUST carry (non-negotiable):**

1. The radio arm is weak (σ = 2.26; apex error 20.5° ≥ the 15° tolerance; amplitude not
   injection-recovery-validated, ~7.7 % residual bias). The cross-check is a **low-power consistency
   test**, not a rejection of the systematic hypothesis.
2. The compared apexes are **full-dipole apexes**, which share the kinematic component by construction;
   the shared component roughly **doubles** the chance of spurious agreement, and the **excess**-direction
   separation is 9.3° (corrected) / **19.7° (raw)**.
3. The excess-apex agreement **depends on the A9 leakage correction**, which models an **incompletely
   removable** systematic (A8 REJECTED); the IR apex error is mildly understated (L-direction
   uncertainty omitted, §3).
4. CatWISE remains **UNCLASSIFIED-by-unfitness** (single-survey) and **4.26σ < 5σ**; the IR arm carries
   the coherent ℓ≥2→ℓ=1 leakage (0.36 D_kin) + ~6 % direct-ℓ=1 extinction.
5. The cross-**wavelength** argument rejects a *frame-specific selection* systematic, **not** a
   **shared large-scale-structure / clustering** contamination, which is frame-independent and would
   correlate the two dipoles without being the kinematic cosmic dipole. (Mitigated by high-z selection
   + clustering-aware nulls, but the cross-wavelength logic itself does not address it — state this.)
6. The headline significance is **not** a global MC p-value of the *joint* excess; it is a per-arm σ
   plus an apex-coincidence. Do not quote a combined sigma.

---

## 6. What survives (fair credit)

This is an adversarial review, but honest framing cuts both ways. The following are genuine and should
**not** be thrown out:

- All recorded numbers reproduce exactly; arithmetic and ordering are clean; blinding/freeze discipline
  held end-to-end (16 sessions, retraction-free).
- The raw IR apex (pre-correction) is **14.8°** from radio — already inside tolerance *before* any
  leakage correction touched it. That is not nothing.
- The leakage correction was frozen **blind to radio** and *improved* agreement — it could not have been
  tuned to the answer.
- Radio passed its **independent-frame galactic fitness** cleanly (z_gal_P2 = 0.37).
- Both arms point into the same general (Secrest/literature) quadrant and both show an excess.
- Under the (over-generous) uniform-random null, the agreement is ~6:1 evidence — weak-but-real positive
  support, fully consistent with the **PRELIM** ceiling.

The result **leans positive**. The correct scientific statement is "**weak, PRELIM-level,
cross-wavelength consistency — supportive of the excess camp, not constraining**," not "shared-systematic
rejected / genuine CP-tension."

---

## 7. FINAL VERDICT

**The PRELIM cross-wavelength-consistent result is DEFENSIBLE *only after the language is downgraded.*
As currently worded (`a5dcab16`), it is NOT defensible and must be reclassified.**

- **Keep:** PRELIM ceiling; "cross-wavelength consistent"; "supportive of the excess camp at a
  disciplined PRELIM level"; all numbers; the honest self-caveats already present.
- **Downgrade:** "shared-systematic **REJECTED**" → "not rejected, weakly consistent (underpowered)";
  drop "genuine CP-tension signal"; drop the amplitude agreement as supporting evidence (it is
  uninformative and mildly anti-kinematic); reframe "8° well within combined error" to foreground that
  the radio apex error *exceeds* the tolerance.
- **Recommended headline classification:** **"PRELIM — cross-wavelength CONSISTENT but cross-check
  UNDERPOWERED; the systematic hypothesis is neither rejected nor confirmed; the apex consistency mildly
  favors a real dipole (LR ≲ 6, optimistic) but the radio arm is too weak to constrain."**
- **Before external publication (still required):** (1) state audit per §3.10 (SHA256s, git-diff of
  frozen constants, 29/29 tests, memory-ID cross-check, "byte-identical estimator" verification — not
  done here); (2) ideally a second radio product (RACS-low south) to tighten the radio apex below the
  15° tolerance — *that* is what would convert this from "underpowered consistency" to "powered
  cross-check."

**The science is real and honestly bounded; the headline prose is the liability. Fix the words, keep the
PRELIM, and the project's discipline record stays intact.**

---

*Reviewer scripts (throwaway, `review/` only): `rederive_joint.py`, `rederive_joint2.py`,
`power_lr.py`. No Brain writes, no pipeline edits. All claims above are reproduced from on-disk
artifacts and the recorded memories (`a5dcab16`, `301af494`, `b6330667`, `afc0a426`, `fda03001`,
`a0c26117`, `8f3a0500`).*
