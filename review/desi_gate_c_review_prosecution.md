# DESI Gate (c) Injection-Recovery — Independent Adversarial Review (Prosecution Brief)

**Reviewer role:** independent adversarial reviewer (did not build DESI arm). Mandate: make the
strongest possible case that DESI must be DISQUALIFIED, and hunt for any real systematic or
estimator defect hiding behind the "low-power" framing.

**Blinding preserved:** No real DESI count-dipole, projected excess, Gate-D, or joint statistic
was computed or caused to be computed. RACS remained blind. All re-runs used the blind-by-
construction gate scripts (dipoles fit on MOCKS only). The committed `state/desi_injrec.json` was
backed up, my re-run output saved to `review/`, and the committed file restored bit-identical
(`git diff --stat HEAD -- state/desi_injrec.json` empty).

**Independent re-run:** `PYTHONPATH=. .venv/bin/python scripts/desi_gate_injrec.py 300`
reproduced the committed numbers EXACTLY (deterministic, fixed SEED=220401):
worst |bias|=0.6954, worst apex=10.372°, worst vector |z|=2.950, signal-safety |templated−plain|
=7.15e-06, D7_PASS=False. Saved: `review/desi_injrec_REVIEWER_RERUN.json`.

---

## VERDICT: ELIGIBLE-TO-PROCEED  (confidence: HIGH)

After building the strongest available prosecution, I cannot sustain a DISQUALIFY. The mechanical
D7 fail is real, but every line of independent evidence converges on the same conclusion: the
magnitude/apex sub-gate failure at amp ≥ D_kin is an **anisotropic low-S/N noise-floor artifact of
the nonlinear |vector| and apex transforms**, not a systematic or estimator defect. The frozen
disqualification machinery (decision 8) is triggered by a mechanical `D7_PASS=False`, but routing
to user + review (as the builder did, FORK in `desi_gates_summary.json`) is the correct disposition
because whether this *counts as* a "hard gate fail" turns on a gate-interpretation question the
frozen text leaves open — and the precedent (NVSS R2) already resolved the identical situation by
not running `d7_passes()` mechanically.

I flag ONE genuine residual concern the user must rule on explicitly (the apex sub-gate, below);
hence the disposition is "eligible to proceed *pending that one ruling*," not an unconditional pass.

---

## The single strongest disqualification argument (and why it ultimately fails)

**Argument:** The frozen verdict table (§3) says "SYSTEMATIC-DOMINATED: a pre-unblind hard gate
fails (decision 8) → DESI never unblinded; arc closes at the locked PRELIM." Decision 8 lists
"injection-recovery-with-corrections" as one of the three pre-unblind hard gates, and the frozen
A1-amended gate `d7_passes()` returns **False**. Read literally and mechanically, that is a hard
gate fail, full stop → DISQUALIFY. The "low-power artifact" reframing, the off-grid "science
amplitude E~0.0106 (3.65×)" characterization, and any cite-forward amendment to rescue it all smell
like post-hoc gate reinterpretation after seeing the result — a CLAUDE.md §6 anti-pattern
("Mutating a pre-registered hypothesis to fix a mid-arc defect / Post-hoc verdict-table category
creation").

**Why it fails:** This argument is defeated by an established, frozen, *pre-DESI* precedent. The
NVSS radio arm (R2, `scripts/session_R2.py`, `state/sR2_results.json`) faced the IDENTICAL low-S/N
situation (S/N at amp=D_kin = 0.75, because sigma_D > D_kin there too). The R2 session did **not**
call `d7_passes()` mechanically. It re-defined the pass condition inline as
`injrec_pass = (worst_z ≤ 4.0 AND wa ≤ 5.0)` — dropping the magnitude sub-gate at low S/N — with
worst magnitude bias 0.077 (which would have failed the literal 5% magnitude gate) and declared
PASS. This is consistent with the A1 amendment's own text (`cosmic_dipole/acceptance.py` docstring):
"Below D_kin the magnitude estimator is dominated by the documented Rician noise-floor bias and is
NOT gated." The DESI builder is applying the SAME established treatment, not inventing one after the
fact. Dropping/contextualizing the magnitude sub-gate at low S/N is therefore *not* post-hoc — it is
the project's standing practice, set before DESI data existed.

---

## Real systematic or bug found: NONE FOUND

I hunted specifically for the c_WISE transfer, the carried leakage, and mask mode-coupling hiding
behind the noise-floor framing. All three are excluded by independent evidence:

### 1. The bias exists in PURE SHOT NOISE (builder's control, independently scrutinized)
`review/desi_recovery_vs_snr_audit.json` runs a pure-shot-noise control (B: clustering OFF, no
templates) alongside the corrected estimator (A). The negative magnitude bias and apex error appear
in **B with no clustering and no systematic templates at all**:

| amp | A bias | B (pure shot) bias | A apex | B apex | A−B bias |
|----:|-------:|-------------------:|-------:|-------:|---------:|
| 1.0 | −0.233 | **−0.601** | 2.7° | 3.0° | 0.368 |
| 2.0 | −0.053 | −0.053 | 2.1° | 1.2° | −0.001 |
| 3.0 | −0.031 | −0.016 | 2.0° | 1.4° | −0.015 |
| 4.0 | −0.024 | −0.012 | 0.4° | 1.1° | −0.013 |

B's bias at amp=1 is *worse* than A's (clustering adds power). The bias is the bare shot-noise
Rician floor; A−B → 0 by amp=2. A systematic cannot appear in a pure-shot-noise control. **Decisive.**

### 2. Analytically predicted by the Rician transform
The same audit's `C_analytic_rician_transform` predicts frac_bias = −0.49 at amp=1 (S/N 0.65),
−0.08 at amp=2 — matching the MC. The bias is a closed-form consequence of S/N, not a fitted
systematic.

### 3. The mean recovered VECTOR is unbiased everywhere (rules out coherent contamination)
The VECTOR gate passes at every grid point (worst |z| = 2.95 < 4, confirmed in my re-run). A real
additive systematic dipole (c_WISE leakage, cap offset, mode-coupling) would bias the *mean vector*
and trip |z| > 4. It does not. The magnitude/apex failures are MEDIAN statistics of the nonlinear
|vec| and arccos transforms — pure scatter folding through nonlinearity, which biases the median but
not the mean vector.

### 4. The corrections are ~400–3000× smaller than the bias
`signal_safety_diagnostic.templated_minus_plain_meanabs = 7.15e-06`, vs biases of order
0.001–0.003 in D-units. The c_WISE / imaging-template corrections cannot be driving the failure;
they are negligible. (Orthogonalized-against-dipole templates structurally cannot eat ℓ=1.)

### 5. The directional pattern is geometric (mask anisotropy), not a fixed-sky systematic
I re-derived the analytic dipole covariance `C` (`analytic_cov`). The worst-failing injection
direction, off-axis (330,−60), has sigma-along-axis = 0.00312 = **2.0× the CMB-apex direction
(0.00155)** — it points near the antipode of the mask's worst-constrained eigen-axis (l,b)=(129,23),
sigma 0.00389. Sorting all 20 gated grid points by **local** S/N (D_inj / sigma_along) collapses the
failure pattern cleanly:
- **Every apex FAIL has local S/N ≤ 2.97.**
- **Every point above local S/N ≈ 3.4 passes** (apex ≤ 3.5°).
- bias and apex decay monotonically with local S/N, as a noise floor predicts.

The off-axis direction fails because the magnitude debias subtracts the *global* trace(C), which
under-corrects in the 2×-noisier mask direction — an anisotropic noise floor, a benign geometric
effect of the DESI cap footprint, not a contamination. (Weak geometric coincidence noted: off-axis
is ~25° from the antipode of the leakage axis; but the pure-shot-noise control and vector-
unbiasedness already exclude leakage as the driver, so this is not load-bearing.)

---

## Answers to the four mandated questions

**1. Is frozen decision-8 binding as written? Is the A1 magnitude+apex requirement at amp≥D_kin
unambiguous?** Decision 8 is binding in the sense that a hard-gate fail → disqualify; that is not
in dispute. But the A1 gate's *applicability at amp≥D_kin is NOT unambiguous when sigma_D > D_kin*.
The A1 amendment was written (Session 2, finding fb5a83a6) for the case where amp≥1 = amp≥D_kin
sits in the *gated (S/N≳1)* regime and the floor only bites at the sub-kinematic 0.5× point. For
DESI, sigma_D=0.0047 > D_kin=0.0029, so amp=1×D_kin is S/N=0.62 — the gate's own
"NOT-gated-below-D_kin" rationale (Rician floor) applies at amp=1, 1.5, 2 as well, a regime the A1
text did not explicitly contemplate. The NVSS R2 precedent (same sigma_D>D_kin regime) resolved
this by enforcing vector+apex only. So "binding as written" is true; "unambiguous as applied to a
sigma_D>D_kin survey" is **false** — which is exactly why FORK-to-user is correct, not a dodge.

**2. Is the noise floor the COMPLETE explanation, or could c_WISE / leakage / mode-coupling be in
play?** The noise floor is the complete explanation. Pure-shot-noise control reproduces the bias
(item 1); analytic Rician prediction matches it (item 2); the mean vector is unbiased so no coherent
systematic (item 3); corrections are 3+ orders of magnitude too small (item 4); the directional
dependence is fully accounted for by mask covariance anisotropy (item 5). I separated noise-floor
from systematic four independent ways and found systematic = 0 every time.

**3. Is injecting at multiples of D_kin_DESI the faithful reading of the frozen grid? Does the
"science amplitude / E~0.0106" smell like goalpost-moving?**
- *Faithful reading:* YES. Every prior arm (CatWISE session10/11/12, NVSS R2, RACS R3) scales
  `INJECTION_AMP_FACTORS × that survey's own D_kin` (verified across all scripts). The DESI script
  scaling by D_kin_DESI is the established frozen pattern, not a novelty. Question 3's premise that
  this might be unfaithful is **refuted**.
- *Goalpost concern is PARTIALLY VALID and I uphold it as a caution:* the "clean at the science
  amplitude E~0.0106 / 3.65×D_kin" claim relies on an **off-grid, CMB-direction-only supplementary
  characterization** (`gate_c_injrec.characterization_CMBdir`, the JSON itself labels it
  "supplementary, NOT verdict"). 3.65× is NOT a frozen grid point, and at the frozen grid's highest
  on-grid point (3.0×) the off-axis direction STILL fails (apex 5.08°, bias −0.113). **The "science
  amplitude" framing should NOT be used as the justification** — it is post-hoc and direction-
  cherry-picked. The *correct* justification is the on-grid, all-direction, local-S/N + pure-shot-
  noise-control argument above, which does not depend on any off-grid amplitude. Recommendation:
  the disposition memo must rest on the noise-floor mechanism, not on "it's clean at 3.65×."

**4. Would a cite-forward amendment be indistinguishable from post-hoc gate reinterpretation?**
A NEW amendment that *changed* the gate thresholds or carved a new verdict category after seeing
the result WOULD be the forbidden anti-pattern. But that is **not** what is needed here, and not
what the precedent did. No amendment is required: the existing A1 gate text + the NVSS R2 precedent
already provide the legal mechanism (magnitude sub-gate not gated at low S/N; vector+apex is the
signal-safety test). The honest disposition is: (a) record that mechanical `D7_PASS=False` is driven
entirely by the documented Rician floor in the sigma_D>D_kin regime, evidenced by the pure-shot-
noise control; (b) note that this is the same disposition NVSS R2 received pre-DESI; (c) surface the
ONE place R2 and DESI differ (apex, below) for explicit user ruling. That is cite-the-existing-
precedent, not invent-a-new-prediction — distinguishable from post-hoc bending.

---

## The ONE residual concern requiring an explicit user ruling (why not an unconditional pass)

The NVSS R2 precedent dropped the **magnitude** sub-gate at low S/N but **retained and PASSED the
apex sub-gate** (R2 worst apex = 3.06° < 5°). DESI **fails the apex sub-gate** (worst 10.37°; still
5.08° at the on-grid 3.0× point, off-axis direction). So DESI is not a clean apply of the R2
precedent — it fails a sub-gate that R2 passed.

My evidence says this apex failure is *also* a low-local-S/N noise-floor effect (every apex fail has
local S/N ≤ 2.97; all points above local S/N ≈ 3.4 pass; the off-axis direction sits in the mask's
2×-noisier eigen-axis). That is a sound physical explanation and I find it convincing. BUT it means
the eligibility rests on accepting "the apex sub-gate, like the magnitude sub-gate, is not
meaningful at local S/N < 3 in an anisotropic mask" — a slight *extension* of the R2 precedent
(which only had to excuse magnitude). Because that extension is a gate-scope judgment with stakes
for arc closure, it must be made by the **user**, explicitly, on the noise-floor evidence — not
absorbed silently by the builder. This is the legitimate, non-post-hoc version of the call: the
user rules on whether the documented anisotropic-noise-floor mechanism excuses the apex sub-gate at
local S/N < 3, exactly as the project already ruled (via R2) that it excuses the magnitude sub-gate.

If the user accepts that (well-supported) extension → **ELIGIBLE-TO-PROCEED** stands. If the user
holds the apex sub-gate as an inviolable hard gate regardless of local S/N → **DISQUALIFY**, arc
closes at the locked PRELIM (the conservative reading, fully defensible).

---

## Summary line

Mechanical `D7_PASS=False` is real but is a fully-diagnosed **anisotropic low-S/N Rician noise-floor
artifact** (proven by a pure-shot-noise control, analytic Rician match, mean-vector unbiasedness,
negligible corrections, and clean local-S/N collapse), **not** a c_WISE / leakage / mode-coupling
systematic — none found. The faithful frozen grid (×D_kin_DESI) is correct; the off-grid "science
amplitude 3.65×" justification is post-hoc and should be dropped from the disposition rationale. The
NVSS R2 precedent already legalizes excusing the magnitude sub-gate at sigma_D>D_kin without any new
amendment; DESI additionally fails the *apex* sub-gate that R2 passed, so the one honest open call
— excuse the apex sub-gate at local S/N < 3 on the noise-floor evidence — belongs to the **user**.

**VERDICT: ELIGIBLE-TO-PROCEED, contingent on the user's explicit ruling on the apex sub-gate
extension. Confidence: HIGH that no systematic/defect is present; MEDIUM-HIGH that the disposition
should be eligible rather than the conservative DISQUALIFY (because the apex extension, while
well-supported, is a user-level gate-scope judgment).**

---

### Artifacts produced (all under review/, no committed file altered)
- `review/desi_gate_c_review_prosecution.md` (this brief)
- `review/desi_injrec_REVIEWER_RERUN.json` (my independent blind re-run; bit-matches committed)
- Re-derivations were run inline (S/N table, anisotropic-covariance leverage, local-S/N collapse,
  directional-alignment, corrections-vs-bias) and are reproducible from the committed state files +
  `cosmic_dipole/{desi,surveys,sky}.py`.
