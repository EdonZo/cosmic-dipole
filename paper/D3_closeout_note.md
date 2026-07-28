# D3 close-out — capture for the eventual write-up (NOT a paper draft)

Status: the DESI-QSO arc (A11 → D2 → A12 → D3 → signal-safety → protected recompute → dual review)
is **CLOSED**. Its terminal disposition is **UNCLASSIFIED**, recorded with the descriptive label
**"NOT-CONFIRMED (uncertified)"** *inside* the UNCLASSIFIED finding. The matter-dipole result of the
project stands where it stood before the arc began: the **locked two-arm IR+NVSS PRELIM**
(`f3ad0dc8`). No verdict was re-fired; the frozen β table did not re-classify post-unblinding.

Ruling: Edo's D3 close-out sign-off (cc-assistant `954a5289`), answering the eight questions routed
by the dual review (`c6255992`). Sources for everything below: `review/d3_disposition_A.md`,
`review/d3_disposition_B.md`, findings `76062485` (D3 terminal) → `c2228a52` (signal-safety) →
`3532c28e` (protected recompute); frozen A11 `0d7db6a7`, A12 `bf1c0c10`, D2 `a95dfc80`.

This file holds the paper-facing content so the eventual PUBLISH session can lift it without
re-deriving — the same role `A10_closeout_note.md` plays for the RACS arc.

---

## 1. The headline framing: a FAILED CONFIRMATION, not a neutral weights controversy

Reviewer A's mandate was to steelman the refutation; it conceded UNCLASSIFIED but required that the
record state the **asymmetry** explicitly. The write-up must not present D3 as "the weights question
is unsettled, so we learned nothing." The outcome was structurally **refute-or-uninformative and
never support**:

- DESI's dipole sits **73.7°–79.2° from `e_lock`** in *every* self-consistent weighting — un-protected
  headline (79.2°), protected primary (75.9°), linear-protected (76.9°), no-imaging-weight (77.2°),
  all apex-agreeing to < 3°.
- The `e_lock`-**parallel** component is consistent with zero in every treatment; under the
  *certified* protected tool it is a **−4.0σ deficit** (−3.1σ at `f_temp = 1.69`). Best case
  **+0.0029 ± 0.0019** against a predicted **+0.0106**.
- The apparent "raw DESI confirms the excess" datum (16° from `e_lock`) is a verified
  **double-correction artifact** — unweighted data paired with weighted randoms. Rebuilt
  consistently it is 0.1317 at 76°.

So no reading of any treatment rescues the excess. What failed was **certification of the
refutation**, not the confirmation attempt — the confirmation attempt simply failed.

## 2. Why the refutation is nonetheless uncertified (each route breaks exactly once)

| route | breaks on |
|---|---|
| Un-protected headline (`D = 0.00368` @ (289°, −30°); joint 2.68σ; Gate-D χ²₃ = 47.9, p = 2×10⁻¹⁰) | the weight is **not signal-safe** — 9–31% ℓ=1 absorption vs the ≤5% bar |
| Dipole-protected recompute (`D = 0.02164` @ (292.0°, −18.4°) = 7.4× D_kin; joint 4.47σ; Gate-D p = 3.0×10⁻¹⁰) | `C_DESI` **self-refutes** at excess/σ_D = 4.67 — the error model rejects itself; adding only 0.0050–0.0084 of isotropic systematic un-fires the gate, against a demonstrated 0.018–0.022 imaging ℓ=1 |
| No-imaging-weight (ℓ≥2 deprojection only) | the un-cleaned map **fails the project's own three-frame fitness gate** (galactic P2 z = 14.7) → UNCLASSIFIED-by-unfitness; cannot legally fire any branch |

Honest pricing of the conceded ~0.022 free-direction systematic: nominal p ~ 3×10⁻¹⁰ degrades to a
**~8–17% directional coincidence (~2σ-equivalent)** — below the branch's ≥3σ bar. Symmetry test that
settles it: a protected 7×-D_kin dipole lying *on* `e_lock` would never have been accepted as
confirmation; equal dignity forbids a lower bar for refutation.

The branch fired **legally** at D3. What broke is an *unstated measurement-model premise* the
pre-unblind gates structurally could not test — `WEIGHT_SYS` was never in the injection-recovery
loop. With certification withdrawn the outcome fits no β bin except the mandatory escape hatch.

## 3. The 2606.00551 cross-reference (ruling item 7) — hedged wording per reviewer B

The dipole-protected reconstruction shows the DESI imaging weight removes an ℓ=1 mode of
**0.0181 at (l, b) = (292.5°, −15.9°)** — 14.5× more ℓ=1 power than any public 5-template linear fit
reproduces. Reviewer B established that this mode lies **27° from the −y axis**, i.e. from the
published **3.45σ y-component residual of arXiv:2606.00551 on the same DR1 QSO catalog**. That paper
also reports a CMB-consistent *weighted* kinematic dipole — consistent with our un-protected
headline, and wildly inconsistent with the protected 6–7× D_kin amplitude, which reinforces the
systematic-dominated reading.

**Mandated hedge — the identification is probable, not established.** Permitted framing:

> The mode removed by the DR1 QSO imaging weight is plausibly the same low-ℓ residual reported at
> 3.45σ in the y-component by [2606.00551] on this catalog, from which it lies 27°. Low-ℓ
> over-correction by flexible quasar imaging weights is a documented regime for DESI
> ([2512.17865], [2604.05213], [2411.12024], [2405.16593], [2411.12020]). We cannot audit the
> removed mode with the public five-template subset; whether it is systematic or true signal
> **cannot be determined from this catalog alone**.

Do **not** write "undocumented", "no public template fit reproduces it" as an indictment, or any
phrasing that asserts the identification.

## 4. Claim wording that is binding on the write-up (reviewer B re-scoping)

1. The absorption result is a claim about **our linear reconstruction** of the imaging-weight
   procedure — verified bit-exact at the recorded seed and reproduced at an independent seed
   (9–31%, direction-dependent, 6× bar violation). Never write "DESI standard weights" simpliciter.
2. Never attribute the DR1 QSO imaging weight to **SYSNet**. `WEIGHT_SYS == WEIGHT_RF` bit-exactly in
   both caps: it is the **regressis random forest**, fit per photometric region. Every SYSNet label
   in the earlier record is a misattribution and is corrected cite-forward.
3. Never call the linear proxy a **lower bound** on the true absorption. The monotonicity claim is
   refuted — a more flexible binned-regression probe absorbed *less* (19.5% vs 28.6% toward
   `e_lock`, identical mocks). The real random forest's ℓ=1 absorption is **unquantified**.
4. The absorption **cannot manufacture** the refutation, only de-certify it: 31% absorption of a true
   `e_lock` dipole yields Gate-D p ≈ 0.34–0.39.

## 5. Mandatory disclosures (carried from A11 decision 12, plus this arc)

- Two of three arms (CatWISE-IR, NVSS) were pre-seen; the joint statistic, weights, verdict table and
  `e_lock` axis were frozen **before** DESI was acquired (`99d80eb`, 2026-06-10), and `e_lock`
  bit-matched its frozen pin at unblinding (absdiff 0.0).
- arXiv:2606.00551 (the DR1 QSO redshift-boost dipole, 3.45σ y-component residual) was pre-seen at
  the field level.
- DESI is a **low-power arm** (σ_D > D_kin, per A12); D3 was always a vector-consistency test, never a
  standalone-amplitude claim.
- Blinding was audited clean across A11 → D2 → A12 → D3 → signal-safety → recompute by two
  independent reviewers; all side-by-side numbers were re-derived from primary inputs with zero
  mismatches (≤1e-13).
- The protected-recompute procedure freeze (`6d802196`) was **Brain-only**, so its
  write-before-run order is not git-certifiable. It is internally evidenced (it contains a
  falsifiable faithfulness prediction that visibly *failed*) and immaterial (all protected variants
  agree to < 3° — no shopping surface). This defect is the reason committed-`.md` freezes are now
  arc policy (CLAUDE.md §6).

## 6. Deferred, pre-registered future options (NOT scheduled; no compute authorized)

Recorded so a future session inherits them rather than re-deriving:

1. **True-RF absorption test** — injection-recovery with the *actual shipped* regressis random-forest
   procedure in the loop. This is the one computation that could flip the disposition to a certified
   NOT-CONFIRMED. Heavy. **Deferred.**
2. **`WEIGHT_SN` / `WEIGHT_IMLIN` sweep** — the shipped alternative weight columns enable a real,
   non-proxy treatment-sensitivity sweep at low cost. If the test is ever resumed, this runs
   **first**, under its own committed freeze.
3. **DESI DR2** (~2027) — a second, deeper QSO sample.

Any of these requires a new pre-registration under the current gates. None of them may re-fire the
frozen β verdict table.
