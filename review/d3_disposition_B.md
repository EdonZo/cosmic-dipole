# D3 Disposition Review — REVIEWER B (adversarial mandate: attack the post-unblinding recompute and the two new claims)

Reviewer: independent adversarial reviewer B, fresh isolated context, 2026-06-11.
Repo at HEAD `af02467` (verified; working tree clean except untracked review files + `weights_decision.md`).
Brain access read-only. My code: `review/d3_dispB_rederive.py`, `review/d3_dispB_inject.py`,
`review/d3_dispB_nonlinear.py`; outputs `review/d3_dispB_*_out.json`.
Number provenance marks: **[R]** = re-derived by my own code from primary on-disk inputs; **[T]** = transcribed
from a committed artifact / Brain memory (cited).

---

## 1. VERDICT

**Disposition recommendation: UNCLASSIFIED stands.** Do **not** restore NOT-CONFIRMED; do **not** re-fire any
verdict-table branch; do **not** promote the protected numbers to a refutation or a rescue. The DESI arm's ℓ=1 is
demonstrably imaging-confounded in *both* treatments: the standard-weighted dipole is computed through a weight
class that demonstrably absorbs 9–31% of an injected ℓ=1 (my independent re-run: 10–30% at a different seed, §5),
and the protection-restored dipole (0.0175–0.0216, 6–7.4× D_kin, ~76° from e_lock in every variant **[R]**) is
dominated by the very imaging ℓ=1 that protection deliberately refuses to remove. Neither is a clean cosmological
ℓ=1. The recorded finding `3532c28e` reaches the same conclusion; my re-derivation confirms every number in it.

**Integrity of the recompute: CLEAN (with documented auditability weaknesses).** Decisive evidence:

1. The procedure freeze `6d802196` **was retrieved** (see §3 — it surfaces only under `tags=["procedure"]`;
   semantic queries fail). Its content pins, *before the result*: PRIMARY = strip-ℓ1, the two cross-checks, the
   faithfulness anchor **with a falsifiable prediction**, the certification grid/seed/bar, the verbatim-frozen
   downstream, and — critically — **"NO VERDICT RE-FIRE … whatever the protected dipole shows"**. The
   no-re-fire rule was pre-committed, not decided after seeing the protected numbers.
2. The freeze's anchor prediction **failed** ("linear-unprotected should reproduce the SYSNet refutation apex
   ~(289,−30); if it does, the linear proxy is validated" — it came out (291.3,−14.5), 16.0° off, 4.59× amplitude
   **[R]**). A freeze back-written after the result would not contain a visibly failed prediction. This is the
   strongest internal evidence the freeze predates the run.
3. The qualitative outcome is **invariant under every defensible alternative choice** (§4): all four protected/
   no-imaging variants give |D| = 0.0175–0.0216 at (292–294, −16 to −18), Gate-D refuses (p ≤ 4.5e-9), joint
   3.89–4.47σ, robustness min 3.47–3.89σ **[R]**. No researcher degree of freedom flips the conclusion.
4. My fully independent re-implementation (own geometry build, own template loader, own estimator, own GLS/e_lock,
   own Mahalanobis) reproduces **every** headline number to all printed digits, and bit-exactly reproduces the
   certification cell at its recorded seed (§2.1, §5.1).

Residual integrity caveats (none rises to SHAPED): the freeze is a Brain memory only — **not git-certifiable**
(§2.2); it contains one internal ambiguity that the as-built code resolved in the direction of the larger headline
amplitude (§4, row 6); the certification bar's restriction to the excess amplitude was sharpened post-freeze (§4,
row 8); its "WEIGHT_SYS is ABSENT from the randoms" premise is factually wrong though consequence-free (§4, row 9);
and the published claims misattribute the weight to **SYSNet** when the DR1 QSO `WEIGHT_SYS` is bit-identical to
`WEIGHT_RF` — the **regressis random forest** (§6.2, on-disk proof). The two new claims are publishable **only in
weakened form** (§5.4, §6.4): the "lower bound on the real procedure" assertion in claim (1) is contradicted by my
flexibility probe (§5.3), and claim (2)'s "no public template fit reproduces it / undocumented" framing is not
defensible against the DESI literature (§6.3).

---

## 2. MANDATORY SHARED CHECKS

### 2.1 Check 1 — independent re-derivation of the headline side-by-side numbers

Code: `review/d3_dispB_rederive.py` (own implementations: footprint/completeness build from
`state/desi_parsed.npz` randoms; hpmaps template loader from the two `QSO_mapprops_*` FITS; ℓ≥2 template
orthogonalization; templated dipole estimator; e_lock GLS from `state/finalize_obs.json` +
`review/fable5_nulls.npz` + `state/joint_unblind_results.json`; Gate-D Mahalanobis with C_DESI from
`state/logs/desi_nulls/nulls_220001_10000.csv`. The frozen GLS joint recipe is driven from my harness;
only `genchi_sf`/`fit_pot` imported from `cosmic_dipole.tail`, as permitted).

Anchors **[R]**: e_lock |E| = 0.010570300076160067 (absdiff vs frozen pin = **0.0**, bit-match), apex
(224.750, 19.165); 2-arm raw joint = 6.0263. n_pix 8930, n_sources 1,015,248, n_eff 939,146.95 — all equal the
committed values.

| Quantity | ON-DISK CLAIM [T] (`state/desi_d3_protected_recompute.json` / `desi_d3_joint_unblind.json`) | MY RE-DERIVATION [R] | Status |
|---|---|---|---|
| Un-protected |D|, apex | 0.0036818661 @ (289.052, −30.296) | 0.00368187 @ (289.052, −30.296) | REPRODUCED |
| Un-protected angle to e_lock | 79.16° | 79.161° | REPRODUCED |
| Un-protected joint lower-edge | 2.684 (gc 2.696 / pot 2.684) | 2.6843 (gc 2.6957 / pot 2.6843) | REPRODUCED |
| Un-protected Gate-D χ²₃, p | 47.912, 2.223e-10 | 47.912, 2.223e-10 | REPRODUCED |
| Un-protected robustness min | 2.4638 @ σ_S=2e-3 | 2.4638 @ σ_S=2e-3 | REPRODUCED |
| PROTECTED strip-ℓ1 |D|, apex | 0.0216361181 @ (291.967, −18.359) | 0.02163612 @ (291.967, −18.359) | REPRODUCED |
| … angle to e_lock; ×D_kin | 75.89°; 7.444 | 75.891°; 7.444 | REPRODUCED |
| … joint lower-edge | 4.4669 (gc 4.4669 / pot 4.9380) | 4.4669 / 4.9380 | REPRODUCED |
| … Gate-D χ²₃, p | 47.283, 3.026e-10 | 47.283, 3.026e-10 | REPRODUCED |
| … robustness min | 3.8861 @ x=0.9 | 3.8861 @ x=0.9 | REPRODUCED |
| linear-protected |D| @ apex; joint; p; rob-min | 0.0174656 @ (294.09, −16.54); 3.9169; 4.500e-9; 3.4861 | identical to printed digits | REPRODUCED |
| no-imaging-weight |D| @ apex; joint; p; rob-min | 0.0174877 @ (294.41, −16.57); 3.8948; 3.694e-9; 3.4689 | identical to printed digits | REPRODUCED |
| comp-weighted strip |D| @ apex | 0.0190550 @ (292.73, −17.39) | identical | REPRODUCED |
| linear-unprotected anchor | 0.0168933 @ (291.35, −14.45); 15.98° / 4.59× off headline | identical; 15.982° / 4.588× | REPRODUCED |
| raw (double-corr) | 0.0105263 @ (216.95, 4.64), 16.4° from e_lock | identical | REPRODUCED |
| ℓ=1 restored by protection | 0.0180546 @ (292.50, −15.94) | 0.01805462 @ (292.500, −15.937) | REPRODUCED |

Every row REPRODUCED; zero mismatches. The full robustness suites (8 rows × 4 variants) also reproduce
(`review/d3_dispB_rederive_out.json`).

### 2.2 Check 2 — git verification of freeze precedence

What git **CAN** certify:
- `scripts/desi_d3_protected_recompute.py`, `state/desi_d3_protected_recompute.json`,
  `scripts/render_d3_protected.py` first (and only) appear in `af02467`, authored/committed
  **2026-06-11 15:30:16 −0400 (19:30:16Z)**. No earlier blob of any of them exists in the repo (`git log
  --follow` shows a single commit).
- The predecessor chain and timestamps: `b660aac` (A12 frozen, Jun-11 01:51:33Z) → `f5d039e` (D3 unblind,
  12:18:38Z) → `f3e90e5` (signal-safety, 17:23:25Z) → `af02467` (recompute, 19:30:16Z). The freeze memory's
  declared baseline ("HEAD f3e90e5") brackets it to the window **17:23–19:30Z**.
- The JSON's embedded `"procedure_freeze": "brain 6d802196"`, the script docstring ("FROZEN in brain 6d802196
  BEFORE this result was seen"), and the commit message all reference the freeze.
- `weights_decision.md` (verbatim transcript extraction): the D3 session **ends at 17:23:59Z** with the
  recompute explicitly **not yet authorized** — the assistant deliberately declined to run it without a user
  ruling ("The one thing I deliberately did *not* do… your call": options A/B/C). The recompute therefore ran in
  a later session under a user authorization of option A. File mtimes are consistent (script 19:26Z, JSON 19:27Z,
  figure 19:28Z, commit 19:30Z).

What git **CANNOT** certify:
- **The freeze-before-run ordering inside the 17:23–19:30Z window.** A Brain memory is not a git artifact; it
  carries no independently verifiable timestamp, and — unlike A11/A12, which have committed
  `state/A11_PREREGISTRATION_FROZEN.md` / `state/A12_PREREGISTRATION_AMENDMENT.md` — **there is no committed
  freeze document for the recompute procedure**. The ordering rests on: (a) the memory's own self-description,
  (b) the script/JSON/commit references to it, and (c) the internal-evidence argument that its anchor
  prediction failed (§1 item 2, §3). I found **no positive evidence** the procedure ran before it was frozen
  (no earlier output files, no orphaned blobs, no transcript trace), and one strong piece of evidence it did not
  (the failed prediction). But strictly: UNVERIFIABLE-BY-GIT, supported by internal evidence.

### 2.3 Check 3 — blinding audit of D2 → D3 → signal-safety → recompute

- **A11 frozen before any DESI data existed**: `99d80eb` (A11, Jun-10 23:51Z) precedes `35db1e7` (D2 acquire,
  Jun-11 01:21Z). A11/A12 carry explicit "no DESI dipole computed" attestations; D2's commit and
  `cosmic_dipole/desi.py` docstring state `fit_dipole` is never called on the real map; the gate-c dual review
  (`review/desi_gate_c_review_audit.md`, commit `da203c0`) independently verified no blinding leak (real ℓ=1
  provably projected out of c_WISE, Δ<1e-9).
- **First real-DESI dipole = the sanctioned D3 unblind** (transcript msg #233, 02:18Z; committed `f5d039e`).
  The raw-vs-weighted fork, the e_lock-aligned raw dipole, and the pause-for-user are all in
  `weights_decision.md` from 02:18Z onward — i.e., everything after that timestamp is knowingly
  post-unblinding, and is consistently **labeled** so: the signal-safety run is "VALIDATE; mocks only — computes
  NOTHING new on real data" (verified: `scripts/desi_weightsys_signalsafety.py` touches real data only to build
  the footprint/templates/nbar); the recompute labels itself "post-unblinding diagnostic (blind already spent)"
  in the script, JSON, commit, and finding.
- **No verdict was re-fired post-unblinding**: D3's mechanical verdict is the only β-table classification; the
  downgrade to UNCLASSIFIED (f3e90e5) and the recompute (af02467) both explicitly decline to re-classify.
  RACS remains never-computed throughout.
- **One pre-registration gap stands** (already flagged in `76062485` caveat-8, honestly): A11 froze
  "LSS-weighted" (decision 1) but never explicitly designated weights-headline vs weights-off, and dipole
  protection was applied to estimator templates but never to the catalog weight. That gap — not a blinding
  violation — is the root of this entire arc.

**Conclusion: no blinding violation found in the sequence.**

---

## 3. THE FREEZE AUDIT (`6d802196`)

**Retrievability (auditability finding).** Direct ID recall fails; semantic recall on its own content fails
across multiple phrasings; tag recall on `["freeze","frozen","pre-registered"]` fails (returns A10/A11). It
surfaces **only** via `brain_recall_by_tags(tags=["procedure"])` (it is the sole type-`procedure`-tagged D3
memory). A freeze that three natural query families cannot surface is a fragile audit anchor; had the tag been
different, the freeze would be effectively unrecoverable. **Recommendation:** future post-unblinding procedure
freezes must be committed `.md` files (like A11/A12), not Brain-only.

**What 6d802196 pins (verified against the as-built script):**

| Pinned in freeze | As-built (`scripts/desi_d3_protected_recompute.py`) | Match |
|---|---|---|
| PRIMARY = strip-ℓ1 of the actual published weight multiplier; ratio = Σ(WEIGHT)/Σ(WEIGHT/WEIGHT_SYS) per pixel; keep monopole+ℓ≥2; counts_prot = counts_nosys×ratio_prot; A6/A7 templated estimator | identical | YES |
| Justification for primary recorded in advance (zero proxy-fidelity loss; minimal change; fewest knobs) | docstring repeats it | YES |
| CROSS-CHECK = linear-protected (`derive_weight_sys(protect=True)`, copied verbatim from c2228a52 tool) | verbatim copy (diff-checked by eye; same clip, same comp-weighting) | YES |
| FAITHFULNESS ANCHOR = linear-unprotected, **with prediction** "should reproduce ~(289,−30)" | run; prediction FAILED (291.3,−14.5; 16.0°/4.59× off) **[R]** | YES (ran); prediction failed |
| Certification: seed 230601, N=200, lmax 191, C1=1e-6, amps {0, D_kin, excess}, dirs {CMB, e_lock, off-axis}, bar ≤5% & ≤5° apex, certify both protected implementations, unprot+none as references | identical (`CERT_*` constants) | YES |
| Downstream verbatim from `desi_d3_joint_unblind.py`: GLS, Gate-D vs frozen E_LOCK_VEC, robustness rows incl. weights-off=raw, D1 L-BFGS, master seed 230301, e_lock bit-match assert | identical; asserts enforced at runtime | YES |
| **NO VERDICT RE-FIRE** — "whatever the protected dipole shows (refutation restored / excess supported / UNCLASSIFIED stands), the disposition routes to DUAL independent review" | `NO_VERDICT` string written unconditionally (no branch on the result anywhere in the script) | YES |

**What it fails to pin / gets wrong:**

1. **No interpretation rule for an anchor FAILURE.** The freeze pre-registers only the validating direction
   ("if it does, the linear proxy is validated"). The actual outcome was failure, and the recorded
   interpretation — "SYSNet removes a LARGE ~(290,−20) dipole that no public 5-template linear fit reproduces"
   (claim 2) — was composed **after seeing the result**. Claim 2 is therefore a post-hoc interpretation, not a
   pre-registered finding, and must be labeled as such in any publication.
2. **No quantitative agreement tolerance for PRIMARY vs CROSS-CHECK.** "If PRIMARY and CROSS-CHECK agree" —
   within what? Apexes agree to 2.7° **[R]** but amplitudes differ by 24% (0.0216 vs 0.0175). "Agreement" was
   judged post-hoc on direction. (Defensible — direction is what Gate-D consumes — but unpinned.)
3. **Internal ambiguity in the strip operator**: the freeze text says "remove its ℓ=1 via **comp-weighted**
   regression on [1,x,y,z] (= `orthogonalize_against_dipole`)" — but `orthogonalize_against_dipole` is
   **unweighted** OLS (`cosmic_dipole/templates.py:34-39`). The as-built PRIMARY used the unweighted operator
   (|D|=0.0216) and ran the comp-weighted reading as an extra variant (|D|=0.0191). See §4 row 6.
4. **Bar amplitude scope**: the freeze states the ≤5%/≤5° bar but not that it is evaluated **at the excess
   amplitude only**; the script adds "(D_kin cells are shot-noise diagnostic per A12)". See §4 row 8.
5. **Factually wrong consistency premise**: "WEIGHT_SYS is a DATA-ONLY imaging correction ABSENT from the
   randoms… randoms carry COMP/FKP, not imaging SYS." On disk, the randoms carry a populated `WEIGHT_SYS`
   column (mean 0.980, range [0.624, 1.556], <0.02% exactly 1.0) **and** their `WEIGHT` includes it as a factor
   (ran WEIGHT/(COMP·ZFAIL·SYS) has the same median 0.9537 as the data; corr(WEIGHT, WEIGHT_SYS)=0.20) **[R]**.
   Because random weights are sampled from data rows (TARGETID_DATA) the imaging factor is angularly shuffled
   within each cap, and it is **common to all recompute variants**, so the operative conclusion (no
   *differential* double-correction between variants) survives — but the stated mechanism is wrong, and the
   per-cap mean ran-weight differs N vs S by 6.6% (0.971 vs 1.036 **[R]**), which lives inside the completeness
   for *every* variant including the headline.
6. **"Protected vs un-protected differ by EXACTLY that ℓ=1"** is loose: it is exact for the ratio *map*, not
   for the estimator output through the mask (strip-ℓ1 vs no-imaging differ by 0.0042 in amplitude purely from
   the weight's ℓ≥2 structure coupling through the footprint).

**Timeline reconstruction** (sources: `weights_decision.md` UTC stamps; git author dates; file mtimes):
02:18Z fork discovered (weighted refutes / raw appears e_lock-aligned) → 02:20Z paused for user → 12:03Z
diagnostic (raw = double-correction artifact; weighted 75–79° from e_lock for every consistent subset) → 12:18Z
D3 committed (`f5d039e`) → 17:17–17:23Z signal-safety designed+run+committed (`f3e90e5`), recompute explicitly
deferred for user ruling → [new session; user authorizes option A] → freeze `6d802196` (Brain-only; window
17:23–19:30Z) → recompute runs (mtimes 19:26–19:28Z) → committed 19:30Z (`af02467`). The freeze necessarily
postdates *all* fork knowledge — it cannot be a pre-unblinding freeze and does not claim to be; what it pins is
the protected-recompute procedure before the *protected* numbers existed.

---

## 4. RESEARCHER-DEGREES-OF-FREEDOM TABLE (the recompute)

| # | Choice | Pinned by | Post-hoc? | Could a different defensible choice flip the outcome? |
|---|---|---|---|---|
| 1 | Strip `WEIGHT_SYS` (not COMP/ZFAIL/FKP) as "the imaging weight" | freeze (explicit); physically correct (COMP=fiber assignment, mirrored in randoms) | No | No — verified `WEIGHT_SYS ≡ WEIGHT_RF` is the imaging-only factor **[R]** |
| 2 | PRIMARY = strip-ℓ1 of real multiplier (vs linear-protected vs no-imaging) | freeze, with recorded justification | No | **No qualitatively**: all variants 75.9–77.2° from e_lock, Gate-D p ≤ 4.5e-9, joint 3.89–4.47σ **[R]**. Quantitatively the primary is the **largest** amplitude (7.44× vs 6.0×) — quote the range in any paper |
| 3 | Template set = 5 public hpmaps cols | inherited frozen D3 pipeline (D2/A11) | No | Real RF uses more templates/regions — affects claim wording, not the recompute (which uses the real weight) |
| 4 | Mask / completeness / estimator | frozen D2/D3 pipeline, byte-identical core | No | — |
| 5 | ℓ-strip on the weight MAP (vs re-deriving weights from orthogonalized templates) | freeze (both: primary = map-strip; cross-check = orthogonalized re-derivation) | No | No — the two give 2.7° apex agreement **[R]** |
| 6 | Unweighted vs comp-weighted ℓ=1 strip | **ambiguous in freeze** (text says comp-weighted, equates to an unweighted function) | Resolved at script time | No qualitatively (1.2° apex apart); amplitude 0.0216 vs 0.0191 (−12%). As-built picked the larger-headline reading; flag in any paper |
| 7 | `WSYS_CLIP=(0.5,2.0)` | c2228a52 (anchored to real catalog range [0.624,1.594]) | Set post-unblinding in the safety test, carried | No — clip nearly never binds at these amplitudes |
| 8 | Certification bar at **excess amplitude only** | **not in freeze**; script cites A12 | Yes (sharpening) | No — at D_kin the protected deviations are identical to the no-weight baseline (e.g. CMB\|D_kin: stripL1 12.4% vs none 12.3% [T]), i.e. mock noise, not absorption; a D_kin bar would incoherently fail "none" too. Defensible but should have been in the freeze |
| 9 | "Consistency guarantee" premise re randoms | freeze | — | Premise false on disk (§3 item 5) but consequence-free for variant *differences* **[R]** |
| 10 | `comp-weighted strip` + `no-imaging` extra rows | beyond freeze (additive variants) | Yes (additive) | They only *strengthen* robustness; no cherry-pick risk since all variants reported |
| 11 | Robustness `weights-off` row = the raw double-correction vector | frozen inheritance from D3/A11 ("weights on/off") | No | Row is scientifically meaningless post-audit (the raw vector is a known artifact) but inert: it is the *maximum* row (4.71σ), never the min that drives the floor |
| 12 | Certification stand-in: in mocks, the **linear** unprotected weight plays the real-RF role for the stripL1 arm | unavoidable (cannot run regressis-RF in the loop); acknowledged in code comment | — | **This is the real scope limit of "CERTIFIED SIGNAL-SAFE"** — see §5.3. Also: "≤1.1% absorption" is a max of N=200 medians whose own SE is ~2%; the honest statement is "consistent with zero at ~2% precision, bar ≤5% passed" |

**Net:** every load-bearing choice was either pinned by the freeze or inherited frozen; the two post-hoc items
(rows 8, 10) are conservative/additive; the one ambiguity (row 6) moves the headline amplitude by 12% within an
outcome-invariant family. This is why I rate the recompute CLEAN rather than SHAPED.

---

## 5. CLAIM (1): "DESI standard weights absorb 9–31% of ℓ=1" (`c2228a52`)

### 5.1 Exact reproduction (recorded seeds)

`review/d3_dispB_inject.py` PART A: my own mock chain + estimator + weight derivation, at the recompute
certification's per-cell seed (cell 4 = e_lock|excess ⇒ seed 230601+4000=234601, N=200), vs the committed grid:

| Method | proj_frac mine [R] | proj_frac recorded [T] | apex mine [R] | apex recorded [T] |
|---|---|---|---|---|
| none | 1.0110871500 | 1.0110871500 | 2.368283 | 2.368283 |
| unprot | 0.6887629979 | 0.6887629979 | 9.241377 | 9.241377 |
| linprot | 1.0113414939 | 1.0113414938570218 | 2.363634 | 2.363634 |
| stripL1 | 1.0105828128 | 1.0105828128159078 | 2.279940 | 2.279940 |

**Bit-level REPRODUCED** (all four methods, 10 decimal places). The committed certification numbers are genuine
and my harness is exactly equivalent — which makes the different-seed test below a clean one-variable check.

### 5.2 Seed-robustness re-run (different seed)

PART B: seed 777013, N=120/cell, my own harness:

| Cell | unprot absorption, mine [R] | recorded (seed 230601, N=200) [T] | protected − none [R] |
|---|---|---|---|
| e_lock \| excess | **+29.6%**, apex 15.5° | +31.0%, apex 12.7° | ≤0.2 pp |
| CMB \| excess | +23.9%, apex 14.9° | +27.5%, apex 18.6° | ≤0.1 pp |
| NGP \| excess | +2.4% | +3.1% | ≤0.1 pp |
| off-axis \| excess | −6.8% | −2.7% | ≤0.1 pp |
| e_lock \| D_kin | +26.7% | +25.1% | 0.0 pp |
| CMB \| D_kin | +21.6% | +23.8% | ≤0.2 pp |
| 4-dir mean @ D_kin / @ excess | 10.2% / 12.3% | 9.5% / 14.7% | — |

**Verified**: the 9–31% range, the direction dependence (max toward e_lock/CMB where the five templates' ℓ=1
components cluster at ~(255–287, 3–13); ~zero toward NGP and off-axis), the ≤5%-bar violation (6× over toward
e_lock), and the protected version's safety (protected tracks the no-weight baseline to ≤0.2 pp in every cell —
the correct safety metric, since the same-mock baseline absorbs the shared shot-noise wander). All
seed-robust within mock noise (±4–5 pp at N=120).

A corollary I verified with C_DESI **[R]** (`d3_dispB` inline calc): a *true* e_lock excess absorbed at the
measured worst case (retain 0.69, 13° apex bias) would yield Mahalanobis χ²₃ ≈ 3.0–3.4, p ≈ 0.34–0.39 — i.e.
Gate-D would **not** have refuted. The observed χ²₃=47.9 cannot be manufactured by this absorption acting on a
true e_lock dipole. So claim (1) does **not** rescue the excess; it (correctly) only destroys the
*certifiability* of the weighted measurement. The recorded nuance in `c2228a52` is quantitatively right.

### 5.3 Scope critique — the test is of a LINEAR PROXY, and the "lower bound" assertion fails

1. **The real DR1 QSO weight is not SYSNet and not linear**: on disk, `WEIGHT_SYS == WEIGHT_RF` bit-exactly for
   100% of rows in both caps **[R]** — the **regressis random-forest** weight (consistent with DESI 2024 II
   [arXiv:2411.12020] and the LSS pipeline paper [arXiv:2405.16593]: WEIGHT_SN=SYSNet / WEIGHT_RF=regressis /
   WEIGHT_IMLIN=linear; QSO default = RF, fit separately per photometric region, with DES and DECaLS fit
   independently). Every "SYSNet" label in `3532c28e`, the recompute script/JSON, and the af02467 commit message
   is a **misattribution**.
2. **"A nonlinear method on un-protected templates absorbs AT LEAST as much ℓ=1 → the linear reconstruction is
   a LOWER BOUND" is asserted, never demonstrated — and it is false as a monotonicity claim.** My probe
   (`review/d3_dispB_nonlinear.py`, seed 424242, N=60): an iterated decile-binned per-template correction
   (strictly more flexible than the linear fit in each 1-D trend) absorbs **19.5%** toward e_lock and **19.6%**
   toward CMB at the excess amplitude — **less** than the linear fit's 28.6% / 23.0% on the identical mocks
   **[R]**. Flexibility does not monotonically increase ℓ=1 absorption; absorption depends on how the method
   loads onto the templates' ℓ=1 subspace (a joint linear fit can be *more* aggressive there than a
   saturating nonparametric fit). RF regularization/validation (explicitly tuned in the DESI pipeline to avoid
   over-correction, cf. arXiv:2411.12024 and the fNL papers) could push either way. **The real RF's signal
   absorption is unquantified — not lower-bounded by 9–31%.**
3. What *is* empirically true on the real sky (from §6): the real RF weight removes ~15× more ℓ=1 from the real
   map than the linear proxy does — so on the actual data (systematic + whatever else) the real procedure is far
   *more* ℓ=1-aggressive than the proxy. That supports the *spirit* of the concern while the mock "lower bound"
   logic remains unproven for an injected signal.
4. Smaller scope items: the proxy omits the per-region (N/DECaLS/DES) splits and the RF's larger template set —
   both *increase* the real procedure's capacity to act at large angular scales; the test grid, bar (≤5% from
   the frozen A1/D7 gate) and amplitudes were assembled post-unblinding (the bar itself is pre-registered; the
   e_lock direction is the locked axis — acceptable, but the test design is post-hoc by construction).

### 5.4 What a publication MAY / MAY NOT claim (claim 1)

MAY claim:
- "A faithful **linear** reconstruction of the DESI DR1 QSO imaging-weight procedure (comp-weighted regression of
  pixel density contrast on the five public imaging templates EBV/PSFDEPTH_W1/STARDENS/PSFDEPTH_R/GALDEPTH_G,
  w=1/(1+model), clipped to [0.5,2]) absorbs 9–31% of an ℓ=1 dipole injected at the locked excess amplitude into
  DESI-footprint mocks (median projected retention; seed-robust under independent re-implementation), with
  10–20° apex bias; the absorption is direction-dependent, maximal toward the template ℓ=1 cluster (which
  contains e_lock and the CMB apex) and consistent with zero toward the NGP. This violates the pre-registered
  ≤5% signal-safety bar. An ℓ≥2-only (dipole-protected) version of the same regression retains 97–104%."
- "The mechanism is geometric: all five templates carry ℓ=1 amplitudes 0.72–1.10 clustered near (l,b)≈(270,8),
  spanning the dipole space, so an unprotected regression can fit — and therefore subtract — a dipole in any
  direction."
- "This absorption cannot explain the D3 refutation direction (a true e_lock dipole absorbed at the measured
  level would still sit ~0.4 in Mahalanobis probability from e_lock, not p≈2e-10); its consequence is that the
  weighted DESI ℓ=1 is not a certifiable measurement, not that the excess is secretly confirmed."

MAY NOT claim:
- "DESI standard weights absorb 9–31% of ℓ=1" *simpliciter* — the tested object is the linear proxy, not the
  shipped RF weight.
- "The real (SYSNet/RF) procedure absorbs at least this much" / "lower bound" — contradicted as a general
  principle by a more-flexible method absorbing less on identical mocks (§5.3.2); the RF was never run in the
  loop.
- Any attribution to "SYSNet" (the DR1 QSO weight is regressis-RF; on-disk WEIGHT_SYS≡WEIGHT_RF).

Referee-proof sentence for the unmeasured part: "The shipped regressis random-forest weights (fit per
photometric region on a larger template set) were not injection-tested; their ℓ=1 response is unquantified, and
neither monotonicity in flexibility nor our linear result bounds it."

---

## 6. CLAIM (2): "SYSNet strips a large ~(290,−20) dipole no public template fit reproduces"

### 6.1 Anchor verification (all [R], `review/d3_dispB_rederive_out.json` "claim2")

| Quantity | My value |
|---|---|
| (i) ℓ=1 of the actual shipped weight multiplier (per-pixel ratio map, OLS on footprint) | amplitude **0.01769** (multiplier units), weight-high toward (112.5, 15.9) ⇔ suppresses (292.5, −15.9) |
| equivalently: dipole the real weight removes from the measured count dipole (strip-ℓ1 − headline) | **0.018055 @ (292.50, −15.94)** = 6.2× D_kin; projection on ê_lock = +0.00458 (43% of \|E_lock\|) |
| (ii) ℓ=1 of the linear 5-template weight on the same data | **0.00118** (multiplier units); removes 0.00124 @ (358.4, −38.4) |
| (iii) ratio (i)/(ii) | **14.5×** — and the directions disagree |
| Anchor vs headline | 15.98° apart, 4.59× amplitude — the recorded "16°/~5×" REPRODUCED |
| Geometry of the removed dipole | 27.3° from the −y axis (l,b)=(270,0) — y-component ≈ 89% of its amplitude; 162.2° from the PHOTSYS-N cap axis (125.0, 29.5), i.e. ~18° from the anti-N-cap direction |
| Cap means of the weight | mean WEIGHT_SYS: N=0.9759, S=0.9764 — the removed ℓ=1 is NOT a simple N/S cap-mean offset; it is a within-footprint gradient |

So the factual core is verified and sharpened: the shipped weight carries a large ℓ=1 (≈1.8% peak-to-center
multiplier gradient) toward (292,−16) that a global linear fit to the 5 public templates reproduces at only the
~7% level. The headline (weighted) dipole 0.00368 is small precisely because this ℓ=1 was divided out.

### 6.2 What the weight actually is (on-disk + literature)

- `WEIGHT_SYS == WEIGHT_RF` **bit-exactly**, both caps, 100% of rows **[R]** ⇒ the DR1 QSO default imaging
  weight is the **regressis random forest** (Chaussidon-class, arXiv:2208.08511), not SYSNet. The catalogs ship
  WEIGHT_SN (SYSNet) / WEIGHT_RF (regressis) / WEIGHT_IMLIN (linear) as the three alternatives
  (arXiv:2405.16593); the DR1 default for QSO is the RF, **fit independently in the three photometric regions
  (BASS/MzLS North, DECaLS, DES)** (arXiv:2411.12020 §6.3 region treatment; search-confirmed "the DES and
  DECaLS regions are fit independently").
- The RF uses a larger regressor set than the 5 public hpmaps columns used here (the regressis QSO set includes
  per-band PSF depths, PSF size, EBV, stellar density, and sky-residual-class maps, per region).

### 6.3 Is the removed dipole plausibly a KNOWN/documented systematic? — Yes, three independent lines

1. **Documented over-correction of large scales by ML weights for QSO.** The DESI imaging-systematics
   literature states explicitly that flexible regressions can remove true low-ℓ power ("if too many templates
   are used, or a very flexible regression model is employed, the weights may accidentally remove power from the
   true density field at low ℓ"), that mock-based corrections are required, and that residual trends are worst
   in DECaLS South (DESI fNL/PNG analyses of DR1 QSOs: arXiv:2512.17865, arXiv:2604.05213; ELG systematics
   companion arXiv:2411.12024; target-level: arXiv:2305.07650, arXiv:2208.08511). A weight that acts strongly at
   ℓ=1 on the QSO sample is therefore **expected, documented behavior** of this method class — not an anomaly
   discovered by this project.
2. **The y-axis residual on this exact catalog was pre-seen.** arXiv:2606.00551 measures the kinematic dipole on
   the *identical* sample (N=1,176,570, 0.8<z<3.0) with the standard weights, finds v=443.8±204.1 km/s toward
   (107.4±86.8, 28.4±45.2) — consistent with the CMB at 1.56σ — and (as pinned in A11 decision 12 / the data
   MANIFEST) reports a **3.45σ y-component residual**. The dipole the weight removes is 27° from −y (89%
   y-component) **[R]**: the project's "large removed dipole" lives on the *same axis* the published analysis
   flags as the residual-systematic axis of this catalog. Also note: the published kinematic-consistent result
   used the weighted map — consistent with our headline (1.27× D_kin); the protected map (6–7.4× D_kin) would be
   wildly inconsistent with that published measurement, reinforcing that the protected ℓ=1 is
   systematic-dominated, not cosmological.
3. **Region-resolved fitting is a documented large-angle actor.** QSO weights are fit independently per imaging
   region (DES / DECaLS / North); region-boundary normalization acts coherently on region-scale (i.e. very low
   ℓ) modes. The removed dipole pointing ~18° from the anti-N-cap axis with **equal per-cap means** **[R]** is
   exactly the signature of within/between-region depth-and-calibration gradients (the σ_cap=5e-3 N/S
   calibration concern A11 itself pinned, Dey+2019 §7.2), not of an unexplained sky signal.

**Therefore "no public 5-template linear fit reproduces it" reduces to "a 5-template global linear subset of a
per-region, larger-template-set random forest does not reproduce the random forest" — expected, and NOT evidence
of an undocumented effect.** The recorded JSON wording ("…that no public 5-template linear fit reproduces") is
accurate as a narrow technical statement; any "undocumented/unexplained large dipole" reading or the
`3532c28e`/commit phrasing "the real DESI imaging cleaning is far more aggressive than any catalog-template
reconstruction" overreaches ("any" was tested against exactly one reconstruction class).

### 6.4 What a publication MAY / MAY NOT claim (claim 2)

MAY claim:
- "The shipped DR1 QSO imaging weight (`WEIGHT_SYS`, bit-identical to the regressis random-forest `WEIGHT_RF`,
  fit per photometric region) carries an ℓ=1 component of ~0.0177 in multiplier units; removing only that ℓ=1
  raises the measured count dipole from 0.00368 @ (289,−30) to 0.0216 @ (292,−18) (0.0175–0.0191 under
  alternative protected variants) — i.e. the weight subtracts an ℓ=1 of 0.0181 toward (292.5,−15.9), ~6× the
  kinematic expectation, dominated by the galactic-y component."
- "A global linear regression on the five public imaging templates reproduces only ~7% of that ℓ=1 amplitude
  (0.0012, in a different direction); the weight's large-scale action therefore comes from the RF's additional
  templates, nonlinearity, and per-region fitting, and cannot be audited with the public 5-template subset."
- "Whether that removed ℓ=1 is systematic (over-correction-prone regime documented in DESI's own large-scale
  analyses) or contains true sky signal cannot be determined from this catalog alone; consequently neither the
  weighted nor the protected DESI ℓ=1 supports a verdict (UNCLASSIFIED)."

MAY NOT claim:
- "SYSNet …" (wrong method; WEIGHT_SYS≡WEIGHT_RF on disk).
- "…that **no public template fit** reproduces" / "more aggressive than **any** catalog-template
  reconstruction" (only one class tested).
- "undocumented", "unexplained", or any insinuation of a hidden DESI defect — the method class, the per-region
  fitting, the over-correction risk at low ℓ, and the y-axis residual on this exact sample are all in the
  published record (arXiv:2411.12020, 2405.16593, 2411.12024, 2512.17865/2604.05213, 2208.08511, 2606.00551).
- Any cosmological reading of the 0.018–0.022 protected amplitude (it is 6–7× D_kin, 71° from the CMB apex,
  and inconsistent with the published kinematic-consistent dipole on the same catalog — it is the imaging
  systematic axis, as `3532c28e` itself concludes).

---

## 7. OPEN QUESTIONS ONLY EDO CAN RULE ON

1. **Terminal label of the arc.** Both treatments are uncertifiable, so the frozen β-table outcome cannot be
   anything but UNCLASSIFIED for the DESI arm. Does the arc terminate at "UNCLASSIFIED third arm + locked 2-arm
   PRELIM stands", or is a D8-class follow-up (e.g., injection-testing the actual regressis-RF in the loop,
   per-region; or a WEIGHT_SN/WEIGHT_IMLIN treatment-sensitivity sweep using the shipped alternative columns)
   authorized? The shipped `WEIGHT_SN` and `WEIGHT_IMLIN` columns make a *real* (non-proxy) treatment-stability
   measurement possible at low cost — but that is new analysis and needs its own freeze.
2. **Freeze-format policy.** Accept my recommendation that post-unblinding procedure freezes must be committed
   `.md` documents (A11/A12-style), given that `6d802196` is Brain-only, surfaced under exactly one tag query,
   and is not git-timestampable?
3. **Correction of the record.** `3532c28e`, `c2228a52`, the af02467 commit message, and the recompute JSON
   carry the SYSNet misattribution and the "no public template fit / lower bound" overstatements. Per the
   no-mutation rule these need a cite-forward erratum memory (and any paper must use §5.4/§6.4 wording). Author
   it now or at PUBLISH time?
4. **Verdict-precedence gap (inherited).** D3 caveat-5 flagged that NOT-CONFIRMED vs PRELIM precedence was
   under-specified in the frozen β table; with D3 now UNCLASSIFIED this is moot for this arc, but the table
   template should be fixed for any future arm.
5. **Disclosure scope for 2606.00551.** The A11 mandatory disclosure covers it, but given §6.3 item 2 (the
   removed dipole lies on the published residual axis), should the paper explicitly cross-reference the
   y-residual as the probable identity of the weight-removed mode? That strengthens honesty at the cost of
   sharper dependence on a pre-seen result.

---

## Appendix: artifacts and provenance

- My scripts/outputs: `review/d3_dispB_rederive.py` → `review/d3_dispB_rederive_out.json`;
  `review/d3_dispB_inject.py` → `review/d3_dispB_inject_out.json` (PART A seed 234601 exact-repro; PART B seed
  777013); `review/d3_dispB_nonlinear.py` → `review/d3_dispB_nonlinear_out.json` (seed 424242).
- On-disk claims verified against: `state/desi_d3_protected_recompute.json`, `state/desi_d3_joint_unblind.json`,
  `state/desi_d3_diagnostic.json`, `state/desi_weightsys_signalsafety.json`, `state/A11_PREREGISTRATION_FROZEN.md`,
  `state/A12_PREREGISTRATION_AMENDMENT.md`, `data/desi/MANIFEST.yaml`, `state/desi_parsed.npz`,
  `state/logs/desi_nulls/nulls_220001_10000.csv`, `review/fable5_nulls.npz`, `state/finalize_obs.json`,
  raw FITS in `data/desi/`.
- Git: `99d80eb` (A11) → `35db1e7` (D2) → `da203c0` (gate-c) → `b660aac` (A12) → `f5d039e` (D3) → `f3e90e5`
  (signal-safety) → `af02467` (recompute). Timeline evidence: `weights_decision.md` (UTC-stamped transcript
  extraction).
- Brain memories read: `0ac4f578` (pre-reg), `0d7db6a7` (A11), `bf1c0c10`/A12 doc, `a95dfc80` (D2, via doc),
  `76062485` (D3), `c2228a52` (signal-safety), `3532c28e` (recompute), **`6d802196` (procedure freeze — full
  text retrieved via `tags=["procedure"]`)**, `a4dd05b6`, `3a0d72f4`.
- External: arXiv:2411.12020 (DESI 2024 II), arXiv:2405.16593 (LSS pipeline; weight columns), arXiv:2411.12024
  (imaging-systematics mitigation), arXiv:2512.17865 + arXiv:2604.05213 (DR1 QSO fNL; low-ℓ over-correction),
  arXiv:2305.07650, arXiv:2208.08511 (Chaussidon+2023 QSO targets), arXiv:2606.00551 (DR1 QSO kinematic dipole,
  same sample, 3.45σ y-residual; v=443.8±204.1 km/s, 1.56σ CMB-consistent), Dey+2019 arXiv:1804.08657 (§7.2
  calibration).
