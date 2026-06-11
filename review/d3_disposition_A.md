# D3 Disposition — Reviewer A (mandate: the case AGAINST UNCLASSIFIED / steelman the refutation)

Reviewer A, fresh isolated context, 2026-06-11. Repo HEAD `af02467` (verified). Brain READ-ONLY.
My analysis code: `review/d3_dispA_rederive.py` (+ `review/d3_dispA_rederive.json`) and
`review/d3_dispA_projection.py` (+ `review/d3_dispA_projection.json`). Nothing outside `review/`
was touched; no commits made.

Number provenance marks: **[R]** = re-derived by my own code from primary on-disk inputs;
**[T]** = transcribed from a committed artifact (path/key cited); **[B]** = Brain memory content.

---

## 1. VERDICT

**UNCLASSIFIED stands — but only after the refutation case is given its full due, and with
mandatory sharpenings of the record.** I was tasked to build the strongest honest case that
NOT-CONFIRMED / SYSTEMATIC-FAVORED should stand. I built it, and most of it survives: the
refutation branch fired legally under the frozen procedure; its *directional* content is
treatment-stable (every self-consistent weighting puts the DESI dipole 73.7–79.2 deg from
e_lock **[R]**); the once-alarming "raw DESI confirms e_lock" datum is a verified
inconsistent-pairing artifact **[R]**; and **no reading of any treatment rescues or even mildly
supports the locked excess** — the e_lock-parallel component of the DESI excess vector never
exceeds +0.0029 against a predicted +0.0106 **[R]**. What does *not* survive is the
certification of the refutation **as a p-valued statistical claim**: every route to "e_lock
excluded at p < 0.0027" relies on exactly one premise that the post-unblinding evidence breaks
(headline route: tool signal-safety; protected route: completeness of the C_DESI error model,
which the protected measurement itself violates at 4.7 sigma **[R]**; no-imaging route: the
three-frame fitness gate, which I find it fails at z up to 14.7 **[R]** — a new result of this
review). Pricing the conceded ~0.022 imaging systematic honestly turns the nominal p ~ 3e-10
into roughly a 1-in-6 to 1-in-12 directional coincidence (~2 sigma-equivalent) — below the
branch's own >= 3 sigma bar. By the project's own constitution (injection-recovery supremacy,
S10/S12 precedent, and the symmetry test: a protected dipole landing *on* e_lock at 7x D_kin
would never have been accepted as confirmation), the fired branch cannot be recorded as a
certified refutation. UNCLASSIFIED is the only verdict the frozen system legally returns once
that certification is withdrawn — the un-protected headline outcome (T = 2.68 sigma < 3, gates
passed, refutation voided) fits **no** beta-table bin at all except the hatch. The arc's
standing scientific result remains the locked 2-arm PRELIM (`f3ad0dc8`), now with a failed —
not merely inconclusive — third-arm confirmation attempt that must be recorded as such.

---

## 2. Mandatory shared checks

### 2.1 Check 1 — Independent re-derivation of every headline number

Method: I rebuilt the footprint, completeness, weighted/unweighted/de-imaged counts and the
five imaging templates from the primary inputs (`state/desi_parsed.npz`,
`data/desi/QSO_mapprops_healpix_nested_nside256_{N,S}.fits`) with my own code; wrote my own
templated WLS estimator, my own strip-ell1/linear-protected/linear-unprotected weight
derivations, my own e_lock 2-arm GLS, my own Mahalanobis/angle algebra, and my own 9-dim GLS
joint harness (only `genchi_sf`/`fit_pot` imported from the frozen tail module, per the review
brief). C_DESI re-derived from the committed null cloud
`state/logs/desi_nulls/nulls_220001_10000.csv` (10,000 rows **[R]**). Script:
`review/d3_dispA_rederive.py`.

Geometry: n_pix = 8930, n_sources = 1,015,248 **[R]** = claims **[T]**. e_lock recomputed from
`state/finalize_obs.json` + `review/fable5_nulls.npz`: |E| = 0.010570300076160067, absdiff to
frozen pin = **0.0** (bit-match), apex (224.750, 19.165) **[R]**. Locked 2-arm anchors: raw
6.0263 / carried 5.1729 **[R]** = locked values **[T]**.

| variant | claim |D| **[T]** | mine **[R]** | claim apex **[T]** | mine **[R]** | ang(e_lock) claim/mine | Maha p claim/mine | verdict |
|---|---|---|---|---|---|---|---|
| headline (SYSNet, un-protected) | 0.0036818661 | absdiff 6.4e-15 | (289.05, -30.30) | diff 6.5e-11 deg | 79.161 / 79.161 | 2.2232e-10 / 2.2232e-10 | **REPRODUCED** |
| PROTECTED strip-ell1 (primary) | 0.0216361181 | absdiff 6.6e-15 | (291.97, -18.36) | diff 9.1e-12 deg | 75.891 / 75.891 | 3.0260e-10 / 3.0260e-10 | **REPRODUCED** |
| protected linear (x-check) | 0.0174656192 | absdiff 6.7e-15 | (294.09, -16.54) | diff 1.1e-11 deg | 76.943 / 76.943 | 4.4999e-09 / 4.4999e-09 | **REPRODUCED** |
| no-imaging-weight | 0.0174876736 | absdiff 6.7e-15 | (294.41, -16.57) | diff 1.1e-11 deg | 77.230 / 77.230 | 3.6937e-09 / 3.6937e-09 | **REPRODUCED** |
| linear un-protected anchor | 0.0168932724 | absdiff 6.6e-15 | (291.35, -14.45) | diff 1.2e-11 deg | 73.658 / 73.658 | — | **REPRODUCED** |
| raw (weights-off, double-corr) | 0.0105263420 | absdiff 1.8e-15 | (216.95, 4.64) | diff 3.8e-11 deg | 16.396 / 16.396 | — | **REPRODUCED** |

Joint sigma (lower-edge) and robustness minimum, my own harness, exact recorded seeds (230301
family):

| arm | joint lower-edge claim **[T]** / mine **[R]** | diff | robustness min claim **[T]** / mine **[R]** | diff | verdict |
|---|---|---|---|---|---|
| headline un-protected | 2.684251565 / 2.684251565 | 4.9e-13 | 2.463831960 @ sigma_S=2e-3 / same | 5.0e-13 | **REPRODUCED** |
| PROTECTED strip-ell1 | 4.466893874 / 4.466893874 | 1.2e-13 | 3.886140749 @ x=0.9 / same | 9.8e-14 | **REPRODUCED** |
| protected linear | 3.916942842 / 3.916942842 | 1.3e-13 | 3.486148549 @ x=0.9 / same | 1.2e-13 | **REPRODUCED** |
| no-imaging | 3.894819937 / 3.894819937 | 1.1e-13 | 3.468943591 @ x=0.9 / same | 1.1e-13 | **REPRODUCED** |

Seed-robustness: with a different mock seed (777001) the headline lower-edge moves 2.684 ->
2.696 and the protected 4.467 -> 4.447 **[R]** — the POT/genchi band is seed-stable at the 0.02
level; nothing rests on the seed.

D1 cross-estimator: my own plain-quadratic matches the project's `fit_dipole` to 2.1e-15
**[R]**; my own L-BFGS Poisson-ML on the headline map lands 0.00165 vs recorded 0.00193, apex
separation mine 5.4 deg vs recorded 2.0 deg — both far inside the frozen tolerance
(vec tol 0.00449, apex <= 10 deg), so **AGREE REPRODUCED (verdict), point value soft**: at
DESI's S/N < 1 the ML point estimate is start-point sensitive (mine started at
counts/comp-mean, theirs at the SurveyNull nbar). On the protected map mine gives 0.91 deg vs
recorded 0.92 deg — **REPRODUCED**. The recorded D1-AGREE verdicts are correct but the plain-ML
agreement at this S/N is a weak test; it should not be cited as strong validation (minor
sharpening, not a defect).

Signal-safety claims spot-checked **[R]**: all five template ell=1 amplitudes/directions
reproduce exactly the c2228a52 claim — EBV 0.719 @ (287.4, 6.1); PSFDEPTH_W1 1.084 @ (264.9,
7.7); STARDENS 1.105 @ (279.5, 3.0); PSFDEPTH_R 0.756 @ (255.4, 12.6); GALDEPTH_G 0.765 @
(259.9, 11.8) — i.e. amplitudes 0.72–1.10 clustered (255–287, 3–13) **[R]**.

**Check-1 conclusion: zero numerical mismatches. The on-disk record is exact.**

### 2.2 Check 2 — Git verification of the procedure freeze (6d802196)

What git CAN certify **[R]**:
- `f3e90e5` (2026-06-11 13:23:25 -0400) adds ONLY `scripts/desi_weightsys_signalsafety.py` +
  `state/desi_weightsys_signalsafety.json` (mocks-only test). `git ls-tree -r f3e90e5` contains
  **no** file matching `protected|recompute`.
- `af02467` (15:30:16 -0400) is the FIRST commit containing
  `scripts/desi_d3_protected_recompute.py`, `scripts/render_d3_protected.py`,
  `state/desi_d3_protected_recompute.json`. Both committed files embed the freeze reference
  (`git grep 6d802196 af02467` hits exactly those two; the JSON field is
  `"procedure_freeze": "brain 6d802196"`).
- The transcript extraction `weights_decision.md` (untracked; source session jsonl last
  modified 13:27 local): msg #455 at 17:23:59Z (= 13:23 local, the f3e90e5 wrap) states
  verbatim that the protected real-data recompute was **deliberately NOT run** ("I held off
  rather than silently cross that line") and asks Edo to authorize option (A). So as of
  13:24 local there was provably no protected real-data result.
- The recompute artifacts implement the freeze text faithfully: primary strip-ell1 of the real
  SYSNet multiplier, linear-protected cross-check, linear-unprotected faithfulness anchor,
  certification grid seed 230601 / N=200 / amps {0, D_kin, excess} / dirs {CMB, e_lock,
  off-axis} / bars 5% & 5 deg, downstream seeds 230301, NO-VERDICT-RE-FIRE routing — all match
  6d802196's content **[B]**, which I retrieved in full (see auditability note below).

What git CANNOT certify:
- A Brain memory has no git timestamp. Within the 13:24–15:30 window the relative order of
  (write 6d802196) vs (run `desi_d3_protected_recompute.py`) is **not externally provable**.
  The freeze claim rests on the memory's self-attestation ("pinned BEFORE the protected dipole
  is seen"), the embedded references, and session-order plausibility.
- Supporting (weak, internal) evidence of authenticity: the freeze text contains an internal
  ambiguity — it describes the ell=1 strip as "comp-weighted regression on [1,x,y,z]
  (= orthogonalize_against_dipole)", but that function is UNWEIGHTED — and the committed script
  resolves it by implementing the unweighted strip as PRIMARY and the comp-weighted strip as a
  sanity variant (they agree to 1.21 deg **[T]** `step1_dipole_matrix`). A retro-fitted
  "freeze" would not naturally contain an ambiguity its own script has to adjudicate. This is
  evidence, not proof.
- I searched for any evidence of a pre-freeze run (earlier protected numbers in any tracked
  file, stray state, figure timestamps): none found; `state/figures/*` are gitignored so figure
  mtimes (15:28 for `d3_protected_recompute.png`) are filesystem-only evidence consistent with
  the claimed order.

Materiality: the freeze protects against protected-METHOD shopping. Empirically the shopping
surface is nil — all three protected variants and the no-imaging reference agree to < 3 deg in
apex and tell one story **[R]**, so even a hostile reading of the freeze timing does not change
any conclusion. **Check-2 conclusion: freeze-before-run is consistent with all certifiable
evidence, not independently provable for the within-session ordering; immaterial to the
disposition because the result is method-shopping-proof.**

Auditability note (per orchestrator request): generic semantic/tag recalls did NOT surface
6d802196 (it did not appear under tags `frozen, procedure, pre-registered` in my query, nor
under several semantic phrasings, nor by querying its bare id). It DID surface, with full
content, on a content-matched query ("PROCEDURE freeze post-unblinding diagnostic plan: ratio
sum WEIGHT over WEIGHT_SYS effective imaging multiplier remove ell=1 keep monopole reapply").
So the memory exists and is intact, but its retrievability is fragile — a future session that
does not already know the procedure's wording may fail to find the freeze that governs it.
Recommend (for Edo, not actioned by me): re-store or re-tag a pointer memory.

### 2.3 Check 3 — Blinding audit of D2 -> D3 -> signal-safety -> protected-recompute

- **A11 frozen before any DESI data**: `99d80eb` (Jun 10 19:51) precedes D2 acquisition/build
  `35db1e7` (Jun 10 21:21). A11 doc asserts blind (no DESI acquired) and contains only locked
  2-arm quantities + literature pins. VERIFIED by commit order + content.
- **D2 is blind**: I scanned every D2-committed `state/desi_*.json` for any 3-vector of dipole
  scale under D/vec/dipole-like keys: none **[R]**. The gate scripts fit-and-discard the real
  dipole (`desi_gate_fitness.py` line "best-fit monopole+dipole ... DISCARDED"); the c_WISE and
  leakage gates expose template/transfer geometry only; the injrec gate and the null cloud
  (`nulls_220001_10000.csv`, mtime Jun 10 21:03) are mocks. `cosmic_dipole/desi.py` documents
  the blind-safety contract. VERIFIED.
- **A12 timing**: `b660aac` (Jun 10 21:51) is AFTER the D2 build but BEFORE unblinding. It
  conditioned only on mock-based gate outputs (the D7 magnitude/apex Rician-floor failure) and
  on the dual gate-c review; it explicitly leaves the beta table, every threshold and every
  frozen constant unchanged (A12 §1). This is the project's sanctioned
  mid-arc-cite-forward-amendment pattern, not a blinding violation. VERIFIED.
- **The blind was spent exactly once, at sanctioned D3**: first real-map `fit_dipole` calls are
  in `scripts/desi_d3_joint_unblind.py` (committed `f5d039e`, the JSON marks
  `BLIND_SPEND: true`); transcript msg #233 (02:18Z Jun 11 = 22:18 EDT Jun 10, after A12)
  shows the dipole first existing inside the D3 session. VERIFIED.
- **Post-unblinding work properly labeled**: `f3e90e5` is mocks-only ("nothing new computed on
  real data" — and its JSON contains only mock grids); `af02467` is labeled post-unblinding
  diagnostic, performs NO verdict re-fire, and routes to dual review. The transcript shows the
  assistant explicitly refusing to run the real-data recompute without authorization. VERIFIED.
- One hygiene note: `state/D3_RESUME.md` (untracked pause-state) was deleted after D3 as
  planned; `weights_decision.md` remains untracked at repo root. Neither affects blinding.

**Check-3 conclusion: no blinding violation anywhere in the sequence.**

---

## 3. The case against UNCLASSIFIED — built at full strength

### 3.1 The refutation is directionally treatment-stable

Gate-D fires in EVERY self-consistent treatment: un-protected p = 2.22e-10; protected primary
3.03e-10; protected linear 4.50e-09; no-imaging 3.69e-09 **[R]**, all 6–7 orders of magnitude
below the frozen 0.0027 bar. The DESI dipole sits 73.7–79.2 deg from e_lock under every
consistent weighting **[R]** — including with NO imaging weight at all. The UNCLASSIFIED
downgrade was triggered by amplitude instability (0.0037 <-> 0.0216, joint 2.68 <-> 4.47), but
the refutation branch is a VECTOR-consistency statement; its firing is not treatment-unstable.
The c2228a52 worry that motivated the downgrade — "the weight may have eaten a real
e_lock-aligned dipole, manufacturing the refutation" — is **empirically dead**: the certified
protected tool (absorption <= 1.1%, apex bias <= 3.5 deg at the excess amplitude, N=200, seed
230601 **[T]** `step2_certification`) restores whatever SYSNet removed, and the restored ell=1
points (292.5, -15.9) at amplitude 0.0181 **[R]** — 75.3 deg from e_lock. Protection does not
move DESI toward the excess; it moves it further into the perpendicular subspace.

### 3.2 The "raw DESI confirms e_lock" datum is an artifact — verified independently

The only number that ever pointed toward e_lock (raw counts, 0.0105 @ (217, 5), 16.4 deg from
e_lock **[R]**) pairs RAW data with completeness built from WEIGHTED randoms. I rebuilt the
completeness from UNWEIGHTED randoms and refit: the "raw" dipole becomes 0.1317 @ (297, -7),
75.8 deg from e_lock **[R]** — the inconsistent-pairing family is wildly unstable (0.0105 vs
0.1317 depending on an arbitrary random-weighting choice) and carries no evidential weight.
Every consistent pairing is 73.7–79.2 deg away. The D3 audit's double-correction ruling
(`desi_d3_joint_unblind.json` mandatory_caveats[1]) is correct.

### 3.3 The required-systematic computation (the conspiracy price of keeping e_lock alive)

If e_lock is TRUE, the DESI dipole should be D_expect = D_kin·CMB + E_lock + L = 0.01311 @
(226.1, 29.0) **[R]**. The systematic S_req = D_observed − D_expect each treatment must then
contain:

| treatment | S_req (e_lock TRUE) **[R]** | S if NO e_lock **[R]** | separation of the two stories |
|---|---|---|---|
| PROTECTED strip-ell1 | 0.02311 @ (325.4, -34.7) = **8.0x D_kin, 2.19x \|E_lock\|** | 0.02200 @ (295.6, -26.2) | 27.0 deg |
| protected linear | 0.01991 @ (334.6, -34.7) | 0.01784 @ (~296,-26) | 31.9 deg |
| no-imaging | 0.01997 @ (334.8, -34.6) | 0.01787 @ (299.0, -26.1) | 31.8 deg |
| headline (a = absorption of e_lock by SYSNet) | 0.01326 @ (30.3, -38.3) at a=0, sliding to 0.0054 @ (317, -61) at a=1 | 0.00541 @ (317.0, -61.3) | 49.4 deg (a=0) |

Directional evidence about where a DESI imaging systematic could plausibly point: the five
template ell=1 vectors cluster at (255–287, 3–13) **[R]**; what SYSNet removes points
(292.5, -15.9) **[R]**; the ratio-field ell=1 coefficient points (112.5, 15.9) (= the antipode,
self-consistent) **[R]**. The NO-e_lock systematic posit is 10.6 deg from the SYSNet-removed
direction and 33–55 deg from the templates **[R]** — it essentially IS the thing DESI's own
pipeline identified and removed. The e_lock-TRUE posit is 34.9 deg from the SYSNet-removed
direction, 54–81 deg from every template **[R]**, 5% larger in amplitude, and — decisively —
must have parallel component S_par = **−0.0076** along e_hat_lock **[R]**, i.e. anti-aligned,
while every template ell=1 projects POSITIVELY on e_hat_lock (cosines +0.47 to +0.86 **[R]**)
and the SYSNet-removed feature projects +0.0046 **[R]**. Keeping e_lock alive requires an
unmeasured systematic, larger than the entire locked excess, pointing where nothing measured
points, with its e_lock-axis sign REVERSED relative to every measured imaging direction.

### 3.4 The new decomposition: the refutation does not even need the contaminated perpendicular

My projection analysis (`review/d3_dispA_projection.py`) splits Gate-D into the 1-dof
e_lock-parallel test (the only axis where e_lock lives; sigma_par = 0.00191 from C_DESI
**[R]**) and the 2-dof perpendicular test:

| treatment | y_par **[R]** | z vs e_lock-true (+0.01057) **[R]** | z vs zero **[R]** | chi2_perp (2dof) / p **[R]** |
|---|---|---|---|---|
| headline (SYSNet) | −0.00165 | **−6.39** | −0.86 | 4.8 / 0.089 |
| PROTECTED strip-ell1 | +0.00293 | **−4.00** | +1.53 | 32.5 / 8.9e-08 |
| protected linear | +0.00160 | **−4.69** | +0.84 | 21.0 / 2.7e-05 |
| no-imaging | +0.00152 | **−4.73** | +0.80 | 21.1 / 2.7e-05 |
| raw double-corr (artifact) | +0.00775 | −1.47 | +4.05 | 10.7 / 4.8e-03 |

Read this table carefully; it is the whole dispute in one place:

- Under SYSNet, the perpendicular residual is CLEAN (p = 0.089) and the parallel test alone
  refutes e_lock-true at −6.4 sigma. Weakness: the tool could have eaten parallel signal
  (un-protected absorption toward e_lock >= 31%, unbounded above — see 4.4).
- Under the CERTIFIED protected tool — which provably cannot eat more than 1.1% of a real
  dipole — the parallel test STILL refutes e_lock-true at **−4.0 sigma**, while the imaging
  junk is quarantined in the perpendicular subspace where e_lock predicts nothing. Even
  inflating C_DESI by the frozen robustness factor f_temp = 1.69, the parallel deficit stays at
  −3.1 sigma.
- Under EVERY treatment, the observed parallel component is also consistent with zero
  (|z| <= 1.5). DESI shows no e_lock-aligned excess anywhere, by any tool, at any amplitude.

This is the strongest form of the refutation case, and it is mine, not the record's: **the
refutation survives the amputation of the contaminated perpendicular components**. It does not
rest on the 0.022-vs-0.0037 amplitude instability at all.

### 3.5 Is the "contaminated compass" argument quantitative or rhetorical?

3532c28e's claim "(292, -17) is largely WHERE THE IMAGING SYSTEMATIC POINTS" is **three-quarters
quantitative, one-quarter inference**:
- Quantitative legs: (i) the protected amplitude 7.4x D_kin is cosmologically absurd (no one,
  including the excess literature, posits a 2.2x-the-locked-excess dipole at (292,-18); CatWISE
  and NVSS see nothing like it); (ii) the template ell=1 amplitudes ~0.7–1.1 spanning dipole
  space reproduce exactly **[R]**; (iii) NEW, from this review: the un-cleaned (no-imaging) map
  catastrophically fails the project's own three-frame P2 fitness gate — z = 3.38 (ecliptic),
  3.54 (equatorial/cap), **14.73 (galactic)** vs the frozen 3.0 bar **[R]** — so the raw DESI
  sky is demonstrably imaging-systematics-laden at ell >= 2 independent of SYSNet, making
  imaging dominance at ell=1 the natural reading; (iv) what SYSNet removes (0.0181 @
  (292.5,-15.9)) sits 0.5–2.5 deg from the protected apexes.
- Inferential leg: the only DIRECT tie of the (292,-18) feature to imaging is SYSNet's own
  removal — the uncertified tool — because the LINEAR 5-template fit attributes only 0.0012 of
  ell=1 to the templates **[R]** (`linear_templates_remove`), 7% of the feature. The templates
  themselves point 24.6–47.5 deg away from (292,-18) **[R]**. So the specific direction
  attribution is SYSNet-circular; the amplitude-implausibility and unfitness legs are not.

Net: "DESI's ell=1 is imaging-confounded at the ~0.02 level" is solidly established;
"the systematic points at (292,-17)" specifically is plausible but partly circular. Neither
reading rescues e_lock (see 3.6).

### 3.6 No reading rescues the excess — the core asymmetry

Enumerate every reading of the protected vector:
1. **SYSNet trustworthy** -> headline stands: y = 0.0054, 1.15 sigma from zero (a clean null
   arm), parallel −0.86 sigma, Maha p = 2.2e-10 vs e_lock. Refutes.
2. **(292,-18) is imaging systematic** (the recorded reading) -> DESI's ell=1 error budget is
   broken; no certified verdict either way; **but** the parallel component (+0.0029) is then
   exactly the parallel tail of that systematic (S_noE projects +0.0029 on e_hat_lock **[R]**)
   — zero residual evidence for e_lock.
3. **(292,-18) is real** (cosmological or kinematic-mismatch) -> DESI sees a 7.4x-D_kin dipole
   76 deg from e_lock that IR and radio do not see -> e_lock is not a universal cosmic dipole
   (and survey-specific origin is conceded anyway, collapsing to reading 2).

In NO reading does DESI provide positive evidence for the locked excess. The strongest
pro-excess datum in the entire D3 record (raw, 16.4 deg) is a verified artifact (3.2). The
asymmetry is total: refute-or-uninformative, never support. **Whatever the disposition label,
the record must not present D3 as neutral.** A "weights controversy, nothing learned" framing
would be false: the third arm failed to confirm under every treatment, including a certified
signal-safe one, and the failure of confirmation is itself strong information at the arc level
(the pre-registered decisive arm did not deliver the predicted +0.0106 parallel signal — it
delivered +0.0029 ± 0.0019 at best).

---

## 4. The strongest pro-UNCLASSIFIED facts, addressed honestly

### 4.1 (a) The headline came through a demonstrably signal-unsafe weight — CONCEDED, with nuance

c2228a52's injection-recovery: un-protected linear reconstruction absorbs 9–31% (31% toward
e_lock at the excess amplitude, 10–20 deg apex bias) vs the frozen <= 5% bar **[T]**
(`desi_weightsys_signalsafety.json` VERDICT). I reproduce its template-geometry premise exactly
**[R]**. The recorded nuance is also correct: 31%/13 deg cannot turn a true e_lock dipole into
one 79 deg away. But the faithfulness-anchor failure (4.4) removes the upper bound on SYSNet's
absorption, so the headline parallel deficit (−6.4 sigma) cannot be certified — absorption of
a~0.6–1.0 of the parallel signal is unexcluded. **Does it break the directional refutation?**
For the headline route, yes (certification-wise). It does NOT touch the protected route, which
was built precisely to close this hole and is certified at <= 1.1% absorption.

### 4.2 (b) Treatment-instability of amplitude/joint-sigma — CONCEDED but immaterial to the branch

|D| swings 0.0037 <-> 0.0216 and the joint 2.68 <-> 4.47 sigma. True, reproduced **[R]**. But
the refutation branch never referenced the DESI standalone amplitude or the joint sigma; it is
the Mahalanobis vector test, which fires in every treatment (3.1), and the parallel-only
version fires in every treatment too (3.4). Amplitude instability is the reason the
*amplitude narrative* is uncertifiable; it is not the reason the refutation would be.

### 4.3 (c) The S10/A5 single-survey ell=1 degeneracy precedent — PARTIALLY CONCEDED

The precedent (6227378d; templates spanning dipole space make single-survey ell=1 claims
uncertifiable when the systematic amplitude is unbounded) is exactly on point — it is why the
protected measurement, although unbiased, measures sky+imaging ell=1 with no way to split them.
It blocks certification of ANY single-survey ell=1 claim, including this refutation. What it
does NOT do is erase the treatment-stable observation that no e_lock-aligned component exists
in any cleaning state of the map (3.4, 3.6) — absence of the predicted signal across the whole
treatment family is not a single-treatment ell=1 claim.

### 4.4 (d) Faithfulness-anchor failure — CONCEDED and double-edged

The linear un-protected proxy (0.0169 @ (291.3, -14.5) **[R]**) is 16.0 deg / 4.6x amplitude
away from the real SYSNet headline. So (i) the c2228a52 absorption numbers are only a LOWER
bound on SYSNet (kills headline certification, 4.1); but (ii) symmetrically, the linear
5-template evidence attributes essentially none of the big dipole to the public templates
**[R]**, so the "imaging systematic at (292,-18)" attribution is SYSNet-circular (3.5). This
fact cuts against BOTH camps' strong readings; net effect: pushes toward "cannot certify
either way" — i.e., toward UNCLASSIFIED.

### 4.5 The error-model self-refutation (the decisive pro-UNCLASSIFIED fact, found by me)

The protected excess is y = 0.0220 with excess/sigma_D = **4.67** under the frozen C_DESI
**[T]**(`step3_downstream`)/**[R]**; the no-imaging map fails the project's own P2 fitness gate
at z up to **14.7** **[R]**. A measurement that rejects its own noise model at ~4.7 sigma
cannot certify a p ~ 3e-10 exclusion of an external hypothesis: the missing systematic term
dominates the error budget. Quantitatively (my critical-inflation computation): adding an
isotropic systematic of only **0.0050 (headline) / 0.0084 (protected) / 0.0068 (others)** to
C_DESI raises the Mahalanobis p above 0.0027 **[R]** — and the demonstrated imaging-ell=1 scale
in this map is 0.018–0.022, 2–4x larger than what is needed to un-fire the gate. Once the
~0.022 systematic is conceded (which the recorded UNCLASSIFIED reading itself does, and which
readings 2/3 of 3.6 force), the honest replacement for "p = 3e-10" is the prior probability
that a free-direction systematic of that size cancels the parallel e_lock signal to within the
observed band: cos(theta) in [−0.41, −0.25], i.e. **~8–17% under an isotropic direction prior**
(less, but not negligibly less, under a template-informed prior) **[R]**. The certified content
of the refutation is therefore ~2 sigma-equivalent — below the branch's own >= 3 sigma bar.
**This is exactly why the refutation case fails**: not because any number is wrong, not because
the direction result is unstable, but because the conceded systematic's directional freedom is
large enough to absorb a −4 sigma parallel deficit at the ~1-in-6 to 1-in-12 level, and a
1-in-10-ish coincidence cannot be recorded as a >= 3 sigma refutation.

### 4.6 The symmetry test (discovery-side mirror)

If the certified protected tool had returned 0.022 @ e_lock (instead of 76 deg away) with
excess/sigma_D = 4.7, would this project have recorded DISCOVERY-CANDIDATE? Unquestionably
not — it would have said "the arm's ell=1 is dominated by something outside the noise model;
the apparent confirmation is uncertifiable" (the entire S9–S12 history is precisely this
refusal). Equal dignity for the refutation branch (A11's own phrase) cuts both ways: a
refutation computed against a self-refuted error model gets the same treatment. This argument
closes the case: NOT-CONFIRMED cannot stand as a certified verdict without applying a lower
evidentiary standard to refutation than to discovery.

---

## 5. What the frozen pre-registration legally supports

- The refutation branch (A11 §3, confirm-item 4): "DESI **fitness-clean** but Mahalanobis
  d = y_DESI − B_DESI·E_lock vs chi2_3, **p < 0.0027**". At D3 both premises held mechanically:
  fitness-clean PASS (P2 z = 0.10/1.04/1.68 **[T]** `desi_gate_fitness.json`, reproduced
  **[R]**) and p = 2.2e-10. **The branch fired legally; nothing in the frozen table was
  violated at firing time.** The signal-safety finding does NOT retroactively falsify the
  fitness-clean premise — fitness is an ell>=2 P2 test that removes-and-discards the dipole by
  construction (`desi_gate_fitness.py`) and so certifies nothing about ell=1. What c2228a52
  falsifies is an UNSTATED measurement-model premise (the catalog weight is ell=1-unbiased)
  that the branch necessarily relies on. Note also: the D2 injection-recovery gate never had
  WEIGHT_SYS in the loop (verified: no reference in `desi_gate_injrec.py` **[R]**) — the weight
  was a fixed input, so the pre-unblind gate system structurally could not have caught this.
  The post-unblind signal-safety test is injection-recovery-class evidence, which CLAUDE.md
  §3.4 and the arc's S10/S12 + cosmo-fow precedents place ABOVE a mechanical verdict.
- Per-treatment legality of a refutation firing today: headline — fitness-clean PASS but tool
  fails the (precedent-frozen, S10/S12) 5% signal-safety bar -> uncertifiable; protected
  strip-ell1 — fitness-clean PASS **[R]** (z = 0.08/1.05/1.64; protection changes only ell=1
  and fitness is ell=2) and tool CERTIFIED, but the C_DESI error model is self-refuted at 4.7
  sigma (4.5) -> uncertifiable; no-imaging — FAILS fitness (z 3.4/3.5/14.7 **[R]**) ->
  UNCLASSIFIED-by-unfitness per §3.7/A11 decision 8, cannot legally fire any branch. Every
  route is broken exactly once. (New finding of this review: the fitness status of the
  non-SYSNet treatments had never been computed.)
- With the refutation's certification withdrawn, the un-protected headline outcome is
  T_A11 = 2.68 sigma — **outside PRELIM's T in [3,5) clause**; PRELIM's robustness clause
  (any variation < 4 sigma) fired at D3 and was correctly flagged as a dual-fire with
  under-specified precedence (caveat-5, `desi_d3_joint_unblind.json`). A 3-arm "PRELIM"
  built on the contested DESI vector inherits the same uncertifiability; SYSTEMATIC-DOMINATED
  cannot fire post-unblind (it is defined pre-unblind-only). **The frozen table therefore has
  no legal bin for this outcome except the mandatory UNCLASSIFIED hatch** — the hatch exists
  precisely for "premises-of-measurement broken post-unblinding", and using it (rather than
  inventing a category or quietly keeping the branch) is the anti-pattern-table's own
  instruction (§6: no-post-hoc-category-creation). The 6d802196 freeze had already bound the
  protected recompute to NO-VERDICT-RE-FIRE and dual-review routing, which is what happened.
- The downgrade chain is procedurally clean: c2228a52 supersedes 76062485's caveat-1
  cite-forward (no mutation), 3532c28e confirms-and-sharpens c2228a52, all committed locally,
  no push, no paper — consistent with §5/§6 supersession discipline.

---

## 6. What a publication could claim under my recommended disposition (UNCLASSIFIED, sharpened)

MAY claim:
1. The locked 2-arm IR+NVSS common excess (|E| = 0.0106 @ (224.75, 19.16), joint 5.17
   sigma carried) remains a PRELIM — unconfirmed, unrefuted (`f3ad0dc8`).
2. The pre-registered DESI third arm **failed to confirm**: under every self-consistent weight
   treatment (DESI-standard SYSNet weights; certified dipole-protected re-weighting; no imaging
   weight), the DESI dipole lies 74–79 deg from the locked excess direction, and the
   e_lock-parallel component of the DESI excess is +0.0029 ± 0.0019 or less against a predicted
   +0.0106 — at most 28% of prediction, consistent with zero. State plainly that no treatment
   yields any positive evidence for the excess.
3. A methodological discovery with field-level value: DESI DR1 QSO catalog imaging weights
   (WEIGHT_SYS) are not dipole-safe — un-protected template regression absorbs 9–31% of an
   injected ell=1 (10–20 deg apex bias), while an ell>=2-only (dipole-protected) version
   retains 97–104%; and the DR1 QSO map carries a ~0.018–0.022 ell=1 + strong P2 imaging
   structure (galactic P2 z ~ 15 un-cleaned) that no linear 5-template model reproduces. Any
   future Ellis-Baldwin test on DESI must treat the catalog weight as part of the estimator
   and injection-validate it.
4. That the frozen refutation branch fired mechanically (Mahalanobis p = 2.2e-10), and why its
   certification was withdrawn (the three-routes-each-broken-once analysis), as a worked
   example of the discipline operating as designed.

MUST NOT claim:
- Any p-valued refutation of the excess from DESI (the 1e-10..1e-9 Mahalanobis numbers may be
  reported only as uncertified mechanical values with the systematic caveat attached).
- Any DESI standalone dipole amplitude as a physical measurement (the 0.0037 and 0.0216 are
  treatment-dependent; A12 already barred standalone-amplitude claims).
- "DESI confirms" anything about the raw/weights-off direction (verified artifact).

MUST disclose: the A11 decision-12 text verbatim (IR+NVSS pre-seen; frozen before DESI
acquisition; arXiv:2606.00551 pre-seen at field level); the c_WISE = 0.221 full-vector Gate-D
form; the carried-leakage M2 treatment; the dual-fire precedence flag (caveat-5); the
signal-safety bar's provenance (S10/S12 precedent, applied to the catalog weight post-hoc
because the pre-unblind gate system structurally could not test it); the freeze-auditability
nuance from §2.2; and that the protected-recompute within-session freeze ordering is
self-attested (git certifies only the commit-level ordering).

If Edo prefers the refutation flavor to survive in the headline: the maximum defensible
formulation is "NOT-CONFIRMED (uncertified): the pre-registered confirmation test failed in
every treatment; a certified refutation is blocked by DESI's own imaging-ell=1 systematics" —
i.e., NOT-CONFIRMED as a description of the *confirmation attempt's outcome*, never as a
certified exclusion of e_lock. I recommend recording this sentence inside the UNCLASSIFIED
finding rather than re-labeling the verdict, to avoid post-hoc category creation.

---

## 7. Open questions only Edo can rule on

1. **Disposition label**: accept UNCLASSIFIED-with-sharpened-record (my recommendation), or
   adopt the "NOT-CONFIRMED (uncertified)" hybrid headline of §6 — a presentation choice, not
   a statistical one; the underlying claims are identical.
2. **Arc continuation**: A11 decision 11 pre-registered a DR2 same-estimator extension only for
   the PRELIM-STRONG bin (never fired). Pursuing a DESI-DR2-with-protected-weights arm (now
   that the weight pathology is understood, e.g. with the strip-ell1 pipeline pre-registered
   from the start and an explicit imaging-ell=1 budget gate) would need a NEW pre-registration
   — is that wanted, or does the arc close at the 2-arm PRELIM?
3. **The 5% signal-safety bar's standing**: it was frozen in S10/S12 for estimator-level
   corrections and applied here to the catalog weight by class-analogy after unblinding. Edo
   should ratify (or not) that analogical application as arc policy, since the entire downgrade
   hangs on it.
4. **Brain hygiene**: 6d802196's fragile retrievability (§2.2) — re-tag/pointer memory?
   Also: `weights_decision.md` sits untracked at repo root; commit, move under `state/`, or
   discard?
5. **Whether to spend compute on closing the last loophole**: a DESI-mock end-to-end test of
   actual SYSNet (not the linear proxy) absorption — the one measurement that would bound the
   headline route's absorption and could, in principle, re-certify the headline parallel
   deficit (−6.4 sigma) as a real refutation. This is the single computation that could still
   flip the disposition to a certified NOT-CONFIRMED; it requires reconstructing the DESI
   SYSNet training, which is heavy but not impossible.

---

## Appendix: file/figure inventory used

Committed claims: `state/desi_d3_joint_unblind.json` (`f5d039e`),
`state/desi_d3_protected_recompute.json` (`af02467`), `state/desi_d3_diagnostic.json`,
`state/desi_weightsys_signalsafety.json` (`f3e90e5`), `state/desi_gate_fitness.json`,
`state/desi_gates_summary.json`, `state/desi_gate_cwise.json`, `state/desi_gate_leakage.json`
(`35db1e7`), `state/A11_PREREGISTRATION_FROZEN.md` (`99d80eb`),
`state/A12_PREREGISTRATION_AMENDMENT.md` (`b660aac`), `state/finalize_obs.json`,
`review/fable5_nulls.npz`, `state/logs/desi_nulls/nulls_220001_10000.csv`. Primary data:
`state/desi_parsed.npz`, `data/desi/QSO_mapprops_*.fits`. Transcript: `weights_decision.md`
(untracked). Brain (read-only): 0ac4f578, f3ad0dc8, 0d7db6a7, bf1c0c10, a95dfc80, 76062485,
c2228a52, 3532c28e, 6d802196, 745da718, 2f1669b0, 6227378d (cited). Figures viewed:
`state/figures/d3_joint_unblind.png`, `d3_protected_recompute.png`,
`desi_weightsys_signalsafety.png` (gitignored; filesystem mtimes only). My outputs:
`review/d3_dispA_rederive.py/.json`, `review/d3_dispA_projection.py/.json`,
`review/d3_disposition_A.md` (this file).
