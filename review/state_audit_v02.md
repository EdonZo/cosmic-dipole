# State Audit — paper/draft.md v0.2 (commit 00ff745)

**Auditor role:** independent state audit, fresh isolated context, per CLAUDE.md §3.10.
Distinct from adversarial review: this is a *mechanical* re-derivation of every quoted number
from on-disk artifacts, SHA256 re-hashing, `git diff` of frozen constants, test execution,
figure regeneration, and fix-closure verification of the v0.1→v0.2 diff (`d65b3e8`→`00ff745`).

**Isolation held:** Brain read-only (pre-flight recall + stats only; zero writes). No
`brain_remember`, no `brain_update`. No edits to `paper/`, `cosmic_dipole/`, `scripts/`,
`state/*.json`, `data/`, or any manifest. The only artifact of this audit is this file. Figure
regeneration re-ran committed render scripts and re-hashed; all outputs returned bit-identical
(nothing changed on disk). Advisory only.

**Audited at HEAD `00ff745`.** Mandate: (1) number-vs-prose on every quantitative claim, with
emphasis on text edited in the v0.1→v0.2 diff; (2) closure of all 13 review items without
collateral damage; (3) mechanical layer (SHA256s, frozen-core byte-identity, tests, figures,
constant-invocation); (4) framing spot-check (PRELIM governs, disclosures present, no claim
strengthened).

---

## Check 1 — NUMBER-VS-PROSE (special attention to v0.2-edited text)

Method: direct reads of `finalize_results.json`, `joint_unblind_results.json`,
`x_alpha_dkin_a3.json`, `survey_meta.json`, `fitness_s9.json`, `fitness_a4.json`,
`s12_fitness.json`, `racs_leakage.json`, `racs_acquire_integrity.json`, the four manifests, and
the four prior reviews; plus independent arithmetic in a throwaway shell.

### 1A. New / edited numbers in v0.2 (the high-risk set)

| Draft claim (v0.2) | On-disk / re-derived | Verdict |
|---|---|---|
| §3.1 Quaia `z_ecl = 52.5`, `z_gal = 286` | fitness_s9.json quaia 52.465 / 286.266 | ✓ |
| §3.1 Quaia uncorrected `61 / 328` | fitness_a4.json quaia 61.419 / 328.004 | ✓ |
| §3.1 Quaia `z>1.0` cut → 361,552 sources | fitness_s9.json quaia n_sources 361552 | ✓ |
| Abstract Quaia "galactic residual z ≈ 286" | 286.27 | ✓ |
| §7.1 Quaia "755,850; 493,549 (sel-fn masked); 361,552 (z>1)" | manifest hdu1_rows 755850 / published 755850; survey_meta 493549; fitness_s9 361552 | ✓ (F1 fixed) |
| §7.1 Quaia f_sky 0.685 | fitness_s9 / survey_meta 0.68492 | ✓ |
| §2.3 α note: CatWISE median 1.122 vs mean 1.230, +3.2% D_kin, ≲0.1σ | x_alpha_dkin_a3 median 1.122 / mean 1.2301; re-derived ΔD_kin = +3.15%; fable5 §1 "+3.2% … ≲0.1σ" | ✓ (C3) |
| §6.2 IR clustering: pinned `C₁ = 0.91×10⁻⁶`; "5.30σ raw → ~4.3–4.8σ" | fitness_s9 clustering_source C₁=0.91e-6; fable5 §5b "5.26σ … toward ~4.3–4.8σ" | ✓ (see NIT-1) |
| §6.2 radio σ band "1.41–2.26" | finalize STEP4 1.4127 / 2.2603 | ✓ |
| §4.1 IR raw apex "5.0° from Secrest (238.2,28.8)" | re-derived sep = 4.955° → 5.0° | ✓ (F3 fixed) |
| §4.1 clip floor "4.26σ" | norm.isf(1e-5) = 4.2649 → 4.26; finalize clip_floor 4.26489 | ✓ (F4 fixed) |
| §4.2 NVSS direct dec ℓ=1 "~0.3 D_kin (~1.3×10⁻³)" | 0.3×0.004431 = 0.00133; racs review §2 "~0.3 D_kin" | ✓ (C5) |
| §5 RACS "leak/β ≈ 0.78" (own voice) | racs_leakage L/β_dec = 7.311e-3/9.415e-3 = 0.776 → 0.78 | ✓ (F5 fixed) |
| §5 "~0.06–0.11 for a dec-symmetric mask" | racs review §1b "~0.06–0.11 for CatWISE" | ✓ |
| §5 RACS in-data direct-ℓ=1 "order 6.5 D_kin (model-dependent)" | racs review §1b "~6.5 D_kin" | ✓ |
| §3 "P₄(galactic) z = 19.1"; "L = 0.30–0.36 D_kin under P₂→P₂+P₄" | A8 review: P4(gal) z=19.1; "robustly 0.30–0.36 D_kin across bases" | ✓ (C4) |
| Abstract P(agree)≈0.40, LR≈11; shared-LSS structural limit named | finalize STEP5 0.3996 / 11.73; §6.2 carries it | ✓ (P5) |
| Abstract / §5 RACS 1.69× D_kin, 98% co-linear, 1.9° from SCP | racs_leakage 1.6870; cos 0.98137; 180−178.122=1.88° | ✓ |

### 1B. Carried-forward headline numbers (re-confirmed unchanged from v0.1)

IR `D = 0.01689`, excess `T = 0.01150 = 1.78 D_kin`; band raw [5.30..5.82]σ / carried
[4.71..4.98]σ (empirical gen-χ KS p 0.6478 PASS, analytic KS p 0.0 FAIL, POT 5.82/4.89,
direct-MC raw 0/10⁶ carried 2/10⁶ → 4.53/4.33 95%CL); D1 IR 0.01689 vs 0.01691 (Δ 1.98e-4, tol
2.90e-3, apex 0.67°); NVSS 0.01530 @ (227.7,32.8), σ 2.26, apex err 20.5°; apex sep 8.0° (raw
14.8°), excess-sep 19.7°/9.3°; amplitude ratio 1.07 debiased (raw 0.98), kin pred 1.46; IR
leakage L=2.31e-3 @ (284.5,−14.9), 0.75 σ_D / 0.36 D_kin; RACS L=7.31e-3 @ (302.8,−25.3),
1.25 σ_D / 1.69 D_kin, indep-perp 1.40e-3. **All match finalize/joint/leakage JSONs to quoted
precision.** (These were exhaustively re-derived by `draft_review_v01.md` §1.1; I re-confirmed
the subset touching v0.2 edits and found no drift.)

**Number-vs-prose verdict: PASS.** Every quantitative claim — including all v0.2-edited text —
resolves to an on-disk artifact at the quoted precision. Two immaterial observations recorded
as NIT-1/NIT-2 below; neither is a discrepancy in the audited sense.

---

## Check 2 — FIX-VERIFICATION (13 items closed, no collateral damage)

### Required (6)

| # | Item | Closed in v0.2 | Verified |
|---|---|---|---|
| 1 | **C1** Quaia disposition | new §3.1 (lines 361–383) + §2.7 parenthetical (300–302) | ✓ numbers match fitness_s9/a4/s12; "≥2 surveys rests on CatWISE+NVSS" added |
| 2 | **F1** §7.1 Quaia row 493,549→split | line 668: "493,549 (sel-fn masked); 361,552 (z>1)" | ✓ both counts on disk |
| 3 | **F2** §7.1 SHA re-scope | lines 674–679: state audit scoped to 5 pre-RACS files; RACS recorded at acquisition + re-verified at v0.2 | ✓ + I independently re-hashed RACS = manifest match |
| 4 | **§3** "not achievable"→"by template-based cleaning" + forward-model path | lines 333–341 | ✓ over-absolute claim qualified; forward model named as open question |
| 5 | **P2** "current radio"→"examined here" + LoTSS untested | abstract (63–69) + §5.2 (575–583) | ✓ |
| 6 | **C6** citations 2509.16732 + 2511.00822 | refs lines 811–814 | ✓ both present; both quoted in §6.2 |

### Strongly recommended (7)

| # | Item | Closed | Verified |
|---|---|---|---|
| 7 | **C2** §6.2 IR clustering-budget paragraph | lines 619–628 | ✓ (NIT-1 on anchor) |
| 8 | **C3** §2.3 mean-vs-median α | lines 236–243 | ✓ +3.15% re-derived |
| 9 | **P1** "methodologically independent re-analysis" | §6.1 line 593 ("same catalog and mask") | ✓ |
| 10 | **P4/P5** abstract pre-seen clause + shared-LSS named | abstract 54–64 | ✓ |
| 11 | **F3/F4** 4.9°→5.0°, 4.27σ→4.26σ | §4.1 lines 396/404 | ✓ both re-derived |
| 12 | **F7/C4/C5/3.2a** NVSS dec circularity; P4 z=19.1 + basis-robust; NVSS direct ℓ=1; RACS lower-bound | §4.2 (435–445), §3 (326–328), §5 (518–520) | ✓ all four present, numbers match reviews |
| 13 | **F5/F6/C7/repro** leak/β 0.78; header HEAD; review ordering+dates; Fig-5 log note + figures-not-in-repo; "survives"→"is measured at" | header (19–20), §7.2 (683–693), §7.3 (696–720), Figures (784–790), §1.3 (137) | ✓ |

**Collateral-damage sweep:**
- Section cross-refs: new §3.1 introduces no renumber collision (§3 has no prior §3.x); every
  in-paper ref (§1.2, §2.2–2.7, §3.1, §6.2, §6.4, §7.3) resolves. §3.3/§3.7/§3.9/§3.10/§9.3/§9.7
  are CLAUDE.md refs inside `<!-- src -->` comments, not paper sections — correct.
- Figures: 5 captions, all 5 referenced in body (Fig1 §2.7, Fig2 §4.2, Fig3 §5, Fig4 §4.1/4.2,
  Fig5 supplementary). No orphans; numbering unchanged.
- New citations (2509.16732, 2511.00822) both land in the reference list and are both invoked.
- No `<!-- src -->` pointer added in v0.2 references a missing file/memory (spot-checked
  fitness_s9, fitness_a4, racs_leakage, x_alpha_dkin_a3, fable5 §1/§5b, A8 review, racs review).

**Fix-verification verdict: PASS.** All 13 items genuinely closed; no broken cross-reference,
orphaned caption, or meaning-changing collateral edit.

---

## Check 3 — MECHANICAL

| Check | Result | Verdict |
|---|---|---|
| Frozen core `git diff c751981..00ff745` (estimator.py, constants.py, sky.py, nulls.py) | 0 / 0 / 0 / 0 lines | ✓ byte-identical **through HEAD 00ff745** |
| CatWISE catalog SHA256 (re-hashed on disk) | `1fc8bcfc…14605d` = manifest | ✓ |
| CatWISE mask SHA256 | `fcacb23a…ab6131` = manifest | ✓ |
| Quaia catalog SHA256 | `efeda9ae…a2acb0` = manifest | ✓ |
| Quaia selection-function SHA256 | `f6668499…edd7d` = manifest | ✓ |
| NVSS SHA256 | `360e2c7e…29fe5d3` = manifest | ✓ |
| RACS `galcut.dat.gz` SHA256 (the v0.2 re-hash claim, F2) | `1764a934…df4173` = manifest + racs_acquire_integrity | ✓ |
| Test suite | **29 passed** (2 deprecation warnings, non-fatal) | ✓ 29/29 |
| Fig 1 `fig_significance_vs_x.png` regen | SHA256 unchanged | ✓ bit-identical |
| Fig 2 `fig_apex_map.png` regen | SHA256 unchanged | ✓ bit-identical |
| Fig 3 `fig_leakage_budget.png` regen | SHA256 unchanged | ✓ bit-identical |
| Fig 4 `fig_null_tail.png` regen | SHA256 unchanged | ✓ bit-identical |
| Constant-invocation: BETA, CMB apex, Nside cited by producing code path | confirmed by prior state audit (PART A) + frozen-diff=0 | ✓ |

All **6** on-disk data files (5 pre-RACS + RACS) independently re-hashed this session and match
their manifests exactly — this both confirms §7.1's table and substantiates the F2 fix's
specific claim that RACS was re-verified against its manifest at v0.2.

**Mechanical verdict: PASS.**

---

## Check 4 — FRAMING SPOT-CHECK

| Check | Finding | Verdict |
|---|---|---|
| PRELIM governs | header, abstract (28), §1.3 (137), §4.3 (475), §6.1 (600), §7.4, closing note — all retain PRELIM | ✓ |
| "consistent with / never confirms" language rule | respected throughout; §6.1 restates it explicitly | ✓ |
| 6 mandatory disclosures present | "Mandatory disclosures" §, items 1–6 all present (lines 746–762) | ✓ |
| New abstract disclosures | pre-seen-arms clause (57–58) + shared-LSS structural limit (54) added | ✓ |
| No v0.2 edit strengthened a claim | full diff inspected: every substantive edit *weakens* or adds caveat (Quaia failure, forward-model open question, "examined here", same-catalog qualifier, IR clustering sensitivity, NVSS circularity); RACS edits strengthen the *disqualification*, not the dipole claim; rest are neutral numeric corrections (5.0°, 4.26σ) | ✓ |
| Closing-note claim "no number, verdict, or claim was strengthened" | confirmed against diff | ✓ |

**Framing verdict: PASS.**

---

## Non-blocking observations (NITs — not discrepancies)

- **NIT-1 (§6.2 anchor).** The "~4.3–4.8σ" clustering-budget band was estimated by the
  verification review (`fable5_june_9.md` §5b) relative to *its own* 5.26σ IR central; the v0.2
  draft re-attributes it to the finalized **5.30σ raw** central without re-deriving. The
  difference (5.26 vs 5.30, 0.04σ) is far inside the band's own order-of-magnitude precision
  ("factor-2 C₁ ≈ −0.2σ, factor-3 ≈ −0.5σ"), and the draft correctly frames it as the review's
  *estimate*. Immaterial; no action required.
- **NIT-2 (§7.2 under-statement).** The draft claims the frozen core is byte-identical
  "through … the v0.1 draft commit (`d65b3e8`)." I verified it actually holds **through HEAD
  `00ff745`** (`git diff c751981..00ff745` = 0 lines on all four files). The draft is thus
  conservative, not wrong — the true invariance extends one commit further than claimed. Could
  be tightened at next touch; not a defect.
- **NIT-3 (semantic label, §3.1).** "uncorrected: 61/328" denotes the A4 gate *without*
  clustering-aware null inflation (`fitness_a4.json`), vs the clustering-aware Session-9 nulls
  (`fitness_s9.json`, 52.5/286). Both numbers are on disk and correctly attributed; the word
  "uncorrected" refers to the null-variance treatment, not the density residual. Unambiguous in
  context.

---

## FINAL RULING

**CLEARED FOR PUBLICATION DECISION.**

No blockers. Every quantitative claim in v0.2 — including all text edited in the
`d65b3e8`→`00ff745` diff — re-derives from on-disk artifacts at the quoted precision. All 13
review items are genuinely closed with no collateral damage. The mechanical layer is clean: the
frozen estimator core is byte-identical through HEAD, all six data-file SHA256s re-hash to their
manifests (RACS re-verified this session, substantiating the F2 fix), the suite passes 29/29,
and Figures 1–4 regenerate bit-identically. PRELIM governs throughout, all six mandatory
disclosures plus the two new abstract disclosures are present, and no v0.2 edit strengthened any
claim — the revision is strictly clarifying and caveat-adding, as the closing note asserts.

The three NITs are immaterial (an estimate-anchor rounding, a conservative under-statement of an
invariance that actually holds further than claimed, and a self-consistent semantic label).
Whether to publish remains the user's separate decision; from a state-integrity standpoint the
v0.2 draft faithfully represents the on-disk record.

*State audit complete. Read-only; no Brain memory written; no draft or pipeline file modified.
The only artifact of this audit is this file.*
