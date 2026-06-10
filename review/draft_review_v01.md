# Adversarial Review — paper/draft.md v0.1 (commit d65b3e8)

**Reviewer role:** independent referee, fresh context, per CLAUDE.md §3.9. I did not write this
draft and did not build the pipeline. Mandate: claim-by-claim provenance verification,
framing (over- and under-claims), the science narrative (§3 ℓ=1 degeneracy, §5 RACS
termination, shared-LSS weighting), completeness vs the Brain record and the four prior
reviews, and figure reproducibility.

**Isolation held:** Brain read-only (recall/stats only, zero writes). No edits to the draft,
`cosmic_dipole/`, `scripts/`, `state/*.json`, or `data/`. My only writes are this file. The
figure-regeneration test re-ran the committed render scripts; all five outputs were verified
**bit-identical** to the pre-existing PNGs (SHA256 compared before/after; nothing changed).

**Audited at HEAD `d65b3e8`** (the draft commit). Note: the draft header says "Code at git
HEAD `6801ebb`" — that is the last *analysis* commit; the draft itself lands one commit later.
I verified the byte-identical-core claim through `d65b3e8` directly (below), so the claim
survives, but the header should say so. Untracked working-tree files
(`scripts/desi_power_calc.py`, `state/desi_power_calc.json`) post-date the draft and are not
part of the reviewed record.

---

## 1. Claim-by-claim verification (mandate item 1)

I re-derived or re-read from disk every headline number in the abstract and §4–§5, plus the
§2.3 nuisance table and the §7 reproducibility claims — 40+ numbers spot-checked, well past
the ≥20 mandate. Method: direct reads of the recorded JSONs (`finalize_results.json`,
`joint_unblind_results.json`, `x_alpha_dkin_a3.json`, `x_alpha_dkin.json`, `sR2_results.json`,
`sR3_results.json`, `racs_leakage.json`, `s13_leakage.json`, `s12_fitness.json`,
`fitness_s9.json`, `survey_nulls_results.json`, `racs_acquire_integrity.json`,
`racs_fitness_vs_cut.json`, `survey_meta.json`, manifests) plus independent arithmetic
(separations, ratios) in a throwaway shell.

### 1.1 Verified exactly (selection)

| Draft claim | On-disk value | Verdict |
|---|---|---|
| IR `D = 0.01689`, apex (243.3°, 26.7°) | 0.016888116, (243.262, 26.681) | ✓ |
| IR excess `T = 0.01150 ≈ 1.78 D_kin` | 0.01150155; 0.01150155/0.00646995 = 1.778 | ✓ |
| σ raw **5.30** / carried **4.71** (empirical gen-χ, KS p = 0.65 PASS) | 5.3024 / 4.7118; ks_p 0.6478 | ✓ |
| POT 5.82 / 4.89; analytic 5.59 / 4.98 (KS p = 0.0 FAIL) | 5.8152/4.8903; 5.5931/4.9785; 0.0 | ✓ |
| Direct-MC: raw 0/10⁶, carried 2/10⁶; ≥4.53 / 4.33 (95% CL) | 0, 2, 4.5264, 4.3261 | ✓ |
| Escalation trigger "lower-edge ≈ 4.98σ" | analytic carried 4.9785 (matches `f3ad0dc8`) | ✓ |
| D1: IR quad 0.01689 vs ML 0.01691, Δvec 2.0×10⁻⁴ (tol 2.9×10⁻³), apex 0.67° | 0.0168881/0.0169077, 1.98×10⁻⁴, 2.896×10⁻³, 0.6687 | ✓ |
| D1 radio: 0.01530 vs 0.01533, apex 0.26° | 0.0152978/0.0153329, 0.2607 | ✓ |
| NVSS D = 0.01530, apex (227.7°, 32.8°), D_kin 0.00443, excess 2.65 D_kin, σ = 2.26, p = 0.012, apex err 20.5° | all exact (excess/D_kin = 2.648; frac_ge 0.0119) | ✓ |
| NVSS fitness z_dec = 0.21, z_gal = 0.37 | 0.2142 / 0.3707 | ✓ (but see F7) |
| Apex sep 8.0° (raw 14.8°); excess-sep 19.7° raw / 9.3° corrected | 8.026 / 14.796 / 19.663 / 9.273 | ✓ |
| Combined apex err 22.4°; DISAGREE only beyond 37.4° | 22.417 / 37.417 | ✓ |
| P(agree\|real) = 0.40; P(\|syst, kinematic pull) = 0.034; LR = 11.7; radius/axis factor 1.510 | 0.39961 / 0.03407 / 11.7275 / 1.50959 | ✓ |
| Amplitude debiased IR 0.01113 / radio 0.01043, ratio 1.07 (raw 0.98), kinematic pred 1.46 | 0.011131 / 0.010427 / 1.0675 / 0.98016 / 1.46008 | ✓ |
| IR leakage L = 2.31×10⁻³ toward (284.5°, −14.9°); 0.75 σ_D; 0.36 D_kin | 2.30786×10⁻³, (284.51, −14.90), 0.7516, 0.3567 | ✓ |
| IR apex-shift 7.1° toward radio; leakage frozen pre-radio | 7.105; git ordering verified by the Fable-5 review (S13 commit < R1 download) | ✓ |
| RACS L = 7.31×10⁻³ toward (302.8°, −25.3°); 1.25 σ_D; 1.69 D_kin; 1.9° from SCP | 7.31102×10⁻³, (302.83, −25.25), 1.2512, 1.6870, 180−178.122 = 1.88° | ✓ |
| RACS 98% co-linear with NVSS axis; sep 11.1°; indep perp 1.40×10⁻³ = 0.24 σ_D / 0.32 D_kin | cos = 0.98137, 11.077°, 1.4046×10⁻³, 0.2404, 0.324 | ✓ |
| RACS z_dec = 4.92 (z_gal = 0.90); cut-scan 4.90/4.51/3.74 at 15/12/10 mJy | 4.9170 / 0.8952; 4.8985/4.5134/3.7443 | ✓ |
| RACS x = 0.865 ± 0.002 ± 0.017, D_kin 0.00433; var/mean 1.08; injrec \|z\| = 2.21, apex 2.97° | 0.86468, 0.00183, 0.01742, 0.0043329; 1.0829; 2.2142, 2.9698 | ✓ |
| RACS footprint −84° < dec < +29°; 2,123,638; 435,048 (S>15, \|b\|>10); 424,733 excised | −84.68/+29.13; all three counts exact | ✓ |
| CatWISE x = 1.529 ± 0.0013 ± 0.025; α median 1.122 (mean 1.23, σ 0.59); D_kin 0.00646 ± 0.0011; pre-A3 x ≈ 1.76 | 1.52913, 0.00128, 0.02466; 1.122/1.2301/0.5856; 0.0064641 ± 0.0011057; 1.7551 | ✓ |
| NVSS x = 0.910 ± 0.002 ± 0.023, D_kin 0.00443 ± 0.0002; Quaia x = 1.496 ± 0.002 ± 0.064, α 1.36, D_kin 0.00682 ± 0.0011 | all exact (`sR2`, `x_alpha_dkin_a3`) | ✓ |
| Fitness 15–17σ CatWISE post-cleaning | z_ecl 15.116, z_gal 17.411 | ✓ |
| KS p = 0.62 (CatWISE) / 0.57 (Quaia) real-mask nulls | 0.6223 / 0.5681 | ✓ |
| −6.0% E(B−V) full-deprojection bias; A6/A7 zero-bias injrec | Brain `6227378d` / `a0c26117` | ✓ |
| Forecast flat 4.4–4.9σ over x ∈ [1.5, 2.0] | `survey_nulls_results.json` forecast_curve: 4.932 → 4.43 | ✓ |
| Dataset SHA256 prefixes + counts (CatWISE 1,355,352 / 1,351,499 / f_sky 0.493; NVSS 1,773,484 / 345,187; Quaia 755,850) | manifests + Brain pins | ✓ |
| Radio σ band 1.41–2.26 under overdispersion; Tiwari & Nusser ~60% z<0.1 | `finalize STEP4` | ✓ |
| Disclosures 1–6 carried "verbatim" from A10 close-out | diffed against `paper/A10_closeout_note.md` — verbatim | ✓ |
| §5.1/§5.2 "verbatim publication paragraphs" | diffed against `racs_disqualification_review.md` §4 — verbatim | ✓ |
| Clip floor superseded; floor value = norm.isf(10⁻⁵) | 4.264891 — but see F5 | (✓) |
| Stouffer ~5.5σ not claimable | `state_audit.md` Dispute 4 (Z = 5.55) | ✓ |
| Seeds 60001/2/3, 700001/800001, 900001, 424242 | memories + `finalize_obs.json` + RACS review | ✓ |
| A10 frozen before RACS acquisition; T_A10 and RACS dipole never computed | git order 16a44f8 < 68560cc; `racs_leakage.json` / `sR3_results.json` `dipole_computed: false` | ✓ |

The quantitative core of the paper is **real and bit-faithful to the record**. Now the
mismatches.

### 1.2 Mismatches found (claim vs disk)

**F1 — §7.1 Quaia row: "493,549 (z>1, sel-fn)" is WRONG.** 493,549 is the masked,
selection-function-weighted count *before* the frozen z>1.0 cut (`survey_meta.json`,
S6-era). The z>1 count is **361,552** (`fitness_s9.json` quaia.n_sources; Brain S9: "493,549
→ 361,552, removed ~27%"). The table conflates two different selections. Fix the label
(either "493,549 (sel-fn masked); 361,552 (z>1)" or just the z>1 number).

**F2 — §7.1 "All five primary dataset SHA256s were independently re-verified … by the state
audit" is a provenance misattribution.** The state audit ran at HEAD `87f3cf1`, *before RACS
existed*; its "ALL 5 MATCH" covers CatWISE catalog+mask, Quaia catalog+selfunc, NVSS — not
RACS. The RACS SHA256 in the table comes from the acquisition's own
`racs_acquire_integrity.json` (self-recorded) and was never independently re-verified by any
review (the RACS disqualification review worked from `racs_parsed.npz`). Placed directly
under a 4-row table that includes RACS, the sentence claims an independent verification that
did not happen. Fix: scope the audit's verification to the five pre-RACS files and state the
RACS SHA's actual provenance (or independently re-hash it, which takes one command).

**F3 — §4.1 "4.9° from the Secrest-2021 apex": the actual separation is 4.96° → "5.0°".**
Computed from the recorded raw apex (243.262, 26.681) vs (238.2, 28.8). "4.9" floors instead
of rounds. Trivial, but this is a number a referee will recompute.

**F4 — §4.1 "originally floored the IR significance at 4.27σ": the floor is 4.26σ**
(norm.isf(10⁻⁵) = 4.2649; every Brain memory and both prior reviews say 4.26). Wrong
rounding direction.

**F5 — §5 / §5.2 "leak/β ≈ 0.75": the recorded RACS value is 0.776.** (7.311/9.415×10⁻³.)
Inside the reviewer's own "≈", and the quoted reviewer paragraph says the same, so this is
defensible as carried-verbatim — but where the draft states it in its own voice (§5), "≈ 0.78"
or "~0.75–0.78" would be exact. Cosmetic.

**F6 — header/§7.2 "Code at git HEAD 6801ebb".** The draft is committed at `d65b3e8`. I
verified `git diff c751981..d65b3e8` on `estimator.py`, `constants.py`, `sky.py`, `nulls.py`
= **0 lines**, and the suite passes **29/29** at `d65b3e8`, so the substantive claims hold
one commit further than stated. Update the header at the next touch.

**F7 — §4.2 quotes the NVSS dec-frame fitness (z_dec = 0.21) without the recorded
circularity caveat.** `sR2_results.json` itself says: "dec-frame P2 partly circular (dec
template derived from dec profile); galactic-P2 is the independent test." Quoting both z's
symmetrically presents the partly-circular one as independent evidence. One parenthetical
fixes it.

Also checked and clean: every `<!-- src -->` pointer I followed resolves to a real file/memory
with the value it claims; the §2.1 amendment-id chain matches the Brain chain; the six joint
review caveats (a)–(e) all appear in §4.2/§4.3/§6.2 with the audit's corrections applied.

---

## 2. Framing — over- and under-claims (mandate item 2)

**PRELIM governs everywhere it must**: header, abstract, §1.3, §4.3, §6.1, §7.4. The frozen
language rule ("consistent with, never confirms") is respected throughout. The disclosures
section is complete (verbatim, all 6) and prominent. The state audit's three upward
corrections are carried, so the under-claim problem the audit found in the enacted memories is
fixed in the draft. The remaining issues are all in the overclaim direction, mostly subtle:

**P1 (moderate) — §6.1 "independent corroboration of the Secrest / Dam-Lewis-Brewer excess
camp."** The IR arm analyzes *Secrest's own catalog file* (the Zenodo-published, pre-selected,
pre-masked AGN sample — §7.1's own pin), with the mask reconstructed to match Secrest
bit-for-bit (frozen D3) and the significance forecast anchored on Secrest's literature
D_ref = 0.01554. That is a *methodologically* independent re-analysis of the *same data* —
exactly what Dam-Lewis-Brewer was. "Independent corroboration" without a qualifier invites the
referee's cheapest kill. Fix: "methodologically independent re-analysis" / "corroboration
under an independent, pre-registered pipeline (same catalog)".

**P2 (moderate) — §5.2 "current wide-area radio surveys cannot deliver an independent dipole
confirmation" (and the abstract's "why current radio surveys cannot…").** The evidence
covers NVSS (underpowered) and RACS-low DR1 (disqualified). It does not cover LoTSS-DR2 —
which the project itself pre-named as the A11 escalation (§6.4, `df1e02eb` sign-off #5) and
which arXiv:2509.16732 used in a published joint dipole. The reviewer's verbatim paragraph
(§5.2 quote) is careful ("a declination-bounded southern radio survey…"); the draft's
plain-terms generalization is not. Fix: "the wide-area radio surveys examined here" + one
clause noting LoTSS-DR2 remains untested by this pipeline.

**P3 (minor) — §1.3 "the CatWISE excess survives as a high-significance single-survey
measurement (~5σ-class)".** The same sentence later withholds the single-survey verdict, but
"survives" is doing work the fitness gate explicitly refused to do — the arm is
UNCLASSIFIED-by-unfitness. Suggest: "the CatWISE excess is measured at ~5σ-class raw
significance but the single-survey arm cannot be certified clean…" (i.e., let "measured", not
"survives", carry the sentence).

**P4 (minor) — abstract omits the mandatory pre-seen disclosure while making the A10-related
claim.** The A10 close-out rule is "must appear on any A10-related claim"; the abstract
describes the A10 termination. One clause suffices: "…was terminated before unblinding (two of
the three arms were pre-seen; the joint statistic was frozen before the third was acquired):
RACS failed…". Pedantic, but the project wrote the rule; a referee who finds the rule will
check the abstract.

**P5 (minor) — abstract's "shared-systematic hypothesis is neither rejected nor confirmed"
does not name the shared-LSS escape.** §6.2 correctly calls shared local-structure "the
single largest un-killed alternative," and notes the cross-wavelength logic *structurally*
cannot reject it — that is a categorically different limitation from "underpowered" (more
data of the same kind fixes underpowered; it does not fix structural). The abstract currently
attributes the non-rejection only to power. Half a sentence fixes it: "…neither rejected nor
confirmed; a frame-independent shared local-structure dipole is not addressed by the
cross-wavelength logic at all."

**Under-claims:** none material found. (If anything, the draft declines to quote the
Fable-5 full-vector LR ≈ 140–300 and the in-pipeline joint GLS ≈ 5.6–6.0σ, keeping the
conservative direction-only LR ≈ 11.7 and refusing any combined σ — correct under the frozen
discipline, and §4.3 explains why.)

---

## 3. The science narrative (mandate item 3)

**3.1 The ℓ=1-degeneracy argument (§3) — strong, but stated one notch too absolutely.**
The two-horn demonstration (aggressive correction eats 6% of a real dipole and fails the
signal-safety gate; gentle correction is provably signal-safe but leaves the systematic's own
ℓ=1 plus 15–17σ of ℓ≥2; data-derived templates are circular) is genuine, blind-established,
and the best methodological content in the paper. But the conclusion — "**a clean
single-survey IR cosmic-dipole certification is not achievable** under honest, non-circular
systematic handling" — is proven only for the **template-deprojection class** of corrections
with unknown response amplitudes. A *forward model* of the selection (per-source detection
probability from the measured depth/extinction maps and the flux distribution —
Wagenveld-2023-style) pins the systematic's ℓ=1 amplitude from external, non-count data and
is not covered by either horn. The draft itself prescribes exactly this escape for the radio
sector in §6.4 ("selection-function-level modeling… would rehabilitate"), so a careful reader
will ask why the same escape does not exist in the IR. (It might fail there too — the
Eddington-bias residual the external templates don't trace is the hard part — but that is an
open question, not a demonstrated impossibility.) Fix: qualify the bold claim to "not
achievable by template-based cleaning" and add one sentence acknowledging selection-function
forward-modeling as the untested third path. The downstream conclusion (the cross-wavelength
arm and the leakage budget are the operative escapes *for this arc*) survives intact.

**3.2 The RACS-termination story (§5) — defensible as discipline, and I verified the
ordering.** The gates were frozen before acquisition (commit `16a44f8` precedes `68560cc`);
the fitness/leakage numbers were computed blind (`dipole_computed: false` in both artifacts);
the disqualification was upheld by an independent review that re-derived every number with
its own code and seed; the joint statistic was deliberately not computed for a stated,
correct calibration reason; and the draft claims neither the RESULT nor the pre-defined
PRELIM-bin. The "not failure spin" framing holds because the draft does the one thing spin
would not: it reports that the *only genuinely out-of-sample test returned no usable
evidence* (§6.3), and it carries the disqualification as a data finding (§5.2) rather than
burying it. Two residual notes: (a) the draft should carry the reviewer's "L is a **lower
bound** on the polar contamination" point (the dec-family's *direct* ℓ=1 is left in by
design; the reviewer's model-dependent diagnostic puts it at order 6.5 D_kin) — one sentence
in §5 makes the disqualification even more obviously forced; (b) the reviewer's contextual
note that even NVSS's *direct* in-data dec-profile ℓ=1 is ~0.3 D_kin (model-free) is nowhere
in the draft — see C5 below, since NVSS is the arm the surviving result leans on.

**3.3 The shared-LSS alternative — given full weight in §6.2, under-weighted in the
abstract** (P5 above). §6.2 is honest and quantitative (60% of the NVSS clustering dipole at
z<0.1; component overdispersion band 1.41–2.26σ carried; "single largest un-killed
alternative"). Two gaps: the overdispersion treatment's source (arXiv:2509.16732) is not in
the reference list though its result is quoted; and the *IR-side* clustering-budget
sensitivity is absent entirely (C2 below).

---

## 4. Completeness vs the Brain record and the four reviews (mandate item 4)

The three named history items are handled: the **clip-floor history** is disclosed twice
(§4.1 and §7.3, with the audit credited); the **power mis-calibration history** is disclosed
(§7.3: 0.22→0.40, LR 6→11, with the 1.510 factor in the src); the **Secrest external-value
dependence** is partially handled (D_ref and the Secrest apex are labeled literature values;
the deeper same-catalog dependence is P1). What a critic would still surface:

**C1 (major) — the Quaia arm vanishes from the paper.** §1.2 frames the CatWISE-vs-Quaia
split as *the* live dispute; §2.3 measures Quaia's x and D_kin; §2.6 quotes its null
calibration; §7.1 pins it. And then the results sections never say what happened: Quaia is
**UNCLASSIFIED-by-unfitness** (S9-corrected z_ecl = 52.5, z_gal = 286 raw — the worst fitness
failure in the arc; no external templates exist for the Gaia scanning law, so the A6/A7
machinery cannot even be attempted; `fitness_s9.json`, Brain S9/S12), and **the Quaia dipole
was never computed** (blind preserved — same clean-slate status as RACS). The Fable-5 review
flagged this as a top-tier blind spot ("the arc never engaged the actual live dispute… the
strongest contrary IR dataset is silent"). As drafted, a referee will ask "where is Quaia?"
and the answer — which is honest and even favorable (another never-unblinded arm, another
demonstrated structural limit: selection-function-dominated surveys fail hard fitness gates)
— is not in the paper. **Required fix:** a short §3.x or §4.x paragraph stating the Quaia
disposition, the fitness numbers, why no dipole exists, and that re-engaging Quaia requires a
selection-function-nuisance treatment under a new pre-registered amendment. The "≥2 surveys"
language of §2.7 should also note the cross-check ended up resting on IR+NVSS only.

**C2 (moderate) — the IR clustering-budget sensitivity (arXiv:2511.00822) is omitted.** The
Fable-5 review (§5b) flagged that a fuller CatWISE error budget — clustering-dipole
orientation/cosmic-variance as a nuisance rather than the pinned fixed Gaussian
C₁ = 0.91×10⁻⁶ — pulls published ~4.9σ results to 3–4σ-class, and would pull this pipeline's
5.30σ raw toward ~4.3–4.8σ. The draft's null pins C₁ and never marginalizes it; the headline
band's sensitivity to that pin is a known, published line of attack and the draft is silent on
it. One paragraph in §6 (and the citation) is the difference between "they didn't know" and
"they bounded it".

**C3 (moderate) — the mean-vs-median α choice is omitted.** D_kin is linear in α, so the
population boost wants the (flux-weighted) mean; the draft pins the median (1.122 vs mean
1.230 — the gap between them is in the §2.3 table for anyone to see). Effect: D_kin +3.2%,
excess down ~0.1σ — i.e., the pinned choice is mildly *anti-conservative*, pre-registered and
honest, but a referee will ask (Fable-5 §1 said exactly this). One sentence in §2.3.

**C4 (minor) — the fitness gate's mode-incompleteness.** The A8 review found the residual
field is multi-mode coherent beyond the gate's P2 basis (P4(gal) z = 19.1; P2(ecl) z = 13.2)
and, in the pipeline's favor, that the leakage is basis-robust (L = 0.30–0.36 D_kin under
P2→P2+P4). §3 quotes "15–17σ" but not the P4 finding or the favorable robustness. Half a
sentence each.

**C5 (minor) — NVSS's direct in-data declination ℓ=1.** The dipole-protected design leaves
each survey's direct ℓ=1 systematic in the data by construction; the RACS review's model-free
estimate puts NVSS's at ~0.3 D_kin (~0.0013, i.e. a ≤5° apex pull at the measured amplitude —
within the 20.5° error, but a coherent polar term on the arm the result leans on). The draft
states the leave-it-in design honestly (§2.4, §2.5) but never quantifies the NVSS direct
term. One sentence in §4.2 or §6.2.

**C6 (minor) — missing references.** arXiv:2509.16732 (source of the §6.2 overdispersion
band and the NVSS component-count concern) and arXiv:2511.00822 (if C2 is adopted) are absent
from the reference list. Both appear in the Brain/finalize record the draft cites through.

**C7 (nit) — §7.3 "passed, in order".** The listed order (A8 → joint → RACS → audit) is not
chronological: the Fable-5 verification and the state audit (both 2026-06-09) precede the
RACS review (2026-06-10), and the audit adjudicates Fable-5's claims rather than
"cross-check[ing] the same" afterward. Say "passed three adversarial reviews, an independent
verification, and a state audit" without the misleadable ordering, or give dates.

---

## 5. Reproducibility (mandate item 5)

**Verified, hands-on:**

- **All five figures regenerate bit-identically.** I hashed the existing PNGs, re-ran
  `render_significance_vs_x.py`, `render_apex_map.py`, `render_leakage_budget.py`,
  `render_null_tail.py`, and `render_injection.py`, and re-hashed: SHA256 identical for all
  five (plus the legacy `null_tail.png`). The four `fig_*` scripts read **only** recorded
  JSONs (`x_alpha_dkin_a3`, `finalize_results`, `finalize_obs`, `joint_unblind_results`,
  `racs_leakage`) — no catalog access, no new analysis; the null-tail script samples a smooth
  reference from the *recorded* eigenvalues with the recorded seed (900001). Claim holds.
- **Caveat the draft should state:** Figure 5 (`render_injection.py`) reads
  `state/logs/injection_grid.log` etc., which are **untracked** (gitignored pattern family) —
  a fresh clone cannot regenerate Fig. 5 from the repo without first re-running the injection
  pipeline (regenerable from seeds, per §7.2, but that is compute, not a render). Also
  `state/figures/` itself is gitignored, so commit `d65b3e8` ships a paper that references
  five PNGs not present in the repository. For any external release, either track the figures
  or state the regeneration commands in the Figures section.
- **Frozen core**: `git diff c751981..d65b3e8` on `estimator.py`, `constants.py`, `sky.py`,
  `nulls.py` = 0 lines. **Tests**: 29/29 pass at `d65b3e8`. (Extends the §7.2 claim through
  the draft commit; see F6.)

---

## VERDICT: **NOT YET — PUBLISHABLE WITH LISTED FIXES** (no structural rewrite needed)

The record behind this draft is, unusually, *better* than the draft's residual defects: every
headline number I re-derived is exact, the verbatim quotes are verbatim, the disclosures are
complete, the PRELIM framing is honest, and the figures regenerate bit-identically. Nothing
found here threatens the verdict, the numbers, or the arc's integrity. But two factual errors
in the reproducibility section (F1, F2), one major completeness gap a referee will certainly
find (C1 — Quaia), and the §3 over-absolute impossibility claim must be fixed before this
goes anywhere external.

### Required before any external distribution

1. **(C1)** Add the Quaia-arm disposition: UNCLASSIFIED-by-unfitness (z_ecl 52.5 / z_gal 286),
   no external templates exist for the Gaia scanning law, dipole never computed (blind
   preserved), re-engagement requires a pre-registered selection-function-nuisance amendment.
   Note in §2.7/§4 that the cross-check rests on IR+NVSS.
2. **(F1)** Fix the §7.1 Quaia row: 493,549 is the sel-fn-masked count *pre* z-cut; the z>1
   count is 361,552.
3. **(F2)** Re-scope the §7.1 SHA-verification sentence: the state audit verified the five
   pre-RACS files; the RACS SHA is acquisition-recorded (or independently re-hash it now and
   cite that).
4. **(§3)** Qualify "a clean single-survey IR certification is not achievable" to the
   template-deprojection method class; acknowledge selection-function forward-modeling as the
   untested third path (the draft already prescribes it for radio in §6.4).
5. **(P2)** Qualify "current radio surveys cannot deliver" to the surveys examined; note
   LoTSS-DR2 (the project's own pre-named A11) is untested by this pipeline.
6. **(C6)** Add the missing citations: arXiv:2509.16732 (overdispersion band quoted in §6.2);
   arXiv:2511.00822 with the C2 paragraph.

### Strongly recommended

7. **(C2)** One §6 paragraph on the IR clustering-budget sensitivity (pinned C₁, no
   orientation nuisance; ~4.3–4.8σ under a 2511.00822-grade budget).
8. **(C3)** One §2.3 sentence on mean-vs-median α (+3.2% D_kin, ~0.1σ, anti-conservative
   direction, pre-registered).
9. **(P1)** "Methodologically independent re-analysis," not "independent corroboration."
10. **(P4, P5)** Abstract: add the pre-seen-arms clause and name the shared-LSS structural
    limitation.
11. **(F3, F4)** 4.9° → 5.0° (Secrest apex separation); 4.27σ → 4.26σ (clip floor).
12. **(F7, C4, C5, 3.2a)** One-line additions: NVSS dec-fitness circularity note; P4(gal)
    z = 19.1 + leakage basis-robustness 0.30–0.36 D_kin; NVSS direct dec ℓ=1 ~0.3 D_kin;
    RACS "L is a lower bound."
13. **(F5, F6, C7, §5-repro)** Cosmetics: leak/β 0.78; header HEAD; review ordering; Fig.-5
    log-dependence note + figures-not-in-repo note; §1.3 "survives" → "is measured at" (P3).

Advisory only. No Brain memory written; no draft or pipeline file modified; the only artifact
of this review is this file.
