# Release-files review — v0.2-prelim public artifacts

**Reviewer role:** isolated, read-only release review per the brief. Scope is *exactly* the new
public-facing artifacts at commit `4e87cf2`: `README.md`, `CITATION.cff`, `LICENSE`, and the
planned GitHub release notes (paper abstract + PRELIM one-liner). **Out of scope** (already
reviewed ≥4×, not re-examined here): `paper/draft.md` body and the pipeline. The paper abstract
was read **only** as the source text for the planned release notes.

**Isolation held:** Brain read-only (recall only; zero writes). No `brain_remember`, no
`brain_update`, no edits to any file. The only artifact of this review is this file. Advisory only.

**Ground truth used:** locked findings `f3ad0dc8` (terminal IR+NVSS PRELIM, reclassifying
`a5dcab16`), `17213e5d`/finalized finding (significance machinery, code `@6478255`),
`97546feb`/A10 close-out (`paper/A10_closeout_note.md`, RACS leakage), and
`review/state_audit_v02.md` (which mechanically re-derived every quoted number on-disk).

---

## VERDICT: **CLEAR TO PUSH.**

No blockers. Every figure quoted in the README, CITATION abstract, and the release-note source
text resolves to the locked on-disk record at the quoted precision; the framing inherits the
**downgraded** terminal language (PRELIM, "neither rejected nor confirmed"), not the superseded
overclaim; all repo-map paths, reproduce-commands, review links, and manifests exist; the A11
pre-registration timestamp argument is accurate against git; LICENSE and CITATION are valid and
name the correct author. A short optional-polish list follows — all minor, none gating.

---

## Check 1 — NUMBERS (every quoted figure vs the locked record)

| Public claim (README / CITATION / abstract) | Locked source | Verdict |
|---|---|---|
| IR `D = 0.0169` | finalized `D=0.01689`; state_audit_v02 §1B | ✓ |
| excess `~1.78 × D_kin` | `T = 0.01150 = 1.78 D_kin` (state_audit_v02 §1B) | ✓ |
| `~5.3σ raw / ~4.7σ leakage-carried`, "lower edge below 5σ" | finalized empirical gen-χ (KS p=0.65 **PASS**, PRIMARY): `5.30 / 4.71`; band lower edges of `[5.30..5.82]/[4.71..4.98]` | ✓ |
| "goodness-of-fit–validated generalized-χ tail, corroborated by 10⁶ direct mocks" | empirical-cov gen-χ is the KS-PASS primary; 1,000,000 clustering-aware templated direct nulls | ✓ (see NIT-3, NIT-4) |
| NVSS apex "consistent (8.0°, tolerance 15°)" | sep(IR_corr,radio)=8.0°; Δθ tol 15° (f3ad0dc8) | ✓ |
| radio apex error "20.5° exceeds the tolerance" | radio apex_err 20.5° (f3ad0dc8) | ✓ |
| abstract `P(agree)≈0.40`, `LR≈11` | finalize STEP5 0.3996 / 11.73 | ✓ |
| RACS declination leakage "1.69 × D_kin" | L/D_kin = 1.687 (A10 close-out) | ✓ |
| RACS "98% co-linear with the NVSS axis" | cos(L_RACS,L_NVSS)=0.9814, sep 11.08° (A10 close-out) | ✓ |
| RACS "failed its declination-frame fitness gate" | P2 z=4.9, threshold 3.0 (A10 close-out) | ✓ |
| Quaia "fails its fitness gate … never unblinded"; abstract "galactic residual z ≈ 286" | fitness_s9 z_gal=286.27; UNCLASSIFIED-by-unfitness, not unblinded | ✓ |
| "29 tests" / `pytest -> 29 passed` | state_audit_v02 §3 ran the suite: **29 passed** | ✓ (see note) |

**Number verdict: PASS.** Every public figure matches the locked record exactly.

Note on the test count: a raw `grep "def test_"` returns 16 functions; the gap is `parametrize`
expansion — the *authoritative* check is state_audit_v02 §3, which executed the suite and got
29 passed with all four figures regenerating bit-identically. The README's "29" is backed.

---

## Check 2 — CLAIMS (overclaim / underclaim against the frozen verdict)

The single most important check for a de-facto abstract: **does the README inherit the
downgraded f3ad0dc8 language, or the superseded a5dcab16 overclaim?** It inherits the
**downgraded** one. The README says the shared-systematic hypothesis is "neither rejected nor
confirmed" and nowhere asserts "shared-systematic REJECTED" or "genuine CP-tension signal" —
the two phrases f3ad0dc8 explicitly *removed* from a5dcab16. **Correct.**

- "Headline verdict: PRELIM … neither a detection … nor a null" — matches the frozen ceiling. ✓
- The 5.3σ figure is reported but immediately de-claimed: lower edge < 5σ **and** arm held
  UNCLASSIFIED-by-unfitness. No sentence reads as "we detect a dipole at 5.3σ." Not an overclaim. ✓
- "consistent with", never "confirms"; "no combined σ is claimed" — matches disclosure #5
  (f3ad0dc8) and A10 close-out #3–4 (T_A10 never computed). ✓
- Radio scoped claim is **NVSS + RACS-low DR1 only** ("the radio surveys examined here"),
  with LoTSS named as untested — matches the audited P2 fix. ✓
- Mandatory disclosure present in the README headline section: two of three arms (IR, NVSS)
  pre-seen; combined statistic frozen before the third arm was acquired. ✓

**Underclaim check (the brief asks to flag these equally):** f3ad0dc8's terminal reading is
"cross-wavelength CONSISTENT but UNDERPOWERED; **mildly favors a real dipole / leans positive**."
The README (and the abstract) carry CONSISTENT + UNDERPOWERED + neither-rejected-nor-confirmed
but omit the "mildly favors / leans positive" lean. This is a *conservative* omission — erring
toward under-claiming, the safe direction for a public README — and the README and abstract are
mutually consistent. **No action required**; logged for symmetry as NIT-5.

**Claims verdict: PASS.**

---

## Check 3 — INTERNAL CONSISTENCY (paths, commands, links, the A11 argument)

- **Repo-map paths** — all exist at `4e87cf2`: `cosmic_dipole/`, `scripts/`, `tests/`, `state/`,
  `data/<survey>/` (4 tracked `MANIFEST.yaml`), `paper/draft.md`, `paper/A10_closeout_note.md`,
  `review/`, `state/A11_PREREGISTRATION_FROZEN.md`, `CLAUDE.md`. ✓
- **Reproduce-it block** — `pip install -e .` resolves (`pyproject.toml` present); all four
  `scripts/render_*.py` exist; `pytest -> 29 passed` and bit-identical figure regen are
  empirically confirmed by state_audit_v02 §3. Figure→script mapping (Fig 1 significance-vs-x,
  Fig 2 apex map, Fig 3 leakage budget, Fig 4 null tail) matches the audit's figure table. ✓
- **Audit-trail links** — all seven `review/*.md` files exist. ✓
- **A11 timestamp argument** — README: "committed … before any DESI data has been acquired …
  the public git timestamp on this commit is the pre-registration proof." Git confirms
  `state/A11_PREREGISTRATION_FROZEN.md` was first added in `99d80eb` (one commit *before* the
  release prep `4e87cf2`), and the file itself states "no DESI data acquired, no dipole computed."
  Commit ordering + file content both hold. ✓ (wording nuance → NIT-1)

**Internal-consistency verdict: PASS.**

---

## Check 4 — CITATION.cff / LICENSE

- **CITATION.cff** — `cff-version: 1.2.0`, well-formed YAML, `type: software`,
  `version: "0.2-prelim"`, `date-released: "2026-06-10"` (= today), `license: MIT`. Author
  **Edon Zogaj** (`given-names: Edon`, `family-names: Zogaj`, `alias: EdonZo`). Abstract numbers
  match the locked record (5.3/4.7σ, UNCLASSIFIED-by-unfitness, NVSS underpowered, RACS
  disqualified, PRELIM). References (Ellis–Baldwin 1984 MNRAS 206; Secrest et al. 2021
  arXiv:2009.14826) are valid. ✓
- **LICENSE** — verbatim MIT, `Copyright (c) 2026 Edon Zogaj`. Author matches CITATION + LICENSE.
  README "Code is released under the MIT License" is consistent. ✓

**CITATION/LICENSE verdict: PASS**, modulo the unverifiable repo URL → NIT-2.

---

## Planned GitHub release notes (abstract + PRELIM one-liner)

No release-notes file exists yet at `4e87cf2` (confirmed via `git ls-tree`). Recommendation:
assemble the release notes **verbatim** from two already-audited sources to inherit their
checked framing — (a) the paper abstract (lines 34–69, every number cross-checked above), and
(b) the README headline verdict box ("Headline verdict: PRELIM. This work neither claims a
detection … nor a null.") as the PRELIM one-liner. Do not paraphrase; paraphrase is where a
clean "consistent with" silently becomes "confirms." If assembled verbatim from these two,
the release notes are cleared by this review.

---

## Optional polish (NITs — none blocking)

- **NIT-1 — A11 "git timestamp is the pre-registration proof" wording.** A git *author*
  timestamp is locally settable; the genuine public proof is the GitHub-recorded commit/push
  date and a public release tag. The substantive claim (A11 frozen before any DESI data) is
  fully supported by commit ordering (`99d80eb` < `4e87cf2`) and file content, so this is
  wording only. Consider "the public commit/push timestamp" or anchoring to the release tag.
- **NIT-2 — CITATION `repository-code: https://github.com/EdonZo/cosmic-dipole`.** Internally
  consistent with `alias: EdonZo` but unverifiable from local state. Confirm it matches the
  actual push target/username before release, or the citation points nowhere.
- **NIT-3 — README drops "empirical" before "generalized-χ tail"** (the abstract keeps it). The
  empirical-covariance gen-χ is the KS-PASS *primary*; "empirical" is the discriminator vs the
  analytic-cov variant (KS FAIL, optimistic). Minor precision loss; consider parity with the abstract.
- **NIT-4 — "corroborated by 10⁶ direct mocks."** The direct-MC 95% CL bound is 4.53σ raw /
  4.33σ carried — a weaker *lower floor* than the 5.30/4.71 gen-χ headline, not a concordant
  confirmation. The framing matches the audited abstract (gen-χ primary, direct-MC as floor), so
  it is consistent; "corroborated" is defensible but reads as fully concordant. No action needed
  for parity; flagged for absolute precision.
- **NIT-5 — conservative underclaim.** README/abstract omit f3ad0dc8's "mildly favors a real
  dipole" lean. Safe direction; no action required.
- **NIT-6 — README "any template cleaning" vs audited abstract "any template-based cleaning."**
  Dropping "-based" slightly broadens the claim toward "any cleaning whatsoever." Restore
  "template-based" for exact parity with the reviewed/audited abstract wording.

---

## FINAL RULING

**CLEAR TO PUSH.** The v0.2-prelim public artifacts faithfully represent the locked on-disk
record: numbers exact, framing PRELIM-governed and downgraded (not the superseded overclaim),
paths/commands/links all resolve, the A11 pre-registration argument holds against git, and
LICENSE/CITATION are valid with the correct author. The six NITs are optional polish; the only
two worth doing before push are **NIT-2** (verify the GitHub repo URL is real) and **NIT-6**
(restore "template-based" for abstract parity). Whether to publish remains the user's separate
decision.

*Release review complete. Read-only; no Brain memory written; no file other than this one
modified.*
