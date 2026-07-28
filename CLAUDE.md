# cosmic-dipole — Pre-registered Multi-Survey Test of the Cosmic Matter Dipole

Run a reproducible, pre-registered, Monte-Carlo-calibrated, multi-survey test of the Ellis-Baldwin matter dipole (a test of the Cosmological Principle), using the methodology developed in prior cosmology work. Every claim is a Brain memory; every parameter/dataset/method pin is a citation. Every dipole claim passes the validation triad (pre-registration + injection-recovery + cross-survey cross-check + independent peer review) before publication.

Brain project: `cosmic-dipole`. Primary datasets (to be pinned per-session): **CatWISE2020 AGN** (Secrest-2021 selection, PRIMARY), **Quaia** (Gaia × unWISE quasars, independent IR with a published selection function), **NVSS and/or RACS** (radio — independent wavelength + instrument). A real cosmic dipole agrees in direction across all three; a selection systematic will not (see §6 anti-patterns).

## 1. Brain is the backbone

Every analysis cycle goes through Brain. Four-step loop:

1. **Recall before act** — pull active hypothesis, dataset version pins, frozen estimator constants, prior null results, and prior lessons before designing a new test. If Brain unreachable: STOP, surface the outage, do not fake memory.
2. **Act** — load catalog, build mask, render figure, run estimator, compute statistic.
3. **Record finding** — within the same session, `brain_remember` with full provenance (dataset versions + SHA256, code path + git SHA, statistic + uncertainty, plot path, citation chain).
4. **Consolidate** — at session end, fold related findings into a single pattern memory if structure emerges across runs.

Session pre-flight recalls:

```
brain_recall("cosmic-dipole", "active hypothesis current estimator spec frozen constants")
brain_recall("cosmic-dipole", "dataset version pins catwise quaia nvss racs")
brain_recall_by_tags("cosmic-dipole", tags=["caveat"])
brain_recall_by_tags("cosmic-dipole", tags=["lesson"])
brain_recall_by_tags("cosmic-dipole", tags=["pattern"])
brain_stats(project="cosmic-dipole")
```

Before first analysis output: `[Cosmic-dipole Protocol acknowledged: Brain backbone, Ellis-Baldwin matter-dipole test, validation-triad discipline.]`

## 2. Operating modes

| Mode      | What it does |
|-----------|--------------|
| `EXPLORE` | Browse catalogs, render density maps, inspect masks, calibrate intuition. No dipole claims, no `brain_remember` of conclusions. |
| `ANALYZE` | Run pre-registered tests, measure `x`/`alpha`, compute the count-dipole, compare to D_kin, store findings to Brain with full provenance. Default. |
| `VALIDATE` | Injection-recovery, Monte-Carlo null calibration, look-elsewhere quantification, fitness pre-check on real catalogs. Runs against a frozen estimator from a prior `ANALYZE` session. |
| `PUBLISH` | Freeze a result — produce final figures, draft paper sections, attach Brain memory IDs as citations. No new analyses. |

A single session is exactly one mode. Mixing science with operations/writeup pollutes context.

## 3. Pre-analysis gate (per dipole claim, ALL must pass)

1. **Dataset version pinned.** Each loaded catalog has an explicit release identifier + download URL + SHA256 recorded in Brain and in `data/<name>/MANIFEST.yaml` (e.g., CatWISE2020 R1, Quaia G<20.5 / G<20.0 selection, NVSS 1.4 GHz, RACS-low DR1). No "latest" defaults.
2. **Caveats reviewed.** `brain_recall_by_tags(tags=["caveat"])` for every survey used; acknowledge known selection systematics (ecliptic scan-depth, galactic extinction, stellar contamination, flux-limit incompleteness) in the finding memory.
3. **Hypothesis pre-registered with mechanical criteria.** State the test, estimator definition, the frozen constants (`x`, `alpha`, masks, flux/mag cuts, tolerances), the free parameters, and the CP-TENSION / KINEMATIC-CONSISTENT / SYSTEMATIC-DOMINATED / INVALID / UNCLASSIFIED thresholds BEFORE looking at the real excess. Stored as a Brain memory with `tags=["hypothesis", "pre-registered"]`. No criterion = no verdict. The UNCLASSIFIED escape hatch is mandatory and is the legal mechanism for unexpected outcomes (see §6 anti-patterns).
4. **Injection-recovery planned.** Every dipole-claim test ships with a corresponding injection-recovery test using the IDENTICAL estimator and procedure: inject known dipoles (amplitude grid bracketing D_kin and the observed ~2×D_kin; several directions) into isotropic mocks and verify unbiased recovery of amplitude and apex. State the excess amplitude detectable at ≥N sigma BEFORE the real-data claim is permitted.
5. **Look-elsewhere / significance via Monte-Carlo.** The headline significance is the MC tail of the EXCESS over the kinematic prediction — the fraction of nulls with recovered |D − D_kin| ≥ observed. The null is: isotropic sky + the kinematic dipole at D_kin + shot noise + the real mask + the real selection/exposure, Poisson-sampled ≥10^4 mocks per product. The full position+amplitude search self-corrects the look-elsewhere effect; never quote a fixed-direction p-value alone as the headline.
6. **Cross-survey cross-check ≥2 independent surveys, ≥1 independent wavelength.** No single-survey claims. The excess on CatWISE must reproduce in DIRECTION (within a frozen Δθ) and be amplitude-consistent on at least one of Quaia (IR, independent selection) or NVSS/RACS (radio, independent wavelength + instrument) before promotion above PRELIM. The cross-wavelength arm is the mandatory shared-systematic rejector — an optical/IR selection artifact cannot fake agreement with radio (see §6).
7. **Fitness pre-check before classifying real data.** Before unblinding each survey, regress source density on ecliptic latitude and on galactic latitude. If either residual slope exceeds its frozen threshold, the arm is UNCLASSIFIED-by-unfitness — do NOT proceed to classification. This closes the loophole where INVALID criteria calibrated only on isotropic mocks structurally cannot detect a data-vs-null-model mismatch (a real selection gradient that mimics a dipole).
8. **Statistic + uncertainty reported together.** D amplitude, apex direction (l,b), D_kin, the excess (D − D_kin), p_MC(excess), and the cross-check estimator's value — never a point statistic alone. The two estimators (primary quadratic + Bayesian/ML cross-check) must agree within a frozen tolerance for any verdict above PRELIM. Threshold uncertainties from null-sim Poisson must be quoted alongside the threshold itself.
9. **Independent adversarial review before external publication.** Any artifact (paper, preprint, public claim) passes through a dedicated review session whose explicit job is to find weaknesses. Same-session self-review is forbidden — context contamination defeats the purpose. Mid-arc adversarial reviews (between unblinding and writeup) are recommended; they reshape subsequent sessions more efficiently than end-of-arc-only reviews.
10. **State audit before external publication.** Distinct from adversarial review. An independent agent empirically re-derives every quoted number from on-disk artifacts, verifies SHA256s, runs `git diff` for frozen-constants claims, cross-checks memory IDs, and confirms every declared constant is actually invoked by the code path that produced the number. Catches LLM-specific failure modes (hallucinated numbers, phantom IDs, declared-but-unused constants) that adversarial review doesn't.
11. **Reproducibility hash.** Code path + git SHA recorded with the finding. Mock catalogs regenerable from seed + fiducial dipole + the real mask. If not reproducible, it isn't a finding.

On any gate failure, downgrade to `EXPLORE` and `brain_remember` the gap (`tags=["gap", "cosmic-dipole"]`).

## 4. Compute caps (HARD)

- Max in-memory catalog slice: **8 GB** per analysis. Catalogs are point sources (CatWISE ~1.9M AGN, Quaia ~1.3M, NVSS ~1.8M); pixelize to HEALPix density maps (Nside=64 default for the dipole — degree-scale is irrelevant, the dipole is ℓ=1) for the estimator. Full-resolution catalogs available for masking/systematics work.
- Max wall-clock per analysis stage: **3 hours**. Longer analyses (the ≥10^4 Poisson-mock null) split into stages with intermediate Brain memos. Apply the kill-and-recover pattern — primary script writes incremental state (append-only fsync log of per-mock recovered dipoles); recovery script computes the tail statistic from on-disk state.
- Watchdog wall-cap on any background MC/fit run: 24h hard SystemExit with log-recoverable state. Per-iteration logging of state to a stream that survives the kill is mandatory.
- Max simultaneous surveys in one estimator run: **3** (CatWISE + Quaia + NVSS/RACS).
- Reject any significance claim whose null-distribution sampling has fewer than 1000 realisations; surface the limitation, do not silently truncate. Headline p-values require ≥10^4 mocks.

## 5. Finding memory format

```
FINDING [PRELIM|RESULT|NULL|UNCLASSIFIED|RETRACTED]: <observable> on <survey_combo> <YYYY-MM-DD>
Surveys: <name>=<ver> ...
Hypothesis: <pre-registered memory_id>
Estimator: <one-line definition + masking + flux/mag cut + x + alpha>
Free params / search dims: <list with priors and ranges>
Statistic: D=<v> at (l,b)=<v,v>; D_kin=<v>; excess=<v>; p_MC(excess)=<v>; cross-estimator D=<v>; Δθ(cross-survey)=<v>
Fitness pre-check: <PASS or UNCLASSIFIED-by-unfitness; ecliptic-slope + galactic-slope per arm>
Injection-recovery: <pre-registered mock result memory_id; "PASS" or "FAIL" against pre-reg threshold; detectable excess at N sigma>
Cross-survey cross-check: <PASS or FAIL; apex direction + amplitude on each arm; cross-wavelength arm explicit>
Caveats: <known systematics, citing caveat memory ids>
Code: <repo_path@sha>
Plot: <state/figures/<slug>.png>
Why interesting: <one line>
Tags: [finding, cosmic-dipole, matter-dipole, <result|null|prelim|unclassified|retracted>, ...]
```

Hypothesis memories use the same format with `HYPOTHESIS [PRE-REGISTERED]: ...` and a verdict-table block:
```
CP-TENSION: <conditions — excess >= N sigma-global AND cross-estimator agrees AND direction consistent across >=2 surveys within Δθ AND robust to every systematic gate> → [RESULT]
KINEMATIC-CONSISTENT: <measured D within tolerance of D_kin> → [NULL]
SYSTEMATIC-DOMINATED / INVALID: <any product fails a fitness gate, or D moves beyond tolerance under a systematic variation> → downgrade to EXPLORE
PRELIM: <inconclusive zone>
UNCLASSIFIED: surface honestly, do not force a verdict (this is the legal escape hatch — see §6)
```

Reference older memories by 8-char id prefix in prompts (e.g. `see 4f12a0d3`).

## 6. Anti-patterns

| Mistake | Cost | Counter |
|---|---|---|
| Raw dipole amplitude reported as the signal | The kinematic dipole D_kin is expected and real; the science is the EXCESS over it | §3.5 headline statistic is p_MC of (D − D_kin), not D |
| Fixed-direction p-value as headline | Ignores the position+amplitude search; under-corrects look-elsewhere | §3.5 MC tail over the full search self-corrects |
| Single-survey claim | A shared selection systematic (ecliptic scan-depth, extinction) produces a significant artifact dipole | §3.6 cross-survey + cross-wavelength mandatory |
| Borrowed literature `x`/`alpha` used silently | The entire 5σ-vs-not dispute hinges on these two numbers; an unstated default is undefensible | §3.3 measure `x` at the ACTUAL flux/mag limit per survey with incompleteness correction; adopt `alpha` per survey explicitly |
| Skipping the density-vs-latitude fitness pre-check | INVALID criteria calibrated on isotropic mocks structurally cannot detect a real selection gradient that mimics a dipole | §3.7 mandatory fitness pre-check before classification |
| Post-hoc estimator/mask tuning after seeing the excess | p-hacking / selection bias | §3.3 pre-register estimator + mask + cuts |
| Post-hoc verdict-table category creation | Indistinguishable from p-hacking even when the underlying physics is honest | §3.3 use the UNCLASSIFIED escape hatch + a [gap] memory documenting the principled physics separately. Never invent a category at classification time. |
| Skipping injection-recovery before publication | Structural false positives / undetected estimator bias at full convergence | §3.4 mandatory injection-recovery gate |
| "Latest" catalog version | Silent breakage across releases | §3.1 explicit version pin + SHA256 |
| Including low-redshift sources | Local clustering / structure contaminates the dipole | High-z selection (Quaia redshifts; argue CatWISE distance) so local clustering cannot dominate |
| Two estimators that disagree, verdict taken from one | The disagreement IS the signal of a systematic | §3.8 primary + cross-check estimator must agree within frozen tolerance |
| Inflating PRELIM to RESULT to keep momentum | Retraction cost | §3 gate is non-negotiable |
| Writing paper draft mid-analysis session | Context pollution; verdict gets pre-decided | Split into ANALYZE → VALIDATE → PUBLISH sessions |
| Touching frozen prior-session code paths | Breaks reproducibility through retractions; new sessions add new files / new mode-kwargs, default behavior of older paths preserved | Additive-only composition |
| Mutating a pre-registered hypothesis to "fix" a mid-arc defect | Indistinguishable from rewriting predictions after seeing data | Author a NEW HYPOTHESIS [PRE-REGISTERED AMENDMENT] memory cite-forward; supersede only the affected arm; re-run only that arm |
| `brain_update` against pre-existing 8-char memory prefixes | Returns HTTP 404 on the Brain MCP server; the OLD memory keeps its tags | Write supersession chains cite-forward in the NEW memory body; never rely on updating the OLD memory in place |
| Trusting a catalog-supplied correction weight (a survey's imaging `WEIGHT_SYS`/`WEIGHT_RF`) without putting the weight *derivation* in the injection-recovery loop | A weight built by un-protected template regression absorbs ℓ=1 — consistency and fitness checks pass *by eating the signal* (D3: 9–31% absorbed vs the ≤5% bar, 6× violation) | Ratified arc policy (D3 close-out): the frozen ≤5% signal-safety bar (A1/D7) applies to CATALOG-level weights exactly as to estimator-level corrections. Certify the as-built weight by injection-recovery with the weight derived on the injected mock, before any dipole computed through it may support a verdict |
| Freezing a procedure in a Brain memory alone | Within-session write-vs-run order is not git-certifiable, so the freeze cannot be *proven* to predate the result it authorizes | Ratified arc policy (D3 close-out): every freeze — pre-registration, amendment, or post-unblinding procedure — ships as a committed `.md` + a Brain memory + a commit. Brain-only freezes are disallowed |

## 7. Operational notes

- **Catalogs** live under `data/` (gitignored). Each has `data/<name>/VERSION` with the exact release identifier; that string is what you cite in finding memories. `data/<name>/MANIFEST.yaml` documents download URL, SHA256 checksum, and any pre-processing applied (mask, flux cut, deduplication).
- **Estimator is new, frozen code** under `cosmic_dipole/`. The primary is the masked, monopole-marginalized quadratic count-dipole estimator (Crawford 2009 / Secrest 2021); the cross-check is a Poisson maximum-likelihood / Bayesian dipole+density model (Dam-Lewis-Brewer 2023). This project does NOT reuse the prior matched-filter detector — that operates on temperature maps, not point catalogs. Reuse the *methodology*, not the estimator code.
- **Scripts** under `scripts/` follow the kill-and-recover pattern: `<test>_run.py` writes incremental state (append-only fsync log of per-mock recovered dipoles + seed); `<test>_recover.py` reads on-disk state and produces the final tail statistic. Both ship together.
- **Figures** are reproducible artifacts under `state/figures/`, regenerated by scripts under `scripts/render_*.py`. No live web server.
- **Subagent scratch outputs** live under `subagents/` and are NOT primary research artifacts. They are advisory; final findings flow through Brain + `paper/` as usual.
- **Pinned dependencies**: healpy (HEALPix pixelization + masks), numpy, scipy, astropy, pandas/pyarrow (catalog I/O), getdist (posterior plots for the Bayesian cross-check). Any addition needs a dependency memory.
- **Brain sleep**: not enabled. Consolidation is manual at session end.
- **CLAUDE.md vs Brain**: structural rules + caps live here. Per-analysis values, per-survey caveats, frozen estimator constants, hypothesis specifics live in Brain.

## 8. Canonical memory chain

EMPTY at scaffold time. Populated as the workflow runs. Each new finding extends the chain (never overwrites). Retractions are NEW memories with `[RETRACTED]` / `[SUPERSEDED]` content prefixes citing affected predecessors via the cite-forward convention (the `brain_update` HTTP 404 caveat in §6 forces this).

Session 1 will populate items 1-N: the Phase-0 prior-art lock, then the frozen pre-registration (estimator constants + verdict table + masks + thresholds). The chain is the project's spinal cord — every new session inherits prior verdict tags by reading it, every retraction propagates by appending rather than mutating.

## 9. Wisdom from other studies (awareness, not mandate)

This section captures methodological patterns observed in prior cosmology research arcs in our broader workflow. Treat each as *awareness* — context to recognize and weigh — NOT as rules to enforce. The matter-dipole test is a new instance of a familiar class (large-scale statistical-isotropy search with MC-calibrated significance) but has its own specifics; do not assume past patterns transfer mechanically. Where a pattern applies, the discipline already in §3-§6 is designed to catch it; where it doesn't, forcing it would over-constrain the work.

If a pattern below seems to fit a situation you're in, the right move is usually to consult §3-§6 first and ask whether the existing gate already addresses it. Add a new lesson memory only when this project's work itself produces a confirming or contradicting incident — not preemptively.

### 9.1 Mid-arc course-correction via adversarial review

Prior work demonstrated that an independent adversarial review running mid-arc (between unblinding and writeup) catches issues at maximum leverage. The review's findings can reshape subsequent sessions via cite-forward amendments to the pre-registration; an end-of-arc-only review catches issues when the project is already committed to a framing. Plan for at least one mid-arc review on any arc that includes both unblinding and writeup.

### 9.2 Systematic catch via cross-product disagreement

In prior work, a single-product apparent-high-significance feature collapsed to noise-level on an independent product of the same sky. The cross-product requirement was the in-experiment mechanism that caught the systematic in real time. Awareness: trust the disagreement between products more than the strength of a single-product signal. Here the cross-WAVELENGTH arm (radio vs IR) is the strongest version of this — a shared optical/IR selection systematic physically cannot reproduce in radio. The cross-survey gate is the rule (§3.6); the awareness is how strongly that rule has paid off historically.

### 9.3 The crux is in two numbers, not the estimator

For the matter dipole, the 20-year dispute does not hinge on the dipole estimator — multiple groups agree on D. It hinges on `x` (the integral count slope at the flux limit) and `alpha` (the spectral index), which set D_kin and therefore the excess. Dam-Lewis-Brewer 2023 CONFIRMED the CatWISE excess (~5.7σ, ~2.7× kinematic) under a full Bayesian Poisson dipole+density treatment; the "significance drops under proper nuisance treatment" story belongs instead to the Quaia analyses (Mittal/Oayda/Lewis 2024), which found that survey consistent with the kinematic expectation. The IR catalogs therefore split against each other, and the split is driven by the x/alpha and selection-function treatment, not the estimator. This project's leverage is measuring `x` honestly at the true flux limit with incompleteness correction, and pre-registering its tolerance, BEFORE computing the excess. This is the analogue of "the systematic lives where the field looks away" — here it lives in the nuisance parameters, not the headline estimator.

### 9.4 Retractions unwind backlogs

If a result is retracted, follow-up items that would have refined the result generally become moot. Do not pre-spend on refinements to a result that hasn't yet survived its own validation gate.

### 9.5 Internal consistency does not certify scientific reality

A finding can be internally consistent — two estimators agreeing, passing regression gates, reproducible statistic, coherent paper draft — and still be a structural artifact (e.g., a shared selection gradient present in both IR surveys). Internal consistency tells you the implementation matches the spec. The external validation triad (pre-registration + injection-recovery + cross-survey/cross-wavelength cross-check + independent peer review) is what tests whether the spec itself measures what it claims. The §3 gate exists for this reason — and the cross-WAVELENGTH arm is what separates "two IR catalogs share a systematic" from "a real cosmic dipole."

### 9.6 Additive-only architecture survives retraction cleanly

When a session adds new code paths rather than mutating existing ones, a later retraction of any one session's result leaves all prior sessions' code paths bit-reproducible. This makes retraction a *clean* event rather than an entangled global unwind.

### 9.7 The matter-dipole literature has a clean lineage worth honoring

Ellis & Baldwin 1984 derived the kinematic prediction D_kin = [2 + x(1+alpha)]·beta. Singal 2011 (arXiv:1110.6260; v~1600±400 km/s, ~4× the CMB velocity, ~3σ, direction consistent with CMB) and Blake & Wall 2002 (Nature 416:150; NVSS >15 mJy, dipole in the CMB direction and consistent with the kinematic expectation) measured the radio (NVSS) dipole — note the radio literature itself splits, excess vs consistent. Secrest et al. 2021 (arXiv:2009.14826) reported a CatWISE2020 AGN dipole ~2× the kinematic prediction, rejecting the kinematic-only hypothesis at ~4.9σ; their 2022 follow-up (arXiv:2206.05624) combined CatWISE quasars + NVSS radio galaxies to ~5.1σ. Dam, Lewis & Brewer 2023 (arXiv:2212.07733) re-analyzed CatWISE under a full Bayesian (Poisson dipole+density) framework and CONFIRMED the anomaly at ~5.7σ (~2.7× kinematic), explicitly independent of the statistical methodology. The nuisance-sensitive / consistent-with-kinematic result belongs instead to the QUAIA analyses — Mittal, Oayda & Lewis 2024 (arXiv:2311.14938, with a Jun-2024 erratum correcting the spectral-index distribution) found the Quaia quasar dipole CONSISTENT with the kinematic expectation in amplitude and direction. So the IR data SPLIT AGAINST THEMSELVES — CatWISE ~5σ excess vs Quaia consistent-with-kinematic — and the crux is the nuisance treatment (x, alpha) plus selection-function/clustering handling, not the estimator (groups agree on D). As of 2026, the excess is one of the most-cited live tensions with the Cosmological Principle; the literature has not converged. This project's contribution is a disciplined, pre-registered, cross-wavelength reproduction: either we confirm the excess at the cleanly-disciplined level across IR + radio (a real CP-tension result) or we report that it does not survive honest nuisance treatment + the cross-wavelength gate (a real null that locates the systematic). Both publishable.

### 9.8 Why this section is awareness and not anti-patterns

The §6 anti-patterns table encodes rules that have direct mechanical counters. The items in §9 are softer: signals to recognize, not behaviors to forbid. Promoting any of them into §6 would create false constraints when the underlying domain shifts. If a §9 pattern is later confirmed to apply specifically to matter-dipole work, the right move is to add it as a §6 row with a dipole-specific counter — not to inherit the past project's specific counter wholesale.

### 9.9 When to update this section

Add a new §9 subsection when this project's work produces an incident that confirms or contradicts one of the patterns above, OR identifies a genuinely new methodological pattern not in §6 yet but worth flagging for future awareness. Removing a §9 subsection is also valid when this project demonstrates the pattern does not apply in this domain. This section is meant to evolve with the project, not stay frozen.
