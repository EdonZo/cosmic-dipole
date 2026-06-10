# Independent Verification Review — the ENTIRE cosmic-dipole arc

**Reviewer:** Fable 5, fresh context, 2026-06-09. I did not build this pipeline.
**Mandate:** even-handed verification of the whole arc — problem framing, methodology, terminal result, what was missed, path to discovery — finding both OVERclaims and UNDERclaims. The two prior reviews attacked from the skeptic side; this review adjudicates where the truth lies, in both directions.
**Isolation held:** Brain read-only (recall only, zero writes). No edits to `cosmic_dipole/`, `scripts/`, `data/`, or any frozen artifact. My only writes are this file and five throwaway scripts + their outputs under `review/` (`fable5_rederive_main.py`, `fable5_addendum.py`, `fable5_power_redo.py`, `fable5_direct_mc.py`, plus `fable5_nulls.npz`, `fable5_main_out.json`, `fable5_direct_out.json`, logs). This verdict is advisory; nothing changes until the user acts.

**Artifacts audited at HEAD `583c8db`.** Memory chain confirmed by recall: pre-registration `0ac4f578`; amendments A1 `44c663e2`, A2/A2′ `0f98af8d`, A3 `7e3ce420`, A4 `b44caf7c`, A6 `da351464`, A8 `b6a4d03b`, A9 `b6330667` (A5 `0074e6bf` and A7 `70fef592` confirmed by consistent cross-citation in S10/S12/A8-review; full bodies not re-pulled); radio pre-reg `fda03001`; prior-art lock `2f1669b0`; dataset pins (CatWISE Zenodo 8303800, Quaia Zenodo 10403370, NVSS VizieR VIII/65 — manifests on disk with SHA256, all three data files present and loadable); caveats `5aaf6434`/`97e75db8`/`00a9dce4`; findings S2 `fb5a83a6`, S5 `ccd11a0e`, S6 `7b1add21`, S7 `ac806479`, S7b `1f626609`, S8 `d8c88642`, S9 `55e431c6`, S10 `6227378d`, S11 `8f3a0500`, S12 `a0c26117`, S13 `afc0a426`, R1 `820ae5da`, R2 `c1c207a5`, A8-reject `301af494`, joint `a5dcab16`, reclassified joint `17213e5d`. Both prior reviews read in full (`review/adversarial_review_A8.md`, `review/adversarial_review_joint.md`) and re-judged, not inherited.

---

## 0. Mechanical verification — the record is real

Before judging interpretation I re-ran the terminal measurement from scratch (`review/fable5_rederive_main.py`, recorded seeds 700001/800001, 10⁴ nulls per arm regenerated):

| Quantity | Recorded (`state/joint_unblind_results.json`) | My re-run | Match |
|---|---|---|---|
| IR D (raw) | 0.016888116395619254 | identical | bit-exact |
| IR apex (l,b) | (243.26202468226876, 26.680858053601156) | identical | bit-exact |
| IR excess T | 0.01150155122897797 | identical | bit-exact |
| IR frac_ge | 0.0 | 0.0 | ✓ |
| IR apex err (stat) | 8.683765229448593 | identical | bit-exact |
| radio D / apex / T / frac / apex err | 0.015297809…, (227.73,32.81), 0.011734…, 0.0119, 20.548… | identical | bit-exact |
| sep full corr/raw, excess corr/raw | 8.026 / 14.796 / 9.273 / 19.663 | identical | ✓ |

Also verified: 29/29 tests pass; `cosmic_dipole/estimator.py`, `sky.py`, `constants.py` byte-identical from Session 2 (`c751981`) to HEAD (`git diff` empty); `state/s13_leakage.json` byte-identical (SHA256 `b8448177…`) between its Session-13 commit `bb3ad6c` (17:41) and HEAD — committed **22 minutes before NVSS was even downloaded** (R1 `2657e4c`, 18:03). The A9 leakage correction is therefore provably blind to radio. D_kin arithmetic re-derived by hand for both arms (IR 0.006470, radio 0.004431 — exact). The CatWISE result independently lands 4.9° from Secrest-2021's apex at 8.7% higher amplitude — a healthy external sanity check.

**The record is bit-reproducible end to end. Every dispute below is about interpretation, statistical method, and language — not arithmetic.** That is itself a rare and creditable property; neither prior review found a number that didn't reproduce, and neither did I.

---

## 1. Is the problem well-posed? — YES, with refinements

The Ellis–Baldwin framing (D_kin = [2 + x(1+α)]β; significance = MC tail of T = |D_vec − D_kin·ĉ_CMB|) is the standard, correct formulation, and three design choices are genuinely strong:

1. **The excess-vector statistic.** T is the magnitude of a 3-component residual; the MC null computes its exact distribution, so the look-elsewhere over direction is captured by construction (the pre-reg's N_eff≈3 note is correct). No hidden trials factor.
2. **The crux placement.** §9.3's thesis — the dispute lives in x and α, not the estimator — is right per the literature, and the arc's honest per-survey x measurement (A3 integral rule) with the significance-vs-x curve is exactly the right treatment of an irreducibly definitional nuisance.
3. **The cross-wavelength frame-orthogonality logic** (WISE systematics live in ecliptic/galactic frames; NVSS's in equatorial) is the correct physical rejector for *frame-specific selection* systematics — with the limitation (correctly recorded in `17213e5d` caveat (c)) that it does **not** address frame-independent shared LSS.

Refinements the setup misses (none fatal):

- **α central value: median vs mean.** D_kin is *linear* in α, so the population-effective boost wants a (flux-weighted) **mean**, not the median. CatWISE: mean α=1.230 vs median 1.122 → D_kin 0.006674 vs 0.006464 (+3.2%) → excess down ~2×10⁻⁴ (≲0.1σ). Direction: the median choice is mildly **anti-conservative**. Pre-registered, so honest — but a referee will ask.
- **Population-level E-B corrections** (per-source α coupled to flux-dependent x; evolution effects — the modern Dalang–Bonvin-type refinements, cf. arXiv:2503.02470 in the arc's own frontier lock) are not modeled. Likely few-% effects on D_kin; flag for any publication.
- **No frequency-dependence discriminant.** Secrest-2022's "no frequency dependence" check is a cheap extra systematic test the arc never ran.
- **The intrinsic-dipole vs velocity-boost distinction is never formalized**, which later corrupts the amplitude-comparison logic (see §3.3 and §4.2): a velocity-type excess predicts excess_IR/excess_radio = D_kin,IR/D_kin,radio = 1.46; an intrinsic density dipole predicts ≈1 (modulo tracer bias). The arc (and the joint review) treated 1.46 as "the" prediction.

---

## 2. Is the methodology sound? — Sound spine, one major terminal-step failure, several real gaps

The spine — pre-registration → injection-recovery with corrections-in-the-loop → fitness gates → blind systematic budgets → frozen cross-check → external review — is sound and was *executed* with unusual discipline. The estimator (`estimator.py`: OLS monopole+dipole, Crawford-debiased magnitude, vector-based statistic) is correct and validated to 1e-8 noiseless. The signal-safety concept (injection-recovery **with the correction in the pipeline**, S10/S11's catch of the D3 depth correction eating ℓ=1) is the best piece of methodology in the arc and is publishable on its own.

### M1 (MAJOR): the terminal significance was never actually computed — the quoted "4.26σ" is a clip floor

`scripts/joint_unblind.py:73`:
```python
sig = float(stats.norm.isf(max(frac, 1.0 / (10 * N_MOCKS_FLOOR))))
```
The IR excess exceeded **all 10⁴ nulls** (`frac_ge = 0.0`), so "σ=4.26" is exactly `norm.isf(1e-5)` — the floor, not a measurement. Meanwhile:

- The frozen D4 (in `0ac4f578`) mandates tail extrapolation ("fit EMPIRICALLY"; validated gen-chi saddlepoint, A2 `0f98af8d`), implemented and validated in `cosmic_dipole/tail.py:66-117`.
- The escalation policy is implemented at `cosmic_dipole/nulls.py:195-205` (`escalation_n_mocks`: within 0.5σ of the bar → `N_MOCKS_ESCALATION`), with the constant declared at `constants.py:56` ("escalation floor if the real statistic nears 5-sigma").
- `nulls.py:181-192` (`classify_sigma`) expects a **lower-edge-of-tail-band** σ.

None of this was invoked at the only place a real dipole was ever computed. The observed statistic sits at **1.045 × T5** (T5 = 0.011006, the 5σ-global threshold under their own validated tail; `review/fable5_addendum.py`) — i.e., *past* the 5σ threshold on the raw statistic — which is precisely the regime the escalation clause was written for. This is the project's own §3.10 failure mode ("declared-but-unused constants… caught by state audit") sitting in the headline result. Ironically the error is **conservative**: the floor understates the IR arm. My re-derivation, using their frozen machinery on the regenerated nulls:

| IR significance (x=1.529) | value |
|---|---|
| recorded (clip floor) | 4.26σ |
| gen-chi saddlepoint, empirical Cov (GoF KS p=0.13, PASS) | **5.26σ** (p=7.0×10⁻⁸), bootstrap [5.23, 5.29] |
| POT alternative across thresholds 90–98% | 4.73 – 7.0σ (97th: 4.73; 98th: 4.83; 99th pathological — GP endpoint artifact) |
| direct, model-free (my 3×10⁵ extra nulls, `fable5_direct_mc.py`) | 0 exceedances → p < 3.3×10⁻⁶; largest null T = 0.00978 vs observed 0.01150 |
| leakage-subtracted (T=0.01041 = 0.945×T5) | 4.68σ; leakage-inflated-null variant 4.60σ |
| x-scan, raw / leakage-corrected | x=1.45: 5.35/4.76 · x=1.7: 5.09/4.50 · x=2.0: 4.79/4.21 |

**Honest IR statement:** "the excess exceeds every one of the 10⁴ terminal nulls and all 3×10⁵ further independent nulls; the validated tail model places it at ≈5.3σ raw / ≈4.7σ with the leakage systematic carried, falling to ≈4.2σ at the most conservative x" — i.e., **a band of ~4.2–5.3σ whose lower edge does not clear 5σ**. Under the frozen "≥5σ at the LOWER edge" rule, PRELIM is still the correct bin — but for the right reasons, not because "4.26 < 5".

### M2 (MAJOR): asymmetric leakage treatment at the terminal step

A9 (`b6330667`) corrects the **apex** for the leakage L (joint_unblind.py:98) but the quoted excess/significance uses the **raw, uncorrected** vector. If L is contamination, the significance should carry it too (subtract: 4.68σ; or inflate nulls: 4.60σ). With the floored 4.26σ this asymmetry was masked; had the honest tail been quoted it would have produced a ~0.6σ overstatement. Nothing froze the excess-magnitude treatment of L — a pre-registration gap. Any publication must apply L consistently to both observables.

### M3 (MAJOR): the cross-check's evidential weight was quantified wrong — in the UNDER direction (by both the team-as-enacted and the joint review)

Three compounding problems, all now in the enacted record (`17213e5d`):

1. **Power mis-calibration.** `review/power_lr.py:21-28` feeds the 68%-radius apex errors (20.5°/9.0°) into a tangent-plane Gaussian as **per-axis σ**. For a symmetric 2D Gaussian the 68% radius is 1.515σ_axis, so the simulated scatter is ~1.5× too wide. I reproduce their P(sep≤15°|real)=0.217 only under the mis-calibration; correctly calibrated it is **0.42** (`fable5_power_redo.py`). The direction-only likelihood ratio is **~11.5**, not ~6.
2. **The radio amplitude information was discarded.** The cross-check verdict and both reviews treat the radio arm as direction-only. But under the systematic hypothesis ("IR excess is an artifact; no cosmic excess"), the radio arm's own 2.26σ excess (MC p=0.0119) is an independent 1.2% fluctuation that the hypothesis must absorb *before any direction information*. The full-vector Gaussian LR for the radio measurement is **≈305 (intrinsic-dipole flavor) / ≈138 (velocity flavor)** against the no-excess hypothesis — versus the recorded "LR ≲6, could be ~1."
3. **"Could be ~1 vs an axis-aligned systematic" is not supportable against the *identified* axes.** Every systematic axis the arc itself identified is far from the radio apex: NGP 57°, leakage axis (284.5,−14.9) 72°, anti-leakage 108°, ecliptic pole 102° (anti 78°). An IR excess pointing along any of them would have produced DISAGREE or deep-UNCLASSIFIED separations (≥40–50°), not 8.0°. The LR~1 scenario requires an *unidentified* systematic coincidentally within ~15° of the radio apex (a-priori sky fraction 1.7%). Moreover the IR arm's own quantified coherent systematic budget — L=0.00231 plus the ~6%-of-D_kin direct ℓ=1 term ≈ 0.00039 — totals **≈0.0027 ≈ 23% of the observed excess (0.0115)**. A pure-systematic explanation needs ~4× the arc's own measured budget, pointing somewhere no identified mechanism points. (The honest residual risk is the *unmodeled* part — the Eddington-bias residual the external templates don't trace — which is why this remains a caveat, not a clearance.)

Genuine counterweights that keep this from flipping to "confirmed": the radio amplitude was never injection-recovery-validated (7.7% bias bound at D_kin, S/N-floor-limited — recorded honestly in `c1c207a5`), the Gaussian LR assumes the radio null is complete (see M4), and P(agree|systematic, full apex incl. shared kinematic pull) = 3.6% — the joint review's §2.3 doubling argument is correct and stands.

### M4 (MAJOR): the radio arm's null model is missing its two known contaminants

- **No local-source removal.** Blake & Wall 2002's *first step* was excising NVSS sources associated with local galaxies; Tiwari & Nusser 2016 find ~60% of the NVSS clustering dipole originates at z<0.1. The arc's radio selection (`radio.py:24-27`: S>15 mJy, |b|>10, dec>−40) has no z-cut, no cross-match, no bright-source mask. Critically, the fiducial clustering term in the nulls (`radio.py:32`, C₁=10⁻⁵, Gaussian synfast) models clustering **variance** (random direction per mock) — it cannot model the **fixed local-structure dipole expectation**, which physically points toward the actual local structure, i.e., broadly CMB-ward (our velocity is *caused* by that structure). This is the leading unkilled alternative for a chunk of the radio excess, and it evades the cross-wavelength logic because it is frame-independent and shared. (The IR arms are far less exposed: color-selected z~1.4 median, Quaia z>1, and the pinned Tiwari+2024 C₁=0.91×10⁻⁶ is small.)
- **Component vs source counting.** NVSS at 45″ resolves bright doubles into multiple catalog **components**; the pinned 1,773,484 is the component count, used directly. Multi-component sources produce overdispersion that inflates dipole detections — the subject of arXiv:2509.16732 (PRL 2025), which introduces a negative-binomial estimator for exactly this and finds the amplitude *uncertainty* grows by up to ~60%. Our radio σ=2.26 is therefore likely modestly overstated; the joint numbers in §5 inherit this.

### M5: the D1 cross-estimator never ran on a real dipole

The Poisson-ML cross-check is implemented (`scripts/unblind.py:46-67`) but gated behind a fitness PASS that never happened (`unblind.py:93-95`), and `joint_unblind.py` omits it. The terminal dipoles are single-estimator numbers. D1's agreement tolerance formally binds only above PRELIM — but it is cheap, and its absence at the only real measurement is a gap a referee will find. (At these S/N levels OLS and Poisson-ML will almost certainly agree; run it.)

### Minor defects (file:line)

- `joint_unblind.py:33,52`: `RADIO_ALPHA=0.75` and `x=0.9098` hardcoded (duplicating `state/sR2_results.json`), vs CLAUDE.md "no hardcoded values"; same for `0.0059` at `session_R2.py:101`.
- `numbercounts.py:81-93`: cumulative counts fitted as if independent Poisson points — x_stat understated (immaterial; syst dominates).
- A4 fitness (`fitness.py:81-96`) tests only P2 in two frames; the A8 reviewer found P4(gal) at z=19.1 — coherent structure outside the gate's basis. Partially mitigated by the leakage's P2→P2+P4 basis robustness (L=0.30–0.36 D_kin), but the gate is mode-incomplete by design.
- `a5dcab16` text error: radio "EXCESS=0.01173 (~3.5x D_kin)" — 0.01173/0.00443 = **2.65×**; 3.45× is D/D_kin. (Propagated nowhere else.)
- Brain memory dates for S7b–S13 say 2026-06-08; git timestamps are 2026-06-09 (14:57–17:41). Bookkeeping nit for the state audit.
- Quaia: alpha pool computed on W1<16.5 rather than the W1<16.4 dipole sample (immaterial); Quaia's α is WISE-band against an optical-G selection (recorded caveat `97e75db8`).

---

## 3. Is the terminal result honestly stated? — Verdict bin correct; prose now slightly UNDER-claims; ordering genuinely respected

**3.1 Ordering/blinding: VERIFIED.** Git proves the freeze sequence: S13 leakage committed 17:41 → NVSS acquired 18:03 (R1) → radio built 18:22 (R2) → joint unblinding 18:55 → review enactment 22:10. The leakage JSON is byte-identical across that span; the cross-check tolerance (Δθ=15°) dates to Session 1, before any data; A8-reject and A9 were frozen at STEP-0 per the record. The dipole-blind discipline through 13 sessions (fitness gates refusing to unblind, `del theta_full` at `session13_leakage.py:51`) is genuine as far as on-disk artifacts can show. The structurally strongest fact in the whole arc: **the leakage correction was frozen before radio existed, and it moved the IR apex 7.1° *toward* radio** (raw 14.8° → corrected 8.0°; excess-apex 19.7° → 9.3°). That cannot be tuning.

**3.2 The PRELIM bin is correct** — under the frozen table it follows from: lower-edge-of-band σ < 5 (my §2.M1 band), CatWISE single-survey UNCLASSIFIED-by-unfitness (A8-reject, properly enacted), and the radio arm's power. None of my findings overturn it. The recommended downgrade from the joint review ("REJECTED"/"genuine CP-tension" removed) was warranted — the original `a5dcab16` headline language did overclaim a rejection the test lacked power to deliver — and it was correctly applied at `583c8db` (language + the L-direction error term, `joint_unblind.py:106`; combined error 22.36→22.42°, immaterial).

**3.3 But the enacted record now UNDER-claims in four quantifiable ways:**

1. "IR 4.26σ" is a clip floor; honest band ≈4.2–5.3σ with the raw central at **5.26σ** and the observed statistic at **1.045×T5** (§2.M1). Both prior reviews repeated 4.26 uncritically.
2. "LR ≲ 6 (optimistic), could be ~1": mis-calibrated and direction-only. Corrected direction-only LR ≈ 11.5; full-vector ≈ 140–300 against a clean-radio no-excess null; the "~1" scenario requires an unidentified systematic pointing at the radio apex (§2.M3) — while it *is* properly capped by the un-modeled radio local-clustering expectation (§2.M4), "~1" overstates the floor.
3. "Amplitude comparison… mildly ANTI-kinematic (1.46 vs ~1.0)": uses raw (noise-inflated) excess magnitudes and a Wald error (±44%) that overstates radio's amplitude uncertainty (~±30% is right for a 3-dof statistic at this S/N). Noise-debiased, the ratio is **1.10 ± 0.42** — 0.8σ from the velocity-flavor prediction (1.46) and 0.25σ from the intrinsic-flavor prediction (≈1). Honest statement: *uninformative between flavors, fully consistent with a common origin* — not "anti-kinematic," and the near-equality is weak evidence FOR a common origin, not zero.
4. "P(sep≤15 | real common dipole)=0.22 — inconclusive most of the time by construction": correct value ≈0.42 (still weak, no longer damning).

**3.4 What the test actually established, quantitatively** (the prompt's explicit questions): the AGREE zone admits 1.7% of random directions (3.6% including the shared kinematic pull — the honest spurious-agreement rate); DISAGREE required sep>37.4° (sky fraction beyond: 89.7%); P(AGREE|real)=0.42, so the test is a coin-flip-grade *consistency* check, not a rejection instrument — the "underpowered" reclassification is right. Within that: the observed 8.0° landed in the favorable 22nd percentile of the systematic-null distribution, the leakage correction (frozen blind) improved it, the radio arm independently shows a p=0.012 excess, and the amplitudes match to 10% (debiased). The evidence *content* of the cross-check is materially larger than the enacted prose concedes; the evidence *ceiling* (shared-LSS escape route, radio's own null-model gaps) is correctly PRELIM.

---

## 4. Did the 16-session amendment chain drift? — Goal-directed, but the brakes worked; prior reviews re-judged

**4.1 My independent read of A1–A9.** A1 (acceptance criterion), A2/A2′ (tail model), A3 (x-window), A4 (fitness regressors) are textbook-honest fixes of genuine defects, each triggered by a validation failure on mocks or spec — not by the data resisting a desired outcome. A3 deserves singling out: the principled rule *increased* the drift from the literature fiducial (1.529 vs 1.7), the opposite of value-tuning. A5→A6→A7→A8 is, as the A8 reviewer said, a four-step goal-directed sequence ("get an IR dipole past the fitness gate") — but every step was authored before computing, three of four *failed their own gates and stopped*, the fourth (A8) was self-flagged as suspect-by-construction and handed to an external review **which rejected it, and the rejection was enacted**. A9 was frozen pre-dipole with the leakage provably pre-radio. The drift *target* was also benign: every finding in the chain restates the PRELIM ceiling; no verdict was upgraded by any amendment.

**Conclusion: no outcome-rationalizing drift in the verdicts.** The honest characterization is "persistent goal pursuit under working brakes." The two real discipline failures are the terminal ones: M1 (the frozen significance machinery abandoned at the finish line — in the conservative direction) and M2 (the asymmetric leakage application — never frozen either way).

**4.2 Re-judging the A8 review (`adversarial_review_A8.md`).** Verdict REJECT — **I concur**, on its strongest ground: a coherent leakage that tilts the apex 8.6–15.8° corrupts the cross-check discriminant whose tolerance is 15°; a single survey cannot self-certify under that. Errors found: (i) §4.1's N-scaling argument is backwards (σ_D ∝ 1/√N *shrinks* with N, so L<σ_D gets **stricter**, not looser, for larger surveys) — already flagged by the project, correctly quarantined; (ii) §4's "physically-anchored" 0.1·D_kin bar is itself part-arbitrary — the measurand is the *excess* (~1.8 D_kin), against which L is 20%, failing a 10%-of-measurand bar by 2.0× not 3.6×; the REJECT survives but the quoted margin is bar-choice-dependent; (iii) minor: it calls L<σ_D's pass at 0.75 "enormous by precision-measurement norms" while §2 correctly shows the decision-relevant comparison is the apex tilt — the review's own decisive argument makes its threshold polemics redundant.

**4.3 Re-judging the joint review (`adversarial_review_joint.md`).** The downgrade verdict — **I concur** (the original "REJECTED"/"genuine CP-tension" was an overclaim). Its §0/§1/§2.1–2.3 are correct and well-executed (I verified the 3.6%-vs-1.7% kinematic-pull doubling independently). Its errors, all in the over-skeptic direction and all now in the enacted record: the §2.5 power/LR mis-calibration (0.22→0.42; 6→11.5), the §4 amplitude treatment (raw instead of debiased magnitudes; Wald ±44% instead of ~±30%; "certainly not supportive" where the debiased ratio is consistent with both excess flavors), the unexamined "4.26σ" floor (§5 takes it at face value — under its skeptic-side mandate, understandable, but it means the review never noticed the project understating its own result), and the "LR could fall to ~1" line, which no *identified* systematic axis supports (§2.M3). Its §3 catch of the omitted L-direction error term was a genuine, verified bug find (low materiality, correctly enacted).

---

## 5. Too conservative or too lenient? — The adjudication

**Against Secrest et al. 2022** (QSO 4.4σ + radio 2.6σ → combined 5.1σ on essentially this data): the arc holds IR 4.26σ(floored) + radio 2.26σ as a *cross-check, not a combination*, per the frozen `fda03001` and the joint review's caveat (e).

**(a) Could a principled joint statistic reach ~5σ without new data? YES — numerically.** Computed on the regenerated terminal nulls (`fable5_main_out.json`), all calibrated on 10⁴ paired mocks with gen-chi/POT extrapolation:

| joint statistic (IR+radio, same data) | σ |
|---|---|
| Stouffer, clipped IR p (the project's own floor) | 4.61 |
| Stouffer / Fisher, honest IR p | 5.32 / 5.51 |
| GLS common-excess vector, raw IR | **6.03** (frac_null 0/10⁴; POT 6.09; apex (232.4, 15.3)) |
| GLS, leakage-corrected IR | **5.58** |
| GLS velocity-flavor (common β_excess) | 6.02 → β_excess = 1.88 β_CMB |
| GLS at most conservative x=2.0, leakage-corrected (est.) | ≈5.1–5.2 |

So Secrest-2022's 5.1σ is *not* statistically over-reached on this data — our stricter pipeline reproduces and even exceeds it when arms are combined, because the two excess vectors add coherently (9.3° apart).

**(b) But our quantified budget identifies what their 5.1σ does not carry, and the un-quantified radio budget cuts both ways.** Three deductions a defensible joint number must survive: (i) the IR coherent leakage (carried: −0.45σ, the 6.03→5.58 step); (ii) the x method-choice envelope (−0.4σ at worst); (iii) the radio local-clustering fixed dipole + component overdispersion (§2.M4) — un-quantified by the arc; literature scales suggest several tenths of σ. Additionally, arXiv:2511.00822 (Nov 2025) shows that a fuller CatWISE error budget (clustering-dipole orientation/cosmic variance as nuisances, higher-order clustering, mask coupling) pulls the published 4.9σ to **3–4σ for realistic scenarios** — the same widening applied to our null (fixed Gaussian C₁=0.91×10⁻⁶) would pull my 5.26σ IR central toward ~4.3–4.8σ (factor-2 C₁ error ≈ −0.2σ; factor-3 ≈ −0.5σ; a free-orientation intrinsic-dipole nuisance costs more).

**Net adjudication: the project is too conservative in its language and too lenient in its radio null model, and the two roughly cancel.** The honest joint significance on existing data, with every quantified systematic carried, is **≈5.0–5.6σ**, degrading to **≈4.5–5.2σ** under a 2511.00822-grade clustering budget and a first-pass radio local-source correction. The PRELIM *classification* is therefore right — not because "4.26 < 5" but because the fully-budgeted number straddles 5σ from below and the joint statistic was not pre-registered (adopting it after seeing both arms would be exactly the post-hoc move the discipline forbids — it can only be legitimized by a new pre-registered amendment, ideally validated on new data, see §7). The PRELIM *prose*, as enacted, undersells: per-arm and jointly, this data sits at the 5σ boundary, not comfortably below it.

---

## 6. What did the whole arc miss? — Blind spots

1. **The cross-check was frozen without a power calculation** (the single most consequential design miss — see (e) below). The radio apex error (~20.5°) was *predictable at pre-registration time* from N=345k and the literature amplitude; nobody computed it before freezing Δθ=15°, so the decisive experiment arrived structurally unable to reject (DISAGREE only beyond 37°), and the arc only discovered this *after* unblinding. A pre-reg power analysis would have forced either RACS acquisition up front or a vector-likelihood cross-check statistic instead of a hard apex cut.
2. **The shared-LSS / local-clustering alternative is modeled as variance, never as a fixed expectation** — and for NVSS not modeled at all (no local-source removal; §2.M4). This is the one alternative the cross-wavelength logic structurally cannot reject, and the arc's only mitigation on the radio side is a generic Gaussian C_ℓ.
3. **NVSS component-vs-source counting / overdispersion** (arXiv:2509.16732) — unaddressed; inflates radio significance and the joint number.
4. **The Quaia arm was abandoned rather than resolved.** The hard fitness gate (z_gal=286!) can never pass on raw selection-function-weighted counts, so the arc never engaged the actual live dispute in the field — CatWISE-excess vs Quaia-kinematic-consistent (Mittal/Oayda/Lewis 2024). A Bayesian selection-function-nuisance treatment (the literature's approach) was the obvious alternative the pre-registration didn't provide for. As stands, "≥2 surveys agree" rests on IR+radio only, and the strongest *contrary* IR dataset is silent.
5. **D1 cross-estimator unexercised on real data** (§2.M5).
6. **No α/x population-level refinements** and the median-vs-mean α choice (§1) — all mildly anti-conservative.
7. **No frequency-dependence test**; no Eddington-bias forward model (the S12 finding correctly identified Eddington bias as the residual driver, then carried it only as "unfitness" rather than modeling it).
8. **The fitness basis is mode-incomplete** (P2-only; P4(gal) z=19 found later by the A8 reviewer).
9. **Nobody ever computed the joint statistic** — for a project whose central claim is multi-survey consistency, the absence of any pre-registered combined estimator (the thing Secrest-2022, Wagenveld-2023, and arXiv:2509.16732 all do) is a strategic, not technical, miss. The frontier moved during the arc: Wagenveld et al. 2023 (NVSS+RACS joint Bayesian: 4.8σ, CMB-aligned, ~3× amplitude), arXiv:2509.16732 (NVSS+RACS-low+LoTSS-DR2 with negative-binomial overdispersion treatment: **3.67±0.49× kinematic, 5.4σ**), arXiv:2511.00822 (CatWISE down to 3–4σ under a full clustering budget), plus the 2025 Colloquium review (arXiv:2505.23526). The arc's results slot *consistently into* this landscape — IR ≈5σ-class raw, radio excess ~2–3σ per survey, joint >5σ before full budgets, ~4.5–5σ after — but the arc engaged none of it after Session 1's lock.

---

## 7. The path to a powered / 5σ result

**Is ≥5σ achievable in principle given the ℓ=1 degeneracy? Yes.** The degeneracy is *per-survey, per-frame*: each survey's selection systematics live on its own axes (ecliptic/galactic for WISE, declination for NVSS, scan-pattern for RACS, Gaia scanning law for Quaia). N surveys with a common excess overdetermine the system; no fundamental ceiling exists there. The genuine floor is the **shared-LSS/clustering budget**, which is addressable with redshifts, not more sky. Ranked by power-per-effort:

1. **RACS-low (+ optionally LoTSS-DR2) second radio arm + a pre-registered joint statistic (A10).** Feasibility: proven — Wagenveld 2023 and arXiv:2509.16732 did exactly this (4.8σ / 5.4σ). For this pipeline: RACS-low DR1 (10⁶-scale source counts at a striping-safe cut, southern sky, 887.5 MHz, independent instrument/frame) plausibly halves the combined radio apex error (~20.5°→~12°), converting the cross-check from unfalsifiable to powered (P(AGREE|real)≈0.8 at a 15° tolerance, spurious rate ~2%, direction-only LR ~40), and roughly doubles radio amplitude weight (single-survey radio ~2.3σ→~3σ-class; joint GLS comfortably >5σ if the excess is real). **This is the single highest-value move** — it simultaneously powers the cross-check, adds a third systematic frame, and feeds the joint statistic. Mandatory companions: negative-binomial/overdispersion treatment + local-source excision (2MRS/RC3-style cross-match or z<0.03 mask) on *both* radio surveys, and the joint statistic frozen **before** RACS is unblinded — that ordering is what makes a ~5σ joint number publishable rather than post-hoc.
2. **Close the IR budget to 2511.00822 grade:** marginalize C₁ uncertainty and an intrinsic-clustering-dipole nuisance (free amplitude+orientation) in the null; re-quote the IR band. This is the difference between "our 5.26σ" and a number a 2026 referee will accept; expect ~4.3–4.8σ raw. Also: run the trivial fixes — escalated direct MC (10⁶ is ~80 min at the measured pace of my fast projector), D1 Poisson-ML on the real dipoles, consistent leakage treatment, mean-α central.
3. **Re-engage Quaia with a selection-function-nuisance Bayesian arm** (pre-registered amendment replacing the hard gate for that arm only). Either Quaia joins at ~kinematic-consistent (capping the joint claim and locating the IR split — a major result either way) or the Mittal result doesn't survive the shared treatment (also major). Leaving it UNCLASSIFIED leaves the field's strongest counter-evidence unexamined by the one pipeline built to arbitrate it.
4. **Decisive future data** (beyond this project's horizon but worth naming in the paper): DESI QSOs (spectroscopic z → compute and excise the clustering dipole directly), VLASS/SKA-precursor radio stacks, SPHEREx/LSST/Euclid AGN samples. A redshift-resolved tracer is the only clean kill of the shared-LSS alternative; it converts the matter-dipole question from "excess over a modeled null" to "tomographic consistency with the kinematic prediction."

What would a **PRELIM-killer** look like? RACS-low disagreeing with the IR apex by >25–30° with its tightened error, or the joint excess collapsing below ~3σ once local-source excision + overdispersion + the full clustering budget are applied. Both are live possibilities; neither is favored by the current evidence.

---

# FINAL VERDICT

**(a) Is the problem well-posed?** Yes. The E-B excess-vector formulation with MC-exact look-elsewhere, per-survey nuisance measurement, and frame-orthogonal cross-checking is the right question asked the right way. Refinements (mean-α, population-level boost corrections, an explicit intrinsic-vs-velocity decomposition, a frequency-dependence test) are needed for publication but none undermines the framing.

**(b) Is the methodology sound?** The spine is sound and unusually well-executed: bit-exact reproducibility across 18 commits, provably blind freezes (leakage pre-radio, git-verified), signal-safety injection-recovery that caught real ℓ=1-eating corrections, and external reviews that were enacted rather than shelved. Against that: **M1** — the terminal significance was never computed with the frozen tail machinery; "4.26σ" is the `norm.isf(1e-5)` clip at `joint_unblind.py:73`, while the implemented escalation policy (`nulls.py:195`, `constants.py:56`) sat uninvoked exactly when its trigger condition (Tobs = 1.045×T5) occurred. **M2** — leakage corrected on the apex but not the significance (nothing frozen either way). **M3** — the cross-check's evidential weight mis-quantified downward (power 0.42 not 0.22; the radio amplitude excess, p=0.012 standalone, dropped from the evidence ledger). **M4** — the radio null lacks local-source excision and overdispersion treatment. **M5** — the D1 cross-estimator never ran on real data. Minor items in §2.

**(c) Is the PRELIM result honestly stated — and is the honest significance higher or lower?** The PRELIM **bin** is correct and the blinding/ordering record is genuine. The original headline ("shared-systematic REJECTED… genuine CP-tension") was an overclaim and the enacted downgrade was right. But the enacted record now **under-claims**: the honest per-arm IR significance is a band ≈4.2–5.3σ (central ~5.3 raw / ~4.7 leakage-carried — confirmed by 3×10⁵ direct mocks with zero exceedances), not "4.26σ"; the cross-check evidence is LR≈11 direction-only and ≈140–300 full-vector against a clean-radio null (capped, realistically, by the un-modeled radio clustering budget — call it "order tens"), not "≲6, possibly ~1"; and the amplitude comparison is debiased-ratio 1.10±0.42 — *consistent with a common origin under either excess flavor*, not "anti-kinematic." Net: **the honest significance is HIGHER than claimed per-arm and jointly (≈5.0–5.6σ joint in-pipeline; ≈4.5–5.2σ under the fullest defensible budget), while the PRELIM classification survives because the lower edge of every honest band sits below 5σ and the joint statistic was not pre-registered.**

**(d) What a publication must include.** The corrected per-arm statement (band + direct-MC floor, escalated 10⁶-mock run); consistent leakage treatment on apex AND amplitude; the D1 cross-estimator result; the six joint-review caveats *with my three corrections* (power 0.42; full-vector LR with its radio-budget cap; debiased amplitude ratio); the radio local-source/overdispersion budget (or the excess re-measured after excision); a 2511.00822-grade clustering-nuisance discussion; the state audit (§3.10) — which should also catch the `a5dcab16` "3.5×" excess-multiple typo and the S7b–S13 memory-date drift; and the honest framing that the cross-check is a consistency test that the result passed in its favorable 22nd percentile, not a systematic rejection.

**(e) The single most important weakness of the whole arc:** **the decisive experiment was frozen without a power analysis.** The radio apex error was predictable from N and the literature amplitude before a single NVSS byte was downloaded; Δθ=15° against a ~20.5° measurement error produced a cross-check that could not reject the hypothesis it existed to test (DISAGREE only beyond 37°), and could only ever deliver "underpowered consistency." Everything else — the LR disputes, the UNCLASSIFIED deadlock, the PRELIM ceiling — flows downstream of that one un-run calculation. (Close second: the terminal-significance floor, M1 — the arc built a 5σ-grade tail machine and then didn't point it at the data.)

**(f) The single highest-value next move:** **acquire RACS-low and pre-register an A10 joint analysis before unblinding it** — joint GLS common-excess statistic (both flavors), negative-binomial overdispersion treatment, local-source excision on both radio catalogs, leakage carried consistently, clustering-nuisance marginalization. One move powers the cross-check (apex error ~20.5°→~12°), adds a third systematic frame, and gives the joint statistic its legitimacy; the in-pipeline numbers say it lands either ≥5σ-with-full-budget (a genuine CP-tension RESULT under the frozen table) or visibly collapses (a located systematic — equally publishable).

**(g) Calibrated bottom line.** The arithmetic is real, the discipline mostly held, and the data genuinely contain an excess the modeled null cannot absorb (0 of 3.1×10⁵ nulls reach it). Where the truth lies: **P(genuine non-kinematic cosmic anisotropy — a real CP violation or an unmodeled-velocity effect) ≈ 0.55**; **P(systematics — dominated by the un-modeled shared/local clustering expectation plus the untraced Eddington-bias residual, with the fuller clustering budget pulling marginal numbers down) ≈ 0.40**; **P(pure statistical fluctuation) ≈ 0.05.** The asymmetry over 50/50 comes from multi-frame apex concordance where every identified systematic axis points elsewhere, the independent radio amplitude excess, and the consistency of this arc's strict-pipeline numbers with four independent literature confirmations; the large systematic share survives because the cleanest IR catalog (Quaia) is kinematic-consistent in the literature and unexamined here, and because the one alternative the cross-wavelength logic cannot touch (shared LSS) is exactly the one the radio null doesn't model. **What would move it decisively:** the RACS-powered pre-registered joint (to ~0.8+ if it holds at full budget; to ~0.2 if the apex disagrees or the excess collapses under local-source excision), or, terminally, a redshift-resolved tracer (DESI QSOs) that computes the clustering dipole instead of modeling it.

The project should be proud of the machine it built; it should now let the machine finish the job it was built for.

---

*Reproduction: `python review/fable5_rederive_main.py` (exact joint re-run + nulls + tails, ~1 min), `python review/fable5_addendum.py` (T5, corrected joint, debiased ratios), `python review/fable5_power_redo.py` (power/LR corrections), `python review/fable5_direct_mc.py` (3×10⁵ direct nulls, ~8 min). Outputs: `review/fable5_main_out.json`, `review/fable5_direct_out.json`, `review/fable5_nulls.npz`. No Brain writes; no pipeline edits.*
