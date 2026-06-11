# cosmic-dipole

**A pre-registered, blind, Monte-Carlo–calibrated, cross-wavelength test of the cosmic matter
dipole** — the Ellis & Baldwin (1984) test of the Cosmological Principle — across CatWISE2020
(mid-IR), Quaia (IR), and NVSS + RACS-low (radio).

> **Headline verdict: PRELIM.** This work neither claims a detection of a Cosmological-Principle
> violation nor a null. It reports what a disciplined, pre-registered, blind re-analysis can and
> cannot establish with current data — and, just as importantly, where the systematic hides.

Companion working paper: [`paper/draft.md`](paper/draft.md) (v0.2, preliminary).
Release: **v0.2-prelim**.

---

## The result in one honest paragraph

On **CatWISE2020** mid-IR quasars we recover a count dipole `D = 0.0169`, an excess over the
kinematic expectation `D_kin` of about **1.78 × D_kin**, significant at **~5.3σ (raw) /
~4.7σ (leakage-carried)** — the lower edge of a goodness-of-fit–validated generalized-χ tail,
corroborated by 10⁶ direct mocks. Because the lower edge sits **below 5σ**, and because the
single-survey IR arm's dominant systematics (ecliptic scan-depth, galactic extinction) are
**ℓ=1-degenerate** with the signal — any template-based cleaning strong enough to remove them also
removes a real dipole — the IR arm is held **UNCLASSIFIED-by-unfitness**. The **Quaia** arm,
the field's strongest contrary IR dataset, **fails its fitness gate** against the published
selection function and was **never unblinded**. A cross-wavelength check against **NVSS** radio
finds the apexes **consistent (8.0°, tolerance 15°)** but **underpowered** (radio apex error
20.5° exceeds the tolerance), so the shared-systematic hypothesis is **neither rejected nor
confirmed**; a frame-independent shared *local-structure* dipole is, additionally, structurally
outside the reach of the cross-wavelength logic. A pre-registered attempt to upgrade to a
**≥5σ three-arm joint statistic** using **RACS-low DR1** was **terminated before unblinding**:
RACS failed its declination-frame fitness gate and carries a declination leakage of 1.69 × `D_kin`,
98% co-linear with the NVSS axis — it cannot serve as independent radio confirmation. **The
result stands at PRELIM.** Redshift-resolved tracers (DESI quasars) are identified as the clean
discriminator; that arm is **pre-registered and in progress** (see below).

**Mandatory disclosure (carried from the frozen pre-registration):** two of the three arms
(CatWISE-IR, NVSS) were pre-seen; the combined statistic was frozen *before* the third arm was
acquired.

---

## What makes this different: discipline frozen *before* the data

The 20-year Ellis–Baldwin dispute does not hinge on the dipole estimator — groups agree on the
measured amplitude `D`. It hinges on two nuisance numbers (the count slope `x` and spectral
index `α`, which set `D_kin`) and on the treatment of selection systematics. So this project
freezes all of that *before* looking at any excess:

- **Pre-registered verdict table** with a mechanical CP-TENSION / KINEMATIC-CONSISTENT /
  SYSTEMATIC-DOMINATED / **UNCLASSIFIED** classification, frozen before any dipole was computed.
- **Headline statistic = the Monte-Carlo tail of the EXCESS over `D_kin`**, not the raw dipole.
- **`x` and `α` measured per survey** at the true flux/magnitude limit with incompleteness
  correction — never a borrowed literature default.
- **Fitness pre-check** (density-vs-ecliptic and density-vs-galactic-latitude) gates every arm
  *before* classification; failing it → UNCLASSIFIED-by-unfitness.
- **Injection-recovery** on isotropic mocks validates every correction is signal-safe.
- **Cross-survey + cross-wavelength** required before any verdict above PRELIM.
- **Independent adversarial review + an empirical state audit** before publication.
- **Additive-only, byte-identical estimator core** across the whole multi-session arc — every
  amendment is a cite-forward pre-registration, never a mutation of a past prediction.

The full frozen ruleset lives in [`CLAUDE.md`](CLAUDE.md).

---

## Repository map

| Path | What it is |
|---|---|
| `cosmic_dipole/` | The frozen estimator + pipeline (quadratic count-dipole estimator, Poisson-ML cross-estimator, generalized-χ tail, fitness gates, clustering-aware nulls, template deprojection). The estimator core is byte-identical across the arc. |
| `scripts/` | Per-session `*_run.py` / `*_recover.py` (kill-and-recover) and `render_*.py` figure generators. |
| `tests/` | 29 tests (estimator, tail, amendments, fitness). |
| `state/` | Committed result JSONs (provenance for every quoted number). Binary mocks, null logs, and figures are gitignored — regenerable from seed. |
| `data/<survey>/` | `VERSION` + `MANIFEST.yaml` (release id, download URL, SHA256). The catalogs themselves are gitignored — pinned, not redistributed. |
| `paper/` | `draft.md` (v0.2 working paper) + `A10_closeout_note.md`. |
| `review/` | The full adversarial-review + state-audit trail (see below). |
| `state/A11_PREREGISTRATION_FROZEN.md` | The frozen pre-registration of the **DESI-QSO arm** (see "What's next"). |

---

## Reproduce it

The committed tests and figures need **no proprietary catalogs** — they run on committed mock
and result JSONs.

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e .

pytest                                    # -> 29 passed

python scripts/render_significance_vs_x.py   # Figure 1  (significance vs the count slope x)
python scripts/render_apex_map.py            # Figure 2  (IR + radio apexes vs CMB)
python scripts/render_leakage_budget.py      # Figure 3  (declination ell=1 leakage budget)
python scripts/render_null_tail.py           # Figure 4  (null tail + observed excess)
# figures are written to state/figures/ (gitignored)
```

To reproduce the *data* arms, acquire each catalog from the URL + SHA256 pinned in
`data/<survey>/MANIFEST.yaml` and place it under `data/<survey>/`.

---

## The audit trail

Every external-facing claim passed independent adversarial review and an empirical state audit
(re-derivation of every quoted number from on-disk artifacts), per `CLAUDE.md` §3.9–§3.10:

- [`review/adversarial_review_A8.md`](review/adversarial_review_A8.md) — IR declination/leakage budget.
- [`review/adversarial_review_joint.md`](review/adversarial_review_joint.md) — joint cross-check (drove the language downgrade; PRELIM unchanged).
- [`review/racs_disqualification_review.md`](review/racs_disqualification_review.md) — independent RACS disqualification.
- [`review/state_audit.md`](review/state_audit.md) — v0.1 state audit.
- [`review/state_audit_v02.md`](review/state_audit_v02.md) — v0.2 state audit.
- [`review/fable5_june_9.md`](review/fable5_june_9.md) — independent full-arc verification.
- [`review/draft_review_v01.md`](review/draft_review_v01.md) — v0.1→v0.2 draft review (13-item fix list, all closed).
- [`review/release_review.md`](review/release_review.md) — release-files review of the public artifacts (README, CITATION, LICENSE; CLEAR TO PUSH).

---

## What's next: the DESI arc (pre-registered, in progress)

The arc established that the radio surveys examined here (NVSS, RACS-low DR1) cannot deliver an
independent dipole confirmation, and that the one alternative the cross-wavelength logic cannot
reject is a **shared local-structure dipole**. Redshift-resolved spectroscopic quasars kill that
by construction. The DESI-QSO joint-statistic amendment is **already frozen**:

> [`state/A11_PREREGISTRATION_FROZEN.md`](state/A11_PREREGISTRATION_FROZEN.md)

This file is committed to the public repository **before any DESI data has been acquired and
before any DESI dipole has been computed.** That is deliberate: **the public git timestamp on
this commit is the pre-registration proof.** The verdict table, the robustness floor, the
gates, and every pinned constant are fixed here in advance; the next session acquires DESI DR1
"unblinded-last" and builds strictly under these frozen gates. No DESI dipole exists in this
repository.

---

## Status & honesty notes

- Verdict is **PRELIM** throughout — "consistent with", never "confirms"; no combined σ is
  claimed.
- This is a **working paper and research code release**, not a peer-reviewed publication.
- The arc ran multi-session, every gate honored, **retraction-free**; the RACS third arm was
  killed by its own fitness gate *before* it could spend the blind — the discipline doing its
  job.

## License & citation

- **Code** is released under the [MIT License](LICENSE).
- To **cite this work**, see [`CITATION.cff`](CITATION.cff).

## Lineage

The methodology embedded in `CLAUDE.md` — pre-registration with a mechanical verdict table and
an UNCLASSIFIED escape hatch, injection-recovery, cross-product/cross-wavelength
systematic-rejection, mid-arc adversarial review, and state audit — is the operational pattern
set developed across prior cosmology arcs in this workflow.
