# cosmic-dipole goals

## Long-term

Produce a disciplined, reproducible verdict on the cosmic matter dipole — specifically the EXCESS over the Ellis-Baldwin kinematic prediction — applying the validation triad (pre-registration + injection-recovery + Monte-Carlo significance + cross-survey/cross-wavelength cross-check + independent adversarial review + state audit). Outcomes can be:
- **CP-TENSION**: a pre-registered confirmation that the excess over D_kin is significant, consistent in direction across ≥2 independent surveys (≥1 independent wavelength), and robust to every selection systematic — a defensible breach of statistical isotropy.
- **KINEMATIC-CONSISTENT / null**: the measured dipole sits within tolerance of D_kin once `x` and `alpha` are measured honestly per survey, demonstrating that historical excess claims were sensitive to nuisance treatment.
- **SYSTEMATIC-DOMINATED**: the excess appears in one survey/wavelength but fails the cross-wavelength gate or a fitness gate, locating the systematic origin honestly.
- **UNCLASSIFIED**: anything the frozen table doesn't cover — surfaced, not forced.

## Near-term (Session 1)

Two steps, in order:
1. **Phase 0 — literature lock (ANALYZE).** WebFetch + pin the state of the art (Ellis-Baldwin 1984; Secrest 2021 arXiv:2009.14826 + 2022 follow-up; Dam-Lewis-Brewer 2023 arXiv:2212.07733; Storey-Fisher 2024 / Quaia; Singal 2011; Blake-Wall 2002). Produce a prior-art table: each catalog's selection, mask, flux/mag limit, measured `x`, `alpha`, reported D, apex, and significance — the exact numbers we must reproduce or beat.
2. **Propose the frozen pre-registration** (estimator constants + verdict table + masks + thresholds) for sign-off BEFORE any real-data dipole is computed.

## Non-goals

- Not building a new theoretical model for the dipole. We test whether the excess over D_kin is real and isotropy-breaching under disciplined methodology; we do not adjudicate the cosmological mechanism if it is.
- Not reusing the prior matched-filter detector. That operates on temperature maps; this is a count-dipole estimator on point catalogs — new, frozen code. Methodology is inherited; estimator code is not.
- Not chasing every isotropy anomaly in parallel. One pre-registered test, finished cleanly, then potentially next.

## Scope discipline

This project inherits the operational discipline embedded in `CLAUDE.md` §3-§6 from the start. Specifically:
- The headline statistic is the MC tail of the EXCESS (D − D_kin), never the raw dipole amplitude.
- `x` and `alpha` measured per survey at the actual flux/mag limit with incompleteness correction — never an unstated borrowed default.
- Cross-survey AND cross-wavelength agreement required before any verdict above PRELIM.
- Density-vs-ecliptic and density-vs-galactic-latitude fitness pre-check before classifying each arm.
- No post-hoc verdict-table categories.
- No `brain_update` on pre-existing memory IDs.
- All amendments cite-forward, never in-place edits.
- Mid-arc adversarial review and pre-publication state audit are non-optional.
