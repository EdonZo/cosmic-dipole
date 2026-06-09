# cosmic-dipole

A pre-registered, Monte-Carlo-calibrated, multi-survey, cross-wavelength test of the cosmic matter dipole — the Ellis-Baldwin test of the Cosmological Principle — using the disciplined methodology developed in prior cosmology work.

## Status

Scaffolded. No findings yet. Session 1 runs Phase 0 (literature lock) and then proposes the frozen pre-registration (estimator constants, scale, masks, verdict table) for sign-off before any real-data dipole is computed.

## The question

Standard cosmology treats the CMB dipole as purely kinematic — our ~370 km/s motion toward (l,b) ≈ (264°, 48°). Ellis & Baldwin (1984) then predict a MATCHING dipole in the number counts of distant sources:

```
D_kin = [2 + x(1 + alpha)] * beta,   beta = v/c
```

where `x = dlogN/dlogS` is the integral count slope at the flux/mag limit and `alpha` is the source spectral index. Secrest et al. 2021 (arXiv:2009.14826) measured a CatWISE2020 AGN count dipole roughly TWICE this prediction, rejecting the kinematic-only hypothesis at ~5σ. Dam, Lewis & Brewer 2023 (arXiv:2212.07733) argued the tension is sensitive to nuisance treatment. The literature has not converged.

**Pre-registered question:** is the EXCESS over the kinematic prediction (a) significant, (b) consistent in direction and amplitude across independent surveys, and (c) robust to every selection systematic — i.e. a real breach of statistical isotropy — or is it a catalog systematic?

## Data products (pinned in `data/<name>/MANIFEST.yaml` with SHA256 + URL)

1. **CatWISE2020 AGN** (Secrest-2021 selection) — PRIMARY, for comparability.
2. **Quaia** (Gaia × unWISE quasars, published selection function + redshifts) — independent IR product.
3. **NVSS and/or RACS** radio sources — independent WAVELENGTH and instrument; the strongest cross-check against a shared optical/IR systematic.

A real cosmic dipole agrees in direction across all three; a selection systematic will not.

## How to run a session here

1. Open Claude Code in this directory. The `.claude/cosmic-dipole-boot.sh` SessionStart hook pre-flights Brain context.
2. Acknowledge the protocol when prompted.
3. Per CLAUDE.md, every session is exactly one mode: `EXPLORE` / `ANALYZE` / `VALIDATE` / `PUBLISH`. Don't mix.

## Where things live

- `CLAUDE.md` — structural rules + caps + canonical memory chain.
- `GOALS.md` — running statement of where we're trying to go.
- `subagents/` — advisory scratch outputs informing scope. Not primary research artifacts.
- `data/` — pinned catalogs (gitignored except VERSION/MANIFEST files).
- `scripts/`, `cosmic_dipole/`, `tests/`, `state/`, `paper/` — to be created by Session 1+.

## Methodology lineage

The discipline embedded in `CLAUDE.md` is the operational pattern set developed across prior cosmology arcs in this workflow. Key conventions enforced from the start:

- Pre-registration with a mechanical verdict table including an UNCLASSIFIED escape hatch, frozen before unblinding.
- The headline statistic is the Monte-Carlo tail of the EXCESS over D_kin, not the raw dipole amplitude.
- `x` and `alpha` measured per survey at the actual flux/mag limit with incompleteness correction.
- Cross-survey cross-check on ≥2 independent surveys, with ≥1 independent wavelength (radio), before any verdict above PRELIM.
- Density-vs-ecliptic and density-vs-galactic-latitude fitness pre-check on each survey before classification.
- Injection-recovery on isotropic mocks (verify unbiased amplitude + apex recovery; state detectable excess at N sigma).
- Mid-arc adversarial review between unblinding and writeup, not only end-of-arc.
- State audit (independent empirical re-derivation of every quoted number, including a declared-constant-is-actually-invoked check) before any external publication.

The intent is to produce either a clean confirmation of the excess under stricter methodology (a CP-tension result) or a null that locates the systematic and shows the historical claim was sensitive to nuisance treatment (a methodology result). Both serve the field.
