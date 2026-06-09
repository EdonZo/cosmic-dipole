"""Tests for the A1 (acceptance) and A2 (tail) amendments. Estimator core untouched."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import stats

from cosmic_dipole.acceptance import (
    VECTOR_GATE_NSIGMA,
    d7_passes,
    evaluate_grid_point,
)
from cosmic_dipole.constants import D_KIN_FIDUCIAL, FIDUCIAL_N_SOURCES
from cosmic_dipole.estimator import fit_dipole
from cosmic_dipole.nulls import d_kin_vector, excess_T, mock_counts
from cosmic_dipole.sky import build_geometry, lb_to_unitvec
from cosmic_dipole.tail import (
    analytic_dipole_cov,
    fit_pot,
    genchi_sf,
    t5_genchi,
    t5_pot,
    validate_tail,
)

GEOM = build_geometry()


# --- A2: generalized-chi saddlepoint --------------------------------------------------

@pytest.mark.parametrize("q", [4.0, 9.0, 16.0, 25.0, 36.0])
def test_genchi_reduces_to_chi2_3(q):
    """Equal eigenvalues => Q ~ chi^2_3; saddlepoint must match scipy in the tail."""
    sf = genchi_sf(q, np.array([1.0, 1.0, 1.0]))
    ref = stats.chi2.sf(q, 3)
    assert sf == pytest.approx(ref, rel=0.05)  # saddlepoint least accurate just above the mean


def test_genchi_t5_matches_chi3_equal_weights():
    t5 = t5_genchi(np.array([1.0, 1.0, 1.0]))
    ref = np.sqrt(stats.chi2.isf(stats.norm.sf(5.0), 3))
    assert t5 == pytest.approx(ref, rel=0.01)


def test_analytic_cov_matches_mc():
    """Geometry-derived dipole covariance matches the empirical covariance of null fits."""
    cov = analytic_dipole_cov(GEOM)
    dkv = d_kin_vector()
    n = 2000
    vecs = np.empty((n, 3))
    for i in range(n):
        rng = np.random.default_rng(30000 + i)
        vecs[i] = fit_dipole(mock_counts(GEOM, dkv, rng), GEOM).vec
    mc_cov = np.cov(vecs.T)
    # eigenvalues agree within ~10% (2000 mocks); trace within 5%
    assert np.trace(cov) == pytest.approx(np.trace(mc_cov), rel=0.05)
    lam_a = np.sort(np.linalg.eigvalsh(cov))
    lam_m = np.sort(np.linalg.eigvalsh(mc_cov))
    assert np.allclose(lam_a, lam_m, rtol=0.15)


def test_pot_tail_basic():
    rng = np.random.default_rng(3)
    t = stats.chi.rvs(3, scale=1.5e-3, size=20000, random_state=rng)
    pot = fit_pot(t)
    t5 = t5_pot(pot)
    assert t5 > pot["u"] > 0
    # POT 5-sigma threshold within ~10% of the direct chi_3 value for chi_3 data
    ref = stats.chi.isf(stats.norm.sf(5.0), 3, scale=1.5e-3)
    assert t5 == pytest.approx(ref, rel=0.15)


def test_validate_tail_passes_on_real_null():
    """The generalized-chi must FIT the actual estimator nulls (chi_3 was rejected in S2)."""
    dkv = d_kin_vector()
    n = 4000
    t = np.empty(n)
    for i in range(n):
        rng = np.random.default_rng(90000 + i)
        t[i] = excess_T(fit_dipole(mock_counts(GEOM, dkv, rng), GEOM).vec, dkv)
    tv = validate_tail(t, GEOM, n_boot=50)
    assert tv.genchi_pass  # KS does not reject the generalized-chi (unlike single-scale chi_3)
    assert tv.t5_genchi > t.max()  # 5-sigma threshold is beyond the sampled range


# --- A1: amended acceptance -----------------------------------------------------------

def _grid_point_sim(amp_factor, lb=(264.021, 48.253), n=300, seed0=0):
    u = lb_to_unitvec(*lb)
    dvec = amp_factor * D_KIN_FIDUCIAL * u
    vecs = np.empty((n, 3)); amps = np.empty(n); lbs = np.empty((n, 2))
    for i in range(n):
        rng = np.random.default_rng(seed0 + i)
        fit = fit_dipole(mock_counts(GEOM, dvec, rng), GEOM)
        vecs[i] = fit.vec; amps[i] = fit.amp; lbs[i] = (fit.l_deg, fit.b_deg)
    return dvec, vecs, amps, lbs


def test_vector_gate_passes_unbiased():
    dvec, vecs, amps, lbs = _grid_point_sim(0.5)  # the S2-failing sub-Dkin point
    r = evaluate_grid_point(dvec, vecs, amps, lbs, 0.5, 0)
    assert r.vector_pass                 # vector unbiased even at 0.5x D_kin
    assert not r.magnitude_applies       # magnitude gate not applied below D_kin
    assert r.max_abs_z <= VECTOR_GATE_NSIGMA


def test_magnitude_gate_scope_and_pass():
    dvec, vecs, amps, lbs = _grid_point_sim(2.0)  # science range
    r = evaluate_grid_point(dvec, vecs, amps, lbs, 2.0, 0)
    assert r.magnitude_applies and r.magnitude_pass and r.apex_pass
    assert abs(r.frac_bias) < 0.05


def test_vector_gate_catches_injected_bias():
    dvec, vecs, amps, lbs = _grid_point_sim(2.0)
    vecs_biased = vecs + 0.2 * np.linalg.norm(dvec) * np.array([1.0, 0, 0])  # 20% offset
    r = evaluate_grid_point(dvec, vecs_biased, amps, lbs, 2.0, 0)
    assert not r.vector_pass
    assert not d7_passes([r])
