"""Analytic + statistical tests for the frozen count-dipole estimator and tail machinery."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import stats

from cosmic_dipole.constants import D_KIN_FIDUCIAL, FIDUCIAL_N_SOURCES
from cosmic_dipole.estimator import fit_dipole
from cosmic_dipole.nulls import classify_sigma, d_kin_vector, excess_T, fit_tail, mock_counts
from cosmic_dipole.sky import angsep_deg, build_geometry, lb_to_unitvec, unitvec_to_lb

GEOM = build_geometry()  # default Nside=64, |b|>30 mask


def _noiseless_counts(geom, dvec):
    """Exact mean counts (no Poisson draw) for a given dipole vector."""
    nbar = FIDUCIAL_N_SOURCES / geom.n_unmasked
    return nbar * (1.0 + geom.pix_vecs @ np.asarray(dvec, float))


# --- coordinate round-trip ---------------------------------------------------

@pytest.mark.parametrize("lb", [(264.0, 48.0), (238.2, 28.8), (0.0, 90.0), (330.0, -60.0),
                                (123.4, -12.3)])
def test_coord_roundtrip(lb):
    v = lb_to_unitvec(*lb)
    l2, b2 = unitvec_to_lb(v)
    v2 = lb_to_unitvec(l2, b2)
    assert angsep_deg(v, v2) < 1e-6


# --- noiseless recovery is exact (linear model) ------------------------------

@pytest.mark.parametrize("lb", [(264.021, 48.253), (238.2, 28.8), (0.0, 90.0), (330.0, -60.0)])
def test_noiseless_recovery_exact(lb):
    dvec = 2.0 * D_KIN_FIDUCIAL * lb_to_unitvec(*lb)
    counts = _noiseless_counts(GEOM, dvec)
    fit = fit_dipole(counts, GEOM)
    # the linear model is exact => raw vector recovers to numerical precision, any mask
    assert np.allclose(fit.vec, dvec, rtol=1e-8, atol=1e-12)
    assert fit.amp_raw == pytest.approx(np.linalg.norm(dvec), rel=1e-8)
    assert angsep_deg(fit.vec, dvec) < 1e-5


def test_pure_monopole_gives_zero_dipole():
    counts = _noiseless_counts(GEOM, np.zeros(3))  # D = 0, pure monopole
    fit = fit_dipole(counts, GEOM)
    assert fit.amp_raw < 1e-10
    assert fit.amp_debiased == 0.0  # debias floors a pure-monopole map to zero


# --- zero dipole recovers consistent-with-noise ------------------------------

def test_zero_dipole_consistent_with_noise():
    """Isotropic Poisson mocks (D=0): recovered vector unbiased about 0; debiased amp small."""
    geom = GEOM
    n = 400
    vecs = np.empty((n, 3))
    amps = np.empty(n)
    for i in range(n):
        rng = np.random.default_rng(1000 + i)
        counts = mock_counts(geom, np.zeros(3), rng)
        fit = fit_dipole(counts, geom)
        vecs[i] = fit.vec
        amps[i] = fit.amp_debiased
    mean_vec = vecs.mean(axis=0)
    per_comp_sigma = vecs.std(axis=0) / np.sqrt(n)
    # each component of the mean is consistent with zero at <4 sigma_of_the_mean
    assert np.all(np.abs(mean_vec) < 4.0 * per_comp_sigma)
    # the noise floor on |D| is comfortably below the fiducial D_kin
    assert np.median(amps) < D_KIN_FIDUCIAL


# --- Poisson injection recovers the injected amplitude (debiased, on average) -

@pytest.mark.parametrize("factor", [1.0, 2.0, 3.0])
def test_poisson_injection_amplitude_unbiased(factor):
    geom = GEOM
    dvec = factor * D_KIN_FIDUCIAL * lb_to_unitvec(264.021, 48.253)
    n = 400
    amps = np.empty(n)
    for i in range(n):
        rng = np.random.default_rng(5000 + i)
        counts = mock_counts(geom, dvec, rng)
        amps[i] = fit_dipole(counts, geom).amp_debiased
    med = np.median(amps)
    true = factor * D_KIN_FIDUCIAL
    assert abs(med - true) / true < 0.05  # frozen D7 bias tolerance


# --- excess statistic + tail -------------------------------------------------

def test_excess_T_zero_at_kinematic():
    dkv = d_kin_vector()
    assert excess_T(dkv, dkv) == pytest.approx(0.0, abs=1e-15)


def test_tail_recovers_chi3_scale():
    """Synthetic T ~ scale*chi_3 => fit recovers the scale and KS does not reject."""
    true_scale = 1.5e-3
    rng = np.random.default_rng(7)
    t = stats.chi.rvs(3, scale=true_scale, size=20000, random_state=rng)
    tail = fit_tail(t, n_boot=100)
    assert tail.chi3_scale == pytest.approx(true_scale, rel=0.03)
    assert tail.ks_chi3[1] > 0.01  # KS does not reject the correct model
    assert tail.t5_chi3 > tail.chi3_scale  # 5-sigma threshold is far in the tail


def test_classify_sigma_bins():
    assert classify_sigma(5.4) == "CP-TENSION-eligible"
    assert classify_sigma(3.2) == "PRELIM"
    assert classify_sigma(1.0) == "KINEMATIC-CONSISTENT-eligible"
