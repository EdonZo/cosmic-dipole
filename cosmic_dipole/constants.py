"""FROZEN constants for the cosmic-dipole estimator.

Single source of truth, matching Brain hypothesis 0ac4f578 (HYPOTHESIS [PRE-REGISTERED
- FROZEN], Session 1, 2026-06-08). DO NOT modify any value here without a
[PRE-REGISTERED AMENDMENT] Brain memory (cite-forward). The state-audit gate verifies
that every constant declared here is actually invoked by the code path that produces a
reported number.

References:
  - Ellis & Baldwin 1984: D_kin = [2 + x(1+alpha)] * beta
  - Crawford 2009 (bias-corrected count-dipole estimator) / Secrest et al. 2021
  - Frozen pre-registration: Brain cosmic-dipole memory 0ac4f578
"""

# --- Pixelization (D1) --------------------------------------------------------
NSIDE = 64  # HEALPix Nside for the dipole density map (ell=1 => degree scale irrelevant)

# --- Kinematic anchor (frozen) -----------------------------------------------
V_CMB_KMS = 369.82       # Planck-2018 solar-system CMB-dipole speed [km/s]
C_KMS = 299792.458       # speed of light [km/s]
BETA = V_CMB_KMS / C_KMS  # ~0.0012336

# CMB solar apex, Galactic (l, b) in degrees -- direction of solar-system motion
CMB_APEX_L_DEG = 264.021
CMB_APEX_B_DEG = 48.253

# Literature fiducial nuisance values. ANCHOR FOR INJECTION ONLY -- the real (x, alpha)
# are MEASURED per survey in a later session (frozen decision N1). Never used to classify
# real data; only to set injected/null dipole amplitudes here.
FIDUCIAL_X = 1.7
FIDUCIAL_ALPHA = 1.26

# Ellis-Baldwin kinematic dipole amplitude at the fiducial nuisance values.
D_KIN_FIDUCIAL = (2.0 + FIDUCIAL_X * (1.0 + FIDUCIAL_ALPHA)) * BETA  # ~0.007207

# --- D7 injection-recovery grid (frozen) -------------------------------------
# Amplitudes as multiples of D_KIN_FIDUCIAL: brackets D_kin and the observed ~2x D_kin.
INJECTION_AMP_FACTORS = (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0)

# Injection directions, Galactic (l, b) in degrees:
#   CMB apex, Secrest-2021 apex, North Galactic pole, one fixed off-axis direction.
# The off-axis direction is a fixed, documented, reproducible choice (NOT data-derived).
INJECTION_DIRECTIONS_LB = (
    (264.021, 48.253),  # CMB apex
    (238.2, 28.8),      # Secrest et al. 2021 measured apex
    (0.0, 90.0),        # North Galactic pole
    (330.0, -60.0),     # fixed off-axis (documented)
)

# D7 acceptance thresholds (frozen).
RECOVERY_BIAS_MAX = 0.05         # max |median fractional amplitude bias|
RECOVERY_APEX_ERR_MAX_DEG = 5.0  # max apex angular error [deg]

# --- D4 null / significance (frozen) -----------------------------------------
N_MOCKS_FLOOR = 10_000          # minimum nulls per product (MC floor)
N_MOCKS_ESCALATION = 1_000_000  # escalation floor if the real statistic nears 5-sigma
SIGMA_GLOBAL_RESULT = 5.0       # CP-TENSION bar (Edo override, headline)
SIGMA_GLOBAL_PRELIM_LOW = 3.0   # PRELIM lower edge

# Mean source count for the fiducial mock (sets the Poisson shot-noise level only).
# CatWISE2020 AGN ~1.36M over f_sky~0.5. NOT a real catalog count -- a mock normalization.
FIDUCIAL_N_SOURCES = 1_360_000

# Default estimator-validation test mask: Galactic-plane cut |b| > GAL_B_CUT_DEG.
# This is the D3 robustness-variation geometry, used this session as the injection-recovery
# test mask. The headline CatWISE run swaps in the bit-for-bit Secrest-2021 mask (later session).
GAL_B_CUT_DEG = 30.0

# --- Operational (kill-and-recover) ------------------------------------------
WATCHDOG_WALL_SEC = 24 * 60 * 60  # 24h hard wall-cap on background MC runs
