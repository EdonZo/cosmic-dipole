"""cosmic_dipole: frozen count-dipole estimator for the Ellis-Baldwin matter-dipole test.

Frozen spec: Brain cosmic-dipole hypothesis 0ac4f578 (Session 1). Additive-only: later
sessions add new modules/kwargs; they never mutate the frozen constants or estimator path.
"""

from . import constants, estimator, nulls, sky

__all__ = ["constants", "estimator", "nulls", "sky"]
