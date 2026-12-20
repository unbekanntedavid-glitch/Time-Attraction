#!/usr/bin/env python3
"""tal_exceptions.py — Dedicated fail-hard typed exceptions for the TAL reachable-window roadmap.

Zero silent clipping, zero silent coercion, zero silent fallback.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""


class TALGateError(Exception):
    """Base exception for all TAL physical, statistical, provenance, and numerical gate failures."""

    error_code = "TAL_GATE_ERROR"

    def __init__(self, message, error_code=None):
        super().__init__(message)
        if error_code is not None:
            self.error_code = error_code


class EOSUnitError(TALGateError):
    error_code = "EOS_UNIT_ERROR"


class MissingBaryonDensityError(TALGateError):
    error_code = "MISSING_BARYON_DENSITY_ERROR"


class NonFiniteInputError(TALGateError):
    error_code = "NON_FINITE_INPUT_ERROR"


class ForbiddenExtrapolationError(TALGateError):
    error_code = "FORBIDDEN_EXTRAPOLATION_ERROR"


class CrossBranchMismatchError(TALGateError):
    error_code = "CROSS_BRANCH_MISMATCH_ERROR"


class StabilityDomainError(TALGateError):
    error_code = "STABILITY_DOMAIN_ERROR"


class EOSThermodynamicError(TALGateError):
    error_code = "EOS_THERMODYNAMIC_ERROR"


class GRLimitMismatchError(TALGateError):
    error_code = "GR_LIMIT_MISMATCH_ERROR"


class ProvenanceTagError(TALGateError):
    error_code = "PROVENANCE_TAG_ERROR"


class Alpha2ConflationError(TALGateError):
    error_code = "ALPHA2_CONFLATION_ERROR"


class UnitScalingError(TALGateError):
    error_code = "UNIT_SCALING_ERROR"


class BoundaryVerificationError(TALGateError):
    error_code = "BOUNDARY_VERIFICATION_ERROR"


class GRDerivedMassCircularityError(TALGateError):
    error_code = "GR_DERIVED_MASS_CIRCULARITY_ERROR"


class HeldOutLeakageError(TALGateError):
    error_code = "HELDOUT_LEAKAGE_ERROR"


class JointPointMismatchError(TALGateError):
    error_code = "JOINT_POINT_MISMATCH_ERROR"


class LikelihoodSNRConsistencyError(TALGateError):
    error_code = "LIKELIHOOD_SNR_CONSISTENCY_ERROR"


class AstrophysicalFloorError(TALGateError):
    error_code = "ASTROPHYSICAL_FLOOR_ERROR"


class ScenarioMonotonicityError(TALGateError):
    error_code = "SCENARIO_MONOTONICITY_ERROR"
