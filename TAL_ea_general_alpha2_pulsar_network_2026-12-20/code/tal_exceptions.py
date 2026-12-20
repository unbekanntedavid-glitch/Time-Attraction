#!/usr/bin/env python3
"""tal_exceptions.py — Dedicated fail-hard exception hierarchy with explicit error codes.

Every Step 0 negative control asserts BOTH isinstance(exc, ExpectedSubclass)
AND exc.error_code == expected_code AND expected reason substring.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""


class TALGateError(Exception):
    """Base class for all fail-hard TAL verification gate errors."""
    error_code = "E_TAL_GATE"

    def __init__(self, reason, error_code=None):
        if error_code is not None:
            self.error_code = error_code
        self.reason = str(reason)
        super().__init__(f"[{self.error_code}] {self.reason}")


class EOSUnitError(TALGateError):
    error_code = "E_UNIT_MISMATCH"


class MissingBaryonDensityError(TALGateError):
    error_code = "E_MISSING_NB"


class NonFiniteInputError(TALGateError):
    error_code = "E_NONFINITE_DATA"


class ForbiddenExtrapolationError(TALGateError):
    error_code = "E_FORBIDDEN_EXTRAPOLATION"


class CrossBranchMismatchError(TALGateError):
    error_code = "E_CROSS_BRANCH_MISMATCH"


class StabilityDomainError(TALGateError):
    error_code = "E_STABILITY_DOMAIN"


class EOSThermodynamicError(TALGateError):
    error_code = "E_THERMO_INCONSISTENCY"
