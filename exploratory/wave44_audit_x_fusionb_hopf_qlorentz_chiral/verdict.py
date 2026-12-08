"""Frozen reduction of independently documented binary evidence."""

CHECKS = (
    "custody", "upstream_replay", "b1_hopf", "b1_sewing",
    "b2_spectral", "stress_scope", "audit_verification",
)


def reduce(checks: dict[str, bool], *, central_counterexample: bool,
           integrity_failure: bool, material_amendment: bool) -> str:
    flags = (central_counterexample, integrity_failure, material_amendment)
    if any(type(flag) is not bool for flag in flags):
        return "AMENDED"
    if central_counterexample or integrity_failure:
        return "REFUTED"
    if set(checks) != set(CHECKS) or any(value is not True for value in checks.values()):
        return "AMENDED"
    if material_amendment:
        return "AMENDED"
    return "VERIFIED_PASS"
