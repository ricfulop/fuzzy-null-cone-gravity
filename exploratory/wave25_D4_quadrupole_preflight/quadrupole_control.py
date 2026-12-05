"""Exact finite-dimensional controls for a global SO(3) quadrupole."""

from fractions import Fraction


def delta(i: int, j: int) -> int:
    return int(i == j)


def stf_projector(i: int, j: int, k: int, ell: int) -> Fraction:
    """P^(2)_{ij,kℓ} on symmetric-traceless 3x3 tensors."""
    return Fraction(
        delta(i, k) * delta(j, ell) + delta(i, ell) * delta(j, k), 2
    ) - Fraction(delta(i, j) * delta(k, ell), 3)


def color_dimension(n: int) -> int:
    if n < 2:
        raise ValueError("SU(N) requires N >= 2")
    return n * n - 1


def isotropic_covariance_coefficient(n: int) -> Fraction:
    """Coefficient c in E[q_ij q_kℓ] = c P^(2)_{ij,kℓ}."""
    d = color_dimension(n)
    return Fraction(2, 3 * (3 * d + 2))


def covariance_component(n: int) -> Fraction:
    """Variance of each orthonormal STF component of q=T/R^2-I/3."""
    return isotropic_covariance_coefficient(n)


def projector_trace() -> Fraction:
    return sum(stf_projector(i, j, i, j) for i in range(3) for j in range(3))


def projector_product(i: int, j: int, k: int, ell: int) -> Fraction:
    return sum(
        stf_projector(i, j, a, b) * stf_projector(a, b, k, ell)
        for a in range(3)
        for b in range(3)
    )


def validate_gate(gate: dict) -> None:
    """Reject drift in the frozen control identity or zero-mode claim gate."""
    control = gate["analytic_isotropic_control"]
    if control["exact_mean"] != "E[q_ij]=0.":
        raise ValueError("isotropic mean identity changed")
    if control["exact_covariance"] != "E[q_ij q_kl] = 2/[3(3d+2)] P2_ij,kl.":
        raise ValueError("isotropic covariance normalization changed")
    expected_coefficients = {"SU2": "2/33", "SU3": "1/39", "SU4": "2/141"}
    if control["coefficient_examples"] != expected_coefficients:
        raise ValueError("serialized covariance coefficients changed")
    diagnostic = gate["zero_momentum_diagnostic"]
    if diagnostic["zero_momentum_can_pass_propagation"] is not False:
        raise ValueError("a k=0 diagnostic cannot pass the propagation gate")
    if diagnostic["grade"] != "DIAGNOSTIC_ONLY":
        raise ValueError("zero-momentum grade must remain diagnostic only")


def planted_anisotropy(diagonal: tuple[Fraction, Fraction, Fraction]):
    """Return the exact traceless part of a diagonal 3x3 inertia tensor."""
    mean = sum(diagonal, Fraction(0)) / 3
    return tuple(value - mean for value in diagonal)
