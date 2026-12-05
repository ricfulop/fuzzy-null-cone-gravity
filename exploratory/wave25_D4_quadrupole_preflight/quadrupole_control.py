"""Exact finite-dimensional controls for a global SO(3) quadrupole."""

from fractions import Fraction
import math
import sys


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
    momentum = gate["fixed_plane_observable"]
    if momentum["momentum_grid_dimensionless"] != [0, 0.25, 0.5, 1, 2, 4]:
        raise ValueError("fixed momentum grid changed")
    if momentum["plane_axes_zero_based"] != [0, 1, 2, 3]:
        raise ValueError("fixed Euclidean plane changed")
    if momentum["transverse_axes_zero_based"] != [0, 1, 2] or momentum["momentum_axis_zero_based"] != 3:
        raise ValueError("transverse or momentum axes changed")
    if momentum["sidecar_layout"]["complex128_values_per_sample"] != 37:
        raise ValueError("sidecar row width changed")
    pairing = momentum["sidecar_layout"]["phase_tensor_pairing"]
    if (
        "same sample_id" not in pairing
        or "phase-only marginals or histograms are insufficient" not in pairing
        or "C=+1/32" not in pairing
        or "C=-3/32" not in pairing
    ):
        raise ValueError("joint phase-tensor pairing control changed")
    block_rule = momentum["sidecar_layout"]["block_id"]
    if "max(50, ceil(20*tau_max))" not in block_rule or "never assign during sampling" not in block_rule.lower():
        raise ValueError("post-burn block assignment rule changed")
    phase_guard = momentum["sidecar_layout"]["phase_weight_envelope_guard"]
    if "finite" not in phase_guard or "|w_i|<=1+1e-8" not in phase_guard:
        raise ValueError("phase-weight envelope guard changed")
    if (
        "D3 paired exports" not in phase_guard
        or "same block_id" not in phase_guard
        or "equal positive counts" not in phase_guard
        or "n_invalid==0" not in phase_guard
        or "pooled check" not in phase_guard
        or "D4 validator pins this consumption requirement" not in phase_guard
        or "row-level enforcement belongs to the D3 checkpoint consumer" not in phase_guard
    ):
        raise ValueError("D3 D4/D5 block-validity gate changed")
    if "Tr(exp(i p X_3) {X_a,X_b})/(2N)" not in momentum["operator_W"]:
        raise ValueError("fixed-plane insertion changed")
    prior = gate["prior_D4_synthetic_controls"]
    expected_prior = {
        "rank_one_isotropic_connected_C0": "1/12",
        "commuting_pair_same_inertia_C0_squared": "54/625",
        "commuting_pair_control_momentum_not_in_grid": "5*pi*sqrt(25/2)/8",
        "commuting_pair_a_norm_squared": "0",
        "commuting_pair_b_norm_squared": "13824/390625",
        "commuting_pair_connected_Cp": "3456/390625",
    }
    if any(prior.get(key) != value for key, value in expected_prior.items()):
        raise ValueError("prior D4 control result changed")
    zero_d = momentum["zero_denominator_control"]
    if zero_d["pooled_values"] != "D=0, M=-1/2, tr(U_minus U_plus)=1/2, A=(D*M-tr(U_minus U_plus))/n^2=-1/8.":
        raise ValueError("zero-denominator accumulator control changed")
    if "C is undefined" not in zero_d["interpretation"] or "HOLD" not in zero_d["interpretation"]:
        raise ValueError("zero-denominator covariance must remain unresolved")
    near_zero = momentum["near_zero_phase_ratio_control"]
    if "D=1e-200 i" not in near_zero["pooled_values"] or "A remains finite" not in near_zero["pooled_values"]:
        raise ValueError("near-zero phase ratio control changed")
    if (
        "|z|>=max(sqrt(float64.tiny),sqrt(|A|/float64.max))" not in near_zero["interpretation"]
        or "sequential division A/z/z" not in near_zero["interpretation"]
        or "C as null" not in near_zero["interpretation"]
        or "C_status" not in near_zero["interpretation"]
        or "not the chain-level denominator/SNR gate" not in near_zero["interpretation"]
    ):
        raise ValueError("near-zero phase representability guard changed")
    future = gate["future_physical_graviton_gate"]
    if "||Q(p)||_F^2<=2/3" not in future["pointwise_quadrupole_norm_bound"]:
        raise ValueError("pointwise quadrupole norm bound changed")
    pairwise_bound = future["analytic_bound_for_current_Q"]
    if "A=(D*M-tr(U_minus U_plus))/n^2" not in pairwise_bound or "no division by D" not in pairwise_bound:
        raise ValueError("finite-sample pairwise identity changed")
    if "|A|<=2/3*(1+tau)^2" not in pairwise_bound or "When D=0, C is undefined" not in pairwise_bound:
        raise ValueError("phase-weighted variance bound changed")
    phase_ceiling = future["necessary_signal_phase_ceiling"]
    if (
        "sqrt(2/3)*(1+tau)|p|" not in phase_ceiling
        or "0.204124" not in phase_ceiling
        or "0.408248" not in phase_ceiling
    ):
        raise ValueError("necessary phase ceiling changed")


def planted_anisotropy(diagonal: tuple[Fraction, Fraction, Fraction]):
    """Return the exact traceless part of a diagonal 3x3 inertia tensor."""
    mean = sum(diagonal, Fraction(0)) / 3
    return tuple(value - mean for value in diagonal)


def _zero3():
    return [[0j for _ in range(3)] for _ in range(3)]


def _trace_product(left, right):
    return sum(left[i][j] * right[j][i] for i in range(3) for j in range(3))


def aggregate_sufficient_statistics(samples):
    """Pool rows; keep A and hold C when its normalized phase denominator is unsafe."""
    d = 0j
    u_plus = _zero3()
    u_minus = _zero3()
    m = 0j
    count = 0
    for weight, q_plus, q_minus in samples:
        count += 1
        d += weight
        for i in range(3):
            for j in range(3):
                u_plus[i][j] += weight * q_plus[i][j]
                u_minus[i][j] += weight * q_minus[i][j]
        m += weight * _trace_product(q_minus, q_plus)
    if count == 0:
        raise ValueError("no samples")
    paired = _trace_product(u_minus, u_plus)
    a = (d * m - paired) / count**2
    z = d / count
    phase_strength = abs(z)
    c = None
    if not all(math.isfinite(value) for value in (a.real, a.imag, z.real, z.imag, phase_strength)):
        c_status = "HOLD_NONFINITE_INPUT"
    elif phase_strength == 0:
        c_status = "HOLD_ZERO_PHASE"
    else:
        # Keep complex division away from underflow and bound the final ratio's scale.
        min_phase_strength = math.sqrt(sys.float_info.min)
        a_strength = abs(a)
        if a_strength > 0:
            min_phase_strength = max(
                min_phase_strength,
                math.sqrt(a_strength / sys.float_info.max),
            )
        if phase_strength < min_phase_strength:
            c_status = "HOLD_PHASE_STRENGTH"
        else:
            candidate = (a / z) / z
            if math.isfinite(candidate.real) and math.isfinite(candidate.imag):
                c = candidate
                c_status = "DEFINED"
            else:
                c_status = "HOLD_NUMERIC_RANGE"
    return {
        "count": count,
        "D": d,
        "U_plus": u_plus,
        "U_minus": u_minus,
        "M": m,
        "A": a,
        "C": c,
        "C_status": c_status,
    }


def conjugated_plus_mean_mutant(stats):
    """Wrong estimator: replace the separately weighted minus mean by conj(plus mean)."""
    d = stats["D"]
    mean_plus = [[value / d for value in row] for row in stats["U_plus"]]
    wrong_minus = [[value.conjugate() for value in row] for row in mean_plus]
    paired = _trace_product(wrong_minus, mean_plus)
    return stats["M"] / d - paired
