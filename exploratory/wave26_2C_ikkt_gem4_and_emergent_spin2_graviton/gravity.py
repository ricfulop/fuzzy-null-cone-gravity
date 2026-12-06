"""Exact compact trace and Fierz–Pauli controls for the FLRW audit."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import factorial

ETA = (-1, 1, 1, 1)
INDICES = tuple(combinations_with_replacement(range(4), 2))


def epsilon(i, j, k):
    return ((j-i)*(k-i)*(k-j))//2


def csquare_on_pauli_basis():
    # Hermitian J_a = sigma_a/2. [J_a,J_b] = i eps_abc J_c.
    # Two commutators remove i, including on the central identity.
    delta = [[-sum(epsilon(a, j, k)*epsilon(a, k, i)
                   for a, k in product(range(3), repeat=2))
              for j in range(3)] for i in range(3)]
    assert delta == [[2, 0, 0], [0, 2, 0], [0, 0, 2]]
    return [0] + [delta[i][i] for i in range(3)]


def heat_kernel_integral_over_pi2(m2):
    # (1/4) int d^4k k^2/(k^2+m^2)^4, Wick-rotated.
    # Angular measure 2*pi^2, then u=k^2. Beta(3,1)=2!/3!.
    return Q(factorial(2), 4*factorial(3)*m2)


def compact_trace_over_pi2(n, beta):
    # beta=3/(m_K R)^2 for the positive scalar trace prescription.
    # F_ab=-i[X_a,X_b] gives C^2=2 Delta_K/m_K^2 (ordered a,b).
    return sum(
        Q(2*eigen, 8) * (2*s+1) / (eigen + beta*s)
        for eigen in csquare_on_pauli_basis() if eigen
        for s in range(n+1)
    )


def rank(rows):
    work = [list(map(Q, row)) for row in rows]
    r = 0
    for c in range(len(work[0])):
        pivot = next((i for i in range(r, len(work)) if work[i][c]), None)
        if pivot is None:
            continue
        work[r], work[pivot] = work[pivot], work[r]
        work[r] = [v / work[r][c] for v in work[r]]
        for i in range(r+1, len(work)):
            m = work[i][c]
            work[i] = [a-m*b for a, b in zip(work[i], work[r])]
        r += 1
    return r


def fp(k, h):
    """Fourier-space 2 G_lin, mostly-plus signature and covariant k."""
    ku = [a*b for a, b in zip(ETA, k)]
    k2 = sum(a*b for a, b in zip(ku, k))
    tr = sum(ETA[i]*h[i, i] for i in range(4))
    d = [sum(ku[i]*h[tuple(sorted((i, j)))] for i in range(4)) for j in range(4)]
    dd = sum(a*b for a, b in zip(ku, d))
    return [k2*h[i, j] - k[i]*d[j] - k[j]*d[i] + k[i]*k[j]*tr
            + (ETA[i]*(dd-k2*tr) if i == j else 0) for i, j in INDICES]


def fp_control():
    momenta = [(1, 0, 0, 1), (3, 1, 2, 2), (0, 1, 2, 3), (2, 0, 0, 0)]
    ranks = []
    for k in momenta:
        columns = [fp(k, {p: int(p == entry) for p in INDICES}) for entry in INDICES]
        ranks.append(rank(columns))
        for axis in range(4):
            h = {(i, j): k[i]*int(j == axis)+k[j]*int(i == axis) for i, j in INDICES}
            assert fp(k, h) == [0]*10
    gauges = [[momenta[0][i]*int(j == a)+momenta[0][j]*int(i == a)
               for i, j in INDICES] for a in range(4)]
    plus = [int(p == (1, 1))-int(p == (2, 2)) for p in INDICES]
    cross = [int(p == (1, 2)) for p in INDICES]
    k = momenta[0]
    assert all(fp(k, dict(zip(INDICES, h))) == [0]*10 for h in (plus, cross))
    assert rank(gauges + [plus, cross]) == 6
    assert ranks == [4, 4, 6, 6]
    # For a conserved source at k=(1,0,0,1), only T11, T22, T12
    # survive in T_mu_nu T^mu_nu - (tr T)^2/2.
    assert sum(ETA[i]*ETA[j]*(1 if i == j else 2)*v*v
               for (i, j), v in zip(INDICES, plus)) == 2
    return {"ward_exact_cases": len(momenta)*4, "operator_ranks": ranks,
            "null_gauge_rank": rank(gauges), "tt_quotient_dim": 10-ranks[0]-rank(gauges),
            "sourced_tt_residue_signs": [1, 1]}


def high_spin_control(spins):
    # a=R sqrt(sinh tau) cosh tau, dt/dtau=R sinh(tau)^(3/2).
    # 1/rho^2 multiplies both scalar matrix mass and H^2.
    return [{"spin": s, "positive_prescription_m_squared_over_H_squared_late": str(Q(4*s, 3)),
             "negative_prescription_m_squared_over_H_squared_late": str(Q(-4*s, 9))}
            for s in spins]


def truncated_frame_poles(m2, q2, c2):
    # x=omega^2, leading local model P=(q^2-x)(x-c^2 q^2+m^2).
    a, b = q2, c2*q2-m2
    assert a != b
    return {"omega_squared_roots": [str(a), str(b)],
            "inverse_slope_residues_up_to_common_factor": [str(1/(b-a)), str(1/(a-b))]}


def run():
    c = compact_trace_over_pi2(3, Q(3, 100))
    assert heat_kernel_integral_over_pi2(1) == Q(1, 12)
    assert c > 0 and compact_trace_over_pi2(3, Q(0)) == 12
    return {
        "background": "Projected fuzzy H_n to open FLRW times static spin-1/2 fuzzy S2",
        "compact_adjoint_laplacian_over_mK_squared": csquare_on_pauli_basis(),
        "compact_flux_double_commutator_over_mK_fourth": [2*v for v in csquare_on_pauli_basis()],
        "compact_classical_eom_coefficient_over_mK_squared": 2,
        "flrw_classical_eom_coefficient_times_R_squared": 3,
        "inverse_G_in_units_mK_squared_over_pi_rho_squared": str(2*c),
        "trace_example_n": 3,
        "trace_example_beta": "3/100",
        "mixed_leading_induced_EH_sign": 1,
        "wick_integral_example_over_pi_squared": str(heat_kernel_integral_over_pi2(1)),
        "fierz_pauli_control": fp_control(),
        "scalar_matrix_laplacian_proxies": high_spin_control(range(3, 9)),
        "compact_singlet_mK_gap": 0,
        "physical_spin3_and_higher_minimum_m_over_H": None,
        "illustrative_local_frame_poles": {
            "c_squared": "1/5",
            "m_squared": "1/10",
            "q_squared_one": truncated_frame_poles(Q(1, 10), Q(1), Q(1, 5)),
            "q_squared_zero": truncated_frame_poles(Q(1, 10), Q(0), Q(1, 5)),
        },
        "full_matrix_ward_residual": None,
        "full_sourced_tt_residues": None,
        "complete_sourced_ghost_audit": "UNRESOLVED",
        "full_higher_spin_decoupling": "UNRESOLVED",
    }
