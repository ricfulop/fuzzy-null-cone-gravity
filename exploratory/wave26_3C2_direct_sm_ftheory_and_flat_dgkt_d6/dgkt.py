"""Charge and flux screens on fixed, published rectangular D6 stencils."""

from fractions import Fraction
from sympy import Matrix

# N and (n1,m1,n2,m2,n3,m3), using each source's stack convention.
STACKS = {
    "mansha-table-II": {
        "a1": (4, (0, 1, 1, 0, 0, -1)),
        "a2": (2, (-4, -1, -2, 1, 1, 0)),
        "a3": (2, (4, 1, 2, 1, -3, -1)),
        "a4": (2, (-1, 0, -2, 1, 2, 1)),
        "a5": (2, (1, 0, 0, 1, 0, -1)),
        "b1": (2, (1, 0, 0, -1, 0, 1)),
        "b2": (2, (-1, 0, 0, 1, 0, 1)),
        "c1": (4, (0, -1, 1, 0, 0, 1)),
        "c2": (4, (0, 1, -1, 0, 0, 1)),
        "d1": (4, (0, -1, 0, 1, 1, 0)),
        "d2": (4, (0, -1, 0, -1, -1, 0)),
        "e1": (2, (1, 0, 1, 0, 1, 0)),
        "e2": (2, (-1, 0, -1, 0, 1, 0)),
        "e3": (2, (1, 0, -1, 0, -1, 0)),
        "e4": (2, (-1, 0, 1, 0, -1, 0)),
    },
    "forste-zavala-table-5": {
        "a1": (4, (0, 1, 0, -1, 1, 0)),
        "a2": (2, (-1, 1, 4, -3, 0, -1)),
        "a3": (2, (1, -3, -4, 1, 0, -1)),
        "b1": (2, (-4, -1, -4, -1, -1, 1)),
        "b2": (2, (4, 1, 4, 1, -1, 1)),
        "c1": (12, (1, 0, 1, 0, 1, 0)),
        "c2": (12, (-1, 0, -1, 0, 1, 0)),
        "c3": (12, (1, 0, -1, 0, -1, 0)),
        "c4": (12, (-1, 0, 1, 0, -1, 0)),
        "d1": (4, (0, 1, 0, -1, 1, 0)),
        "d2": (4, (0, 1, 0, 1, -1, 0)),
        "e1": (12, (1, 0, 0, 1, 0, -1)),
        "e2": (12, (-1, 0, 0, 1, 0, 1)),
    },
}


def bulk(wrap):
    n, m, p, q, r, s = wrap
    return (n*p*r, -n*q*s, -m*p*s, -m*q*r)


def odd(wrap):
    n, m, p, q, r, s = wrap
    return (-m*q*s, m*p*r, n*q*r, n*p*s)


def candidate(name, stacks):
    ratios = (8, 4, 3) if name == "mansha-table-II" else (Fraction(4, 3), 1, Fraction(14, 11))
    # Use one rational representative of the Förste–Zavala shape family.
    a, b, c = ratios
    period = (a*b*c, a, b, c)
    calibrated_real = (1, b*c, a*c, a*b)
    charges = {stack: [N*q for q in bulk(wrap)] for stack, (N, wrap) in stacks.items()}
    total = [sum(q[i] for q in charges.values()) for i in range(4)]
    target = [-16, 16, 16, 16]
    residual = [x-y for x, y in zip(target, total, strict=True)]
    fw = {stack: str(sum(x*y for x, y in zip(odd(wrap), period, strict=True)))
          for stack, (_, wrap) in stacks.items()}
    volume = {stack: str(sum(x*y for x, y in zip(bulk(wrap), calibrated_real, strict=True)))
              for stack, (_, wrap) in stacks.items()}
    fw_rank = Matrix([odd(wrap) for _, wrap in stacks.values()]).rank()
    extra = {}
    if name == "mansha-table-II":
        tuned = (8, 4, 4)
        a1, b1, c1 = tuned
        h_direction = (a1*b1*c1, a1, b1, c1)
        extra = {
            "tuned_shape": tuned,
            "tuned_fw_periods_zero": all(
                sum(x*y for x, y in zip(odd(wrap), h_direction, strict=True)) == 0
                for _, wrap in stacks.values()
            ),
            "tuned_min_real_calibration": min(
                sum(x*y for x, y in zip(bulk(wrap), (1, b1*c1, a1*c1, a1*b1), strict=True))
                for _, wrap in stacks.values()
            ),
        }
    # For Re Omega = calibration, Im Omega is orientifold odd and has
    # coefficients (u1*u2*u3, u1, u2, u3) in the signed odd basis.
    return {
        "id": name,
        "wrapped_stacks": len(stacks),
        "bulk_by_stack": charges,
        "bulk_total": total,
        "o6_target": target,
        "bulk_residual": residual,
        "shape": list(map(str, ratios)),
        "bulk_freed_witten_matrix_rank": fw_rank,
        "bulk_freed_witten_kernel_dimension": 4-fw_rank,
        **extra,
        "period_direction": list(map(str, period)),
        "fw_period_by_stack": fw,
        "calibration_real_by_stack": volume,
        "bulk_h_flux_rank_allowed_at_nonzero_mass": 0 if not any(residual) else None,
        "source_h21_untwisted": 3,
        "source_h21_twisted": 48,
        "rr_axions_before_gauging": 52,
        "rr_axions_flat_min_fixed_stacks_h_zero": 52 - len(stacks),
        "rr_axions_flat_min_one_flux_direction": 52 - 1 - len(stacks),
        "published_three_family_parent": True,
    }


def run():
    return [candidate(name, stacks) for name, stacks in STACKS.items()]
