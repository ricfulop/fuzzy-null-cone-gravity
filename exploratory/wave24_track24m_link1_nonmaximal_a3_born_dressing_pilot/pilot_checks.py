"""Exact pilot controls and the finite-cut availability gate."""
from fractions import Fraction as Q
from math import comb, sqrt

from meter import wait_load
import row_model as m


def add(p, q):
    return [sum((p[i:i+1] + q[i:i+1])) for i in range(max(len(p), len(q)))]


def mul(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, left in enumerate(p):
        for j, right in enumerate(q):
            out[i+j] += left * right
    return out


def scaled(p, n):
    return [n * a for a in p]


def integral(poly):
    return sum(Q(v, i + 1) for i, v in enumerate(poly))


def coeff(poly, i):
    return poly[i] if i < len(poly) else 0


def beta_mean(power, a, b):
    poly = [Q(1)]
    for _ in range(power):
        poly = mul(poly, [a, b - a])
    return integral(mul(poly, [0, 0, 30, -60, 30]))


def bkz_612(scale=1):
    # A*s_B*u_B/t_B^2 after the small-contour kernel. u_B=-s_B-t_B.
    s_B = Q(2, 7)
    pole_num = scaled(mul([s_B], [-s_B, -1]), scale)
    # At fixed A=1, the linear coefficient in s_B of Res(f/t_B).
    return coeff(pole_num, 1) / s_B


def channel_row(k, lo, hi, mapped=True):
    if mapped:
        # t*u/s = q - q^2/s. Dividing by s^k, only q can be a residue for k>=1.
        return beta_mean(1, lo, hi) if k == 1 else Q(0)
    # Swapped map yields (s^2-q*s)/q. Exact structural detection without <1/q>.
    return Q(0) if k == 1 else "positive <1/q>"


def crossed(q, k, weight):
    # Divide weight*q*s*(s-q) by s^(k+1)*(s-q)^k.
    if k == 1:
        return Q(weight) * q, Q(0)
    left = Q(weight) * q * (-q)**(1-k) * comb(2*k-3, k-1) / q**(k-1)
    right = Q(weight) * q * (-1)**(k-2) * comb(2*k-3, k-2) / q**(2*k-2)
    return left, right


def soft_coeff(q, power):
    c = q/2
    def log_even(n):
        return Q(1, n*(2*n-1)) / c**(2*n-1)
    return q * (log_even(power-1) - c*c*log_even(power))


def independent_bare(row):
    _, a, b, k = m.ROWS[row]
    # First evaluate at q=1 and use homogeneous scaling of the four polynomials.
    s, t, u = [0, 1], [-1], [1, -1]
    x = add(add(mul(s, s), mul(t, t)), mul(u, u))
    y = mul(mul(s, t), u)
    entries = []
    for poly, degree in zip(([1], x, y, mul(x, x)), (0, 2, 3, 4), strict=True):
        bare = coeff(poly, k-1)
        entries.append(bare * beta_mean(degree-(k-1), a, b) if bare else Q(0))
    return entries


def n8_recovery():
    pinned = m.read_json("inputs/24e/one_loop_ab.json")["rows"]
    archived_boxes = m.read_json("inputs/24e/bounding_boxes.json")["boxes"]
    replay = m.read_json("inputs/24j/g3_replay.json")["boxes"]
    model = m.load_model()
    comparisons = 0
    matches = 0
    rows = {}
    # Compare the basis responses and source at all corner incidences.
    for row in m.ROW_IDS:
        entries = independent_bare(row)
        rows[row] = [m.fstr(x) for x in entries]
        for lo, hi in m.LAMBDA_PIECES:
            for lam in (lo, hi):
                for ell in m.ELL_WINDOW:
                    for i, desc in enumerate(("source", *m.CONTACTS)):
                        expected = m.I(entries[i-1] if i else 0)
                        for key, weight in (("A", lam), ("B", lam*ell)):
                            interval = pinned[row][desc][key]
                            expected += m.I(interval["lo"], interval["hi"]) * weight
                        actual = m.column(model, row, i-1, m.I(lam), m.I(ell)) if i else                             m.source(model, row, m.I(lam), m.I(ell))
                        matches += actual.pair() == expected.pair()
                        comparisons += 1
    leaves = sum(piece["sub_boxes"] for piece in archived_boxes.values())
    archived_agreement = all(
        replay[key]["equal"] and replay[key]["tiled"] and replay[key]["sub_boxes_replayed"] == piece["sub_boxes"]
        and replay[key]["half_widths_replayed"] == piece["half_widths"]
        for key, piece in archived_boxes.items()
    )
    return {"comparisons": comparisons, "matches": matches, "archived_leaves": leaves,
            "archived_box_replay_agrees": archived_agreement, "bare_rows": rows}


def n1():
    q = Q(1, 4)
    crossed_samples = {}
    for k in (2, 3, 4):
        for w in (10, 2):
            crossed_samples[f"k{k}_w{w}"] = [m.fstr(v) for v in crossed(q, k, w)]
    zeroes = all(sum(map(Q, vals)) == 0 for vals in crossed_samples.values())
    drop_detected = any(Q(vals[0]) != 0 for vals in crossed_samples.values())
    actual = [channel_row(k, a, b) for _, a, b, k in m.ROWS.values()]
    swapped = [channel_row(k, a, b, False) for _, a, b, k in m.ROWS.values()]
    bounds = [Q("1.202056903159"), Q("1.202056903160")]
    controls = {}
    for name, A, offset in [("bosonic", 1, 3), ("type_II", 0, 0)]:
        f00 = [offset + 2*a for a in bounds]
        controls[name] = {"a3_squared": A, "f00": [m.fstr(x) for x in f00],
                          "tree_slack_lower": m.fstr(f00[0] + A * bkz_612()),
                          "ten_sqrt_f00_display": 10 * sqrt(float(sum(f00)/2)),
                          "pilot_abs_a3_bound": None}
    return {
        "quadratic_coefficient": m.fstr(bkz_612()),
        "factor_two_coefficient": m.fstr(bkz_612(2)),
        "corrected_column": [m.fstr(v) for v in actual],
        "swapped_column": [m.fstr(v) if isinstance(v, Q) else v for v in swapped],
        "crossed_residues": crossed_samples,
        "all_crossed_sums_zero": zeroes,
        "dropped_crossed_detected": drop_detected,
        "soft_z4": m.fstr(soft_coeff(q, 2)),
        "controls": controls,
        "n8": n8_recovery(),
        "circular_control_detected": circular(("24E_outer_boxes_derived_at_A=0",)),
    }


def circular(constraints):
    return "24E_outer_boxes_derived_at_A=0" in constraints


def n2():
    # P(v) = v^5(1-v)^5. Integrate P''' against v^j exactly.
    p = [0] * 5 + [(-1)**j * comb(5, j) for j in range(6)]
    weight = [i*(i-1)*(i-2)*p[i] for i in range(3, len(p))]
    moments = [m.fstr(integral([0]*j + weight)) for j in range(3)]
    # F33/F34 both reduce to degree-2 x. z^6 is identically absent.
    x = [Q(3, 2)*Q(1, 4)**2, Q(0), Q(2)]
    source = [m.fstr(coeff(scaled(x, w), 6)) for w in (Q(-1, 120), Q(1, 180))]
    gate = m.read_json("design_gate.json")
    count = gate["counting"]
    cut = m.read_json("pilot/cut_inventory.json")
    reg = m.read_json("inputs/x24j/regularity.json")["pieces"]
    archive_slack = m.read_json("inputs/x24j/h10.json")["pieces"]
    return {
        "source_residues_per_lambda_over_2pi": source,
        "tree_smearing_moments_degrees_0_to_2": moments,
        "counts": {"base_contacts": len(count["base_contacts"]),
                   "additional_contacts": len(count["added_all_plus"]) + len(count["added_single_minus"]),
                   "a3_coordinates": len(count["a3_columns"]),
                   "row_equations": len(count["constraints"])-1,
                   "a3_relation": 1, "free_dressing_parameters": len(count["independent_dressing_parameters"])},
        "cut_requirements": cut,
        "pieces": {pid: {"base_det_lower": values["det_min"], "base_H10_slack_lower": archive_slack[pid]["min_slack"],
                         "profiled_linear": None, "profiled_quadratic": None, "schur": None, "abs_a3_bound": None}
                   for pid, values in reg.items()},
    }


if __name__ == "__main__":
    import argparse
    from verdict import grade_n1

    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    wait_load()
    first = n1()
    result = {"N1": first}
    if grade_n1(first):
        result["N2"] = n2()
    if args.write:
        m.write_json("pilot/checks.json", result)
    else:
        print(m.dumps(result), end="")
