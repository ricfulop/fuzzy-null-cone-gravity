"""Spin-2 soft cutoff and success-branch Petz reconstructions."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
import importlib.util
import math
import sys

from flint import acb, arb, acb_mat, ctx
import numpy as np
from scipy.sparse import csr_matrix, diags, eye, kron
import sympy as sp
from scipy.sparse.linalg import expm_multiply

from verdict import DESIGN

SOURCE = "paper2/verification/projection_and_constraint_defects.py"


def parent(root, shell):
    source = root / SOURCE
    if str(source.parent) not in sys.path:
        sys.path.insert(0, str(source.parent))
    spec = importlib.util.spec_from_file_location("pinned_spin2", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    basis, _, (_, _, Lz), (Kx, Ky, _) = module.build_spin2_gelfand_naimark_generators(shell)
    labels = [(a, b) for a in basis for b in basis]
    q = np.array([2 + ((a[0] - 1) * (a[0] + 2) + (b[0] - 1) * (b[0] + 2)) // 2 for a, b in labels])
    identity = eye(len(basis), format="csr")
    operators = tuple((kron(csr_matrix(op), identity) + kron(identity, csr_matrix(op))).tocsr()
                      for op in (Kx, Ky, Lz))
    return labels, q, operators


def columns(size, indices):
    out = np.zeros((size, len(indices)), dtype=complex)
    out[indices, np.arange(len(indices))] = 1
    return out


def opnorm(matrix):
    return float(np.linalg.norm(matrix, ord=2))


def act_exp(operator, vectors, eta):
    return expm_multiply((1j * eta) * operator, vectors)


def taper(excess, width):
    if width == 0:
        return (excess == 0).astype(float)
    if width == "flat":
        return np.ones(excess.shape)
    return np.exp(-0.5 * (excess / width)**2)


def petz_rotation(weights, local_pair):
    """Polar factor of V sqrt(sigma) on the success block.

    sqrt(sigma) is identity up to a scalar and one positive coherent 2x2
    block. On the erasure flag the Petz map instead returns normalized
    sqrt(sigma)(I - V†V)sqrt(sigma). We use its success block only.
    """
    a, b = local_pair
    projector = diags((weights > 0).astype(float), format="lil")
    if weights[a] > 0 and weights[b] > 0:
        root = np.array([[1.0, 0.37], [0.37, 0.82]])
        u, _, vh = np.linalg.svd(weights[[a, b], None] * root)
        polar = u @ vh
        for i, row in enumerate(local_pair):
            for j, col in enumerate(local_pair):
                projector[row, col] = polar[i, j]
    return projector.tocsr()


def pareto(rows, keys):
    return [i for i, r in enumerate(rows) if not any(
        all(s[key] <= r[key] for key in keys) and any(s[key] < r[key] for key in keys)
        for s in rows)]


def exact_ladder_diagonal(j, m, k):
    """K±=[L±,Kz] up to the common sign; their squared norms fix the diagonal."""
    def z(magnetic):
        return sp.sqrt(sp.Rational((max(j, k)**2 - 4) * (max(j, k)**2 - magnetic**2),
                                   4*max(j, k)**2 - 1))
    amplitudes = []
    for step in (1, -1):
        target = m + step
        if abs(target) > k:
            amplitudes.append(sp.Integer(0))
            continue
        on_k = sp.sqrt((k-step*m)*(k+step*m+1))*z(m) if abs(m) <= k else 0
        on_j = sp.sqrt((j-step*m)*(j+step*m+1))*z(target) if abs(target) <= j else 0
        amplitudes.append(sp.simplify((on_k - on_j)**2))
    return sp.simplify((amplitudes[1] - amplitudes[0])/2)


def arb_diagonal():
    """Rebuild the pinned angular commutators from exact integers and Arb roots."""
    ctx.prec = 192
    labels = [(j, m) for j in range(2, 5) for m in range(-j, j + 1)]
    n = len(labels)
    lx, ly, kz = (acb_mat(n, n) for _ in range(3))
    lookup = {jm: i for i, jm in enumerate(labels)}
    i = acb(0, 1)
    for col, (j, m) in enumerate(labels):
        if m < j:
            row = lookup[j, m + 1]
            a = arb((j - m) * (j + m + 1)).sqrt() / 2
            lx[row, col], ly[row, col] = a, -i * a
        if m > -j:
            row = lookup[j, m - 1]
            a = arb((j + m) * (j - m + 1)).sqrt() / 2
            lx[row, col], ly[row, col] = a, i * a
        if j < 4:
            row = lookup[j + 1, m]
            a = (arb(((j + 1)**2 - 4) * ((j + 1)**2 - m*m)) / (4 * (j + 1)**2 - 1)).sqrt()
            kz[row, col], kz[col, row] = -i * a, i * a
    x, y = i * (ly * kz - kz * ly), -i * (lx * kz - kz * lx)
    transitions = {}
    for j, m, target in ((2, 2, 3), (3, 3, 2), (3, 3, 4)):
        col = lookup[j, m]
        value = sum((2 * (x[row, col].conjugate() * y[row, col]).imag
                     for row, (shell, _) in enumerate(labels) if shell == target), arb(0))
        transitions[j, target] = value
    exact = {(2, 3): Fraction(-2), (3, 2): Fraction(15, 7), (3, 4): Fraction(-36, 7)}
    for key, value in transitions.items():
        a = exact[key]
        if exact_ladder_diagonal(key[0], key[0], key[1]) != sp.Rational(a.numerator, a.denominator):
            raise ValueError(f"Exact ladder contraction differs for {key}")
        if not (value.contains(arb(a.numerator) / a.denominator) and value.rad() < arb("1e-50")):
            raise ValueError(f"Unexpected spin-2 transition diagonal {key}: {value}")
    total_first_norms = []
    for operator in (x, y):
        norm2 = sum((abs(operator[row, lookup[j, j]])**2
                     for j in (2, 3) for row in range(n)), arb(0))
        if not norm2 < arb(81)/16:
            raise ValueError("The stretched-state first-action norm bound failed")
        total_first_norms.append(norm2.str(24))
    return {"transition_diagonals": {f"{j}->{k}": {"exact": str(exact[j, k]), "ball": value.str(30)}
            for (j, k), value in transitions.items()},
            "first_action_norm_squared_arb_X_Y": total_first_norms}


@cache
def exact_one_body(j, m):
    """Exact nonzero Kx, Ky entries from the pinned rotation construction."""
    def z(k, magnetic):
        if abs(magnetic) > min(j, k):
            return 0
        shell = max(j, k)
        return sp.I * (j-k) * sp.sqrt(sp.Rational(
            (shell**2 - 4)*(shell**2 - magnetic**2), 4*shell**2 - 1))

    for_output = []
    for k in (j-1, j+1):
        if k < 2:
            continue
        for step in (1, -1):
            r = m + step
            if abs(r) > k:
                continue
            left = (sp.sqrt((k-step*m)*(k+step*m+1))*z(k, m) if abs(m) <= k else 0)
            right = (sp.sqrt((j-step*m)*(j+step*m+1))*z(k, r) if abs(r) <= j else 0)
            a = sp.simplify(left-right)/2
            if a != 0:
                for_output.append(((k, r), step*a, -sp.I*a))
    return tuple(for_output)


def exact_profile():
    """Derive every stretched output amplitude as an exact radical."""
    def action(pair):
        return [((k, pair[1]), x, y) for k, x, y in exact_one_body(*pair[0])] + [
            ((pair[0], k), x, y) for k, x, y in exact_one_body(*pair[1])]

    def cost(pair):
        return sum(1+(j-1)*(j+2)//2 for j, _ in pair)

    targets = [((2, 2), (3, 3)), ((3, 3), (2, 2)), ((3, 1), (4, 4)), ((3, 3), (4, 2))]
    expected = [[sp.Rational(15, 7), sp.Rational(15, 7), 0, 0],
                [-2, -sp.Rational(15, 7), 4/sp.sqrt(21), -2*sp.sqrt(5)/7],
                [-sp.Rational(36, 7), 0, -4/sp.sqrt(21), 2*sp.sqrt(5)/7]]
    for sign in (1, -1):
        probe = ((2, sign*2), (3, sign*3))
        profile = defaultdict(lambda: defaultdict(lambda: 0))
        for intermediate, x1, y1 in action(probe):
            for final, x2, y2 in action(intermediate):
                profile[cost(intermediate)][final] += (x2*y1-y2*x1)/sp.I
        assert set(profile) == {6, 12, 13}
        signed_out = [((j, sign*m), (k, sign*r)) for (j, m), (k, r) in targets]
        for step_cost, row in zip((6, 12, 13), expected, strict=True):
            support = {i: sp.simplify(value) for i, value in profile[step_cost].items()
                       if sp.simplify(value) != 0}
            goal = {i: sp.simplify(sign*value) for i, value in zip(signed_out, row, strict=True)
                    if value != 0}
            assert support == goal, (sign, step_cost, support, goal)
    return {str(step_cost): [str(sp.simplify(value)) for value in row]
            for step_cost, row in zip((6, 12, 13), expected, strict=True)}


def commutator_coefficients(x, y, p, q, lookup):
    """Verify the complete stretched commutator polynomial against pinned matrices."""
    targets = [((2, 2), (3, 3)), ((3, 3), (2, 2)), ((3, 1), (4, 4)), ((3, 3), (4, 2))]
    indices = [lookup[k] for k in targets]
    expected = np.array([[15/7, 15/7, 0, 0],
                         [-2, -15/7, 4/np.sqrt(21), -2*np.sqrt(5)/7],
                         [-36/7, 0, -4/np.sqrt(21), 2*np.sqrt(5)/7]])
    errors = []
    for cost, goal in zip((6, 12, 13), expected, strict=True):
        mask = (q == cost)[:, None]
        vector = (x @ (mask*(y @ p)) - y @ (mask*(x @ p)))[:, 0]
        target = np.zeros_like(vector)
        target[indices] = 1j * goal
        errors.append(float(np.linalg.norm(vector-target)))
    return max(errors)


def run_boost(root):
    design = DESIGN["boost"]
    analytic_profile = exact_profile()
    records = []
    dimensions = []
    for n, shell in zip(design["N"], design["parent_jmax"], strict=True):
        labels, q, (x, y, l) = parent(root, shell)
        lookup = {label: i for i, label in enumerate(labels)}
        probes = [lookup[((2, s * 2), (3, s * 3))] for s in (1, -1)]
        p = columns(len(q), probes)
        xx, yy = x @ p, y @ p
        descendant = np.flatnonzero(np.any((abs(xx) + abs(yy)) > 1e-12, axis=1))
        # Keep the prescribed probes, their first descendants and a separate
        # coherent reference pair before filling by occupation cost.
        reference = [lookup[((2, 0), (2, 0))], lookup[((3, 0), (3, 0))]]
        priority = list(dict.fromkeys([*probes, *descendant, *reference]))
        active = np.array(list(dict.fromkeys([*priority, *np.argsort(q, kind="stable")]))[:n])
        cl = [int(np.flatnonzero(active == g)[0]) for g in reference]
        low, edge = (q[active] <= design["ceiling"],
                     np.isin(active, np.r_[probes, descendant]))
        restricted = tuple(op[active, :][:, active] for op in (x, y, l))
        excess = np.maximum(q[active] - design["ceiling"], 0)
        ref_eta = [act_exp(x, p, eta) for eta in design["rapidity"]]
        big_labels, _, (big_x, _, _) = parent(root, shell + 2)
        big_lookup = {label: i for i, label in enumerate(big_labels)}
        big_p = columns(len(big_labels), [big_lookup[labels[i]] for i in probes])
        grow = [big_lookup[labels[i]] for i in active]
        ref_grown = [act_exp(big_x, big_p, eta)[grow] for eta in design["rapidity"]]
        dparent = x @ yy - y @ xx + 1j * (l @ p)
        profile_error = commutator_coefficients(x, y, p, q, lookup)
        active_set = set(active)
        all_comm_targets = all(lookup[((j, s*m), (k, s*r))] in active_set
                               for s in (1, -1) for (j,m),(k,r) in
                               [((3,3),(2,2)), ((3,1),(4,4)), ((3,3),(4,2))])
        dimensions.append({"N": n, "parent": len(q), "parent_jmax": shell,
                           "admitted_dimension": int(sum(q <= design["ceiling"])),
                           "admitted_dropped": int(sum(q <= design["ceiling"]) - sum(low)),
                           "parent_lie_probe": opnorm(dparent),
                           "commutator_profile_error": profile_error,
                           "commutator_targets_all_retained": all_comm_targets})
        cases = []
        for width in design["widths"]:
            w = taper(excess, width)
            wf = diags(w)
            v = p[active] * w[:, None]
            eps_low = float(np.max((excess * w)[low], initial=0))
            eps_edge = float(np.max((excess * w)[edge], initial=0))
            eps_global = float(np.max(excess * w))
            # One descendant superposition measures non-isometry even when
            # every prepared low-energy probe is preserved.
            hi = next(i for i in descendant if q[i] == 12)
            k_hi = int(np.flatnonzero(active == hi)[0])
            overlap_witness = float((1 - w[k_hi]**2) / 2)
            for method in design["reconstructions"]:
                transform = wf if method == "sandwich" else petz_rotation(w, cl)
                X, Y, L = (transform @ op @ transform.conj().T for op in restricted)
                comm = X @ Y - Y @ X
                action = max(opnorm(X @ v - w[:, None] * xx[active]),
                             opnorm(Y @ v - w[:, None] * yy[active]))
                rapidity = []
                for eta, ref, grown in zip(design["rapidity"], ref_eta, ref_grown, strict=True):
                    moved = act_exp(X, v, eta)
                    target = ref[active] * w[:, None]
                    rapidity.append({
                        "eta": eta,
                        "transport_opnorm": opnorm(moved - target),
                        "overlap_opnorm": opnorm(v.conj().T @ moved - p.conj().T @ ref),
                        "parent_enlargement_encoded_opnorm": opnorm((ref[active] - grown) * w[:, None]),
                        "min_encoded_success_on_probe_span": float(np.linalg.svd(target, compute_uv=False)[-1]**2),
                    })
                w12, w13, w16 = map(float, taper(np.array([3, 4, 7]), width))
                witness = (50. / 7) - 2 * w12*w12 - (36. / 7) * w13*w13
                exact_full = math.sqrt(witness**2 + (15/7)**2*(1-w12*w12)**2
                                       + (172/147)*w16*w16*(w12*w12-w13*w13)**2)
                lie = (comm + 1j * L) @ v
                rot_error = abs(float(np.real(v[:, 0].conj() @ (L @ v[:, 0]))) - 5)
                diagonal = abs(float(np.imag(v[:, 0].conj() @ lie[:, 0])))
                cases.append({
                    "N": n, "method": method, "width": width,
                    "rank": int(sum(w > 0)), "eps_low": eps_low, "eps_edge": eps_edge,
                    "eps_global": eps_global,
                    "lie_opnorm": opnorm(lie), "lie_stretched_diagonal": diagonal,
                    "sandwich_analytic_diagonal": witness if method == "sandwich" else None,
                    "sandwich_analytic_full_lie_norm": (exact_full
                                                       if method == "sandwich" and all_comm_targets else None),
                    "nested_opnorm": opnorm(X @ (comm @ v) - comm @ (X @ v) + Y @ v),
                    "first_action_opnorm": action,
                    "stretched_rotation_error": rot_error,
                    "admitted_space_gram_opnorm": float(sum(low) < sum(q <= design["ceiling"])),
                    "probe_gram_opnorm": opnorm(v.conj().T @ v - np.eye(len(probes))),
                    "probe_descendant_overlap_error": overlap_witness,
                    "petz_reference_rotation_opnorm": (opnorm(transform[cl, :][:, cl].toarray() - np.diag((w[cl] > 0).astype(float)))
                                                       if method == "success_Petz" else None),
                    "inverse_filter_norm": float(1 / min(w[w > 0])) if min(w[w > 0]) >= 1e-300 else None,
                    "rapidity": rapidity,
                    "rapidity_transport_max": max(row["transport_opnorm"] for row in rapidity),
                    "rapidity_overlap_max": max(row["overlap_opnorm"] for row in rapidity),
                })
        objectives = ["eps_edge", "lie_opnorm", "nested_opnorm", "first_action_opnorm",
                      "rapidity_transport_max", "rapidity_overlap_max",
                      "probe_descendant_overlap_error", "admitted_space_gram_opnorm"]
        front = set(pareto(cases, objectives))
        for i, row in enumerate(cases):
            row["sample_pareto_nondominated"] = i in front
            row["joint_max_error"] = max(row[k] for k in objectives)
        records.extend(cases)
    certificate = arb_diagonal()
    sandwich = [r for r in records if r["method"] == "sandwich"]
    diag_agreement = max(abs(r["lie_stretched_diagonal"] - r["sandwich_analytic_diagonal"]) for r in sandwich)
    full_formula_error = max(abs(r["lie_opnorm"] - r["sandwich_analytic_full_lie_norm"])
                             for r in sandwich if r["sandwich_analytic_full_lie_norm"] is not None)
    floor_slack = min(r["lie_opnorm"] + (137 / 252)*r["eps_edge"]**2 - 50/7 for r in sandwich)
    general_slack = min(r["lie_stretched_diagonal"] + (137/252)*r["eps_edge"]**2
                        + 9*r["first_action_opnorm"] + 2*r["first_action_opnorm"]**2
                        + r["stretched_rotation_error"] - 50/7 for r in records)
    verified = (full_formula_error < 1e-11 and general_slack > -1e-11 and diag_agreement < 1e-11 and floor_slack > -1e-11
                and all(r["eps_low"] == 0 and r["probe_gram_opnorm"] < 1e-12 for r in records)
                and all(max(d["parent_lie_probe"], d["commutator_profile_error"]) < 1e-11
                        for d in dimensions))
    return {"rows": records, "dimensions": dimensions, "arb_transition_diagonals": certificate,
            "max_diagonal_formula_error": diag_agreement, "max_full_lie_formula_error": full_formula_error,
            "exact_full_norm_squared_cross_coefficient": "172/147",
            "exact_profile_divided_by_i_order_source_swap_and_two_cost16_outputs": analytic_profile, "minimum_floor_slack": floor_slack,
            "minimum_action_stability_floor_slack": general_slack,
            "diagnostics_verified": verified, "floor_certified": bool(certificate) and verified,
            "sandwich_scope_verified": all(d["parent"] > d["N"] for d in dimensions) and verified,
            "joint_pass": all(min(r["joint_max_error"] for r in records if r["N"] == n) <= 0.01
                              for n in design["N"][-3:])}
