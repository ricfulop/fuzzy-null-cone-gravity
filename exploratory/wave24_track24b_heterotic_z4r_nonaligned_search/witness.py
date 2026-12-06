"""Independent verification of the paired-remnant witness certificate."""
from fractions import Fraction as F
from itertools import product

from model24 import HIGGS, TRIPLETS, dot, phase4
from fixed import moment, profile, restricted
from mass import matching
from paired import joint_spaces
from stabilizer import anomaly_characters, discrete_image, even_relaxation, parity_candidates
from spectrum import MATTER, LIGHT_HIGGS, exact_solve
from strata import MARKED
from verdict import class_grade
import exact as X


def phases(model, e, u):
    return {n: (dot(model.q[n], u) + F(phase4(e, model.geo[n]), 4)) % 1 for n in model.fields}


def hidden_lifts(model, support, p):
    options = []
    for prefix, size in model.blocks:
        slots = [None] * size
        for n, idxs in support.items():
            if n not in model.block or model.block[n][0] != prefix:
                continue
            wanted = (-model.block[n][1] * p[n]) % 1
            for idx in idxs:
                assert slots[idx] in (None, wanted)
                slots[idx] = wanted
        if None not in slots:
            assert sum(slots) % 1 == 0
            options.append((tuple(slots),))
        else:
            missing = slots.count(None)
            fixed = sum(x for x in slots if x is not None)
            # These choices all supply a determinant-one lift on the unused span.
            first = (F(-fixed, missing) % 1,) * missing
            second = (F(-fixed) % 1,) + (F(0),) * (missing - 1)
            choices = list(dict.fromkeys((first, second)))
            if missing == 2 and fixed == 0:
                choices.extend(((F(1, 2), F(1, 2)), (F(1, 4), F(3, 4))))
            options.append(tuple(tuple(next(it) if v is None else v for v in slots)
                                 for choice in choices for it in [iter(choice)]))
    return product(*options)


def cartan(model, u, hidden):
    rows = list(model.basis)
    rhs = list(u)
    for (prefix, size), ph in zip(model.blocks, hidden):
        n = prefix + "1"
        labels = [tuple(a - b for a, b in zip(w, model.fields[n]["pab"])) for w in model.weights[n]]
        ph = list(ph)
        ph[-1] -= sum(ph)
        rows.extend(labels)
        rhs.extend(ph)
    visible = model.data["su3c"] + model.data["su2l"]
    rows.extend(visible)
    rhs.extend([0] * len(visible))
    lift = exact_solve(rows, rhs)
    assert lift is not None
    return lift


def phase_order(model, e, u, hidden):
    from math import lcm
    lift = cartan(model, u, hidden)
    order = lcm(*( (dot(w, lift) + F(phase4(e, model.geo[n]), 4)).denominator
                   for n, f in model.fields.items() for w in f["weights"]))
    return order, lift


def anomalies(model, e, u):
    return tuple((dot(q, u) + F(phase4(e, g), 4)) % 1 for q, g in anomaly_characters(model))


def parity_for(model, active, support, parent, prior):
    expected = parity_candidates(model, active, anomaly_characters(model))
    template_ids = {t["id"] for t in prior["fixed_templates"]
                    if any(r["support"] == parent for r in t["classes"])}
    best = None
    for candidate in prior["fixed"]:
        e = candidate["e"]
        if sum(e[:3]) % 4 or e not in expected:
            continue
        for row in candidate["candidates"]:
            if row.get("fixed_template") not in template_ids:
                continue
            u = tuple(map(F, row["u"]))
            if any(anomalies(model, e, u)):
                continue
            p = phases(model, e, u)
            assert all(p[n] == F(1, 2) for n in MATTER)
            assert all(p[n] == 0 for n in LIGHT_HIGGS)
            for hidden in hidden_lifts(model, support, p):
                order, lift = phase_order(model, e, u, hidden)
                key = (order, e, row["u"], hidden)
                if best is None or key < best[0]:
                    best = (key, lift)
                if order == 2:
                    return e, u, hidden, order, lift
    if best is None:
        raise ValueError("No unbroken mixed-anomaly-free parity on the witness")
    (order, e, u, hidden), lift = best
    return e, tuple(map(F, u)), hidden, order, lift


def exact_point(model, support, active, fi_coeff):
    # In the candidate the only multi-component fields are the two x's.
    # First expand the semi-invariant at the compatible axes, then rotate.
    axial = support | {"x4": (1,), "x5": (2,)}
    assert all(len(s) == 1 for s in axial.values())
    sq_norm = dict.fromkeys(axial, F(0))
    for i, a in zip(active, fi_coeff, strict=True):
        inv = model.invariants[i]
        assert a > 0
        assert any(all(j in axial[n] for j, n in zip(slots, inv.names)) for slots in inv.slots)
        for n in inv.names:
            sq_norm[n] += a
    assert all(x > 0 for x in sq_norm.values())
    directions = {n: tuple(F(i in s) for i in range(len(model.fields[n]["weights"])))
                  for n, s in axial.items()}
    directions.update({"x4": (F(0), F(3, 5), F(4, 5)), "x5": (F(0), F(-4, 5), F(3, 5))})
    ab, blocks = moment(model, directions, norms_squared=sq_norm)
    assert not any(ab)
    assert all(not any(x for row in m for x in row) for m in blocks.values())
    assert sq_norm["x4"] == sq_norm["x5"] > 0
    # Check exact generator values up to positive products of field norms.
    from sympy import Matrix
    nonzero = []
    for i, inv in enumerate(model.invariants):
        if not all(n in directions for n in inv.names):
            continue
        vecs = [directions[n] for n in inv.names]
        if len(vecs) == 1:
            value = vecs[0][0]
        elif inv.names[0].startswith("x") and len(vecs) == 2:
            value = dot(*vecs)
        else:
            value = Matrix(vecs).det()
        if value:
            nonzero.append(i)
    assert tuple(nonzero) == active
    return directions, sq_norm


def check(model, cone, mass, candidate, prior):
    active = tuple(candidate["active"])
    support = {n: tuple(v) for n, v in candidate["joint_support"].items()}
    parent = dict(candidate["first_support"])
    odd_e = candidate["e"]
    odd_u = tuple(map(F, candidate["u"]))
    assert (sum(odd_e[:3]) % 4) == 1
    assert support in joint_spaces(model, {n: tuple(v) for n, v in parent.items()}, profile(model, odd_e, odd_u))
    assert restricted(model, support, range(len(model.invariants))) == active
    assert set(n for n, slots in support.items() if len(slots) > 1) == {"x4", "x5"}

    directions, sq_norm = exact_point(model, support, active, tuple(map(F, candidate["FI"])))
    rank = X.rank_q([cone.rows[i] for i in active])
    assert rank == 8
    # SU(3)_h and SU(2)_y have full column spans. SU(2)_z is untouched.
    assert X.rank_q([directions[n] for n in directions if model.block.get(n, (None,))[0] == "x"]) == 3
    assert X.rank_q([directions[n] for n in directions if model.block.get(n, (None,))[0] == "y"]) == 2
    assert not any(n.startswith("z") for n in directions)

    parity_e, parity_u, bank, order, lift = parity_for(model, active, support, parent, prior)
    assert not any(anomalies(model, parity_e, parity_u)) and not sum(parity_e[:3]) % 4
    assert order == 2
    odd_bank = next(hidden_lifts(model, support, phases(model, odd_e, odd_u)))
    odd_order, odd_lift = phase_order(model, odd_e, odd_u, odd_bank)
    odd_residue = anomalies(model, odd_e, odd_u)
    assert set(odd_residue) == {F(1, 2)}
    odd_matter = {n: str(phases(model, odd_e, odd_u)[n]) for n in MATTER + LIGHT_HIGGS}
    # Any prescribed R4 would place this point inside the independently
    # excluded R-type target cover. The odd generator here is different.
    edges = mass.upper(active)
    upper = [len(matching(b, edges)) for b in (MARKED, TRIPLETS, HIGGS)]
    assert upper == candidate["upper"] == [5, 3, 5]
    for b, rank_target, block in zip((MARKED, TRIPLETS), (5, 3), candidate["lower"]):
        monomials = {tuple(p.split("/")): {int(i): c for i, c in v.items()} for p, v in block.items()}
        assert len(monomials) == len(matching(b, monomials)) == rank_target
        assert all(p in edges and mass.verify_dressing(p, v, active) for p, v in monomials.items())
    grades = {"D1": "PASS", "rank": "PASS" if rank == 8 else "FAIL",
              "S1": "PASS" if order == 2 and not any(anomalies(model, parity_e, parity_u)) else "FAIL",
              "C2": "PASS" if upper == [5, 3, 5] else "FAIL"}
    return {
        "grade": class_grade(*grades.values()),
        "grades": grades,
        "active": list(active),
        "support_dim": sum(map(len, support.values())),
        "upper_marked_triplet_full": upper,
        "edges": ["/".join(p) for p in edges],
        "R_relaxation": even_relaxation(mass, active),
        "rank_U1": 8,
        "hidden_identity_stabilizer": "SU(2)_z",
        "discrete_image": discrete_image(model, active),
        "annihilator": mass.stabilizer(active)[0],
        "parity": {"e": parity_e, "u": list(map(str, parity_u)), "cartan_lift": list(map(str, lift)),
                   "hidden_eigenphases": [[str(x) for x in row] for row in bank],
                   "order_on_reconstructed_fields": order, "theta4": 0, "mixed_turns": ["0"] * 5},
        "odd": {"e": odd_e, "u": candidate["u"], "cartan_lift": list(map(str, odd_lift)),
                "hidden_eigenphases": [[str(x) for x in row] for row in odd_bank],
                "order_on_reconstructed_fields": odd_order, "theta4": 1,
                "matter_phases": odd_matter, "mixed_turns": list(map(str, odd_residue))},
        "Dflat": {"norms_squared": {n: str(a) for n, a in sq_norm.items()},
                  "directions": {n: list(map(str, v)) for n, v in directions.items()}},
    }
