"""Highest-weight decomposition and untwisted current-product projections."""
from collections import Counter, defaultdict
from itertools import combinations, product

from inputs import LEFT, PSI

D2 = ((3, 4), (8, 9), (10, 11), (12, 13), (14, 15))
ABELIAN = (5, 6, 7, 16, 17, 18)
D3_DIMS = {(0, 0, 0): "1", (1, 1, 1): "4", (1, 1, -1): "4bar",
           (2, 0, 0): "6", (2, 2, 0): "15"}


def su4_weights(highest):
    if highest == (0, 0, 0):
        return {(0, 0, 0): 1}
    if highest == (2, 0, 0):
        return {tuple(2*sign if j == i else 0 for j in range(3)): 1
                for i, sign in product(range(3), (-1, 1))}
    if highest == (2, 2, 0):
        return {(0, 0, 0): 3} | {tuple(0 if k == i else a if (k-i) % 3 == 1 else b for k in range(3)): 1
                                for i, a, b in product(range(3), (-2, 2), (-2, 2))}
    if highest in ((1, 1, 1), (1, 1, -1)):
        return {row: 1 for row in product((-1, 1), repeat=3)
                if sum(x < 0 for x in row) % 2 == (highest[-1] < 0)}
    raise ValueError(f"Unhandled SU(4) highest weight: {highest}")


def split_weight(q):
    assert all((q[i]+q[j]) % 2 == 0 for i, j in D2)
    return q[:3] + tuple(w for i, j in D2 for w in ((q[i]+q[j])//2, (q[i]-q[j])//2))


def weyl_height(row):
    return 2*row[0]+row[1]+sum(row[3:])


def decompose(row):
    subsets = defaultdict(Counter)
    for (helicity, q), number in row.items():
        abelian = tuple(q[i] for i in ABELIAN)
        subsets[helicity, abelian][split_weight(q)] += number
    out = []
    for (helicity, abelian), pending in sorted(subsets.items()):
        while pending:
            high = max(pending, key=lambda weight: (weyl_height(weight), weight))
            su4 = high[:3]
            su2 = high[3:]
            assert su4[0] >= su4[1] >= abs(su4[2]) and min(su2) >= 0
            multiple = pending[high]
            multiset = su4_weights(su4)
            su2_weights = [range(w, -w-1, -2) for w in su2]
            for q, count in multiset.items():
                for charges in product(*su2_weights):
                    all_q = q + charges
                    left = pending[all_q] - multiple*count
                    if left < 0:
                        raise ValueError(f"Incomplete representation {high}, {all_q}")
                    if left:
                        pending[all_q] = left
                    else:
                        pending.pop(all_q)
            out.append({"helicity_times_2": helicity, "abelian_charges_times_2": list(abelian),
                        "SU4": D3_DIMS[su4], "SU2_dimensions": [w+1 for w in su2], "multiplicity": multiple})
    return out


def moduli(model):
    geometry, wilson, alternate = [], [], []
    r_pairs = model.pairs("right")[0]
    for i in range(1, 7):
        lmask = model.signatures[f"y{i}"] ^ model.signatures[f"w{i}"]
        for j in range(1, 7):
            rmask = model.signatures[f"Y{j}"] ^ model.signatures[f"W{j}"]
            blockers = lmask ^ rmask
            geometry.append({"left": i, "right": j,
                             "odd_under": [v for k, v in enumerate(model.names) if blockers >> k & 1]})
        for name, a, b in r_pairs[:16]:
            if lmask == model.signatures[a] ^ model.signatures[b]:
                wilson.append([i, name])
    _, real_right = model.pairs("right")
    for oscillator in sorted(LEFT-PSI):
        for a, b in combinations(real_right, 2):
            if model.signatures[oscillator] ^ model.signatures[a] ^ model.signatures[b] == model.row(0):
                alternate.append([oscillator, a, b])
    return {"geometric": geometry, "geometric_survivors": sum(not x["odd_under"] for x in geometry),
            "neutral_cartan_Wilson_survivors": wilson, "nonstandard_real_bilinears": alternate,
            "additional_commuting_current_products": len(alternate)}


def analyse(model):
    labels, rows, tachyons = model.spectrum()
    sectors = []
    totals = Counter()
    family_index = Counter()
    fractional = []
    for (a, level), row in rows.items():
        total = sum(row.values())
        totals[model.spin[a]] += total
        reps = decompose(row)
        for rep in reps:
            if rep["helicity_times_2"] != 1:
                continue
            observable = rep["SU4"] + "," + ",".join(str(x) for x in rep["SU2_dimensions"][:2])
            hidden_dim = 1
            for d in rep["SU2_dimensions"][2:]:
                hidden_dim *= d
            family_index[observable] += rep["multiplicity"]*hidden_dim
        for (h, q), n in row.items():
            # The conventional k_Y=5/3 PS embedding has 6Q_em=-sum(P1..3)+3P4
            # in the doubled-charge coordinates. A weight with q1=q2=q3
            # lies at zero SU(3) weight.
            six_q = -sum(q[:3]) + 3*q[3]
            if q[0] == q[1] == q[2] and six_q % 6:
                fractional.append([a, h, list(q), n])
        sectors.append({"sector": a, "label": model.label(a), "mass_times_16": level,
                        "statistics": "boson" if model.spin[a] > 0 else "fermion", "states": total,
                        "representations": reps,
                        "weights": [[h, list(q), n] for (h, q), n in sorted(row.items())]})
    return {"sector_count": model.size, "massless_sectors": len(sectors),
            "massless_bosons": totals[1], "massless_fermions": totals[-1], "NF_minus_NB": totals[-1]-totals[1],
            "right_charge_basis": labels, "abelian_labels": [labels[i] for i in ABELIAN],
            "gauge_algebra": "su(4)+su(2)_L+su(2)_R+u(1)^6+su(2)^8",
            "gauge_vectors_per_helicity": sum(n for (h, _), n in rows[0, 0].items() if h == 2),
            "fermion_observable_reps_at_helicity_plus_half": dict(sorted(family_index.items())),
            "net_left_families": family_index["4,2,1"]-family_index["4bar,2,1"],
            "net_right_families": family_index["4bar,1,2"]-family_index["4,1,2"],
            "fractional_zero_color_weight_states": fractional,
            "fractional_charge_in_thirds_for_all_weights": all((-sum(q[:3])+3*q[3]) % 2 == 0
                for row in rows.values() for _, q in row),
            "preprojection_tachyons": tachyons, "moduli": moduli(model),
            "sectors": sectors}
