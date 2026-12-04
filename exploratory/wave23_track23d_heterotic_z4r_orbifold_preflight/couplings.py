"""Gauge and standard orbifold selection rules for visible couplings."""
from itertools import combinations, combinations_with_replacement, product
import sympy as sy

SECTORS = {
    "U1": (0, (2, 0, 0), 0), "U2": (0, (0, 2, 0), 0), "U3": (0, (0, 0, 2), 0),
    "T10": (1, (0, 1, 1), 0b101000), "T01": (2, (1, 0, 1), 0b100010),
    "T11": (3, (1, 1, 0), 0b001010),
}


def average_weight(field):
    return tuple(sum(col) / len(col) for col in zip(*field["weights"]))


def quantum(field):
    t, r, mask = SECTORS[field["sector"]]
    if field["oscillator"][0] is not None:
        raise ValueError("Oscillator selection rule required")
    loc = sum(n << i for i, n in enumerate(field["localization"]))
    weight = average_weight(field)
    gauge = tuple(int(24 * p) for p in weight)
    if any(24 * p != a for p, a in zip(weight, gauge)):
        raise ValueError("Unexpected gauge charge denominator")
    return gauge, t, r, loc, frozenset((mask,)) if mask else frozenset()


def merge(a, b):
    return (
        tuple(x + y for x, y in zip(a[0], b[0])), a[1] ^ b[1],
        tuple((x + y) % 4 for x, y in zip(a[2], b[2])),
        a[3] ^ b[3], a[4] | b[4],
    )


IDENTITY = ((0,) * 16, 0, (0, 0, 0), 0, frozenset())


def total(items):
    out = IDENTITY
    for item in items:
        out = merge(out, item)
    return out


def permits(value):
    gauge, twist, r, n, masks = value
    if any(gauge) or twist or r != (2, 2, 2):
        return False
    allowed = {0}
    for mask in masks:
        allowed |= {translation ^ mask for translation in allowed}
    return n in allowed


def holomorphic_composites():
    mesons = tuple(tuple(names.split()) for names in (
        "x1 xb1", "x2 xb3", "x2 xb4", "x2 xb5", "x4 xb3", "x5 xb3",
        "x4 xb4", "x4 xb5", "x5 xb4", "x5 xb5",
    ))
    baryons = (("x1", "x2", "x3"), ("x1", "x3", "x4"), ("x1", "x3", "x5"))
    y_pairs = tuple(combinations(("y3", "y4", "y5", "y6"), 2))
    return mesons + baryons + y_pairs


def dressing_catalog(quantum_by_label, max_degree):
    """Index gauge and R/point charges before testing free-orbit localization."""
    generators = [(f"phi{i}",) for i in range(1, 15)] + list(holomorphic_composites())
    gen_values = [total(quantum_by_label[n] for n in gen) for gen in generators]
    entries = [{} for _ in range(max_degree + 1)]

    def visit(degree, start, value, names):
        entries[degree].setdefault(value[:3], {}).setdefault(value[3:], names)
        for i in range(start, len(generators)):
            gen = generators[i]
            if degree + len(gen) <= max_degree:
                visit(degree + len(gen), i, merge(value, gen_values[i]), (*names, *gen))

    visit(0, 0, IDENTITY, ())
    return entries


def witness(value, entries):
    target = tuple(-g for g in value[0]), value[1], tuple((2 - r) % 4 for r in value[2])
    for order, group in enumerate(entries):
        for (n, masks), names in group.get(target, {}).items():
            candidate = (*target, n, masks)
            if permits(merge(value, candidate)):
                return {"order": order, "VEVs": names}
    return None


def formal_rank(entries):
    """Structural rank by a maximum matching, with a concrete nonzero minor."""
    nrows, ncols = len(entries), len(entries[0])

    def extend(row, used):
        for col in range(ncols):
            if entries[row][col] is None or col in used:
                continue
            used.add(col)
            if col not in matching or extend(matching[col], used):
                matching[col] = row
                return True
        return False

    matching = {}
    for row in range(nrows):
        extend(row, set())
    return len(matching), sorted((row, col) for col, row in matching.items())


def coupling_replay(fields):
    q = {name: quantum(f) for name, f in fields.items()}
    catalog = dressing_catalog(q, 6)

    def mass(rows, cols):
        entries = [[witness(total((q[a], q[b])), catalog) for b in cols] for a in rows]
        rank, match = formal_rank(entries)
        linear = [[w if w is not None and w["order"] <= 1 else None for w in row] for row in entries]
        return {"rows": rows, "columns": cols, "entries": entries, "formal_rank": rank,
                "minor_matching_zero_based": match, "linear_formal_rank": formal_rank(linear)[0]}

    higgs = mass([f"hb{i}" for i in range(1, 7)], [f"h{i}" for i in range(1, 7)])
    triplets = mass([f"deltab{i}" for i in range(1, 4)], [f"delta{i}" for i in range(1, 4)])
    hidden = mass(["z1", "z2"], ["z3", "z4", "z5", "z6"])
    up_support = (1, 3, 4)
    down_support = (1, 3, 5, 6)
    textures = {}
    for label, left, right, prefix, support in (
        ("up", "q", "ub", "hb", up_support),
        ("down", "q", "db", "h", down_support),
        ("lepton", "l", "eb", "h", down_support),
    ):
        out = []
        texture = []
        dressed = []
        for i in range(1, 4):
            row = []
            dressed_row = []
            for j in range(1, 4):
                hits = []
                dressed_hits = {}
                for k in support:
                    names = (f"{left}{i}", f"{right}{j}", f"{prefix}{k}")
                    value = total(q[name] for name in names)
                    w = witness(value, catalog)
                    if w is not None:
                        dressed_hits[names[-1]] = w
                    if permits(value):
                        out.append(names)
                        hits.append(names[-1])
                row.append(hits or None)
                dressed_row.append(dressed_hits)
            texture.append(row)
            dressed.append(dressed_row)
        rank, match = formal_rank(texture)
        witness_matrix = sy.Matrix([
            [sum(sy.Symbol(f"{label}_{h}_{'12' if i==j and i<2 else f'{i}{j}'}") for h in hit)
             if hit else 0 for j, hit in enumerate(row)] for i, row in enumerate(texture)
        ])
        textures[label] = {
            "trilinears": out, "entries": texture, "generic_structural_rank": rank,
            "minor_matching_zero_based": match, "determinant_in_generic_couplings": str(witness_matrix.det()),
            "dressed_entries_through_degree_six": dressed,
        }
    return {"Higgs": higgs, "triplets": triplets, "hidden_z_doublets": hidden, "leading_Yukawas": textures}
