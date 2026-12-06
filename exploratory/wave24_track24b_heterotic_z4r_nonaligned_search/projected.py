"""Search complete covers by congruence branching and certified cone pruning."""
from collections import Counter
from functools import cache
from fractions import Fraction as F
from math import lcm
from model24 import phase4, dot
from targets import normal
import exact as X


@cache
def append(h, q):
    hh, trans = normal(h + (q,))
    return hh, tuple(tuple(int(x) for x in row) for row in trans)


@cache
def kernels(h, rows):
    return tuple((i, *append(h, q)) for i, q in enumerate(rows) if len(append(h, q)[0]) == len(h))


def lifts(h, rhs):
    points = [()]
    for row, phase in reversed(list(zip(h, rhs))):
        j = next(i for i, x in enumerate(row) if x)
        points = [(x,) + tail for tail in points for k in range(row[j])
                  for x in [(F(phase, 4) - dot(row[j + 1:], tail) + k) / row[j] % 1]]
    return points


def split_indices(h, available, rows, rhs, force_fi, negative):
    """Choose a mandatory branch family; each child adds an independent character."""
    independent = [i for i in available if len(append(h, rows[i])[0]) > len(h)]
    options = [tuple(independent)]
    if force_fi:
        options.append(tuple(i for i in available if i in negative))
    for y in X.nullspace_q(h, len(rhs)):
        b = dot(y, rhs)
        if b >= 0:
            options.append(tuple(i for i in independent if dot(y, rows[i]) > 0))
        if b <= 0:
            options.append(tuple(i for i in independent if dot(y, rows[i]) < 0))
    return min(options, key=len)


def run_discrete(model, cone, e, roots, limit=100000):
    """A proof DAG. Each leaf is excluded, unresolved at the cap or full rank."""
    rows = cone.rows
    geo = tuple(-phase4(e, i.geo) % 4 for i in model.invariants)
    # Physical anomalous trace pairing uses the induced metric on the projected lattice.
    trace = model.data["T"]
    metric = tuple(dot(b, trace) for b in model.basis)
    negative = {i for i, q in enumerate(rows) if dot(q, metric) < 0}
    nodes = []
    memo = {}
    finite = set()
    counts = Counter()

    def visit(h, rhs):
        key = h, rhs
        if key in memo:
            return memo[key]
        if len(nodes) >= limit:
            raise RuntimeError("Projected proof DAG reached its per-part limit")
        idx = memo[key] = len(nodes)
        node = {"h": h, "b4": rhs}
        nodes.append(node)

        if len(h) == model.n:
            finite.update(lifts(h, rhs))
            node["grade"] = "FINITE"
        else:
            forbidden = set()
            for i, _, trans in kernels(h, rows):
                if dot(trans[-1], rhs + (geo[i],)) % 4:
                    forbidden.add(i)
            potential = tuple(i for i in range(len(rows)) if i not in forbidden)
            allowed, proofs = cone.prune(potential)
            if proofs:
                node["face"] = proofs
            if X.rank_q([rows[i] for i in allowed]) < 8:
                node["grade"] = "RANK"
            else:
                force_fi = not any(i in negative and append(h, rows[i])[0] == h and
                                   dot(append(h, rows[i])[1][-1], rhs + (geo[i],)) % 4 == 0
                                   for i in allowed)
                branch = split_indices(h, allowed, rows, cone.rhs, force_fi, negative)
                if not branch:
                    node["grade"] = "EMPTY_BRANCH"
                else:
                    node["grade"] = "SPLIT"
                    children = {}
                    for i in branch:
                        h2, trans = append(h, rows[i])
                        b2 = tuple(dot(t, rhs + (geo[i],)) % 4 for t in trans)
                        if any(b2[len(h2):]):
                            raise ValueError("Inconsistent child escaped the feasibility mask")
                        children[i] = visit(h2, b2[:len(h2)])
                    node["branches"] = children
        counts[node["grade"]] += 1
        return idx

    root_ids = [visit(h, rhs) for h, rhs in roots]
    return root_ids, nodes, finite, counts


def neutral(model, e, u, geo=None):
    scale = lcm(4, *(x.denominator for x in u))
    u_int = [int(x * scale) for x in u]
    return tuple(i for i, row in enumerate(model.invariants)
                 if (dot(row.q, u_int) + scale // 4 *
                     (phase4(e, row.geo) if geo is None else geo[i])) % scale == 0)
