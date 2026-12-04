"""Compact hidden gauge factors and symbolic fixed-space conjugacy strata."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, product
from model24 import dot, phase4


@cache
def factor_strata(size, labels):
    """Weyl-sorted required eigenvalues and partitions of unused eigenspaces.

    An unused eigenvalue has no fixed fields. With >=2 distinct free
    eigenvalues the determinant equation has a solution avoiding the
    finitely many collision hyperplanes. The one-free-value case is exact.
    """
    result = []
    for k in range(size + 1):
        for used in combinations_with_replacement(labels, k):
            remaining = size - k
            case = [((), ())] if remaining == 0 and sum(used) % 1 == 0 else []
            if remaining:
                for free in range(remaining):
                    phase = F(free - sum(used), remaining) % 1
                    if phase not in labels:
                        # Fixed components are ordered first. The unused
                        # eigenvalues in the continuous case remain symbolic.
                        case.append(((remaining,), (phase,)))
                for sizes in ((1, 1), (1, 2), (1, 1, 1)):
                    if sum(sizes) == remaining:
                        case.append((sizes, None))
            for partitions, phases in case:
                result.append((used, partitions, phases))
    return result


def profile(model, e, u):
    return tuple((dot(model.q[n], u) + F(phase4(e, model.geo[n]), 4)) % 1
                 for n in model.candidates)


def hidden_options(model, weights):
    weights = dict(zip(model.candidates, weights))
    singles = {n: (0,) for n in weights if n not in model.block and weights[n] == 0}
    distributions = []
    for prefix, size in model.blocks:
        needed = {n: -sign * weights[n] % 1 for n, (p, sign) in model.block.items() if p == prefix}
        options = []
        for used, partitions, phases in factor_strata(size, tuple(sorted(set(needed.values())))):
            comp = {n: tuple(i for i, v in enumerate(used) if v == w) for n, w in needed.items()}
            multiplicities = tuple(used.count(v) for v in sorted(set(used))) + partitions
            options.append(({n: v for n, v in comp.items() if v},
                            {"used": [str(x) for x in used],
                             "unused_multiplicities": partitions,
                             "unused_eigenphases": [str(x) for x in phases] if phases is not None else None,
                             "centralizer_unitary_blocks": multiplicities}))
        distributions.append(options)
    for bundle in product(*distributions):
        yield singles | bundle[0][0] | bundle[1][0] | bundle[2][0], tuple(b[1] for b in bundle)


def restricted(model, support, neutral_indices):
    """A contraction restricts nontrivially iff at least one slot permutation survives."""
    def nonzero(inv):
        return any(all(j in support.get(n, ()) for n, j in zip(inv.names, slots))
                   for slots in inv.slots)
    return tuple(i for i in neutral_indices if nonzero(model.invariants[i]))


def moment(model, vectors, fi=1, norms_squared=None):
    """Hermitian moment map, exact for scalar types with exact conjugation."""
    ab = [fi * t for t in model.trace]
    hidden = {name: [[0] * size for _ in range(size)] for name, size in model.blocks}
    for n, v in vectors.items():
        scale = norms_squared[n] if norms_squared is not None else 1
        norm = scale * sum(x * x.conjugate() for x in v)
        ab = [x + norm * q for x, q in zip(ab, model.q[n])]
        if n in model.block:
            prefix, sign = model.block[n]
            for j, a in enumerate(v):
                for k, b in enumerate(v):
                    term = scale * a * b.conjugate()
                    hidden[prefix][j][k] += term if sign > 0 else -term.conjugate()
    for matrix in hidden.values():
        dimension = len(matrix)
        trace = sum(matrix[i][i] for i in range(dimension))
        for j in range(dimension):
            for k in range(dimension):
                matrix[j][k] = dimension * matrix[j][k] - (trace if j == k else 0)
    return ab, hidden
