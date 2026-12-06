"""Connected planar Wick expansion for the Euclidean 10D adjoint action.

The Gaussian parameters here are covariances. This enumerates labelled Wick
pairings of the ordinary free energy, including two-particle-reducible graphs.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import factorial


def pairs(items):
    if not items:
        yield ()
        return
    for i in range(1, len(items)):
        for remainder in pairs(items[1:i] + items[i+1:]):
            yield ((items[0], items[i]),) + remainder


def pair_map(pairing, length):
    partners = list(range(length))
    for a, b in pairing:
        partners[a], partners[b] = b, a
    return partners


def cycles(permutation):
    remaining = set(range(len(permutation)))
    while remaining:
        i = min(remaining)
        orbit = []
        while i in remaining:
            remaining.remove(i)
            orbit.append(i)
            i = permutation[i]
        yield orbit


def connected(graph):
    reached, pending = set(), [0]
    while pending:
        vertex = pending.pop()
        if vertex not in reached:
            reached.add(vertex)
            pending.extend(graph[vertex] - reached)
    return len(reached) == len(graph)


def fermion_loops(fermion_pairing, cubic, partners):
    # Wick permutation sign for ascending slot indices.
    crossings = sum(i < k < j < l for i, j in fermion_pairing for k, l in fermion_pairing)
    sign = (-1)**crossings
    pending = set(cubic)
    loops = []
    while pending:
        first = min(pending)
        slot = first + 1
        loop = []
        while (slot - 1 if (slot-1) in pending else slot - 2) in pending:
            vertex = slot - 1 if (slot-1) in pending else slot - 2
            pending.remove(vertex)
            loop.append(vertex)
            out = vertex + (2 if slot == vertex+1 else 1)
            dest = partners[out]
            if dest < out:
                sign *= -1
            slot = dest
        loops.append(tuple(loop))
    return tuple(loops), sign


def flavor_classes(quartic, words, cubic, bosons):
    edges = dict()
    for i, edge in enumerate(bosons):
        edges.update(dict.fromkeys(edge, i))
    parent = list(range(len(bosons)))

    def root(key):
        while parent[key] != key:
            key = parent[key]
        return key

    for start, alternating in zip(quartic, words):
        for i, j in ((0, 2), (1, 3)) if alternating else ((0, 3), (1, 2)):
            parent[root(edges[start+i])] = root(edges[start+j])
    classes = [root(i) for i in range(len(parent))]
    return {v: classes[e] for v, e in edges.items()}, Counter(classes)


@lru_cache(maxsize=None)
def diagrams(order, imaginary_vertex=True):
    terms = Counter()
    pcount = Counter()
    for nq in range(order+1):
        nf = 2*(order-nq)
        quartic = tuple(range(0, 4*nq, 4))
        cubic = tuple(range(4*nq, 4*nq+3*nf, 3))
        rings = [tuple(range(a, a+4)) for a in quartic] + [tuple(range(a, a+3)) for a in cubic]
        size = 4*nq + 3*nf
        ring, successor = [0]*size, [0]*size
        for i, word in enumerate(rings):
            for prev, nxt in zip(word, word[1:]+word[:1]):
                successor[prev] = nxt
                ring[prev] = i
        boson_legs = tuple(range(4*nq)) + cubic
        fermion_legs = tuple(a+i for a in cubic for i in (1, 2))
        boson_pairs = tuple(pairs(boson_legs))
        fermion_pairs = tuple(pairs(fermion_legs))
        for bp, fp in product(boson_pairs, fermion_pairs):
            pairing = bp + fp
            graph = [set() for _ in rings]
            for i, j in pairing:
                graph[ring[i]].add(ring[j])
                graph[ring[j]].add(ring[i])
            if not connected(graph):
                continue
            mate = pair_map(pairing, size)
            faces = sum(1 for _ in cycles([successor[x] for x in mate]))
            if len(rings) - len(pairing) + faces != 2:
                continue
            pcount[(nq, nf)] += 1
            loops, fsign = fermion_loops(fp, cubic, mate)
            for words in product((False, True), repeat=nq):
                flavors, powers = flavor_classes(quartic, words, cubic, bp)
                ids = list(dict.fromkeys(flavors[a] for loop in loops for a in loop))
                encoded = tuple(tuple(ids.index(flavors[a]) for a in loop) for loop in loops)
                bound = tuple(powers.pop(key) for key in ids)
                free = tuple(sorted(powers.values()))
                # i at each fermion vertex; -log connected vacuum graphs.
                sign = -fsign * (-1)**(words.count(False) + (nf//2 if imaginary_vertex else 0))
                coefficient = Fraction(sign, 2**nq * factorial(nq) * factorial(nf))
                terms[nf, bound, free, encoded] += coefficient
    return {k: v for k, v in terms.items() if v}, dict(pcount)


@lru_cache(maxsize=None)
def multiply(a, b):
    inversions = 0
    while b:
        low = b & -b
        inversions += (a // low // 2).bit_count()
        b ^= low
    return (-1)**inversions


def mask(*indices):
    return sum(1 << i for i in indices)


@lru_cache(maxsize=None)
def spin_trace(indices, form, dimension, spin, full_spin, amplitudes):
    # In the complex-Weyl determinant controls the conjugate Grassmann
    # block cancels odd loops for a real, single-axis vector covariance.
    if full_spin and len(indices) % 2:
        return ()
    origin = (0,) * amplitudes
    partial = {(0, origin): 1}
    for index in indices:
        updated = Counter()
        vector = 1 << index
        for (a, power), val in partial.items():
            interm = a ^ vector
            val *= multiply(a, vector)
            for three, component, coefficient in form:
                exponents = tuple(e + (j == component) for j, e in enumerate(power))
                updated[interm ^ three, exponents] += val * coefficient * multiply(interm, three)
        partial = {k: v for k, v in updated.items() if v}
    terms = Counter()
    for (index, exponents), value in partial.items():
        if index == 0:
            terms[exponents] += spin * value
        elif not full_spin and dimension == 10 and index == (1 << dimension)-1:
            terms[exponents] += spin * value * 1j
    return tuple((k, v) for k, v in terms.items() if v)


def expand(left, right):
    result = Counter()
    for a, c in left:
        for b, d in right:
            result[tuple(x+y for x, y in zip(a, b))] += c*d
    return tuple((k, v) for k, v in result.items() if v)


def polynomial(order, axes, form, spin=16, full_spin=False):
    """Return {(boson exponents..., fermion exponents...): exact coefficient}."""
    dimension, groups = len(axes), max(axes)+1
    amplitudes = 1 + max((row[1] for row in form), default=-1)
    terms, counts = diagrams(order, imaginary_vertex=not full_spin)
    result = Counter()
    for (nf, bound, free, loops), coeff in terms.items():
        flavors = Counter()
        if not spin and nf:
            continue
        for assignment in product(range(dimension), repeat=len(bound)):
            weights = (((0,)*amplitudes, 1),)
            for loop in loops:
                loop_spin = spin_trace(tuple(assignment[j] for j in loop), form, dimension, spin,
                                       full_spin, amplitudes)
                weights = expand(weights, loop_spin)
                if not weights:
                    break
            if weights:
                powers = [0] * groups
                for direction, power in zip(assignment, bound):
                    powers[axes[direction]] += power
                for exp, factor in weights:
                    flavors[tuple(powers) + exp] += factor
        for powers, factor in flavors.items():
            for assignment in product(range(dimension), repeat=len(free)):
                exponents = list(powers)
                for direction, power in zip(assignment, free):
                    exponents[axes[direction]] += power
                # Keep real and imaginary contributions exact through cancellation.
                f = complex(factor)
                assert int(f.real) == f.real and int(f.imag) == f.imag
                p = tuple(exponents)
                result[p, 0] += coeff * int(f.real)
                result[p, 1] += coeff * int(f.imag)
    assert not any(v for (k, imag), v in result.items() if imag)
    return {k: v for (k, imag), v in sorted(result.items()) if not imag and v}, counts
