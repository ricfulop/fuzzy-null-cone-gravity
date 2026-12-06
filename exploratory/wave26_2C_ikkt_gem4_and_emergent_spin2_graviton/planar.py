"""Connected planar Wick expansion for the Euclidean 10D adjoint action.

The Gaussian parameters here are covariances. This enumerates labelled Wick
pairings of the ordinary free energy, including two-particle-reducible graphs.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product

import numpy as np
from math import factorial, lcm, prod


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


def face_count(successor, mates):
    seen = [False]*len(mates)
    count = 0
    for start in range(len(mates)):
        if not seen[start]:
            count += 1
            i = start
            while not seen[i]:
                seen[i] = True
                i = successor[mates[i]]
    return count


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


def cycle_partitions(n, minimum=1):
    if n == 0:
        yield ()
    for first in range(minimum, n+1):
        for rest in cycle_partitions(n-first, first):
            yield (first,) + rest


def fermion_configurations(cubic):
    """Fermion pairings modulo permutations of labelled cubic vertices.

    Each fixed set of cycle lengths is represented by consecutive oriented
    vertex cycles. Choose the outgoing stub at every vertex. Division by
    cyclic rotations, reversal and equal-length loop swaps gives the Wick
    multiplicity. Length-one and length-two cycles obey the same count,
    since reversed stub orientations are also enumerated for those loops.
    """
    for lengths in cycle_partitions(len(cubic)):
        rotations = prod(2*length for length in lengths)
        exchanges = prod(factorial(count) for count in Counter(lengths).values())
        weight = Fraction(factorial(len(cubic)), rotations * exchanges)
        successors = []
        offset = 0
        for length in lengths:
            successors.extend(range(offset+1, offset+length))
            successors.append(offset)
            offset += length
        for orientation in product((0, 1), repeat=len(cubic)):
            pairing = tuple(sorted(
                tuple(sorted((cubic[i]+1+orientation[i], cubic[j]+2-orientation[j])))
                for i, j in enumerate(successors)
            ))
            yield pairing, weight


@lru_cache(maxsize=None)
def diagrams(order, imaginary_vertex=True, *, labelled=False):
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
        boson_pairs = tuple(pairs(boson_legs)) if nf else None
        fermion_pairs = (
            ((pairing, 1) for pairing in pairs(fermion_legs))
            if labelled else fermion_configurations(cubic)
        )
        symmetry_factor = 2**nq * factorial(nq) * factorial(nf)
        configurations = (
            (fp, multiplicity, bp)
            for fp, multiplicity in fermion_pairs
            for bp in (boson_pairs if boson_pairs is not None else pairs(boson_legs))
        )
        for fp, multiplicity, bp in configurations:
            pairing = bp + fp
            mate = pair_map(pairing, size)
            faces = face_count(successor, mate)
            if len(rings) - len(pairing) + faces != 2:
                continue
            graph = [set() for _ in rings]
            for i, j in pairing:
                graph[ring[i]].add(ring[j])
                graph[ring[j]].add(ring[i])
            if not connected(graph):
                continue
            pcount[(nq, nf)] += multiplicity
            loops, fsign = fermion_loops(fp, cubic, mate)
            for words in product((False, True), repeat=nq):
                flavors, powers = flavor_classes(quartic, words, cubic, bp)
                ids = list(dict.fromkeys(flavors[a] for loop in loops for a in loop))
                encoded = tuple(tuple(ids.index(flavors[a]) for a in loop) for loop in loops)
                bound = tuple(powers.pop(key) for key in ids)
                free = tuple(sorted(powers.values()))
                # i at each fermion vertex; -log connected vacuum graphs.
                sign = -fsign * (-1)**(words.count(False) + (nf//2 if imaginary_vertex else 0))
                coefficient = Fraction(sign * multiplicity, symmetry_factor)
                terms[nf, bound, free, encoded] += coefficient
    assert all(Fraction(count).denominator == 1 for count in pcount.values())
    return {k: v for k, v in terms.items() if v}, {key: int(value) for key, value in pcount.items()}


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


@lru_cache(maxsize=64)
def assignments(dimension, n):
    return np.array(list(product(range(dimension), repeat=n)), dtype=np.intp)


@lru_cache(maxsize=1)
def clifford_sign_table():
    masks = np.arange(1024, dtype=np.intp)
    parity = np.array([(-1)**i.bit_count() for i in range(1024)], dtype=np.int8)
    sign = np.ones((1024, 1024), dtype=np.int8)
    for j in range(10):
        sign[:, (masks & (1 << j)) != 0] *= parity[masks >> (j+1), None]
    return sign


@lru_cache(maxsize=512)
def loop_tensor(dimension, form, spin, full_spin, loop):
    """Evaluate a chiral trace on every assignment of its distinct indices."""
    if len(loop) == 1 or (full_spin and len(loop) % 2):
        return {}
    signs = clifford_sign_table()
    directions = assignments(dimension, 1 + max(loop))
    vectors = 1 << directions[:, loop]
    vector_mask = np.zeros(len(directions), dtype=np.intp)
    vector_sign = np.ones(len(directions), dtype=np.int8)
    for direction in vectors.T:
        vector_sign *= signs[vector_mask, direction]
        vector_mask ^= direction
    suffix = np.bitwise_xor.accumulate(vectors[:, ::-1], axis=1)[:, -2::-1]
    blades = [mask for mask, _, _ in form]
    commute = np.stack([signs[mask, suffix]*signs[suffix, mask] for mask in blades])
    chirality = (1 << dimension)-1
    amplitudes = 1 + max(row[1] for row in form)
    result = {}
    valid = {int(m): np.flatnonzero(vector_mask == m) for m in np.unique(vector_mask)}
    for choice in product(range(len(form)), repeat=len(loop)):
        mask = 0
        factor = spin
        powers = [0]*amplitudes
        for index in choice:
            blade, amplitude, multiplicity = form[index]
            factor *= multiplicity * multiply(mask, blade)
            mask ^= blade
            powers[amplitude] += 1
        exp = tuple(powers)
        for target, phase in ((mask, 1), (mask ^ chirality, 1j)):
            if target not in valid or (phase == 1j and (full_spin or dimension != 10)):
                continue
            ix = valid[target]
            value = vector_sign[ix]*signs[target, mask]
            for i, index in enumerate(choice[:-1]):
                value *= commute[index, ix, i]
            if exp not in result:
                result[exp] = np.zeros(len(directions), dtype=np.complex128)
            result[exp][ix] += factor*phase*value
    return result


@lru_cache(maxsize=512)
def power_bins(axes, bound):
    directions = assignments(len(axes), len(bound))
    powers = np.asarray(axes)[directions]
    encoding = (9**powers) @ np.asarray(bound, dtype=np.intp)
    return np.unique(encoding, return_inverse=True)


def contractions(axes, form, spin, full_spin, bound, loops, amplitudes):
    directions = assignments(len(axes), len(bound))
    weights = {(0,)*amplitudes: np.ones(len(directions), dtype=np.complex128)}
    for loop in loops:
        slots = list(dict.fromkeys(loop))
        order = tuple(slots.index(slot) for slot in loop)
        indices = directions[:, slots] @ len(axes)**np.arange(len(slots)-1, -1, -1)
        factors = loop_tensor(len(axes), form, spin, full_spin, order)
        combined = {}
        for a, ra in weights.items():
            for b, rb in factors.items():
                exp = tuple(x+y for x, y in zip(a, b))
                value = ra*rb[indices]
                if exp in combined:
                    combined[exp] += value
                else:
                    combined[exp] = value
        weights = combined
    groups = max(axes)+1
    codes, bins = power_bins(axes, bound)
    output = Counter()
    for exp, values in weights.items():
        re = np.bincount(bins, weights=values.real, minlength=len(codes))
        im = np.bincount(bins, weights=values.imag, minlength=len(codes))
        for j in np.flatnonzero((re != 0) | (im != 0)):
            assert abs(re[j]) < 2**53 and abs(im[j]) < 2**53
            assert re[j] == int(re[j]) and im[j] == int(im[j])
            idx = int(codes[j])
            powers = tuple((idx//9**g)%9 for g in range(groups))
            output[powers + exp] += complex(re[j], im[j])
    return output


def polynomial(order, axes, form, spin=16, full_spin=False, *, labelled=False):
    """Return exact rational coefficients through order four."""
    if order not in (1, 2, 3, 4):
        raise ValueError("integer tensor contraction bound established through order 4")
    groups = max(axes)+1
    amplitudes = 1 + max((row[1] for row in form), default=-1)
    if (sum(abs(row[2]) for row in form) > 3 or spin > 16 or len(axes) > 10
            or any(row[0].bit_count() != 3 for row in form)):
        raise ValueError("spin trace integer bound exceeded")
    diagrams_by_type, counts = diagrams(order, imaginary_vertex=not full_spin, labelled=labelled)
    denominator = lcm(*(coeff.denominator for coeff in diagrams_by_type.values()))
    multiplicities = tuple(axes.count(i) for i in range(groups))
    result = Counter()
    for (nf, bound, free, loops), coeff in diagrams_by_type.items():
        if not spin and nf:
            continue
        if not loops:
            flavors = {((0,)*(groups+amplitudes)): 1}
        else:
            flavors = contractions(axes, form, spin, full_spin, bound, loops, amplitudes)
        for powers, factor in flavors.items():
            for assignment in product(range(groups), repeat=len(free)):
                exponents = list(powers)
                multiplier = int(coeff * denominator)
                for group, power in zip(assignment, free):
                    exponents[group] += power
                    multiplier *= multiplicities[group]
                p = tuple(exponents)
                result[p, 0] += multiplier * int(factor.real)
                result[p, 1] += multiplier * int(factor.imag)
    assert not any(v for (k, imag), v in result.items() if imag)
    return {k: Fraction(v, denominator) for (k, imag), v in sorted(result.items())
            if not imag and v}, counts
