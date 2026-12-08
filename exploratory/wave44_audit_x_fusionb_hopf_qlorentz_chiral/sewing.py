"""Link-state sewing, block reversals and SU(2) fusion-path entropy."""
from functools import cache
from itertools import permutations, product
from math import isqrt
import mpmath as mp
import numpy as np
from scipy.linalg import expm

from hopf import bracket


@cache
def links(n, through=None):
    through = n % 2 if through is None else through
    def walk(i, stack, pair):
        if len(stack) > n - i + through:
            return
        if i == n:
            if len(stack) == through:
                yield pair
            return
        yield from walk(i + 1, stack + (i,), pair)
        if stack:
            mate = stack[-1]
            changed = list(pair)
            changed[mate], changed[i] = i, mate
            yield from walk(i + 1, stack[:-1], tuple(changed))

    return tuple(walk(0, (), (-1,) * n))


@cache
def loops(n, through=None):
    states = links(n, through)

    def count(a, b):
        unseen = set(range(n))
        cycles = 0
        while unseen:
            pending = [unseen.pop()]
            ends_a, ends_b = 0, 0
            while pending:
                i = pending.pop()
                ends_a += a[i] == -1
                ends_b += b[i] == -1
                for k in (a[i], b[i]):
                    if k in unseen:
                        unseen.remove(k)
                        pending.append(k)
            if ends_a != ends_b:
                return -1  # A same-side pair of through-lines is zero in this standard module.
            cycles += ends_a == ends_b == 0
        return cycles

    result = np.zeros((len(states), len(states)), dtype=int)
    for i, a in enumerate(states):
        for j in range(i + 1):
            result[i, j] = result[j, i] = count(a, states[j])
    return result


def loop_gram(n, delta, through=None):
    counts = loops(n, through)
    return np.where(counts >= 0, delta ** counts, 0)


@cache
def reconnect(n, at, through):
    states = links(n, through)
    lookup = {state: i for i, state in enumerate(states)}
    move, fixed = np.zeros((len(states), len(states))), np.zeros(len(states))
    for col, state in enumerate(states):
        a, b = state[at:at+2]
        if a == at + 1:
            fixed[col] = 1
            continue
        if a == b == -1:
            continue
        new = list(state)
        new[at], new[at + 1] = at + 1, at
        if a != -1:
            new[a] = b
        if b != -1:
            new[b] = a
        move[lookup[tuple(new)], col] = 1
    return move, np.diag(fixed)


def cap(n, at, delta, through=None):
    move, fixed = reconnect(n, at, through)
    return move + delta * fixed


def projector(n, at, delta, through):
    operator = np.eye(len(links(n, through)))
    q_prev, q_current = 1, delta
    for i in range(3):
        operator -= q_prev / q_current * (operator @ cap(n, at + i, delta, through) @ operator)
        q_prev, q_current = q_current, delta * q_current - q_prev
    return operator


def compressed(gram, word, delta, through=None):
    n = 4 * word.count("g") + word.count("f")
    at = 0
    proj = np.eye(len(gram))
    for c in word:
        if c == "g":
            proj = projector(n, at, delta, through) @ proj
        at += 4 if c == "g" else 1
    u, s, _ = np.linalg.svd(proj)
    q = u[:, s > 1e-9]
    return q.T @ gram @ q


def inertia(gram):
    values = np.linalg.eigvalsh((gram + gram.T) / 2)
    scaled = values / max(np.max(np.abs(values), initial=0), 1e-200)
    return int(np.sum(scaled < -1e-12)), float(np.min(scaled, initial=1))


def reversal(count):
    return (-1) ** (count * (count - 1) // 2)


def block_reversals(word):
    """All binary parenthesizations, with the crossing sign when reversing adjacent blocks."""
    if len(word) == 1:
        return [1]
    out = []
    for cut in range(1, len(word)):
        a, b = word[:cut], word[cut:]
        out.extend(x * y * (-1) ** (a.count("f") * b.count("f"))
                   for x, y in product(block_reversals(a), block_reversals(b)))
    return out


def permutation_sign(word, order):
    return (-1) ** sum(word[a] == word[b] == "f" and a > b
                       for i, a in enumerate(order) for b in order[i+1:])


def permutation_consistent(word):
    n = len(word)
    for order in permutations(range(n)):
        current = list(range(n))
        sign = 1
        for at, item in enumerate(order):
            pos = current.index(item)
            while pos > at:
                sign *= (-1) ** (word[current[pos - 1]] == word[current[pos]] == "f")
                current[pos - 1], current[pos] = current[pos], current[pos - 1]
                pos -= 1
        if sign != permutation_sign(word, order):
            return False
    return True


def diagonal_signs(n):
    return np.array([(-1) ** (sum((j - i - 1) // 2 for i, j in enumerate(a) if i < j)
                             + (a.index(-1) // 2 if -1 in a else 0)) for a in links(n)])


def charged_symbolic():
    """Exact standard-module rank and norm for the outgoing spin-one channel."""
    import sympy as sy

    d = sy.Symbol("d", real=True)
    moves = [tuple(sy.Matrix(a.astype(int)) for a in reconnect(6, i, 2)) for i in range(3)]
    proj = sy.eye(len(links(6, 2)))
    for i, c in enumerate((1 / d, d / (d*d - 1), (d*d - 1) / (d**3 - 2*d))):
        shift, fixed = moves[i]
        proj = (proj - c * proj * (shift + d * fixed) * proj).applyfunc(sy.factor)
    gram = sy.Matrix([[d**int(x) if x >= 0 else 0 for x in row] for row in loops(6, 2)])
    v = proj[:, 0]
    norm = sy.cancel((v.T * gram * v)[0])
    expected = (d**4 - 3*d*d + 1) / (d*d - 1)
    assert sy.cancel(norm - expected) == sy.cancel(norm.subs(d, -d) - norm) == 0
    assert (proj**2 - proj).applyfunc(sy.cancel).is_zero_matrix and sy.trace(proj) == 1
    return {"rank": 1, "norm_positive_loop": "[5]_q/[3]_q",
            "norm_negative_loop": "[5]_q/[3]_q", "norm_inherited_reversal": "-[5]_q/[3]_q",
            "projected_basis_link": list(links(6, 2)[0])}


def sewn_grams(areas):
    rows = []
    for area in areas:
        p = area // 4 + 2
        d = float(bracket(2, p))
        naive, graded, mixed_naive, mixed_graded = 0, 0, 0, 0
        parity_error = 0.
        for n in range(2, 15):
            signs = diagonal_signs(n)
            pos, neg = d ** loops(n), (-d) ** loops(n)
            parity_error = max(parity_error, float(np.max(np.abs(reversal(n) * neg - signs[:, None] * pos * signs))))
            naive += inertia(neg)[0]
            graded += inertia(reversal(n) * neg)[0]
        for nf in range(11):
            g = compressed((-d) ** loops(nf + 4), "g" + "f" * nf, -d)
            mixed_naive += inertia(g)[0]
            mixed_graded += inertia(reversal(nf) * g)[0]
        g = reversal(10) * (-d) ** loops(10)
        terms = [np.eye(len(g)) + cap(10, i, -d) / d for i in range(9)]
        step = expm(-sum(terms))
        chain_min = min(inertia(g @ np.linalg.matrix_power(step, n))[1] for n in range(1, 9))
        rows.append({"area": area, "naive": naive, "graded": graded, "mixed_naive": mixed_naive,
                     "mixed_graded": mixed_graded, "parity_error": parity_error, "chain_min": chain_min})
    stress = []
    for word in ("ggg", "ggf", "gff", "fgfgf", "gfgfg", "gffff", "ffg", "fgf"):
        n = 4 * word.count("g") + word.count("f")
        count = word.count("f")
        signs = block_reversals(word)
        for p in (7, 8, 9, 34):
            d = float(bracket(2, p))
            g = compressed((-d) ** loops(n), word, -d)
            graded, minimum = inertia(reversal(count) * g)
            stress.append({"word": word, "p": p, "graded": graded, "minimum": minimum,
                           "rank": len(g), "naive": inertia(g)[0], "sign": reversal(count),
                           "parenthesizations": len(signs), "parenthesis_agree": set(signs) == {reversal(count)},
                           "permutation_agrees": permutation_consistent(word)})
    charged = []
    for p in (7, 8, 9, 34):
        d = float(bracket(2, p))
        g = compressed(loop_gram(6, -d, 2), "gff", -d, 2)
        ref = compressed(loop_gram(6, d, 2), "gff", d, 2)
        charged.append({"p": p, "word": "gff", "through": 2, "rank": len(g),
                        "inherited_ghosts": inertia(reversal(2) * g)[0],
                        "outgoing_sign_ghosts": inertia(-reversal(2) * g)[0],
                        "positive_loop_ghosts": inertia(ref)[0]})
    return {"rows": rows, "stress": stress, "charged_through_line_stress": charged,
            "charged_exact": charged_symbolic()}


def fusion_row(k, steps):
    """Exact endpoint counts using reflection at both walls of the A_(k+1) graph."""
    from math import comb

    def binomial(index):
        return comb(steps, index) if 0 <= index <= steps else 0

    width = k + 2
    values = []
    for j in range(steps % 2, min(steps, k) + 1, 2):
        mid = (steps + j) // 2
        count = sum(binomial(mid + l * width) - binomial(mid + 1 + l * width)
                    for l in range(-steps // width - 1, steps // width + 2))
        values.append(count)
    return values


@mp.workdps(55)
def area_audit(areas):
    rows = []
    for a in areas:
        k = a // 4
        p = k + 2
        n = 2 * ((isqrt(a) + 1) ** 2 // 2)
        # Diagonalize the finite path adjacency in its sine basis.
        th = mp.pi / p
        log_corner = mp.log(4 * sum(mp.sin(j * th)**2 * (2 * mp.cos(j * th))**n
                                    for j in range(1, (p + 1) // 2)) / p)
        dimension = sum(p + 1 - m for m in range(8, p, 2))
        entropy = log_corner + (48 * n - 1) * mp.log(2) + mp.log(dimension)
        glue = None
        if a <= 4096:
            whole = fusion_row(k, n)[0]
            splits = [(n // 2, n - n // 2), (n // 4, n - n // 4),
                      (2 * (n // 3), n - 2 * (n // 3)), (n // 2 + n // 4, n - n // 2 - n // 4)]
            glue = all(sum(a1 * a2 for a1, a2 in zip(fusion_row(k, left), fusion_row(k, right))) == whole
                       for left, right in splits)
            if not mp.almosteq(mp.log(whole), log_corner):
                raise AssertionError("integer reflection and sine spectral counts differ")
        rows.append({"area": a, "cells": n, "physical_gg_dimension": dimension, "entropy": float(entropy),
                     "exact_gluing": glue})
    last, previous = rows[-1], rows[-2]
    return {"rows": rows, "alpha": float(mp.log(last["entropy"] / previous["entropy"], 2))}
