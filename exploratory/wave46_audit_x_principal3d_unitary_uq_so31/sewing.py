"""Independent link pairings, Jones–Wenzl projection, and charged inner products."""
from functools import cache
from itertools import combinations
from math import comb

import numpy as np
import sympy as sy


@cache
def paths(n, t):
    states = []
    for close in combinations(range(n), (n-t)//2):
        stack, state = [], [-1]*n
        for v in range(n):
            if v in close:
                if not stack:
                    break
                u = stack.pop()
                state[u], state[v] = v, u
            else:
                stack.append(v)
        else:
            states.append(tuple(state))
    return states


def connect(a, b):
    n = len(a)
    parent = list(range(n))

    def root(v):
        while parent[v] != v:
            v = parent[v]
        return v

    for state in (a, b):
        for u, v in enumerate(state):
            if v != -1:
                parent[root(u)] = root(v)
    components = set(map(root, range(n)))
    left = [root(v) for v in range(n) if a[v] == -1]
    right = [root(v) for v in range(n) if b[v] == -1]
    return len(components)-len(left) if set(left) == set(right) and len(left) == len(set(left)) else -1


@cache
def glued_counts(n, t):
    states = paths(n, t)
    return np.array([[connect(a, b) for b in states] for a in states])


def gram(n, t, loop):
    counts = glued_counts(n, t)
    return np.where(counts < 0, 0., loop**np.maximum(counts, 0))


@cache
def moves(n, t, i):
    states = paths(n, t)
    index = {state: k for k, state in enumerate(states)}
    fixed, change = [], []
    for col, state in enumerate(states):
        x, y = state[i:i+2]
        if x == i+1:
            fixed.append(col)
        elif (x, y) != (-1, -1):
            result = list(state)
            result[i], result[i+1] = i+1, i
            if x >= 0:
                result[x] = y
            if y >= 0:
                result[y] = x
            change.append((index[tuple(result)], col))
    return fixed, change


def project(word, t, loop, symbolic=False):
    n = sum(4 if c == "g" else 1 for c in word)
    d = len(paths(n, t))
    identity = sy.eye(d) if symbolic else np.eye(d)
    proj = identity
    start = 0
    for letter in word:
        if letter == "g":
            p = identity
            q0, q1 = 1, loop
            for i in range(start, start+3):
                e = sy.zeros(d) if symbolic else np.zeros((d, d))
                fixed, change = moves(n, t, i)
                for j in fixed:
                    e[j, j] = loop
                for row, col in change:
                    e[row, col] = 1
                p = p-q0/q1*(p @ e @ p)
                if symbolic:
                    p = p.applyfunc(sy.cancel)
                q0, q1 = q1, loop*q1-q0
            proj = proj @ p
            start += 4
        else:
            start += 1
    return proj


def reversal(n):
    return (-1)**(n*(n-1)//2)


def parity_gauge(n, t):
    """Left endpoint parity of the cup pattern."""
    return np.array([(-1)**sum(i for i, j in enumerate(state) if i < j)
                     for state in paths(n, t)])


def measure(word, t, delta):
    n, nf = 4*word.count("g")+word.count("f"), word.count("f")
    positive, negative = gram(n, t, delta), gram(n, t, -delta)
    out_sign = reversal(nf)*reversal(t)
    gauge = parity_gauge(n, t)
    p, p_positive = (project(word, t, d) for d in (-delta, delta))
    u, s, _ = np.linalg.svd(p)
    basis = u[:, s > 1e-9]
    corrected = basis.T @ (out_sign*negative) @ basis
    eig = np.linalg.eigvalsh((corrected+corrected.T)/2)
    inherited = eig*reversal(t)
    rank = len(eig)
    # Include null directions of the full projected form separately.
    vector = p[:, -1]
    return dict(
        dimension=len(p), rank=rank, radical=len(p)-rank,
        outgoing_ghosts=int(np.count_nonzero(eig < -1e-10)),
        inherited_ghosts=int(np.count_nonzero(inherited < -1e-10)),
        corrected_min=float(eig[0]), corrected_max=float(eig[-1]),
        diagram_norm=float(vector @ (out_sign*negative) @ vector),
        gram_congruence=float(np.max(np.abs(out_sign*negative-gauge[:, None]*positive*gauge[None, :]))),
        projector_conjugacy=float(np.max(np.abs(p-gauge[:, None]*p_positive*gauge[None, :]))),
        projector_idempotence=float(np.max(np.abs(p @ p-p))),
    )


def charged_identity():
    d = sy.Symbol("d")
    p = project("gff", 2, -d, symbolic=True)
    counts = glued_counts(6, 2)
    g = sy.Matrix([[(d*-1)**int(k) if k >= 0 else 0 for k in row] for row in counts])
    vector = p[:, -1]
    return str(sy.factor((vector.T @ g @ vector)[0]))


def ballot(n, height):
    k = (n-height)//2
    return comb(n, k)-(comb(n, k-1) if k else 0)
