"""Finite helicity modules and independent ordered tensor actions."""
from itertools import product
from math import pi, sin, sqrt

import mpmath as mp
import numpy as np
from scipy import sparse as sp

LABEL = {"g": 4, "f": 1}


def bracket(x, p):
    return np.sin(np.pi * np.asarray(x) / p) / sin(pi / p)


def series(two_k, p, helicity=1, length=None):
    d = p + 1 - two_k if length is None else length
    weights = helicity * (two_k / 2 + np.arange(d))
    levels = np.arange(1, d)
    amp = np.sqrt(bracket(levels, p) * bracket(two_k + levels - 1, p))
    up = sp.diags(amp, -1, shape=(d, d), dtype=complex, format="csr")
    return weights, up if helicity == 1 else up.T, up.T if helicity == 1 else up


def multiply(a, b, p, twist=1):
    aw, ap, am = a
    bw, bp, bm = b
    phase = 1j * pi * twist / p
    left = sp.diags(np.exp(-phase * aw))
    right = sp.diags(np.exp(phase * bw))
    w = (aw[:, None] + bw).ravel()
    return w, *(sp.kron(x, right, format="csr") + sp.kron(left, y, format="csr")
                for x, y in ((ap, bp), (am, bm)))


def maximum(matrix):
    if sp.issparse(matrix):
        matrix = matrix.data
    return float(np.max(np.abs(matrix), initial=0))


def closure(module, p):
    w, up, down = module
    return maximum(up @ down - down @ up + sp.diags(bracket(2 * w, p)))


def r_tensor(a, b, p):
    """Evaluate the ordered q-exponential, accumulating ratios of adjacent coefficients."""
    aw, ap, _ = a
    bw, _, bm = b
    q = np.exp(1j * pi / p)
    e = sp.diags(q ** aw) @ ap
    f = -bm @ sp.diags(q ** (-bw))
    ep, fp = sp.eye(len(aw), format="csr"), sp.eye(len(bw), format="csr")
    series_sum = sp.eye(len(aw) * len(bw), dtype=complex, format="csr")
    coefficient = 1
    # (q^H J+)^n and (-J- q^-H)^n carry cancelling commutation phases.
    for n in range(1, min(len(aw), len(bw))):
        ep, fp = ep @ e, fp @ f
        coefficient *= q ** (n - 1) * (q - q.conjugate()) / bracket(n, p)
        series_sum += coefficient * sp.kron(ep, fp, format="csr")
    return sp.diags(q ** (2 * np.outer(aw, bw).ravel())) @ series_sum


def tensor_stress(word, p):
    factors = [series(LABEL[c], p) for c in word]
    left = factors[0]
    for factor in factors[1:]:
        left = multiply(left, factor, p)
    right = factors[-1]
    for factor in reversed(factors[:-1]):
        right = multiply(factor, right, p)
    result = {"word": word, "p": p, "dim": len(left[0]), "closure": closure(left, p),
              "associator": max(maximum(x - y) for x, y in zip(left, right))}
    if len(word) == 3:
        a, b, c = factors
        da, db, dc = map(lambda m: len(m[0]), factors)
        r12 = sp.kron(r_tensor(a, b, p), sp.eye(dc), format="csr")
        r23 = sp.kron(sp.eye(da), r_tensor(b, c, p), format="csr")
        perm = np.arange(da * db * dc).reshape(da, db, dc).transpose(0, 2, 1).ravel()
        inv = np.argsort(perm)
        rotated = sp.kron(r_tensor(a, c, p), sp.eye(db), format="csr")
        r13 = rotated[inv, :][:, inv]
        result["yang_baxter"] = maximum(r12 @ r13 @ r23 - r23 @ r13 @ r12)
    return result


@mp.workdps(50)
def local_action(word, p, initial, *, twist=1):
    """Compute [J+, J-] on a single state by two short exact-support paths."""
    sizes = [LABEL[c.lower()] for c in word]
    signs = [-1 if c.isupper() else 1 for c in word]
    theta = mp.pi / p

    def qn(x):
        return mp.sin(theta * x) / mp.sin(theta)

    def act(vector, direction):
        out = {}
        for state, value in vector.items():
            weights = [sgn * (mp.mpf(size) / 2 + n) for sgn, size, n in zip(signs, sizes, state)]
            for pos, (n, size, sgn) in enumerate(zip(state, sizes, signs)):
                target = n + direction * sgn
                if not 0 <= target <= p - size:
                    continue
                bond = min(n, target)
                amplitude = mp.sqrt(qn(bond + 1) * qn(size + bond))
                phase = mp.exp(1j * theta * twist * (sum(weights[pos+1:]) - sum(weights[:pos])))
                key = state[:pos] + (target,) + state[pos+1:]
                out[key] = out.get(key, 0) + value * amplitude * phase
        return out

    v = {initial: 1}
    plus_minus, minus_plus = act(act(v, -1), 1), act(act(v, 1), -1)
    total = sum(s * (mp.mpf(k) / 2 + n) for s, k, n in zip(signs, sizes, initial))
    keys = plus_minus.keys() | minus_plus.keys() | {initial}
    delta = {k: plus_minus.get(k, 0) - minus_plus.get(k, 0) for k in keys}
    delta[initial] += 2 * total
    norm = mp.sqrt(sum(abs(x / 2) ** 2 for x in delta.values()))
    target = abs(total - qn(2 * total) / 2)
    return float(norm), float(target)


def qgn(two_k, two_jmax, p):
    """Classical rotation ladder plus the shell-changing boost from the 2B structure function."""
    basis = [(j, m) for j in range(two_k, two_jmax + 1, 2) for m in range(-j, j + 1, 2)]
    index = {label: i for i, label in enumerate(basis)}
    d = len(index)
    lp, kz = np.zeros((d, d)), np.zeros((d, d), dtype=complex)
    for (j2, m2), column in index.items():
        j, m = j2 / 2, m2 / 2
        if (j2, m2 + 2) in index:
            lp[index[j2, m2 + 2], column] = sqrt((j - m) * (j + m + 1))
        if (j2 + 2, m2) in index:
            top = j + 1
            coefficient = sqrt(bracket(top - two_k / 2, p) * bracket(top + two_k / 2, p)
                               * (top**2 - m**2) / (4 * top**2 - 1))
            row = index[j2 + 2, m2]
            kz[row, column], kz[column, row] = -1j * coefficient, 1j * coefficient
    ly = (lp - lp.T) / (2j)
    x = 1j * (ly @ kz - kz @ ly)
    return index, x, np.diag([m / 2 for _, m in basis])


def boost(module):
    w, up, down = module
    return ((up + down) / 2).toarray(), np.diag(w)


def defect(x, l):
    y = -1j * (l @ x - x @ l)
    return x @ y - y @ x + 1j * l


def qgn_pairs(p):
    gi, gx, gl = qgn(4, 8, p)
    fi, fx, fl = qgn(1, 3, p)
    gd, fd = defect(gx, gl), defect(fx, fl)
    cases = {}
    for name, ((i, j), (u, v)), right, ri in [
        ("gg_probe", ((4, 4), (6, 6)), gd, gi),
        ("gg_ir", ((4, 4), (4, 4)), gd, gi),
        ("gf_ir", ((4, 4), (1, 1)), fd, fi),
    ]:
        a, b = gi[i, j], ri[u, v]
        cases[name] = float(np.linalg.norm(np.kron(gd[:, a], np.eye(len(ri))[:, b])
                                         + np.kron(np.eye(len(gi))[:, a], right[:, b])))
    return cases


def hopf_audit(areas):
    pairs = {"gg_probe": ("gg", (0, 1)), "gg_ir": ("gg", (0, 0)), "gf_ir": ("gf", (0, 0)),
             "negative_gg_probe": ("GG", (0, 1)), "opposite_gf_ir": ("Gf", (0, 0))}
    words = ["ggg", "ggf", "gff", "fgfgf", "gfgfg"]
    scales = []
    obstruction = []
    for area in areas:
        p = area // 4 + 2
        hp, pr, exact = {}, {}, {}
        for name, (word, state) in (pairs | {w: (w, (0,) * len(w)) for w in words}).items():
            hp[name], exact[name] = local_action(word, p, state)
            pr[name], _ = local_action(word, p, state, twist=0)
        near_edge, _ = local_action("ggg", p, (p // 2 - 6, 0, 0))
        scales.append({"area": area, "p": p, "hopf": hp, "primitive": pr, "qgn": qgn_pairs(p),
                       "weight_tracking_defect": near_edge,
                       "sparse_formula_error": max(abs(hp[n] - exact[n]) for n in hp)})
        weight = p // 2 + 1
        occupations = range(p - 3)
        count = lambda m: sum(0 <= m - 4 - n < len(occupations) for n in occupations)
        obstruction.append({"area": area, "weight": weight, "q_2m": float(bracket(2 * weight, p)),
                            "dim": count(weight), "lower_dim": count(weight - 1)})
    r_checks = []
    controls = []
    for p, word in product((7, 8, 9, 10, 12, 16), ("gg", "gf", "ff")):
        a, b = [series(LABEL[c], p) for c in word]
        h, op = multiply(a, b, p), multiply(a, b, p, -1)
        r = r_tensor(a, b, p)
        r_checks.append({"p": p, "word": word, "closure": closure(h, p),
                         "intertwining": max(maximum(r @ x - y @ r) for x, y in zip(h[1:], op[1:]))})
        controls.append({"p": p, "word": word, "primitive_nonclosure": closure(multiply(a, b, p, 0), p)})
    gn_controls = []
    for p in (7, 8, 9):
        _, x, l = qgn(4, 2 * p - 6, p)
        dd = defect(x, l)
        dd = np.kron(dd, np.eye(len(l))) + np.kron(np.eye(len(l)), dd)
        weights = (np.diag(l)[:, None] + np.diag(l)).ravel()
        gn_controls.append(maximum(dd + 1j * np.diag(bracket(2 * weights, p) / 2 - weights)))
    top = scales[-4:]
    slopes = {name: float(np.polyfit(np.log([r["area"] for r in top]),
                                    np.log([r["hopf"][name] for r in top]), 1)[0])
              for name in top[0]["hopf"]}
    braiding = []
    for p in (8, 16, 32, 64):
        f = series(1, p)
        ff = r_tensor(f, f, p)[0, 0]  # Flip fixes the lowest product state.
        braiding.append({"p": p, "real": float(ff.real), "imag": float(ff.imag),
                         "distance_to_fermi_sign": float(abs(ff + 1))})
    return {"scales": scales, "slopes": slopes, "r_checks": r_checks, "primitive_controls": controls,
            "qgn_control_nonclosure": gn_controls, "obstruction": obstruction, "braiding": braiding,
            "tensor_stress": [tensor_stress(word, p) for p, word in product((7, 8, 9), words)],
            "compressed_interior_closure": closure(series(4, 34, length=3), 34),
            "genuine_endpoint_closure": closure(series(4, 34), 34)}
