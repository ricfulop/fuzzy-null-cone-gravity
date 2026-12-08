"""Finite exchange operators and norm tests with explicit ordered tensor spaces."""
from functools import cache

import numpy as np
from scipy.linalg import solve

from principal import adj, norm, particle, product_columns, q_number


def factor(first, second, sector):
    x, y = first["factors"][sector], second["factors"][sector]
    h = first["h"]
    na, nb = len(x["a"]), len(y["a"])
    unitary = np.kron(first["u"], second["u"])
    phase = np.exp(2*h*np.multiply.outer(x["a"], y["a"])).ravel()
    series = np.eye(na*nb, dtype=complex)
    up, down = np.eye(na), np.eye(nb)
    left, right = np.eye(na), np.eye(nb)
    weight = 1
    # Each E raises and each F lowers the compact magnetic weight.
    for n in range(1, int(min(np.ptp(first["basis"][:, 1]), np.ptp(second["basis"][:, 1])))+1):
        up, down = up @ x["E"], down @ y["F"]
        left, right = left @ x["plus"], y["minus"] @ right
        weight *= np.exp(h*(n-1))*2*np.sinh(h)/q_number(n, h)
        series += weight*np.kron(left @ up, down @ right)
    return unitary @ (phase[:, None]*(adj(unitary) @ series))


def permutation(na, nb):
    return np.arange(na*nb).reshape(na, nb).T.ravel()


@cache
def exchange(a, b, p, last):
    pa, pb = (particle(name, 1, last, p, "A") for name in (a, b))
    na, nb = (len(part["basis"]) for part in (pa, pb))
    flip, unflip = permutation(na, nb), permutation(nb, na)
    rb = factor(pb, pa, 1)[np.ix_(unflip, unflip)]
    ra = factor(pa, pb, 0)
    return solve(rb.T, ra.T).T[flip]


def spectrum(matrix):
    eig = np.linalg.eigvals(matrix)
    return {
        "modulus_min": float(np.min(np.abs(eig))),
        "modulus_max": float(np.max(np.abs(eig))),
        "off_circle_at_1e-8": int(np.count_nonzero(np.abs(np.abs(eig)-1) > 1e-8)),
        "max_imag": float(np.max(np.abs(eig.imag))),
        "real_min": float(np.min(eig.real)),
        "real_max": float(np.max(eig.real)),
    }


def pair_diagnostics(p):
    parts = tuple(particle(name, 1, 4, p, "A") for name in "gf")
    braid = exchange("g", "f", p, 4)
    gram = adj(braid) @ braid
    delta = gram-np.eye(len(gram))
    ir = product_columns(parts, 2)
    compressed = gram[np.ix_(ir, ir)]
    # The gf flip has distinct domain and codomain, so its invariant spectrum
    # is that of the two exchanges returning to gf.
    mono = exchange("f", "g", p, 4) @ braid
    return dict(full_defect=norm(delta), ir_columns_defect=norm(delta[:, ir]),
                full_squared_norm_range=np.linalg.eigvalsh(gram)[[0, -1]].tolist(),
                ir_squared_norm_range=np.linalg.eigvalsh(compressed)[[0, -1]].tolist(),
                monodromy=spectrum(mono),
                monodromy_hermitian_defect=norm(mono-adj(mono)),
                identical_exchange={n: spectrum(exchange(n, n, p, 2)) for n in "gf"})


def braid_word(word, p, last, path, ir, full=False):
    parts = [particle(n, 1, last, p, "A") for n in word]
    dims = [len(part["basis"]) for part in parts]
    dim = int(np.prod(dims))
    indices = np.arange(dim) if full else product_columns(parts, ir)
    initial = np.zeros((dim, len(indices)), complex)
    initial[indices, np.arange(len(indices))] = 1
    block = initial.reshape(*dims, len(indices))
    names = list(word)
    for j in path:
        a, b = names[j:j+2]
        da, db = dims[j:j+2]
        moved = np.moveaxis(block, (j, j+1), (0, 1))
        transformed = exchange(a, b, p, last) @ moved.reshape(da*db, -1)
        block = np.moveaxis(transformed.reshape(db, da, *moved.shape[2:]), (0, 1), (j, j+1))
        names[j:j+2], dims[j:j+2] = [b, a], [db, da]
    return block.reshape(dim, -1), "".join(names)


def triple_braid(word, p):
    braids = {}
    for last, full in ((1, True), (3, False)):
        left, order = braid_word(word, p, last, (0, 1, 0), 1, full)
        right, _ = braid_word(word, p, last, (1, 0, 1), 1, full)
        gram = adj(left) @ left
        eig = np.linalg.eigvalsh(gram)
        data = dict(
            squared_norm_range=eig[[0, -1]].tolist(),
            norm_defect=float(np.max(np.abs(eig-1))),
            braid_word_relative_defect=norm(left-right)/norm(left),
            dimensions=list(left.shape),
        )
        if full:
            if order == word:
                endomorphism = left
            else:
                returning, _ = braid_word(order, p, last, (0, 1, 0), 1, True)
                endomorphism = returning @ left
            data["spectrum_kind"] = "longest_exchange" if order == word else "return_monodromy"
            data["spectrum"] = spectrum(endomorphism)
        braids["small_full" if full else "large_lowest_input"] = data
    return braids
