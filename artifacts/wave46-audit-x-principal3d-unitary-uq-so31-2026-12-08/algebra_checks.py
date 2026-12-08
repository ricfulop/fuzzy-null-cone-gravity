"""Direct Hopf relation tests using full output columns for fixed IR inputs."""
import numpy as np

from principal import (adj, bracket, chiral_relations, coproduct_terms, index_ir, norm, particle,
                       q_number, sum_tensor, tensor, terms_columns)


def multiply_columns(left, right, ii, sign):
    for a in left:
        for b in right:
            first, *rest = [x @ y[:, k] for x, y, k in zip(a, b, ii)]
            yield (sign*first, *rest)


def product_q_number(parts, chiral, ii):
    """Apply the spectral function of the *total* Cartan to the IR columns."""
    carts = [p["factors"][chiral]["a"] for p in parts]
    z = carts[0]
    for a in carts[1:]:
        z = np.add.outer(z, a)
    vecs = [p["u"] for p in parts]
    tensor_coordinates = tensor([adj(u)[:, k] for u, k in zip(vecs, ii)])
    dim, ncols = tensor_coordinates.shape
    data = (q_number(2*z, parts[0]["h"]).ravel()[:, None]*tensor_coordinates).reshape(*z.shape, ncols)
    for axis, u in enumerate(vecs):
        moved = np.moveaxis(data, axis, 0)
        data = np.moveaxis((u @ moved.reshape(len(u), -1)).reshape(moved.shape), 0, axis)
    return data.reshape(dim, ncols)


def product_relations(parts):
    chiral = coproduct_terms(parts)
    ii = [index_ir(p, 1) for p in parts]
    norms = {}
    for s, gen in enumerate(chiral):
        for x, y in (("Z", "E"), ("Z", "F"), ("E", "F")):
            comm = sum_tensor([*multiply_columns(gen[x], gen[y], ii, 1),
                               *multiply_columns(gen[y], gen[x], ii, -1)])
            target = product_q_number(parts, s, ii) if x == "E" else terms_columns(gen[y], ii)
            norms["AB"[s]+x+y] = norm(comm + target if y == "F" and x == "Z" else comm-target)
    for x in ("E", "F", "Z"):
        for y in ("E", "F", "Z"):
            norms["A"+x+"B"+y] = norm(sum_tensor([
                *multiply_columns(chiral[0][x], chiral[1][y], ii, 1),
                *multiply_columns(chiral[1][y], chiral[0][x], ii, -1)]))
    return norms


def exact_obstruction(p, design):
    part = particle("g", 1, 5, p, design)
    a, b = part["factors"]
    top = np.argmax(part["basis"][:, 1])
    return {"magnetic_weight": float(part["basis"][top, 1]),
            "E_annihilates": float(np.linalg.norm(a["E"][:, top])),
            "cross_own_adjoint": norm(b["F"]-adj(a["E"])),
            "cross_diagonal": float(bracket(a["E"], b["F"])[top, top].real),
            "E_adjoint_norm_squared": float(np.sum(np.abs(adj(a["E"])[:, top])**2))}


def execute():
    data = {}
    for p in (34, 16386):
        data[str(p)] = {}
        for design in ("A", "B"):
            source = particle("g", 1, 16, p, design)
            ir = index_ir(source, 3)
            data[str(p)][design] = {
                "highest_weight": exact_obstruction(p, design),
                "16_shell_graviton": {k: norm(v[:, ir]) for k, v in chiral_relations(*source["factors"]).items()},
                "products": {word: product_relations([particle(n, 1, 2, p, design) for n in word])
                             for word in ("gf", "ggg", "ggf", "gff")},
            }
    return data
