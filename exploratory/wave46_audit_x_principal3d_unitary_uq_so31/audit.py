"""Compute the independent finite audit and the three extension probes."""
import json
from itertools import permutations
from math import comb, isqrt, log, pi
from pathlib import Path

import mpmath as mp
import numpy as np

from braid import pair_diagnostics, triple_braid
from principal import (adj, bracket, cartesian_errors, chiral_relations, coefficient,
                       combine_terms, coproduct_terms, dense_cart, hermiticity, index_ir,
                       norm, particle, q_number, tensor, terms_columns)
from sewing import ballot, charged_identity, measure

HERE = Path(__file__).resolve().parent
PLAN = json.loads((HERE/"design_gate.json").read_text())
AREAS = PLAN["areas"]
DESIGNS = ("A", "B")


def comm_metrics(parts, ir):
    chiral = coproduct_terms(parts)
    generators = combine_terms(chiral)
    indices = [index_ir(x, ir) for x in parts]
    return {"boost_star": hermiticity(generators, indices),
            "comm15": cartesian_errors(generators, indices)}


def single_metrics(part):
    ops = dense_cart(part["factors"])
    indices = index_ir(part, 3)
    defects = chiral_relations(*part["factors"])
    return {
        "boost_star": max(norm((k-adj(k))[:, indices]) for k in ops[3:]),
        "comm15": cartesian_errors([[(x,)] for x in ops], [indices]),
        "factor_and_cross_ir": {key: norm(value[:, indices]) for key, value in defects.items()},
        "factor_and_cross_full": {key: norm(value) for key, value in defects.items()},
    }


def edge(part):
    ops = dense_cart(part["factors"])
    j = part["basis"][:, 0]
    top = np.diag(j == max(j))
    j = float(max(j))
    m, rho = 2, 1
    raw = bracket(ops[3], ops[4])+1j*ops[2]
    expected = 1j*(2*j+3)*coefficient(j+1, m, rho)*(ops[2] @ top)
    return {"J": j, "norm": norm(raw), "relative_residual": norm(raw-expected)/norm(expected)}


def nested_residual(parts, ir):
    """Build each grouped exponential from sums of the joint eigenvalues."""
    ii = [index_ir(part, ir) for part in parts]
    h = parts[0]["h"]
    dims = [len(part["basis"]) for part in parts]
    worst = 0.0
    for s in range(2):
        a, b, c = [part["factors"][s] for part in parts]

        def group(i, j, sign):
            eigenvalues = np.add.outer(parts[i]["factors"][s]["a"], parts[j]["factors"][s]["a"]).ravel()
            u = tensor([parts[i]["u"], parts[j]["u"]])
            restricted = (ii[i][:, None]*dims[j]+ii[j][None, :]).ravel()
            return u @ (np.exp(sign*h*eigenvalues)[:, None]*adj(u)[:, restricted])

        left_plus, left_minus = group(0, 1, 1), group(0, 1, -1)
        right_plus, right_minus = group(1, 2, 1), group(1, 2, -1)
        for gen in ("E", "F", "Z"):
            lhs = terms_columns(coproduct_terms(parts[:2])[s][gen], ii[:2])
            rhs = terms_columns(coproduct_terms(parts[1:])[s][gen], ii[1:])
            if gen == "Z":
                eye = [np.eye(n)[:, idx] for n, idx in zip(dims, ii)]
                left = tensor([lhs, eye[2]])+tensor([eye[0], eye[1], c[gen][:, ii[2]]])
                right = tensor([a[gen][:, ii[0]], eye[1], eye[2]])+tensor([eye[0], rhs])
            else:
                left = tensor([lhs, c["plus"][:, ii[2]]])+tensor([left_minus, c[gen][:, ii[2]]])
                right = tensor([a[gen][:, ii[0]], right_plus])+tensor([a["minus"][:, ii[0]], rhs])
                worst = max(worst, norm(left_plus-tensor([a["plus"][:, ii[0]], b["plus"][:, ii[1]]])),
                            norm(right_minus-tensor([b["minus"][:, ii[1]], c["minus"][:, ii[2]]])))
            worst = max(worst, norm(left-right))
    return worst


def local_casimir(part):
    a, b = part["factors"]
    return (a["cas"]-b["cas"])/1j


def casimir_value(m, rho, p, design):
    if design == "B":
        return m*rho
    with mp.workdps(35):
        t = mp.pi/p
        return float(mp.sinh(m*t)*mp.sin(rho*t)/mp.sinh(t)**2)


def intertwiner(f, b):
    aops, bops = (dense_cart(x["factors"]) for x in (f, b))
    n = len(aops[0])
    e = np.eye(n)
    singular = np.linalg.svd(np.vstack([np.kron(a.T, e)-np.kron(e, b)
                                        for a, b in zip(aops, bops)]), compute_uv=False)
    return {"nullity": int(np.sum(singular <= singular[0]*1e-9)),
            "smallest": float(singular[-1]), "largest": float(singular[0])}


def factored_norm(terms):
    gram = sum(tensor([adj(x) @ y for x, y in zip(a, b)]) for a in terms for b in terms)
    return float(np.sqrt(max(0, np.linalg.eigvalsh((gram+adj(gram))/2)[-1])))


def centrality(p, rho, last, design):
    maxima = {}
    for word in ("ff", "gf"):
        parts = tuple(particle(n, rho, last, p, design) for n in word)
        cops = [local_casimir(x) for x in parts]
        ids = [index_ir(x, 2) for x in parts]
        residuals = []
        for chiral in coproduct_terms(parts):
            for terms in chiral.values():
                for slot, cas in enumerate(cops):
                    summands = []
                    for term in terms:
                        factors = list(term)
                        factors[slot] = bracket(cas, factors[slot])
                        summands.append([x[:, k] for x, k in zip(factors, ids)])
                    residuals.append(factored_norm(summands))
        maxima[word] = max(residuals)
    return maxima


def theorem_a(operators, state):
    statistics = []
    eigen = {}
    for a, b in permutations(range(3), 2):
        x, l = operators[3+a], operators[b]
        y = -1j*bracket(l, x)
        d = bracket(x, y)+1j*l
        if state == "BW":
            if a not in eigen:
                eigen[a] = np.linalg.eigh((x+adj(x))/2)
            values, u = eigen[a]
            w = np.exp(-2*pi*(values-values[0]))
            w /= np.sum(w)
            l, d, y = (m @ u for m in (l, d, y))
        else:
            w = np.ones(len(x))/len(x)
        ld, dd, ll, yy = [np.sum(w*np.sum(m.conj()*n, axis=0))
                          for m, n in ((l,d), (d,d), (l,l), (y,y))]
        statistics.append({"direction": "xyz"[a]+"xyz"[b],
                           "residual": float(abs(ld-1j*(yy+ll))/abs(yy+ll)),
                           "ratio": float(np.sqrt((dd/ll).real))})
    return statistics


def area_ladder():
    rows = []
    with mp.workdps(45):
        for area in AREAS:
            last = area.bit_length()-3
            cells = (isqrt(area)+1)**2//2*2
            d = (last+3)**2-4
            cats = mp.loggamma(cells+1)-2*mp.loggamma(cells//2+1)-mp.log(cells//2+1)
            rows.append(dict(area=area, cells=cells, entropy=float(2*cats+(48*cells-1)*mp.log(2)+2*mp.log(d))))
    # Exact gluing controls at the first rung for each split convention.
    n = rows[0]["cells"]
    total = comb(n, n//2)//(n//2+1)
    splits = (n//2, n//4, n//3, 2*(n//3), 3*(n//4))
    errors = [sum(ballot(k, j)*ballot(n-k, j) for j in range(k % 2, min(k, n-k)+1, 2))-total
              for k in splits]
    return {"rows": rows, "first_rung_gluing_exact": all(x == 0 for x in errors),
            "top_exponent": log(rows[-1]["entropy"]/rows[-2]["entropy"])/log(2)}


def execute(progress=False):
    ladder, theorem, triples, rho_ladder = {}, {d: [] for d in DESIGNS}, {}, {}
    for area in AREAS:
        p, last = area//4+2, area.bit_length()-3
        row = {}
        for design in DESIGNS:
            full = {n: particle(n, 1, last, p, design) for n in "gf"}
            row[design] = {n: single_metrics(x) for n, x in full.items()}
            if design == "B":
                row[design]["edge"] = edge(full["g"])
            cpart = {n: particle(n, 1, min(10,last), p, design) for n in "gf"}
            row[design]["pairs"] = {word: comm_metrics([cpart[n] for n in word], 2)
                                    for word in ("gg", "gf")}
            for name, part in full.items():
                for state in ("BW", "trace"):
                    theorem[design] += [dict(area=area, word=name, state=state, **r)
                                        for r in theorem_a(dense_cart(part["factors"]), state)]
            small = {n: particle(n, 1, 3, p, design) for n in "gf"}
            for word in ("gg", "gf"):
                ops = [sum(tensor(t) for t in terms)
                       for terms in combine_terms(coproduct_terms([small[n] for n in word]))]
                theorem[design] += [dict(area=area, word=word, state="BW", **r)
                                    for r in theorem_a(ops, "BW")]
            row[design]["weyl"] = intertwiner(particle("f", 1, 2, p, design), particle("b", 1, 2, p, design))
            row[design]["gap"] = 2*casimir_value(.5, 1, p, design)
            row[design]["centrality"] = {str(cap): centrality(p, 1, cap, design) for cap in (min(last,10), 16)}
        circle = particle("g", 1, last, p, "circle")
        row["circle"] = single_metrics(circle)
        row["circle"]["gf"] = comm_metrics([particle(n, 1, 3, p, "circle") for n in "gf"], 2)
        ladder[str(area)] = row
        triples[str(area)] = {}
        for design in DESIGNS:
            triples[str(area)][design] = {}
            for word in ("ggg", "ggf", "gff"):
                parts = [particle(n, 1, 2, p, design) for n in word]
                triples[str(area)][design][word] = dict(comm_metrics(parts, 1), nesting=nested_residual(parts, 1))
        if progress:
            print(f"Area {area} complete", flush=True)
        particle.cache_clear()
    for p in (34, 16386):
        rho_ladder[str(p)] = {}
        for rho in PLAN["rho"]:
            record = {}
            for design in DESIGNS:
                f = particle("f", rho, 2, p, design)
                b = particle("b", rho, 2, p, design)
                f16 = particle("f", rho, 16, p, design)
                ir = index_ir(f16, 2)
                scalar = casimir_value(.5, rho, p, design)
                record[design] = dict(gap=2*scalar, weyl=intertwiner(f, b),
                    scalar_residual=norm((local_casimir(f16)-scalar*np.eye(len(f16["basis"])))[:, ir]),
                    centrality={str(cap): centrality(p, rho, cap, design)
                                for cap in (5 if p == 34 else 10, 16)})
            rho_ladder[str(p)][str(rho)] = record
        particle.cache_clear()

    braid_ps = (34, 1026, 16386)
    pairing = {str(p): pair_diagnostics(p) for p in braid_ps}
    triple_braids = {str(p): {word: triple_braid(word, p) for word in ("ggg", "ggf", "gff")} for p in braid_ps}
    sew = {str(p): {word: measure(word, t, float(q_number(2, -pi/p)))
                    for word, t in (("gff", 2), ("gfff", 3), ("ggf", 3), ("fff", 3))}
           for p in braid_ps}
    sew["q1"] = {word: measure(word, t, 2.) for word, t in (("gff", 2), ("gfff", 3), ("ggf", 3), ("fff", 3))}
    sew["exact_gff"] = charged_identity()
    return {"ladder": ladder, "theorem_a": theorem, "triples": triples, "rho": rho_ladder,
            "pairing": pairing, "triple_braids": triple_braids, "sewing": sew, "area": area_ladder(),
            "squared_cutoff_first_rung": centrality(34, 1, 25, "A"),
            "finite_weight_floors": {word: 2*sum({"g":2,"f":.5}[c] for c in word)
                                     for word in ("f", "g", "gf", "gg")}}
