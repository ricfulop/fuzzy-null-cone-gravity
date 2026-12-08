"""Literal squared-cutoff check using only the magnetic blocks reached by the test."""
from functools import cache
from math import pi

import numpy as np

from audit import AREAS, factored_norm
from principal import SPIN, adj, coefficient, q_number, regular_ratio


def restricted(m, rho, last, p, design):
    h = -pi/p if design == "A" else 0
    j_min, j_max = abs(m), abs(m)+last
    j_ir = j_min+1
    inputs = np.arange(-j_ir, j_ir+1)
    outputs = np.arange(-j_ir-1, j_ir+2)
    dimensions = [int(j_max-max(j_min, abs(w))+1) for w in outputs]
    offsets = dict(zip(outputs, np.cumsum([0, *dimensions[:-1]])))
    width = sum(int(j_ir-max(j_min, abs(w))+1) for w in inputs)

    @cache
    def spin_basis(w):
        return np.arange(max(abs(w), j_min), j_max+1)

    @cache
    def longitudinal(w):
        j = spin_basis(w)
        z = np.diag((m*rho*w/(j*(j+1))).astype(complex))
        x = 1j*np.sqrt((j[1:]**2-w*w)*np.array([coefficient(s, m, rho) for s in j[1:]]))
        z += np.diag(x, 1)+np.diag(x.conj(), -1)
        eig, u = np.linalg.eigh(z)
        return z, eig, u

    @cache
    def cartan(w, sign, key):
        kz, energy, u = longitudinal(w)
        v = (w+sign*1j*energy)/2
        spin = (m+sign*1j*rho-1)/2
        functions = {
            "phi": lambda: np.sqrt(regular_ratio(spin-v, h)*regular_ratio(spin+v+1, h)),
            "plus": lambda: np.exp(h*v), "minus": lambda: np.exp(-h*v),
            "cas": lambda: q_number(v, h)*q_number(v+1, h),
        }
        if key == "Z":
            return (w*np.eye(len(v))+sign*1j*kz)/2
        if h == 0 and key != "cas":
            return np.eye(len(v))
        return (u*functions[key]()) @ adj(u)

    @cache
    def ladder(w, sign, gen):
        if gen == "F":
            l, k = bare_ladders(w-1)
            return cartan(w-1, sign, "phi") @ (l.T+sign*1j*adj(k))/2
        l, k = bare_ladders(w)
        return (l+sign*1j*k) @ cartan(w, sign, "phi")/2

    @cache
    def bare_ladders(w):
        below, above = spin_basis(w), spin_basis(w+1)
        l = (above[:, None] == below)*np.sqrt(np.maximum(0, (below-w)*(below+w+1)))
        k = longitudinal(w+1)[0] @ l - l @ longitudinal(w)[0]
        return l, k

    @cache
    def casimir(w):
        a, b = (ladder(w+1, sign, "F") @ ladder(w, sign, "E")+cartan(w, sign, "cas")
                for sign in (1, -1))
        return (a-b)/1j

    def factor(sign, key, commutator=False):
        shift = {"E": 1, "F": -1}.get(key, 0)
        matrix = np.zeros((sum(dimensions), width), complex)
        start = 0
        for w in inputs:
            length = int(j_ir-max(j_min, abs(w))+1)
            output = w+shift
            value = (ladder(w, sign, key) if shift else np.eye(len(spin_basis(w))) if key == "I" else
                     cartan(w, sign, key))
            if commutator:
                value = casimir(output) @ value[:, :length] - value @ casimir(w)[:, :length]
            at = offsets[output]
            matrix[at:at+len(value), start:start+length] = value[:, :length]
            start += length
        return matrix

    values = {sign: {key: factor(sign, key) for key in ("Z","E","F","plus","minus","I")} for sign in (1,-1)}
    comms = {sign: {key: factor(sign, key, True) for key in ("Z","E","F","plus","minus")} for sign in (1,-1)}
    return values, comms


def centrality(p, rho, last, design):
    parts = {name: restricted(SPIN[name], rho, last, p, design) for name in "gf"}
    output = {}
    for word in ("ff", "gf"):
        (a, ca), (b, cb) = (parts[n] for n in word)
        scores = []
        for s in (1, -1):
            for gen in ("E", "F", "Z"):
                right, left = ("I", "I") if gen == "Z" else ("plus", "minus")
                lhs = [(ca[s][gen], b[s][right])]
                rhs = [(a[s][left], cb[s][gen])]
                if gen != "Z":
                    lhs.append((ca[s][left], b[s][gen]))
                    rhs.append((a[s][gen], cb[s][right]))
                scores.extend((factored_norm(lhs), factored_norm(rhs)))
        output[word] = max(scores)
    return output


def execute():
    rows = {}
    for a in AREAS:
        n, p = a.bit_length()-3, a//4+2
        rows[str(a)] = {d: centrality(p, 1, n*n, d) for d in ("A", "B")}
    return rows


if __name__ == "__main__":
    import argparse
    import json
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    target = Path(__file__).resolve().parent/"results/squared.json"
    result = json.dumps(execute(), indent=2, sort_keys=True, allow_nan=False)+"\n"
    if args.check:
        if target.read_text() != result:
            raise SystemExit("Squared-cutoff reproduction mismatch.")
        print("CHECK PASSED: squared cutoff matches byte for byte.")
    else:
        target.write_text(result)
