"""Explicit sections: certified lower bounds for h^0 on the genus-10 matter curves (Task 3).

For a genus-10 curve C = V(f1, f2) (f_i in |Kbar|) the divisors D_i, i in MISS =
{2,4,5,7,8,9,10}, do not meet C, so x_i is a nowhere-vanishing section of O(D_i)|_C.  A Cox
monomial x^b (b_i >= 0 for i outside MISS; any sign on MISS) is therefore a section of the
line bundle O_C(sum_{i not in MISS} b_i D_i).  Two monomials whose exponents agree on MISS-
free classes on C differ by a character: x^b / x^{b'} = t^m with <m, v_i> = b_i - b'_i for
i in {1, 3, 6, 11} (solved exactly; the remaining components are absorbed by the MISS units).
Sections of one bundle are thus the functions t^{m_b} on C cap T, and their linear rank is the
rank of their normal forms modulo the ideal (f1, f2, w a b c - 1).

Lower-bound certificate: a primitive integer relation among the t^{m_b} over QQ would reduce
to a nontrivial relation over GF(p), because C is flat over Z_(p) (complete intersection
with smooth special fibre); hence rank over GF(p) <= rank over QQ and rank_p = n proves
h^0 >= n over QQ.  Combined with the mod-p upper bounds of curve_cohomology.py this makes the
genus-10 values two-sided.

Run: uv run --isolated --no-project --with passagemath-singular python curve_sections.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True

import smoothness_check as S  # noqa: E402
from sage.all__sagemath_singular import GF, matrix  # noqa: E402

PRIMES = [32003, 1000003]
CURVES = {"(3,2)_1/6": ("s3", "s9"), "(3b,1)_-2/3": ("s5", "s9"), "(1,1)_1": ("s1", "s5")}
REL = (1, 3, 6, 11)


def mono(**kw):
    b = [0] * 11
    for k, v in kw.items():
        b[int(k[1:]) - 1] += v
    return b


def char_of(b, bref):
    """m with <m, v_i> = b_i - bref_i on rays 1, 3, 6, 11 (v1=(1,0,0), v3=(-1,2,0), v6=(0,-2,3), v11=(0,1,-3))."""
    d = {i: b[i - 1] - bref[i - 1] for i in REL}
    m0 = d[1]
    assert (d[3] + m0) % 2 == 0
    m1 = (d[3] + m0) // 2
    assert (d[6] + 2 * m1) % 3 == 0
    m2 = (d[6] + 2 * m1) // 3
    assert m1 - 3 * m2 == d[11], "classes differ on C"
    return (m0, m1, m2)


def pullbacks(k, extra):
    """x1^i x3^(k-i) times the monomial `extra` (pullbacks of O_P1(k) twisted by extra)."""
    out = []
    for i in range(k + 1):
        b = list(extra)
        b[0] += i
        b[2] += k - i
        out.append((f"x1^{i} x3^{k - i}" + (" * " + fmt(extra) if any(extra) else ""), b))
    return out


def fmt(b):
    return " ".join(f"x{i + 1}^{e}" if e != 1 else f"x{i + 1}" for i, e in enumerate(b) if e)


def section_sets():
    """Each entry: bundle on C -> list of (label, Cox exponent vector)."""
    return {
        "2D6 (~4f+2t)": pullbacks(2, mono(D11=1)) + [("x6^2", mono(D6=2))],
        "2D11 (~4f+t)": pullbacks(2, mono(D6=1)) + [("x11^2", mono(D11=2))],
        "D6+D11 (~4f)": pullbacks(4, [0] * 11) + [("x6 x11", mono(D6=1, D11=1))],
        "3D1 (~3f, theta char.)": pullbacks(3, [0] * 11),
        "D6 (~2f+t)": [("x6", mono(D6=1))],
    }


def rank_mod_curve(curve, fns, p):
    R = S.torus_ring(GF(p))
    a, b, c, w = R.gens()
    f1, f2 = (S.laurent_to_poly(S.sec_terms(n), R, shift=1) for n in CURVES[curve])
    I = R.ideal([f1, f2, w * a * b * c - 1])
    gb = I.groebner_basis()
    nfs = []
    for m in fns:
        s = max(0, -min(m))
        nfs.append((a ** (m[0] + s) * b ** (m[1] + s) * c ** (m[2] + s) * w ** s).reduce(gb))
    monos = sorted({mm for f in nfs for mm in f.monomials()})
    idx = {mm: i for i, mm in enumerate(monos)}
    M = matrix(GF(p), len(nfs), len(monos))
    for r, f in enumerate(nfs):
        for coef, mm in zip(f.coefficients(), f.monomials()):
            M[r, idx[mm]] = coef
    return int(M.rank())


def main():
    t0 = time.time()
    out = {"method": __doc__.strip().splitlines()[0], "results": []}
    for curve in CURVES:
        for bundle, secs in section_sets().items():
            bref = secs[0][1]
            fns = [char_of(b, bref) for _, b in secs]
            row = {"curve": curve, "bundle": bundle, "sections": [lab for lab, _ in secs],
                   "characters_relative_to_first": [list(m) for m in fns]}
            for p in PRIMES:
                row[f"rank_GF{p}"] = rank_mod_curve(curve, fns, p)
            row["certified_lower_bound_h0_QQ"] = max(row[f"rank_GF{p}"] for p in PRIMES)
            out["results"].append(row)
            print(curve, bundle, [row[f"rank_GF{p}"] for p in PRIMES], "of", len(secs), flush=True)
    out["seconds"] = round(time.time() - t0, 1)
    (HERE / "data" / "curve_sections_genus10.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
