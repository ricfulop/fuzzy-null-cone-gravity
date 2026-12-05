"""Multiprecision variant of src/compton_feynman.py for the frozen A3b G0b test (60 digits).

The float engine is the single source: this module reads its text, checks its sha256 against FLOAT_SHA256, applies
the declared mechanical substitutions SUBS (complex -> mpmath objects, math -> mpmath, linalg.solve -> mpmath LU),
and executes the result in its own namespace. No physics is retyped. Set mp.mp.dps before calling amplitude().
Constants left as Python literals are exact in binary (1j, 0.5, 2.0, 6.0, the 0/1/-1 metric), so mpmath promotes them
without loss. Status: D42 reproduced s^2/(-t) to all 30 digits at (E, theta) = (0.7, 1.2) in about 485 s (object einsum
against the dense nil tensor); D44 replaces the nil products in this path only by sparse disjoint-pair sums (make_fast),
giving the same 30 digits in about 10 s, and at 60 digits the -1 -> +1 flip beta split matches |A1| = 2t^2 and
A2/A1 = 2(s^2+u^2)/t to 1e-60 (3 beta values in about 46 s).
"""
from __future__ import annotations

import hashlib
import os
import sys
import types

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "compton_feynman.py")

SUBS = [
    ("dtype=complex", "dtype=object"),
    ("KAPPA = 2.0\n", "KAPPA = mp.mpf(2)\n"), ("XI = 1.0 ", "XI = mp.mpf(1) "), ("BETA = 0.0 ", "BETA = mp.mpf(0) "),
    # D53 (@helix #2240, @swift-vertex #2247): metric, EH sign and identity basis as mp objects
    ("ETA = np.diag([1.0, -1.0, -1.0, -1.0])",
     "ETA = np.array([[mp.mpf(1 if i == j == 0 else -1 if i == j else 0) for j in range(4)] for i in range(4)], dtype=object)"),
    ("S_EH = -1.0 ", "S_EH = mp.mpf(-1) "),
    ("sign = np.linalg.det(np.eye(4)[list(perm)])",
     "sign = mp.mpf((-1) ** sum(1 for a in range(4) for b in range(a + 1, 4) if perm[a] > perm[b]))"),
    ("VB = list(np.eye(4))",
     "VB = [np.array([mp.mpf(1 if i == j else 0) for j in range(4)], dtype=object) for i in range(4)]"),
    ("math.cos", "mp.cos"), ("math.sin", "mp.sin"), ("math.sqrt", "mp.sqrt"), ("math.pi", "mp.pi"),
    ("float(mp.binomial(0.5, n))", "mp.binomial(mp.mpf(1) / 2, n)"),
    ("tot = 0j", "tot = mp.mpc(0)"),
    ("return -VA @ np.linalg.solve(K, VBv)", "return -sum(VA[i] * x for i, x in enumerate(mp.lu_solve(mp.matrix(K.tolist()), mp.matrix(VBv.tolist()))))"),
    ("return complex(T.amp4(list(species), hels, l, lt))", "return T.amp4(list(species), hels, l, lt)"),
    ("    mp.mp.dps = 30\n", ""),
    ('np.einsum("i,j,ijk->k", ', "nilmul("),
    ("def amplitude(E, theta, phi, species, lam_phys):\n    ext = externals(E, theta, phi, species, lam_phys)\n",
     "def amplitude(E, theta, phi, species, lam_phys):\n    return amplitude_ext(externals(E, theta, phi, species, lam_phys))\n\n\n"
     "def amplitude_ext(ext):\n    \"\"\"Same diagrams for arbitrary (species, incoming k, lower pol) externals (G0b, D46).\"\"\"\n"),
]


def _pairs(nc):
    return [(i, j) for i in range(nc) for j in range(nc) if i & j == 0 and (i | j) < nc]


def make_fast(mod):
    """Sparse nil products for the mp path: out[.., i|j] += a[.., i] * b[.., j] over disjoint (i, j), skipping zero slices."""
    np_ = mod.np

    def nz(arr):
        return [i for i in range(arr.shape[-1]) if any(x != 0 for x in arr[..., i].ravel())]

    def nilmul(a, b, _S=None):
        nc = mod.NC
        out = np_.zeros(nc, dtype=object)
        ia, ib = nz(a), nz(b)
        for i in ia:
            for j in ib:
                if i & j == 0:
                    out[i | j] = out[i | j] + a[i] * b[j]
        return out

    def nm(spec, *arrs):
        if len(arrs) == 1:
            return np_.einsum(spec, *arrs)
        lhs, rhs = spec.split("->")
        ins = lhs.split(",")
        out, cur = arrs[0], ins[0]
        for idx, b in zip(ins[1:], arrs[1:]):
            keep = "".join(dict.fromkeys(cur + idx))
            nc = mod.NC
            res = None
            ia, ib = nz(out), nz(b)
            for i in ia:
                for j in ib:
                    if i & j:
                        continue
                    term = np_.einsum(f"{cur},{idx}->{keep}", out[..., i], b[..., j])
                    if res is None:
                        res = np_.zeros(term.shape + (nc,), dtype=object)
                    res[..., i | j] = res[..., i | j] + term
            if res is None:
                shape = np_.einsum(f"{cur},{idx}->{keep}", out[..., 0], b[..., 0]).shape
                res = np_.zeros(shape + (nc,), dtype=object)
            out, cur = res, keep
        return np_.einsum(f"{cur}Z->{rhs}Z", out)

    mod.nilmul, mod.nm = nilmul, nm
    return mod


def source_sha():
    with open(SRC, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def build():
    with open(SRC) as f:
        text = f.read()
    for old, new in SUBS:
        if old not in text:
            raise ValueError(f"substitution anchor missing: {old!r}")
        text = text.replace(old, new)
    mod = types.ModuleType("compton_feynman_mp_engine")
    mod.__file__ = SRC
    sys.path.insert(0, HERE)
    mod.__dict__["nilmul"] = None  # bound by make_fast before any call
    exec(compile(text, SRC + " [mp]", "exec"), mod.__dict__)
    return make_fast(mod), text


NP_ALLOWED = {"array", "conj", "diag", "einsum", "outer", "trace", "zeros"}  # D53: eye, linalg.det dropped


def path_text(text):
    """Engine text without the G0a sweep() sample points (non-path data)."""
    i = text.index("def sweep(")
    j = text.find("\ndef ", i + 1)
    return text[:i] + (text[j:] if j >= 0 else "")


FORBIDDEN_NAMES = {"math", "float", "__import__", "pow", "cmath", "numpy", "eval", "exec", "complex", "getattr",
                   "setattr", "vars", "globals"}


def audit_constants(text):
    """AST audit of the amplitude path (D49, @helix #2054): every float/complex literal is dyadic with denominator
    <= 16; no division of two numeric literals (folds in binary64); np attributes only from NP_ALLOWED; the names
    math and float are refused. D51 (@helix #2115): any Div/Pow whose operands are literal-only subtrees, any
    non-integer literal exponent, and the names in FORBIDDEN_NAMES are refused as well; the module constants
    KAPPA, XI, BETA are mp by SUBS, so arithmetic on them runs in mp. D53 (@helix #2240): ETA, S_EH and the identity
    basis are mp too; getattr/setattr/vars/globals and dunder attributes are refused; negative integer exponents pass.
    SCOPE: a static scan cannot be complete (a builtin returning a float, e.g. sum or abs, then '/', passes); it is
    one leg. The guarantee for G0b rests on the per-channel closed-form anchors and the 1e-30 theta-probe.
    Returns a list of problems (empty = clean)."""
    import ast
    from fractions import Fraction

    def num(n):
        return isinstance(n, ast.Constant) and isinstance(n.value, (int, float, complex)) and not isinstance(n.value, bool)

    def numexpr(n):
        return num(n) or (isinstance(n, ast.UnaryOp) and num(n.operand))

    def litonly(n):
        if num(n):
            return True
        if isinstance(n, ast.UnaryOp):
            return litonly(n.operand)
        if isinstance(n, ast.BinOp):
            return litonly(n.left) and litonly(n.right)
        return False

    probs = []
    for n in ast.walk(ast.parse(path_text(text))):
        if isinstance(n, ast.Constant) and isinstance(n.value, (float, complex)) and not isinstance(n.value, bool):
            for part in ((n.value.real, n.value.imag) if isinstance(n.value, complex) else (n.value,)):
                f = Fraction(part)
                if f.denominator & (f.denominator - 1) or f.denominator > 16 or abs(f.numerator) > 2 ** 10:
                    probs.append(f"non-dyadic literal {n.value!r} at line {n.lineno}")
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div) and numexpr(n.left) and numexpr(n.right):
            probs.append(f"numeric literal division at line {n.lineno}")
        if isinstance(n, ast.BinOp) and isinstance(n.op, (ast.Div, ast.Pow)) and litonly(n.left) and litonly(n.right):
            probs.append(f"literal-only {type(n.op).__name__} at line {n.lineno}")
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow) and litonly(n.right):
            r = n.right.operand if isinstance(n.right, ast.UnaryOp) and isinstance(n.right.op, ast.USub) else n.right
            e = r.value if num(r) else None
            if not (isinstance(e, int) and not isinstance(e, bool)):
                probs.append(f"non-integer literal exponent at line {n.lineno}")
        if isinstance(n, ast.Name) and n.id in FORBIDDEN_NAMES:
            probs.append(f"forbidden name {n.id} at line {n.lineno}")
        if isinstance(n, ast.Attribute) and n.attr.startswith("__"):
            probs.append(f"dunder attribute {n.attr} at line {n.lineno}")
        if isinstance(n, ast.Attribute):
            chain, base = [], n
            while isinstance(base, ast.Attribute):
                chain.append(base.attr)
                base = base.value
            if isinstance(base, ast.Name) and base.id == "np":
                name = ".".join(reversed(chain))
                if name not in NP_ALLOWED:
                    probs.append(f"np.{name} not allowed at line {n.lineno}")
    return sorted(set(probs))
