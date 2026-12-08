"""M1: reproduce Paper II Prop 3's 7.46 boost-compression baseline exactly.

Outputs results/m1_baseline.json with
  * b = top singular value of D_xy(P_9) on the (j1=2, j2=3) columns, checked against 5 sqrt(109)/7;
  * the probe vectors (stretched states |2,+-2>|3,+-3>);
  * the exact budget profile d(B)^2 = ||D(P_B) psi||^2 for B = 9..15 (sympy, rational);
  * the exact single-graviton j_cut = 2 shell defect (the IR-leakage constant);
  * a read-only cross-check against paper2/verification/projection_and_constraint_defects.py.
"""
from __future__ import annotations

import importlib.util
import math
import sys
from fractions import Fraction
from pathlib import Path

import common as C  # noqa: E402  (pins threads before NumPy)
import numpy as np
import sympy as sp

REPO = C.HERE.parents[1]
PAPER2_CODE = REPO / "paper2" / "verification" / "projection_and_constraint_defects.py"


# ---------------------------------------------------------------------------
# Exact single-graviton generators (sympy) and exact two-graviton action on sparse kets
# ---------------------------------------------------------------------------
def exact_generators(j_hi: int):
    basis = C.gn_basis(j_hi)
    idx = {jm: i for i, jm in enumerate(basis)}
    dim = len(basis)
    lx = sp.zeros(dim, dim)
    ly = sp.zeros(dim, dim)
    kz = sp.zeros(dim, dim)
    for (j, m), col in idx.items():
        if m + 1 <= j:
            row = idx[(j, m + 1)]
            lp = sp.sqrt((j - m) * (j + m + 1))
            lx[row, col] += lp / 2
            ly[row, col] += -sp.I * lp / 2
        if m - 1 >= -j:
            row = idx[(j, m - 1)]
            lm = sp.sqrt((j + m) * (j - m + 1))
            lx[row, col] += lm / 2
            ly[row, col] += sp.I * lm / 2
        if j - 1 >= 2 and abs(m) <= j - 1:
            row = idx[(j - 1, m)]
            kz[row, col] += sp.I * sp.sqrt(sp.Rational(j * j - 4, 4 * j * j - 1)) * sp.sqrt(j * j - m * m)
        if j + 1 <= j_hi and abs(m) <= j + 1:
            row = idx[(j + 1, m)]
            c1 = sp.I * sp.sqrt(sp.Rational((j + 1) ** 2 - 4, 4 * (j + 1) ** 2 - 1))
            kz[row, col] += -c1 * sp.sqrt((j + 1) ** 2 - m * m)
    kx = sp.I * (ly * kz - kz * ly)
    ky = -sp.I * (lx * kz - kz * lx)
    kx = kx.applyfunc(sp.expand)
    ky = ky.applyfunc(sp.expand)
    return basis, idx, kx, ky


def _columns(mat, basis):
    cols = {}
    for c, jm in enumerate(basis):
        entries = {}
        for r, jm2 in enumerate(basis):
            v = mat[r, c]
            if v != 0:
                entries[jm2] = v
        cols[jm] = entries
    return cols


class ExactPair:
    """Exact two-graviton boost action on dict kets {(j1, m1, j2, m2): sympy number}."""

    def __init__(self, j_hi: int):
        basis, _, kx, ky = exact_generators(j_hi)
        self.kx = _columns(kx, basis)
        self.ky = _columns(ky, basis)
        self.j_hi = j_hi

    def apply(self, which: str, ket: dict, only_first: bool = False) -> dict:
        cols = self.kx if which == "x" else self.ky
        out: dict = {}
        for (j1, m1, j2, m2), coef in ket.items():
            for (a, ma), v in cols[(j1, m1)].items():
                key = (a, ma, j2, m2)
                out[key] = out.get(key, 0) + v * coef
            if not only_first:
                for (b, mb), v in cols[(j2, m2)].items():
                    key = (j1, m1, b, mb)
                    out[key] = out.get(key, 0) + v * coef
        return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def exact_defect_norm_sq(pair: ExactPair, ket: dict, inside, only_first: bool = False):
    """||D(P) ket||^2 for a diagonal projector given by the predicate inside(state)."""
    def proj(vec, keep):
        return {k: v for k, v in vec.items() if inside(k) == keep}

    p_ket = proj(ket, True)
    t1 = proj(pair.apply("x", proj(pair.apply("y", p_ket, only_first), False), only_first), True)
    t2 = proj(pair.apply("y", proj(pair.apply("x", p_ket, only_first), False), only_first), True)
    total = {}
    for k, v in t1.items():
        total[k] = total.get(k, 0) - v
    for k, v in t2.items():
        total[k] = total.get(k, 0) + v
    norm_sq = sum(sp.expand(v * sp.conjugate(v)) for v in total.values())
    norm_sq = sp.nsimplify(sp.simplify(norm_sq))
    return norm_sq


def single_shell_defect_exact(j_cut: int):
    """Exact ||D(P_{j <= j_cut})|| restricted to the j = j_cut shell of one graviton."""
    basis, idx, kx, ky = exact_generators(j_cut + 2)
    dim = len(basis)
    p = sp.diag(*[1 if j <= j_cut else 0 for (j, _m) in basis])
    q = sp.eye(dim) - p
    d = (-p * kx * q * ky * p + p * ky * q * kx * p).applyfunc(sp.expand)
    shell = [idx[(j_cut, m)] for m in range(-j_cut, j_cut + 1)]
    blk = d.extract(shell, shell)
    gram = (blk.H * blk).applyfunc(sp.simplify)
    eigs = [sp.nsimplify(sp.simplify(e)) for e in gram.eigenvals().keys()]
    top = max(eigs, key=lambda e: float(e))
    return top, eigs


def load_paper2_module():
    spec = importlib.util.spec_from_file_location("paper2_prop3_readonly", PAPER2_CODE)
    module = importlib.util.module_from_spec(spec)
    sys.dont_write_bytecode = True
    spec.loader.exec_module(module)
    return module


def main() -> dict:
    out: dict = {"module": "m1_baseline_prop3", "model": "two spin-2 Gel'fand-Naimark gravitons, shells 2..5 each (1024 states)"}
    tg = C.TwoGraviton(5, 5)
    kx, ky = tg.K[0], tg.K[1]
    lz = tg.L[2]
    closure = (kx @ ky - ky @ kx) + 1j * lz
    interior = np.where((tg.j1 <= 4) & (tg.j2 <= 4))[0]
    out["parent_boost_closure_interior_err"] = float(np.linalg.norm(closure[:, interior]))

    idx23 = np.where((tg.j1 == 2) & (tg.j2 == 3))[0]
    scan = []
    for budget in (9, 10, 11, 12, 13, 16):
        proj = C.diag_projector(tg.cost <= budget)
        dmat = C.compression_defect(kx, ky, proj)
        lhs = (proj @ kx @ proj) @ (proj @ ky @ proj) - (proj @ ky @ proj) @ (proj @ kx @ proj) - proj @ (kx @ ky - ky @ kx) @ proj
        block = np.linalg.svd(dmat[np.ix_(idx23, idx23)], compute_uv=False)
        rect = np.linalg.svd(dmat[:, idx23], compute_uv=False)
        scan.append({"B": budget, "identity_err": float(np.linalg.norm(lhs - dmat)),
                     "block_norm_23": float(block[0]), "rect_top_singular_23": float(rect[0])})
    out["budget_scan"] = scan
    d9 = C.compression_defect(kx, ky, C.diag_projector(tg.cost <= 9))
    u, s, vh = np.linalg.svd(d9[:, idx23])
    b = float(s[0])
    top_space = vh[np.abs(s - s[0]) < 1e-10].conj().T
    out["b"] = b
    out["b_exact_expression"] = "5*sqrt(109)/7"
    out["b_minus_exact_abs"] = abs(b - C.BASELINE_EXACT)
    out["top_singular_multiplicity"] = int(top_space.shape[1])
    lz_block = lz[np.ix_(idx23, idx23)]
    probe_m = sorted(float(np.real(v.conj() @ lz_block @ v)) for v in top_space.T)
    out["probe_total_M"] = probe_m
    stretched = tg.ket(2, 2, 3, 3)
    out["stretched_state_defect"] = float(np.linalg.norm(d9 @ stretched))
    stretched_m = tg.ket(2, -2, 3, -3)
    out["stretched_state_defect_minus"] = float(np.linalg.norm(d9 @ stretched_m))

    # exact rational budget profile on the probe and the IR-only profile
    pair = ExactPair(6)
    ket = {(2, 2, 3, 3): sp.Integer(1)}
    profile = []
    for budget in range(9, 16):
        val = exact_defect_norm_sq(pair, ket, lambda k, B=budget: C.omega(k[0]) + C.omega(k[2]) <= B)
        if not val.is_Rational:
            raise ValueError(f"non-rational defect norm at B={budget}: {val}")
        profile.append({"B": budget, "depth": budget - 9, "d_sq": f"{val.p}/{val.q}", "d": math.sqrt(float(val))})
    out["exact_budget_profile_on_probe"] = profile
    if Fraction(profile[0]["d_sq"]) != C.BASELINE_SQ:
        raise ValueError("exact baseline mismatch")

    top, eigs = single_shell_defect_exact(2)
    out["single_graviton_jcut2_defect_sq"] = f"{sp.Rational(top).p}/{sp.Rational(top).q}"
    out["single_graviton_jcut2_defect"] = math.sqrt(float(top))
    out["single_graviton_jcut2_gram_eigs"] = sorted(float(e) for e in eigs)
    ir_only = exact_defect_norm_sq(pair, ket, lambda k: C.omega(k[0]) + C.omega(k[2]) <= 9, only_first=True)
    out["probe_ir_only_defect_sq_B9"] = f"{sp.Rational(ir_only).p}/{sp.Rational(ir_only).q}"

    # read-only cross-check with Paper II's own script
    mod = load_paper2_module()
    b_p, _, (lx_p, ly_p, lz_p), (kx_p, ky_p, kz_p) = mod.build_spin2_gelfand_naimark_generators(5)
    b_m, _, (lx_m, ly_m, lz_m), (kx_m, ky_m, kz_m) = C.gn_generators(5)
    out["paper2_generator_max_abs_diff"] = float(max(np.max(np.abs(a - c)) for a, c in
                                                     ((kx_p, kx_m), (ky_p, ky_m), (kz_p, kz_m), (lz_p, lz_m))))
    p3 = mod.evaluate_prop3_lorentz_compression_defect()
    rows = {r["B"]: r for r in p3["two_body_total_budget_leakage"]}
    out["paper2_block_B9"] = float(rows[9.0]["defect_on_j1_2_j2_3"])
    out["paper2_block_B12"] = float(rows[12.0]["defect_on_j1_2_j2_3"])
    out["paper2_block_B13"] = float(rows[13.0]["defect_on_j1_2_j2_3"])
    C.write_json(C.RESULTS / "m1_baseline.json", out)
    C.record_decision("M1", "baseline reproduced as 5*sqrt(109)/7",
                      "worst (2,3) column of D(P_9) is the stretched pair |2,+-2>|3,+-3>",
                      f"b={b:.12f}; |b-5sqrt109/7|={out['b_minus_exact_abs']:.1e}; exact d^2=2725/49")
    return out


if __name__ == "__main__":
    res = main()
    print(f"b = {res['b']:.12f}  exact diff {res['b_minus_exact_abs']:.2e}")
    for row in res["exact_budget_profile_on_probe"]:
        print(row)
    print("single j_cut=2 defect", res["single_graviton_jcut2_defect"], res["single_graviton_jcut2_defect_sq"])
