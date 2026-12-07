"""Stage 0: exact baseline of the 50/7 and 5 sqrt(109)/7 wall and the Paper II cross-check.

* Exact (sympy) probe defect of the static cost ceiling C = 9 + d for d = 0..6 on |2,+-2;3,+-3>.
* IR single-shell defect 2 (a lone spin-2 shell has P K P = 0, so D = i L_z there).
* Read-only cross-check against paper2/verification/projection_and_constraint_defects.py.
* Convention check: Paper II's (K_x, K_y) are minus the standard vector-operator components.
Writes results/s0_baseline.json.
"""
from __future__ import annotations

import importlib
import sys
from fractions import Fraction

import common as C  # noqa: E402  (pins threads first)
import numpy as np
import sympy as sp

PROBES = ((2, 2, 3, 3), (2, -2, 3, -3))


# ---------------------------------------------------------------------------
# Exact sparse engine: vectors are dicts {(j1, m1, j2, m2): sympy coefficient}
# ---------------------------------------------------------------------------
def c_exact(j: int):
    return sp.I * sp.sqrt(sp.Rational(j * j - 4, 4 * j * j - 1))


def single_apply(op: str, j: int, m: int):
    """Exact single-particle action on |j, m>: list of ((j', m'), coefficient)."""
    if op == "lp":
        return [((j, m + 1), sp.sqrt((j - m) * (j + m + 1)))] if m + 1 <= j else []
    if op == "lm":
        return [((j, m - 1), sp.sqrt((j + m) * (j - m + 1)))] if m - 1 >= -j else []
    if op == "lz":
        return [((j, m), sp.Integer(m))]
    if op == "kz":
        out = []
        if j - 1 >= 2 and abs(m) <= j - 1:
            out.append(((j - 1, m), c_exact(j) * sp.sqrt(j * j - m * m)))
        out.append(((j + 1, m), -c_exact(j + 1) * sp.sqrt((j + 1) ** 2 - m * m)))
        return out
    raise ValueError(op)


def apply_single(op: str, vec: dict, which: int) -> dict:
    out: dict = {}
    for (j1, m1, j2, m2), coeff in vec.items():
        j, m = (j1, m1) if which == 1 else (j2, m2)
        for (jn, mn), c in single_apply(op, j, m):
            key = (jn, mn, j2, m2) if which == 1 else (j1, m1, jn, mn)
            out[key] = out.get(key, 0) + coeff * c
    return out


def add(*terms):
    out: dict = {}
    for scale, vec in terms:
        for key, val in vec.items():
            out[key] = out.get(key, 0) + scale * val
    return out


def lx(vec, which):
    return add((sp.Rational(1, 2), apply_single("lp", vec, which)), (sp.Rational(1, 2), apply_single("lm", vec, which)))


def ly(vec, which):
    return add((-sp.I / 2, apply_single("lp", vec, which)), (sp.I / 2, apply_single("lm", vec, which)))


def kz(vec, which):
    return apply_single("kz", vec, which)


def kx_single(vec, which):
    # K_x = i [L_y, K_z]
    return add((sp.I, ly(kz(vec, which), which)), (-sp.I, kz(ly(vec, which), which)))


def ky_single(vec, which):
    # K_y = -i [L_x, K_z]
    return add((-sp.I, lx(kz(vec, which), which)), (sp.I, kz(lx(vec, which), which)))


def kx_tot(vec):
    return add((1, kx_single(vec, 1)), (1, kx_single(vec, 2)))


def ky_tot(vec):
    return add((1, ky_single(vec, 1)), (1, ky_single(vec, 2)))


def cost_of(key) -> int:
    return C.omega(key[0]) + C.omega(key[2])


def project(vec: dict, ceiling: int, inside: bool) -> dict:
    return {k: v for k, v in vec.items() if (cost_of(k) <= ceiling) == inside}


def exact_probe_defect(ceiling: int, probe) -> tuple:
    """D psi = -P Kx Q Ky psi + P Ky Q Kx psi for the static ceiling (exact)."""
    psi = {probe: sp.Integer(1)}
    t1 = project(kx_tot(project(ky_tot(psi), ceiling, False)), ceiling, True)
    t2 = project(ky_tot(project(kx_tot(psi), ceiling, False)), ceiling, True)
    dpsi = add((-1, t1), (1, t2))
    norm_sq = sp.nsimplify(sp.simplify(sum(sp.expand(v * sp.conjugate(v)) for v in dpsi.values())))
    diag = sp.simplify(dpsi.get(probe, 0))
    return sp.Rational(norm_sq), diag


def intermediate_split(probe) -> dict:
    """Exact contributions to <psi, [Kx, Ky] psi> grouped by intermediate cost (unprojected)."""
    psi = {probe: sp.Integer(1)}
    out = {}
    kyp, kxp = ky_tot(psi), kx_tot(psi)
    costs = sorted({cost_of(k) for k in list(kyp) + list(kxp)})
    for c in costs:
        a = {k: v for k, v in kyp.items() if cost_of(k) == c}
        b = {k: v for k, v in kxp.items() if cost_of(k) == c}
        # <psi| Kx Pi_c Ky |psi> - <psi| Ky Pi_c Kx |psi> = <Kx psi|Pi_c|Ky psi> - <Ky psi|Pi_c|Kx psi>
        val = sum(sp.conjugate(b.get(k, 0)) * a[k] for k in a) - sum(sp.conjugate(a.get(k, 0)) * b[k] for k in b)
        out[c] = sp.nsimplify(sp.simplify(sp.expand(val)))
    return out


# ---------------------------------------------------------------------------
# Float engine on dense two-graviton matrices
# ---------------------------------------------------------------------------
def float_profile(j_hi: int = 6) -> dict:
    basis, _idx, (lx1, ly1, lz1), (kx1, ky1, kz1) = C.gn_generators(j_hi)
    gens = C.two_particle([lx1, ly1, lz1, kx1, ky1, kz1], [lx1, ly1, lz1, kx1, ky1, kz1])
    _lxt, _lyt, lzt, kxt, kyt, _kzt = gens
    labels = C.pair_labels(basis, basis)
    cost = np.array([C.omega(a) + C.omega(c) for (a, _b, c, _d) in labels])
    pos = {lab: i for i, lab in enumerate(labels)}
    rows = []
    block23 = np.array([a == 2 and c == 3 for (a, _b, c, _d) in labels])
    for d in range(0, 7):
        ceiling = 9 + d
        p = np.diag((cost <= ceiling).astype(float))
        dmat = C.compression_defect(kxt, kyt, p)
        # identity check: [PKxP, PKyP] + i P Lz P equals -P Kx Q Ky P + P Ky Q Kx P on the probe span
        lie = (p @ kxt @ p) @ (p @ kyt @ p) - (p @ kyt @ p) @ (p @ kxt @ p) + 1j * (p @ lzt @ p)
        vals = []
        for pr in PROBES:
            e = np.zeros(len(labels), dtype=complex)
            e[pos[pr]] = 1.0
            vals.append((float(np.linalg.norm(dmat @ e)), float(abs(e.conj() @ dmat @ e)),
                         float(np.linalg.norm((lie - dmat) @ e))))
        rows.append({"depth": d, "ceiling": ceiling, "probe_op": max(v[0] for v in vals),
                     "probe_diag": max(v[1] for v in vals), "lie_vs_identity_err": max(v[2] for v in vals),
                     "block_23_opnorm": C.opnorm(dmat[np.ix_(block23, block23)])})
    return {"j_hi": j_hi, "rows": rows}


def ir_single_shell() -> dict:
    basis, _idx, (_lx, _ly, lz), (kx, ky, _kz) = C.gn_generators(6)
    shell2 = np.diag([1.0 if j == 2 else 0.0 for (j, _m) in basis])
    d = C.compression_defect(kx, ky, shell2) + 0j
    lie = (shell2 @ kx @ shell2) @ (shell2 @ ky @ shell2) - (shell2 @ ky @ shell2) @ (shell2 @ kx @ shell2) \
        + 1j * shell2 @ lz @ shell2
    return {"shell": 2, "defect_opnorm": C.opnorm(lie), "identity_err": float(np.abs(lie - d).max()),
            "pkp_norm": C.opnorm(shell2 @ kx @ shell2)}


def convention_check(j_hi: int = 7) -> dict:
    basis, _idx, (lx, ly, lz), (kx, ky, kz) = C.gn_generators(j_hi)
    inner = np.array([j <= j_hi - 1 for (j, _m) in basis])
    sub = np.ix_(inner, inner)

    def res(m):
        return float(np.abs(m[sub]).max())

    k_std = (-kx, -ky, kz)
    l_ops = (lx, ly, lz)
    worst_vec = 0.0
    worst_closure = 0.0
    eps = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (1, 0, 2): -1, (2, 1, 0): -1, (0, 2, 1): -1}
    for a in range(3):
        for b in range(3):
            target_k = np.zeros_like(kx)
            target_l = np.zeros_like(kx)
            for (i, j, c), s in eps.items():
                if i == a and j == b:
                    target_k = target_k + 1j * s * k_std[c]
                    target_l = target_l - 1j * s * l_ops[c]
            worst_vec = max(worst_vec, res(l_ops[a] @ k_std[b] - k_std[b] @ l_ops[a] - target_k))
            worst_closure = max(worst_closure, res(k_std[a] @ k_std[b] - k_std[b] @ k_std[a] - target_l))
    raw = res(lx @ ky - ky @ lx - 1j * kz)
    return {"standard_vector_relation_max_residual": worst_vec,
            "standard_boost_closure_max_residual": worst_closure,
            "paper2_basis_lx_ky_minus_i_kz_residual": raw,
            "paper2_kxky_plus_i_lz_residual": res(kx @ ky - ky @ kx + 1j * lz),
            "note": "Paper II's (K_x, K_y) equal minus the standard components (rotation by pi about z); "
                    "[K_x, K_y] + i L_z is unchanged by this map"}


def paper2_crosscheck() -> dict:
    root = C.HERE.parent.parent
    folder = root / "paper2" / "verification"
    sys.dont_write_bytecode = True
    saved = list(sys.path)
    sys.path.insert(0, str(folder))
    try:
        mod = importlib.import_module("projection_and_constraint_defects")
        worst = 0.0
        for j_max in (5, 6, 10):
            theirs = mod.build_spin2_gelfand_naimark_generators(j_max)
            mine = C.gn_generators(j_max)
            if theirs[0] != mine[0]:
                raise AssertionError("basis order differs")
            for a, b in zip(theirs[2] + theirs[3], mine[2] + mine[3]):
                worst = max(worst, float(np.abs(a - b).max()))
        prop3 = mod.evaluate_prop3_lorentz_compression_defect()
    finally:
        sys.path[:] = saved
        for name in ("projection_and_constraint_defects", "fuzzy_scaling_resolution"):
            sys.modules.pop(name, None)
    row9 = [r for r in prop3["two_body_total_budget_leakage"] if r["B"] == 9.0][0]
    return {"generator_max_abs_diff": worst, "paper2_block_23_defect_at_B9": row9["defect_on_j1_2_j2_3"],
            "paper2_parent_interior_closure_err": prop3["parent_interior_boost_closure_err"]}


def main() -> dict:
    profile_exact = {}
    diag_exact = None
    for d in range(0, 7):
        vals = [exact_probe_defect(9 + d, pr) for pr in PROBES]
        sq = vals[0][0]
        if vals[1][0] != sq:
            raise AssertionError("probe pair disagree")
        profile_exact[str(d)] = f"{sq.p}/{sq.q}" if sq.q != 1 else f"{sq.p}"
        if d == 0:
            diag_exact = sp.nsimplify(sp.Abs(vals[0][1]))
    target = C.DESIGN["probe"]["baseline_targets"]["depth_profile_d_sq"]
    norm = {k: (v if "/" in v else f"{v}/1") for k, v in target.items()}
    mine = {k: (v if "/" in v else f"{v}/1") for k, v in profile_exact.items()}
    profile_ok = all(Fraction(norm[k]) == Fraction(mine[k]) for k in norm)
    b_exact = sp.sqrt(sp.Rational(Fraction(profile_exact["0"]).numerator, Fraction(profile_exact["0"]).denominator))
    b_float = float(sp.N(b_exact, 30))
    split = intermediate_split(PROBES[0])
    flo = float_profile()
    ir = ir_single_shell()
    conv = convention_check()
    cross = paper2_crosscheck()
    b_err = abs(flo["rows"][0]["probe_op"] - C.B_EXACT)
    out = {
        "stage": "s0_baseline",
        "exact_depth_profile_d_sq": profile_exact,
        "exact_profile_matches_gate": bool(profile_ok),
        "b_exact": str(b_exact),
        "b_exact_float": b_float,
        "diag_exact_depth0": str(diag_exact),
        "diag_matches_50_over_7": bool(sp.simplify(diag_exact - sp.Rational(50, 7)) == 0),
        "intermediate_cost_contributions_exact": {str(c): str(v) for c, v in split.items()},
        "float_profile": flo,
        "baseline_b_abs_err": float(b_err),
        "ir_single_shell": ir,
        "convention": conv,
        "paper2_crosscheck": cross,
        "paper2_crosscheck_max_abs": max(cross["generator_max_abs_diff"],
                                         abs(cross["paper2_block_23_defect_at_B9"] - float(C.DIAG_EXACT)),
                                         abs(cross["paper2_block_23_defect_at_B9"]
                                             - flo["rows"][0]["block_23_opnorm"])),
        "paper2_crosscheck_note": "Paper II reports the (j1, j2) = (2, 3) block operator norm of D at B = 9, "
                                  "which is the diagonal value 50/7; the full ||D psi|| = 5 sqrt(109)/7 also "
                                  "counts the off-block components",
    }
    C.write_json(C.RESULTS / "s0_baseline.json", out)
    C.record_decision("S0", "baseline reproduced exactly with sympy",
                      "exact depth profile and 50/7 diagonal confirm the frozen targets",
                      f"profile={profile_exact}; b={b_exact}")
    C.record_decision("S0", "Paper II K_x, K_y are minus the standard vector components",
                      "K_x = i[L_y,K_z], K_y = -i[L_x,K_z] is a rotation by pi about z of the standard basis; "
                      "[K_x,K_y] + i L_z is unchanged; 2B closure checks use K_std = (-K_x, -K_y, K_z)",
                      "results/s0_baseline.json convention")
    return out


if __name__ == "__main__":
    res = main()
    print("profile", res["exact_depth_profile_d_sq"], "ok", res["exact_profile_matches_gate"])
    print("b", res["b_exact"], res["baseline_b_abs_err"], "diag", res["diag_exact_depth0"])
    print("split", res["intermediate_cost_contributions_exact"])
    print("paper2", res["paper2_crosscheck"], "max", res["paper2_crosscheck_max_abs"])
    print("conv", res["convention"])
    print("ir", res["ir_single_shell"])
