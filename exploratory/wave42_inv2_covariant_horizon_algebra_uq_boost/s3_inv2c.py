"""Stage 3: Invention 2C, the state-dependent complexity-graded modular code.

For a reference state rho the code C_l(rho) is the direct sum of the full (j1, j2) shell blocks within
l boost steps (|j1 - j1'| + |j2 - j2'| <= l) of a shell pair in supp(rho). It is rotation covariant and keeps
true (unclipped) costs; X = Pi K_x Pi, Y = Pi K_y Pi, L = Pi L_z Pi. The code is a function of the
system's reduced density matrix (declared rule); the branch-wise rule is a diagnostic. The area response
is the state's own modular operator A_rho = A_0 - 4 G K_rho, K_rho = -log rho.
Writes results/s3_inv2c.json.
"""
from __future__ import annotations

import math
from fractions import Fraction
from functools import lru_cache

import common as C  # noqa: E402
import mpmath as mp
import numpy as np
import scipy.linalg as sla
from scipy.integrate import quad

AREAS = C.AREAS
PROBES = ((2, 2, 3, 3), (2, -2, 3, -3))
CHI = (3, 3, 3, 3)
LADDER = C.DESIGN["scales"]["numeric_ladders"]


def budget(area: int) -> int:
    return C.budget_of_area(area)


def code_shells(support, l: int, j_cap: int) -> set:
    out = set()
    for (a, b) in support:
        for j1 in range(2, j_cap + 1):
            for j2 in range(2, j_cap + 1):
                if abs(j1 - a) + abs(j2 - b) <= l:
                    out.add((j1, j2))
    return out


@lru_cache(maxsize=3)
def two_model(j_hi: int, only_first: bool = False):
    basis, _idx, g = C.gn_sparse(j_hi)
    gens = C.two_sparse(g, only_first)
    labels = C.pair_labels(basis, basis)
    shell = np.array([(a * 100 + c) for (a, _b, c, _d) in labels])
    return labels, gens, shell


def code_ops(j_hi: int, shells: set, only_first: bool = False):
    labels, gens, shell = two_model(j_hi, only_first)
    keys = np.array([a * 100 + b for (a, b) in sorted(shells)])
    idx = np.flatnonzero(np.isin(shell, keys))
    return idx, [C.restrict(g, idx) for g in gens], labels


def embed(labels, idx, key) -> np.ndarray:
    pos = {lab: i for i, lab in enumerate(labels)}
    loc = {int(g): n for n, g in enumerate(idx)}
    v = np.zeros(len(idx), dtype=complex)
    v[loc[pos[key]]] = 1.0
    return v


def probe_rung(l: int) -> dict:
    j_hi = 3 + l + 1
    shells = code_shells({(2, 3)}, l, j_hi)
    idx, ops, labels = code_ops(j_hi, shells)
    _l2, full, _s = two_model(j_hi)
    pos = {lab: i for i, lab in enumerate(labels)}
    lx, ly, lz, kx, ky, kz = ops
    out = {"l": l, "code_dim": int(len(idx)), "code_shells": len(shells), "probe_op": 0.0, "probe_diag": 0.0,
           "delta": 0.0, "delta_l": 0.0}
    for pr in PROBES:
        v = embed(labels, idx, pr)
        dv = kx @ (ky @ v) - ky @ (kx @ v) + 1j * (lz @ v)
        out["probe_op"] = max(out["probe_op"], float(np.linalg.norm(dv)))
        out["probe_diag"] = max(out["probe_diag"], float(abs(np.vdot(v, dv))))
        e = np.zeros(len(labels), dtype=complex)
        e[pos[pr]] = 1.0
        for a in (3, 4):
            target = full[a] @ e
            got = np.zeros(len(labels), dtype=complex)
            got[idx] = ops[a] @ v
            out["delta"] = max(out["delta"], float(np.linalg.norm(got - target)))
        out["delta_l"] = max(out["delta_l"], float(abs(np.vdot(v, lz @ v).real - (pr[1] + pr[3]))))
    return out


def ir_rung(l: int, fixed_code: bool) -> float:
    """IR graviton |2, m1> (x) |j2, j2>: own reduced-state code (gating) or the probe's code (diagnostic)."""
    worst = 0.0
    j2_list = range(2, 7) if not fixed_code else range(max(2, 3 - l), 3 + l + 1)
    for j2 in j2_list:
        j_hi = max(2 + l, j2 + l, 3 + l) + 1
        support = {(2, 3)} if fixed_code else {(2, j2)}
        shells = code_shells(support, l, j_hi)
        if (2, j2) not in shells:
            continue
        idx, ops, labels = code_ops(j_hi, shells, only_first=True)
        lz, kx, ky = ops[2], ops[3], ops[4]
        cols = []
        for m1 in range(-2, 3):
            v = embed(labels, idx, (2, m1, j2, j2))
            cols.append(kx @ (ky @ v) - ky @ (kx @ v) + 1j * (lz @ v))
        worst = max(worst, float(np.linalg.norm(np.array(cols).T, 2)))
    return worst


def code_validity(l: int) -> dict:
    """Construction checks of the probe's code: rotation covariance, Hermiticity, su(2) closure on the code."""
    import scipy.sparse.linalg as spl
    j_hi = 3 + l + 1
    shells = code_shells({(2, 3)}, l, j_hi)
    idx, ops, _labels = code_ops(j_hi, shells)
    _lab, full, shell = two_model(j_hi)
    comp = np.setdiff1d(np.arange(full[0].shape[0]), idx)
    leak = max(float(spl.norm(full[a][comp][:, idx])) / float(spl.norm(full[a][idx][:, idx]))
               for a in range(3))
    herm = max(float(spl.norm(op - op.conj().T)) / max(float(spl.norm(op)), 1e-300) for op in ops)
    lx, ly, lz = ops[0], ops[1], ops[2]
    su2 = float(spl.norm(lx @ ly - ly @ lx - 1j * lz)) / float(spl.norm(lz))
    return {"l": l, "rotation_leak_rel": leak, "hermiticity_rel": herm, "su2_closure_rel": su2,
            "max_rel": max(leak, herm, su2)}


def bw_single(l: int) -> dict:
    _basis, _idx, g = C.gn_sparse(2 + l)
    x, lz = g[3], g[2]
    y = -1j * (lz @ x - x @ lz)
    return dict(C.bw_statistics([(x, y, lz)]), l=l, dim=g[0].shape[0])


def bw_two(l: int) -> dict:
    j_hi = 3 + l + 1
    shells = code_shells({(2, 3)}, l, j_hi)
    _idx, ops, _labels = code_ops(j_hi, shells)
    x, lz = ops[3], ops[2]
    y = -1j * (lz @ x - x @ lz)
    return dict(C.bw_statistics([(x, y, lz)]), l=l)


# ---------------------------------------------------------------------------
# No-signaling test under the declared reduced-state rule and the branch-wise diagnostic
# ---------------------------------------------------------------------------
def code_grams(l: int, shells: set, max_len: int = 6) -> dict:
    """G_W on the code spanned by `shells` for the Alice basis (psi_+, chi)."""
    j_hi = 3 + l + 2
    idx, ops, labels = code_ops(j_hi, shells)
    return C.gram_words(ops[3], ops[4], [embed(labels, idx, PROBES[0]), embed(labels, idx, CHI)], max_len)


def shells_of(weights) -> set:
    """Shell support of Alice's (reduced) state from its weights on (psi_+, chi)."""
    sup = set()
    if abs(weights[0]) > 1e-20:
        sup.add((2, 3))
    if abs(weights[1]) > 1e-20:
        sup.add((3, 3))
    return sup


def signaling(l: int, p_text: str, max_len: int = 6) -> dict:
    j_cap = 3 + l + 2
    cache: dict = {}

    def grams(sup):
        key = tuple(sorted(sup))
        if key not in cache:
            cache[key] = code_grams(l, code_shells(sup, l, j_cap), max_len)
        return cache[key]

    dec = C.branch_coefficients(p_text)
    res = {}
    for rule in ("reduced_state", "branch_wise"):
        vals = {}
        for choice, branches in dec.items():
            reduced = [sum(abs(b[i]) ** 2 for b in branches) for i in range(2)]
            if rule == "reduced_state" or choice == "none":
                g = grams(shells_of(reduced))
                vals[choice] = {w: C.contract(gw, branches) for w, gw in g.items()}
            else:
                acc: dict = {}
                for b in branches:
                    g = grams(shells_of([abs(b[0]) ** 2, abs(b[1]) ** 2]))
                    for w, gw in g.items():
                        acc[w] = acc.get(w, 0) + C.contract(gw, [b])
                vals[choice] = acc
        worst = 0.0
        first_len = None
        for choice in ("Z", "X"):
            for w, v in vals[choice].items():
                d = float(abs(v - vals["none"][w]))
                worst = max(worst, d)
                if d > 1e-9 and (first_len is None or len(w) < first_len):
                    first_len = len(w)
        res[rule] = {"max_abs": worst, "first_signaling_word_length": first_len}
    res["max_word_magnitude"] = max(float(abs(v)) for v in vals["none"].values())
    return res


# ---------------------------------------------------------------------------
# Scalar-stress test: modular area response versus a stress-only response
# ---------------------------------------------------------------------------
def entropy(rho) -> float:
    vals = np.linalg.eigvalsh(rho)
    vals = vals[vals > 0]
    return float(-np.sum(vals * np.log(vals)))


def modular_expectation(rho) -> float:
    """<K_rho>_rho with K_rho = -log rho, via the Schur-based matrix logarithm."""
    return float(-np.trace(rho @ sla.logm(rho)).real)


def scalar_stress() -> dict:
    p = 0.25
    rows = []
    worst = 0.0
    for m in SCALAR_M:
        eye = np.eye(m) / m
        ref = np.kron(np.diag([p, 1 - p]), eye)
        s_ref = entropy(ref)
        a_ref = -modular_expectation(ref)  # <A_rho>/(4G) - A_0/(4G) = -<K_rho>
        for qv in SCALAR_Q:
            rho = np.kron(np.diag([qv, 1 - qv]), eye)
            ds = entropy(rho) - s_ref
            da = -modular_expectation(rho) - a_ref
            res = abs(da + ds)
            worst = max(worst, res)
            rows.append({"m": m, "q": qv, "delta_S_matter": ds, "delta_area_modular": da, "delta_S_gen": da + ds})
    # same-stress coherent state (W34-B: Tr(P rho) = 3/4 with coherence 1/4)
    coh = np.array([[0.75, 0.25], [0.25, 0.25]])
    inc = np.diag([0.75, 0.25])
    coh_rows = []
    for m in SCALAR_M:
        eye = np.eye(m) / m
        ref = np.kron(np.diag([p, 1 - p]), eye)
        sgen_ref = entropy(ref) - modular_expectation(ref)
        for name, st in (("coherent", coh), ("incoherent", inc)):
            rho = np.kron(st, eye)
            sgen = entropy(rho) - modular_expectation(rho)
            worst = max(worst, abs(sgen - sgen_ref))
            coh_rows.append({"m": m, "state": name, "delta_S_gen_modular": sgen - sgen_ref})
    # W34-B controls: stress-only (scalar) response and the noncommuting path
    def h(x):
        return -x * mp.log(x) - (1 - x) * mp.log(1 - x)
    with mp.workdps(40):
        scalar_gap = float(h(mp.mpf(3) / 4) - h((1 + 1 / mp.sqrt(2)) / 2))
        exact_running = float(h(mp.mpf(1) / 4) - h((1 + 1 / mp.sqrt(2)) / 2))
    start = np.diag([0.25, 0.75])
    change = np.array([[0.5, 0.25], [0.25, -0.5]])
    path_res = 0.0
    for t in np.linspace(0.0, 1.0, 11):
        rho = start + t * change
        sgen = entropy(rho) - modular_expectation(rho)
        path_res = max(path_res, abs(sgen))
    worst = max(worst, path_res)

    def rate(t):
        vals, vecs = np.linalg.eigh(start + t * change)
        return float(np.trace(change @ ((vecs * np.log(vals)) @ vecs.T)))
    running = quad(rate, 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)[0]
    # stress-only linear response at the reference (W34-B linear rows): Delta S_gen = -KL(rho_q || rho_p)
    lin = []
    for qv in SCALAR_Q:
        kl = qv * math.log(qv / p) + (1 - qv) * math.log((1 - qv) / (1 - p))
        lin.append({"q": qv, "delta_S_gen_linear_scalar": -kl})
    return {"modular_residual_max": worst, "jump_rows": rows, "same_stress_rows": coh_rows,
            "noncommuting_path_S_gen_max_abs": path_res,
            "running_modular_integral": running, "running_modular_integral_exact": exact_running,
            "running_minus_exact": abs(running - exact_running),
            "scalar_same_stress_gap_nats": scalar_gap,
            "modular_same_stress_gap_nats": max(abs(r["delta_S_gen_modular"]) for r in coh_rows),
            "linear_scalar_rows": lin}


SCALAR_Q = [float(Fraction(q)) for q in ("1/16", "1/8", "1/4", "3/8", "1/2", "5/8", "3/4", "7/8", "15/16")]
SCALAR_M = [1, 2, 4, 8, 16, 32, 64]


def code_overlap_gram() -> dict:
    worst = 0.0
    rows = []
    for l in (1, 2, 3):
        j_hi = 3 + l + 2
        labels, _gens, shell = two_model(j_hi)
        masks = []
        for sup in ({(2, 3)}, {(3, 3)}, {(2, 3), (3, 3)}, {(4, 2)}):
            keys = [a * 100 + b for (a, b) in code_shells(sup, l, j_hi)]
            masks.append(np.isin(shell, keys).astype(float))
        p1, p2, p3, p4 = masks
        for name, vals in (("P1P2P1", p1 * p2 * p1), ("P1P2P3P2P1", p1 * p2 * p3 * p2 * p1),
                           ("P1P4P1", p1 * p4 * p1)):
            scale = max(1.0, float(np.max(np.abs(vals))))
            rel = float(np.min(vals)) / scale
            worst = min(worst, rel)
            rows.append({"l": l, "product": name, "min_rel_eig": rel, "rank": int(np.sum(vals > 0.5))})
        del labels
    return {"min_rel_eig": worst, "rows": rows,
            "note": "shell-block code projectors commute, so every overlap product is a projector"}


def main() -> dict:
    out: dict = {"stage": "s3_inv2c"}
    rows = []
    for area in AREAS:
        l = budget(area)
        pr = probe_rung(l)
        rows.append({"area": area, "l": l, **pr, "ir_leak": ir_rung(l, False),
                     "ir_leak_fixed_code": ir_rung(min(l, 4), True),
                     "bulk_log_dim": math.log(pr["code_dim"])})
    out["rows"] = rows
    single = [bw_single(l) for l in LADDER["2C_single_graviton_budget"]]
    two = [bw_two(l) for l in LADDER["2C_two_graviton_budget"]]
    out["bw_single"] = single
    out["bw_two"] = two
    sig = [{"l": l, "p": pp, **signaling(l, pp)} for l in (1, 2) for pp in ("1/4", "1/2", "3/4")]
    out["signaling"] = sig
    out["scalar_stress"] = scalar_stress()
    out["code_overlap"] = code_overlap_gram()
    top = rows[-1]
    w34 = (top["probe_diag"] + 9 * top["delta"] + 2 * top["delta"] ** 2 + top["delta_l"] - 50.0 / 7.0)
    bw_rungs = two + single
    gate = {
        "probe_op_by_rung": [r["probe_op"] for r in rows],
        "probe_diag_by_rung": [r["probe_diag"] for r in rows],
        "ir_leak_by_rung": [r["ir_leak"] for r in rows],
        "eps_desc_top": 0.0,
        "delta_top": top["delta"],
        "w34b_slack_top": w34,
        "k_bw_by_numeric_rung": [r["k_bw"] for r in bw_rungs],
        "l_rms_bw_by_numeric_rung": [r["l_rms"] for r in bw_rungs],
        "ir_floor_l_rms_by_numeric_rung": [r["l_rms"] for r in single],
        "kms_residual_max": max(r["kms_residual"] for r in bw_rungs),
        "stationarity_residual_max": max(r["stationarity"] for r in bw_rungs),
        "signaling_max": max(r["reduced_state"]["max_abs"] for r in sig),
        "theorem_a_identity_residual_max": max(r["identity_residual_rel"] for r in bw_rungs),
        "scalar_stress_modular_residual_max": out["scalar_stress"]["modular_residual_max"],
        "k_probe_stationary_by_rung": None,
        "k_probe_stationary_mirror_by_rung": None,
    }
    out["eps_desc_note"] = "the code keeps full shell blocks with their true costs; nothing is clipped"
    out["gate_fields"] = gate
    validity = [code_validity(l) for l in sorted({budget(a) for a in AREAS})]
    out["code_validity"] = validity
    out["construction_validity_max_rel"] = max(v["max_rel"] for v in validity)
    out["numeric_rung_order"] = ("two-graviton budgets " + str(LADDER["2C_two_graviton_budget"])
                                 + " then single-graviton budgets " + str(LADDER["2C_single_graviton_budget"]))
    C.write_json(C.RESULTS / "s3_inv2c.json", out)
    C.record_decision("S3", "2C gating IR family uses each configuration's own reduced-state code, spectators j2 = 2..6",
                      "the declared rule encodes every state in the code of its own reduced density matrix; the "
                      "probe's fixed code applied to the IR graviton is reported as a diagnostic",
                      "ir_leak_fixed_code=" + ",".join(f"{r['ir_leak_fixed_code']:.3g}" for r in rows))
    C.record_decision("S3", "2C signaling at budgets l in {1, 2} under both rules",
                      "the reduced-state rule cannot depend on Bob's choice; the branch-wise rule is the declared "
                      "diagnostic and signals at the first word length reported",
                      "branch_wise first lengths=" + ",".join(str(r["branch_wise"]["first_signaling_word_length"])
                                                             for r in sig))
    C.record_decision("S3", "2C construction validity: rotation leak, Hermiticity and su(2) closure on the code",
                      "the code is a sum of full shell blocks, so the restricted rotations must close exactly",
                      f"construction_validity_max_rel={out['construction_validity_max_rel']:.3e}")
    C.record_decision("S3", "2C scalar-stress residual uses Schur logm for K_rho and eigenvalues for S",
                      "two independent routes, so the cancellation Delta S_gen = 0 is not an algebraic tautology "
                      "of one routine",
                      f"modular_residual_max={out['scalar_stress']['modular_residual_max']:.3e}")
    return out


if __name__ == "__main__":
    res = main()
    g = res["gate_fields"]
    for key in ("probe_op_by_rung", "ir_leak_by_rung", "k_bw_by_numeric_rung", "l_rms_bw_by_numeric_rung",
                "ir_floor_l_rms_by_numeric_rung"):
        print(key, ["%.6e" % v for v in g[key]])
    for key in ("delta_top", "w34b_slack_top", "kms_residual_max", "stationarity_residual_max", "signaling_max",
                "theorem_a_identity_residual_max", "scalar_stress_modular_residual_max"):
        print(key, g[key])
    print("fixed-code IR", [r["ir_leak_fixed_code"] for r in res["rows"]])
    print("code dims", [r["code_dim"] for r in res["rows"]])
    print("signaling", [(r["l"], r["p"], r["reduced_state"], r["branch_wise"], r["max_word_magnitude"]) for r in res["signaling"]])
    ss = res["scalar_stress"]
    print("scalar", ss["modular_residual_max"], ss["scalar_same_stress_gap_nats"], ss["modular_same_stress_gap_nats"],
          ss["running_minus_exact"], ss["noncommuting_path_S_gen_max_abs"])
    print("overlap", res["code_overlap"]["min_rel_eig"])
    print("validity", res["construction_validity_max_rel"], [(v["l"], v["max_rel"]) for v in res["code_validity"]])
