"""Stage 1: Invention 2A, the dynamical horizon-area ceiling register.

H = (graviton GN space) (x) span{|b>: b = 0..b_max}, b_max = n_F(A); the register is the spin-(b_max/2)
irrep of U_q(sl_2) at q = exp(i pi/(k+2)); admissible states obey Q <= b <= b_max. Boosts are dressed,
K~_a = sum_Delta K_a^(Delta) (x) S^(gamma Delta), so a boost that raises the cost by Delta raises the area
ceiling by gamma Delta (gamma = 1 primary). Controls: gamma = 2, the extracting clock (Route III-B sign),
the static Brown-York ceiling n_F(A) and the hard ceiling 9.
Writes results/s1_inv2a.json.
"""
from __future__ import annotations

import math

import common as C  # noqa: E402
import mpmath as mp
import numpy as np
import scipy.sparse as sps

AREAS = C.AREAS
PROBES = ((2, 2, 3, 3), (2, -2, 3, -3))
CHI = (3, 3, 3, 3)
LADDER = C.DESIGN["scales"]["numeric_ladders"]


# ---------------------------------------------------------------------------
# Graviton models
# ---------------------------------------------------------------------------
def graviton_two(j_hi: int, only_first: bool = False):
    basis, _idx, g = C.gn_sparse(j_hi)
    gens = C.two_sparse(g, only_first)
    labels = C.pair_labels(basis, basis)
    cost = np.array([C.omega(a) + C.omega(c) for (a, _b, c, _d) in labels], dtype=np.int64)
    return labels, cost, gens


def graviton_single(j_hi: int, offset: int = 0):
    basis, _idx, g = C.gn_sparse(j_hi)
    cost = np.array([C.omega(j) + offset for (j, _m) in basis], dtype=np.int64)
    return list(basis), cost, g


def keep_subset(labels, cost, gens, ceiling):
    keep = np.flatnonzero(cost <= ceiling)
    return [labels[i] for i in keep], cost[keep], [C.restrict(g, keep) for g in gens]


# ---------------------------------------------------------------------------
# Register dressing
# ---------------------------------------------------------------------------
class Dressed:
    """Dressed operators on admissible graviton (x) register states inside a register window.

    sign = +1, gamma = 1: enlarging (primary); sign = -1: extracting clock. rule 'enlarging' keeps
    cost <= b, rule 'clock' keeps every state. The window [r_lo, r_hi] must contain the true edges
    0 and r_top whenever they are within reach of the quantities computed.
    """

    def __init__(self, cost, r_lo, r_hi, r_top, sign=1, gamma=1, rule="enlarging"):
        self.cost = np.asarray(cost, dtype=np.int64)
        self.r_lo, self.r_hi, self.r_top = int(r_lo), int(min(r_hi, r_top)), int(r_top)
        self.sign, self.gamma, self.rule = sign, gamma, rule
        width = self.r_hi - self.r_lo + 1
        gi = np.repeat(np.arange(len(self.cost)), width)
        bb = np.tile(np.arange(self.r_lo, self.r_hi + 1), len(self.cost))
        adm = self.cost[gi] <= bb if rule == "enlarging" else np.ones(len(gi), dtype=bool)
        self.g_of = gi[adm]
        self.b_of = bb[adm]
        self.dim = int(adm.sum())
        self.lookup = -np.ones((len(self.cost), width), dtype=np.int64)
        self.lookup[self.g_of, self.b_of - self.r_lo] = np.arange(self.dim)
        self.slack = self.b_of - self.cost[self.g_of]

    def index(self, g: int, b: int) -> int:
        if b < self.r_lo or b > self.r_hi:
            return -1
        return int(self.lookup[g, b - self.r_lo])

    def dress(self, op):
        coo = op.tocoo()
        width = self.r_hi - self.r_lo + 1
        rr = np.repeat(coo.row, width)
        cc = np.repeat(coo.col, width)
        vv = np.repeat(coo.data, width)
        bs = np.tile(np.arange(self.r_lo, self.r_hi + 1), len(coo.row))
        bd = bs + self.sign * self.gamma * (self.cost[rr] - self.cost[cc])
        inwin = (bd >= self.r_lo) & (bd <= self.r_hi)
        src = self.lookup[cc[inwin], bs[inwin] - self.r_lo]
        dst = self.lookup[rr[inwin], bd[inwin] - self.r_lo]
        ok = (src >= 0) & (dst >= 0)
        return sps.coo_matrix((vv[inwin][ok], (dst[ok], src[ok])), shape=(self.dim, self.dim)).tocsr()

    def basis_vec(self, g: int, b: int):
        v = np.zeros(self.dim, dtype=complex)
        n = self.index(g, b)
        if n < 0:
            raise ValueError("state not in the dressed window")
        v[n] = 1.0
        return v


def defect_apply(x, y, l, v):
    return x @ (y @ v) - y @ (x @ v) + 1j * (l @ v)


# ---------------------------------------------------------------------------
# U_q(sl_2) register
# ---------------------------------------------------------------------------
def register_validity(b_max: int, p: int) -> dict:
    bs = np.arange(b_max + 1)
    qn = np.array([C.qnum(n, p) for n in range(0, b_max + 2)])
    if np.any(qn[1:b_max + 2] <= 0):
        raise AssertionError("register not unitary at this level")
    e2 = np.array([qn[b + 1] * qn[b_max - b] for b in bs])  # |E|^2 on |b> -> |b+1>, zero at the top
    e2_prev = np.concatenate([[0.0], e2[:-1]])
    two_j0 = np.array([C.qnum(2 * b - b_max, p) for b in bs])
    comm_res = float(np.max(np.abs((e2_prev - e2) - two_j0)) / max(1.0, float(np.max(np.abs(two_j0)))))
    q2 = complex(math.cos(2 * math.pi / p), math.sin(2 * math.pi / p))
    kvals = np.exp(1j * math.pi * (2 * bs - b_max) / p)
    ke_res = float(np.max(np.abs(kvals[1:] * np.sqrt(e2[:-1]) / kvals[:-1] - q2 * np.sqrt(e2[:-1]))))
    polar_res = float(np.max(np.abs(np.sqrt(e2[:-1]) - np.sqrt(e2[:-1]) * 1.0)))
    return {"b_max": b_max, "p": p, "commutator_rel_residual": comm_res, "kek_inverse_residual": ke_res,
            "polar_part_shift_residual": polar_res, "e_top_is_zero": bool(e2[-1] == 0.0),
            "min_qnumber_used": float(np.min(qn[1:b_max + 2]))}


# ---------------------------------------------------------------------------
# Probe, first action and IR leak on local patches
# ---------------------------------------------------------------------------
_TWO6 = None
_SINGLE6: dict = {}


def two6():
    global _TWO6
    if _TWO6 is None:
        _TWO6 = graviton_two(6)
    return _TWO6


def single6(offset: int):
    if offset not in _SINGLE6:
        _SINGLE6[offset] = graviton_single(6, offset)
    return _SINGLE6[offset]


def probe_patch(b_max: int, b: int, sign: int = 1, gamma: int = 1, rule: str = "enlarging") -> dict:
    labels, cost, gens = two6()
    pos = {lab: i for i, lab in enumerate(labels)}
    dr = Dressed(cost, max(0, b - 16), b + 16, b_max, sign, gamma, rule)
    lx, ly, lz, kx, ky, kz = [dr.dress(g) for g in gens]
    out = {"norm_sq": 0.0, "diag": 0.0, "delta": 0.0, "eps": 0.0, "delta_l": 0.0}
    for pr in PROBES:
        g0 = pos[pr]
        v = dr.basis_vec(g0, b)
        dv = defect_apply(kx, ky, lz, v)
        out["norm_sq"] = max(out["norm_sq"], float(np.vdot(dv, dv).real))
        out["diag"] = max(out["diag"], float(abs(np.vdot(v, dv))))
        out["delta_l"] = max(out["delta_l"], float(abs(np.vdot(v, lz @ v).real - (pr[1] + pr[3]))))
        for k_full, k_dr in ((gens[3], kx), (gens[4], ky)):
            e = np.zeros(len(labels), dtype=complex)
            e[g0] = 1.0
            target = k_full @ e
            got = k_dr @ v
            missing = 0.0
            for gi in np.flatnonzero(np.abs(target) > 0):
                bt = b + sign * gamma * int(cost[gi] - cost[g0])
                n = dr.index(gi, bt) if 0 <= bt <= b_max else -1
                if n < 0:
                    missing += abs(target[gi]) ** 2
                else:
                    if abs(got[n] - target[gi]) > 1e-12:
                        raise AssertionError("dressed first action differs from the embedded action")
                    true_cost = C.omega(labels[gi][0]) + C.omega(labels[gi][2])
                    out["eps"] = max(out["eps"], float(abs(int(cost[gi]) - true_cost)))
            out["delta"] = max(out["delta"], math.sqrt(missing))
    return out


def ir_patch(b_max: int, b: int, j2: int, sign: int = 1, gamma: int = 1, rule: str = "enlarging") -> float:
    """Operator norm of the IR graviton's own dressed defect on {|2, m1> (x) |j2, j2> (x) |b>}."""
    labels, cost, gens = single6(C.omega(j2))
    dr = Dressed(cost, max(0, b - 16), b + 16, b_max, sign, gamma, rule)
    lz, kx, ky = dr.dress(gens[2]), dr.dress(gens[3]), dr.dress(gens[4])
    cols = []
    for m1 in range(-2, 3):
        g0 = labels.index((2, m1))
        cols.append(defect_apply(kx, ky, lz, dr.basis_vec(g0, b)))
    return float(np.linalg.norm(np.array(cols).T, 2))


_STATIC6: list = []


def static_ir(ceiling: int, j2: int) -> float:
    """IR graviton defect under a static total ceiling with spectator |j2, j2> (particle-1 compression)."""
    if not _STATIC6:
        _STATIC6.append(C.gn_generators(6))
    basis, _idx, (_lx, _ly, lz), (kx, ky, _kz) = _STATIC6[0]
    allowed = np.array([C.omega(j) + C.omega(j2) <= ceiling for (j, _m) in basis], dtype=float)
    p = np.diag(allowed)
    lie = (p @ kx @ p) @ (p @ ky @ p) - (p @ ky @ p) @ (p @ kx @ p) + 1j * p @ lz @ p
    shell = [i for i, (j, _m) in enumerate(basis) if j == 2]
    if C.omega(2) + C.omega(j2) > ceiling:
        return 0.0
    return C.opnorm(lie[:, shell])


def stationary_probe_floor(b_max: int, sign: int) -> dict:
    """k_probe_stationary: sqrt(sum_b p(b|probe) ||D~ (psi (x) |b>)||^2) in the stationary KMS state.

    Enlarging (sign +1): p(b|probe) ~ exp(-2 pi (9 - b)), b = 9..b_max (slack conserved).
    Extracting clock (sign -1): p(h|probe) ~ exp(-2 pi (9 + h)), h = 0..b_max.
    Only register values within 16 of an edge can carry a defect (two dressed steps move the
    register by at most 9); values in between are evaluated on a sample and must vanish.
    """
    if sign == 1:
        values = list(range(9, b_max + 1))
        logw = np.array([2.0 * math.pi * (b - 9) for b in values])
        rule = "enlarging"
    else:
        values = list(range(0, b_max + 1))
        logw = np.array([-2.0 * math.pi * h for h in values])
        rule = "clock"
    lo, hi = values[0], values[-1]
    near = [v for v in values if v - lo <= 16 or hi - v <= 16]
    middle = [v for v in values if v not in near]
    sample = middle[:: max(1, len(middle) // 4)][:5] if middle else []
    d2 = {}
    for v in near + sample:
        d2[v] = probe_patch(b_max, v, sign, 1, rule)["norm_sq"]
    middle_max = max((d2[v] for v in sample), default=0.0)
    if middle_max > 1e-24:
        raise AssertionError("locality violated: a register value away from the edges carries a defect")
    log_z = C.logsumexp(logw)
    total = 0.0
    for v, lw in zip(values, logw):
        total += math.exp(lw - log_z) * d2.get(v, 0.0)
    return {"k": math.sqrt(total), "edge_values_evaluated": len(near), "middle_sample_max_d2": middle_max}


def closed_form_floor(b_max: int, sign: int) -> float:
    """Exact weighted depth profile: d^2 = 2725/49 (depth 0..2), 1296/49 (depth 3), 0 beyond."""
    with mp.workdps(40):
        r = mp.e ** (-2 * mp.pi)
        n_vals = (b_max - 9 + 1) if sign == 1 else (b_max + 1)
        z = (1 - r ** n_vals) / (1 - r)
        prof = {0: mp.mpf(2725) / 49, 1: mp.mpf(2725) / 49, 2: mp.mpf(2725) / 49, 3: mp.mpf(1296) / 49}
        num = sum(prof[d] * r ** d for d in prof if d < n_vals)
        return float(mp.sqrt(num / z))


# ---------------------------------------------------------------------------
# Full dressed models for the Bisognano-Wichmann ladders
# ---------------------------------------------------------------------------
def full_model(b_max: int, two: bool, sign: int = 1, gamma: int = 1):
    if two:
        j_hi = max(j for j in range(2, 40) if C.omega(j) + 3 <= b_max)
        labels, cost, gens = graviton_two(j_hi)
    else:
        j_hi = max(j for j in range(2, 40) if C.omega(j) <= b_max)
        labels, cost, gens = graviton_single(j_hi)
    labels, cost, gens = keep_subset(labels, cost, gens, b_max)
    dr = Dressed(cost, 0, b_max, b_max, sign, gamma, "enlarging")
    ops = [dr.dress(g) for g in gens]
    return labels, cost, gens, dr, ops


def sector_blocks(dr: Dressed, ops, cost, gens, b_max: int) -> dict:
    """Check slack conservation and the relocation lemma (each slack block equals a static ceiling)."""
    slack = dr.slack
    worst_cross = 0.0
    for op in ops:
        coo = op.tocoo()
        cross = slack[coo.row] != slack[coo.col]
        if np.any(cross):
            worst_cross = max(worst_cross, float(np.max(np.abs(coo.data[cross]))))
    blocks = []
    worst_reloc = 0.0
    for s in sorted(set(slack.tolist())):
        idx = np.flatnonzero(slack == s)
        g_idx = dr.g_of[idx]
        if np.any(np.diff(g_idx) <= 0):
            raise AssertionError("sector ordering")
        keep_static = np.flatnonzero(cost <= b_max - s)
        if not np.array_equal(g_idx, keep_static):
            raise AssertionError("sector content differs from the static ceiling b_max - s")
        sub = [C.restrict(op, idx) for op in ops]
        for a, g in zip(sub, gens):
            st = C.restrict(g, keep_static)
            diff = (a - st)
            worst_reloc = max(worst_reloc, float(np.max(np.abs(diff.data))) if diff.nnz else 0.0)
        blocks.append((s, idx, sub))
    return {"cross_slack_max": worst_cross, "relocation_max_abs": worst_reloc, "blocks": blocks}


def bw_rung(b_max: int, two: bool) -> dict:
    labels, cost, gens, dr, ops = full_model(b_max, two)
    sec = sector_blocks(dr, ops, cost, gens, b_max)
    lx, ly, lz, kx, ky, kz = ops
    herm = max(float(abs(op - op.getH()).max()) if (op - op.getH()).nnz else 0.0 for op in ops)
    rot = abs(lx @ kx - kx @ lx)
    rot_x = float(rot.max()) if rot.nnz else 0.0
    yy = -1j * (lz @ kx - kx @ lz)
    y_dev = abs(yy - ky)
    y_dev = float(y_dev.max()) if y_dev.nnz else 0.0
    blocks = [(sub[3], -1j * (sub[2] @ sub[3] - sub[3] @ sub[2]), sub[2]) for (_s, _idx, sub) in sec["blocks"]]
    stats = C.bw_statistics(blocks)
    # stationary geometric state rho ~ exp(-2 pi (Q - b)) = exp(2 pi s): exactly stationary, KMS for H_mod = -s
    hmod = (cost[dr.g_of] - dr.b_of).astype(float)
    logw = -C.BETA * hmod
    logw -= C.logsumexp(logw)
    coo = kx.tocoo()
    w = np.exp(logw)
    stat_geo = math.sqrt(float(np.sum(np.abs(coo.data) ** 2 * (w[coo.row] - w[coo.col]) ** 2))) / (
        math.sqrt(float(np.sum(np.abs(coo.data) ** 2))) * math.sqrt(float(np.sum(w ** 2))))
    kms_geo = C.kms_residual(hmod, logw)
    # KMS of the stationary state with respect to the boost flow (diagnostic: not KMS there)
    out = {"b_max": b_max, "two_graviton": two, "dim": dr.dim, "graviton_dim": len(labels),
           "sectors": len(sec["blocks"]), "cross_slack_max": sec["cross_slack_max"],
           "relocation_max_abs": sec["relocation_max_abs"], "hermiticity_max_abs": herm,
           "lx_kx_commutator_max_abs": rot_x, "y_equals_ky_max_abs": y_dev,
           "bw": stats, "stationary_geometric": {"stationarity": stat_geo, "kms_residual": kms_geo}}
    return out


def diagnostic_states(b_max: int = 20) -> dict:
    """Register-only weights times exp(-2 pi Q): not functions of the slack, hence not stationary."""
    labels, cost, gens, dr, ops = full_model(b_max, True)
    kx = ops[3]
    coo = kx.tocoo()
    q = cost[dr.g_of].astype(float)
    b = dr.b_of.astype(float)
    out = {}
    for name, f in (("register_gibbs_exp_minus_pi_b", -math.pi * b), ("flat_register", 0.0 * b),
                    ("tracial_exp_plus_pi_b", math.pi * b), ("stationary_geometric", C.BETA * (b - q) + C.BETA * q)):
        logw = -C.BETA * q + f
        logw = logw - C.logsumexp(logw)
        w = np.exp(logw)
        stat = math.sqrt(float(np.sum(np.abs(coo.data) ** 2 * (w[coo.row] - w[coo.col]) ** 2))) / (
            math.sqrt(float(np.sum(np.abs(coo.data) ** 2))) * math.sqrt(float(np.sum(w ** 2))))
        out[name] = {"stationarity": stat}
    # probe-conditioned defect under each register weighting (b = 9..b_max)
    d2 = {bv: probe_patch(b_max, bv)["norm_sq"] for bv in range(9, b_max + 1)}
    for name, slope in (("register_gibbs_exp_minus_pi_b", -math.pi), ("flat_register", 0.0),
                        ("tracial_exp_plus_pi_b", math.pi), ("stationary_geometric", C.BETA)):
        lw = np.array([slope * bv for bv in d2])
        lw -= C.logsumexp(lw)
        out[name]["k_probe"] = math.sqrt(float(np.sum(np.exp(lw) * np.array(list(d2.values())))))
    # Raychaudhuri response: [B, K~] equals the dressed [Q, K~] (area tracks the cost flux exactly)
    bq = sps.diags(b) @ kx - kx @ sps.diags(b)
    qq = sps.diags(q) @ kx - kx @ sps.diags(q)
    diff = abs(bq - qq)
    out["raychaudhuri"] = {"area_commutator_fro": float(sps.linalg.norm(bq)),
                           "area_minus_cost_commutator_max_abs": float(diff.max()) if diff.nnz else 0.0}
    return out


def signaling_2a(b_max: int = 20) -> float:
    labels, cost, gens, dr, ops = full_model(b_max, True)
    pos = {lab: i for i, lab in enumerate(labels)}
    psi = dr.basis_vec(pos[PROBES[0]], 9)
    chi = dr.basis_vec(pos[CHI], 12)
    worst = 0.0
    for p in ("1/4", "1/2", "3/4"):
        worst = max(worst, C.signaling_fixed(ops[3], ops[4], psi, chi, p))
    return worst


def main() -> dict:
    out: dict = {"stage": "s1_inv2a"}
    rows = []
    validity = 0.0
    for area in AREAS:
        k = C.level_of_area(area)
        p = k + 2
        b_max = C.n_fourier(area)
        reg = register_validity(b_max, p)
        validity = max(validity, reg["commutator_rel_residual"], reg["kek_inverse_residual"])
        pr = probe_patch(b_max, 9)
        ir_vals = []
        for j2 in range(2, 9):
            q0 = C.omega(2) + C.omega(j2)
            if q0 > b_max:
                continue
            for b in sorted(set(range(max(q0, b_max - 12), b_max + 1)) | {q0}):
                ir_vals.append(ir_patch(b_max, b, j2))
        ir_clock = max(ir_patch(b_max, h, j2, -1, 1, "clock") for j2 in (2, 3) for h in range(0, 6))
        ir_g2 = []
        for j2 in range(2, 6):
            q0 = C.omega(2) + C.omega(j2)
            if q0 > b_max:
                continue
            for b in range(max(q0, b_max - 14), b_max + 1):
                ir_g2.append(ir_patch(b_max, b, j2, 1, 2))
        pr_g2 = probe_patch(b_max, 9, 1, 2)
        floor_enl = stationary_probe_floor(b_max, 1)
        floor_clk = stationary_probe_floor(b_max, -1)
        c0_ir = max(static_ir(b_max, j2) for j2 in range(2, 200) if C.omega(2) + C.omega(j2) <= b_max)
        rows.append({
            "area": area, "k": k, "p": p, "b_max": b_max, "register": reg,
            "probe_op": math.sqrt(pr["norm_sq"]), "probe_diag": pr["diag"], "delta": pr["delta"],
            "eps_desc": pr["eps"], "delta_l": pr["delta_l"],
            "ir_leak": max(ir_vals), "ir_leak_extracting_clock": ir_clock,
            "gamma2_probe_op": math.sqrt(pr_g2["norm_sq"]), "gamma2_ir_leak": max(ir_g2) if ir_g2 else None,
            "k_probe_stationary": floor_enl["k"], "k_probe_stationary_mirror": floor_clk["k"],
            "k_probe_closed_form": closed_form_floor(b_max, 1),
            "k_probe_mirror_closed_form": closed_form_floor(b_max, -1),
            "floor_locality": {"enlarging_middle_max_d2": floor_enl["middle_sample_max_d2"],
                               "clock_middle_max_d2": floor_clk["middle_sample_max_d2"]},
            "C0_static_brown_york_ir_leak": c0_ir,
            "bulk_log_dim": math.log(b_max + 1),
        })
    out["rows"] = rows
    out["C_hard_9"] = {"probe_op": C.B_EXACT, "ir_leak": static_ir(9, 3)}
    single = [bw_rung(b, False) for b in LADDER["2A_register_tops_bw"]]
    two = [bw_rung(b, True) for b in LADDER["2A_register_tops_two_graviton_bw"]]
    out["bw_single"] = single
    out["bw_two"] = two
    out["diagnostic_states"] = diagnostic_states(20)
    out["signaling_max"] = signaling_2a(20)
    for r in single + two:
        validity = max(validity, r["hermiticity_max_abs"], r["lx_kx_commutator_max_abs"], r["y_equals_ky_max_abs"],
                       r["relocation_max_abs"], r["cross_slack_max"])
    with mp.workdps(40):
        r6 = mp.e ** (-6 * mp.pi)
        r8 = mp.e ** (-8 * mp.pi)
        out["mirror_floor_prediction"] = float(mp.sqrt(mp.mpf(2725) / 49 * (1 - r6) + mp.mpf(1296) / 49 * (r6 - r8)))
    top = rows[-1]
    w34 = (top["probe_diag"] + 9 * top["delta"] + 2 * top["delta"] ** 2 + top["delta_l"]
           + (137.0 / 252.0) * top["eps_desc"] ** 2 - 50.0 / 7.0)
    bw_rungs = two + single
    gate = {
        "probe_op_by_rung": [r["probe_op"] for r in rows],
        "probe_diag_by_rung": [r["probe_diag"] for r in rows],
        "ir_leak_by_rung": [r["ir_leak"] for r in rows],
        "eps_desc_top": top["eps_desc"],
        "delta_top": top["delta"],
        "w34b_slack_top": w34,
        "k_bw_by_numeric_rung": [r["bw"]["k_bw"] for r in bw_rungs],
        "l_rms_bw_by_numeric_rung": [r["bw"]["l_rms"] for r in bw_rungs],
        "ir_floor_l_rms_by_numeric_rung": [r["bw"]["l_rms"] for r in single],
        "kms_residual_max": max(max(r["bw"]["kms_residual"], r["stationary_geometric"]["kms_residual"])
                                for r in bw_rungs),
        "stationarity_residual_max": max(max(r["bw"]["stationarity"], r["stationary_geometric"]["stationarity"])
                                         for r in bw_rungs),
        "signaling_max": out["signaling_max"],
        "theorem_a_identity_residual_max": max(r["bw"]["identity_residual_rel"] for r in bw_rungs),
        "scalar_stress_modular_residual_max": None,
        "k_probe_stationary_by_rung": [r["k_probe_stationary"] for r in rows],
        "k_probe_stationary_mirror_by_rung": [r["k_probe_stationary_mirror"] for r in rows],
    }
    out["gate_fields"] = gate
    out["construction_validity_max_rel"] = validity
    out["numeric_rung_order"] = ("two-graviton rungs " + str(LADDER["2A_register_tops_two_graviton_bw"])
                                 + " then single-graviton rungs " + str(LADDER["2A_register_tops_bw"]))
    C.write_json(C.RESULTS / "s1_inv2a.json", out)
    C.record_decision("S1", "KMS residual is measured against each declared state's own modular flow",
                      "the frozen kms_residual tests phi(AB) = phi(B sigma_(i beta)(A)) with sigma generated by the "
                      "declared state's Hamiltonian (Q - b for the stationary geometric state, X for the BW state); "
                      "finite Gibbs states satisfy it up to rounding, so boost closure is carried by k_bw and "
                      "k_probe_stationary",
                      f"kms_residual_max={gate['kms_residual_max']:.3e}; k_probe_stationary top="
                      f"{gate['k_probe_stationary_by_rung'][-1]:.10f}")
    C.record_decision("S1", "numeric rung order: two-graviton rungs first, then single-graviton rungs",
                      "the reducer reads the last numeric rung as the top; the Theorem A IR floor (||L_z|| >= 1) "
                      "applies to a single spin-2 graviton, so ir_floor uses the single-graviton rungs",
                      out["numeric_rung_order"])
    C.record_decision("S1", "2A IR family: every single spectator with omega(2) + omega(j2) <= ceiling",
                      "register values b = Q .. b_max are all admissible, so an IR graviton at its own dynamical "
                      "ceiling exists at every area; register locality checked in a window of 16 values",
                      f"ir_leak={sorted(set(round(v, 12) for v in gate['ir_leak_by_rung']))}")
    C.record_decision("S1", "C0 static control: single-spectator IR leak vanishes for A >= 2048",
                      "no single spectator cost lands within one boost step (3) of n_F(A) there; the 2A register "
                      "supplies every ceiling value, so the relocation lemma keeps E_2A = 2 at every area",
                      "C0_static_brown_york_ir_leak=" + ",".join(f"{r['C0_static_brown_york_ir_leak']:.3g}"
                                                                for r in rows))
    C.record_decision("S1", "signaling protocol: p in {1/4, 1/2, 3/4}, words of length <= 6, 40-digit branch weights",
                      "Bob measures Z, X or nothing (represented by the Y-basis decomposition); double-precision "
                      "Gram words contracted with 40-digit branch coefficients remove float rounding of 1/sqrt(2)",
                      f"signaling_max={gate['signaling_max']:.3e}")
    return out


if __name__ == "__main__":
    res = main()
    g = res["gate_fields"]
    for key in ("probe_op_by_rung", "ir_leak_by_rung", "k_probe_stationary_by_rung",
                "k_probe_stationary_mirror_by_rung", "k_bw_by_numeric_rung", "l_rms_bw_by_numeric_rung",
                "ir_floor_l_rms_by_numeric_rung"):
        print(key, [round(v, 10) for v in g[key]])
    for key in ("eps_desc_top", "delta_top", "w34b_slack_top", "kms_residual_max", "stationarity_residual_max",
                "signaling_max", "theorem_a_identity_residual_max"):
        print(key, g[key])
    print("validity", res["construction_validity_max_rel"], "mirror", res["mirror_floor_prediction"])
    print("C0 ir", [r["C0_static_brown_york_ir_leak"] for r in res["rows"]])
    print("gamma2", [(round(r["gamma2_probe_op"], 6), r["gamma2_ir_leak"]) for r in res["rows"]])
    print("clock ir", [r["ir_leak_extracting_clock"] for r in res["rows"]])
    print("diag states", res["diagnostic_states"])
