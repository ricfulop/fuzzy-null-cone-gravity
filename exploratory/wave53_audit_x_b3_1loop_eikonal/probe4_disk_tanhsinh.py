"""Probe 4: Independent 130/160-dps Levin-u 3F2 + nested double-exponential tanh-sinh disk quadrature.

Independently implements:
- 5-point central-gauge kinematics (S, t1=-0.4, t2=-0.3, w=1) and spinor-helicity MHV/anti-MHV amplitudes
- Type-II KLT sine kernel across all five helicity sectors
- Levin u-transform convergence acceleration for 3F2(1) (no PR #108 tail recurrence)
- Nested double-exponential tanh-sinh quadrature (step-halving h -> h/2) on:
    * real contour (depth = 0, adaptive composite tanh-sinh panels for S in {64, 100, 250, 625})
    * displaced contour 1 (peak Im(T) = -0.15i, depth = 1/5, global nested tanh-sinh for S in {64, 100, 250, 625, 1600})
    * displaced contour 2 (peak Im(T) = -0.20i, depth = 4/15, global nested tanh-sinh for S in {64, 100, 250, 625, 1600})
- Fixed-tension controls T = 2 and T = 2 - 0.15i
"""
from dataclasses import dataclass
from itertools import combinations
import math
from time import perf_counter

import mpmath as mp
from mpmath.libmp import from_man_exp, to_fixed

PAIRS = (((0, 1, 2, 3, 4), (1, 0, 3, 2, 4)), ((0, 2, 1, 3, 4), (2, 0, 3, 1, 4)))
UNIVERSE = frozenset(range(4))
P = ((), ())
M = (tuple(UNIVERSE),) * 2
V = ((), (2, 3))
U = (tuple(UNIVERSE), (0, 1))
A = ((0,), (0, 1))
D = ((1, 2, 3), (2, 3))
B = ((1, 2, 3), ())

STATES = {
    "hhhhh": (M, P, M, P, P),
    "hhh_gg": (M, P, U, V, P),
    "hhh_psipsi": (M, P, D, A, P),
    "hh_g_psipsi": (M, P, A, B, V),
    "hh_g_psipsi_central_fermion": (M, P, V, A, B),
}
TRANSFERS = ("-0.4", "-0.3")
WIDTH = 1
MESH_TOLERANCE = 1e-10
FIXED_TENSIONS = {"T=2": ("2", "0"), "T=2-0.15i": ("2", "-0.15")}
CONTOUR_DEPTHS = {
    "real": ("0", 0.0),
    "displaced_015": ("1/5", -0.15),
    "displaced_020": ("4/15", -0.20),
}


def _bracket(a, b):
    return a[0] * b[1] - a[1] * b[0]


def _cycle(order):
    return zip(order, order[1:] + order[:1])


def _switched(order):
    return (order[0], order[2], order[1], order[3], order[4])


def _central_gauge(order):
    for i in range(5):
        rot = order[i:] + order[:i]
        if {rot[4], rot[0]} in ({0, 4}, {2, 4}):
            return rot
    raise ValueError("Missing central-negative cyclic gauge")


def _ym_component(angle, square, legs, side):
    words = [state[side] for state in legs]
    n = len(angle)
    total = sum(len(w) for w in words)
    if total == 4 * n - 8 and total != 8:
        words = [UNIVERSE.difference(w) for w in words]
        spins = square
    else:
        spins = angle
    pairs = [tuple(i for i, w in enumerate(words) if f in w) for f in range(4)]
    if any(len(pair) != 2 for pair in pairs):
        return lambda order: 0
    indices = [i for pair in pairs for i in pair]
    sgn = (-1) ** sum(a > b for a, b in combinations(indices, 2))
    num = sgn * math.prod(_bracket(spins[i], spins[j]) for i, j in pairs)
    return lambda order: num / math.prod(_bracket(spins[i], spins[j]) for i, j in _cycle(order))


def _kinematics(ctx, energy):
    t = ctx.mpf(TRANSFERS[0])
    u = ctx.mpf(TRANSFERS[1])
    kappa = -t - u + ctx.sqrt(t * u)
    s = ctx.mpc(energy, 3 * WIDTH)
    jet = ctx.mpc(ctx.sqrt(kappa * energy), WIDTH)
    rt = ctx.sqrt(s)
    pp, pm = (s - jet + t) / rt, -t / rt
    qp, qm = -u / rt, (s - jet + u) / rt
    cp, cm = (jet - t + u) / rt, (jet - u + t) / rt
    x = ctx.sqrt(pp * pm)
    y = (cp * cm - pp * pm - qp * qm) / (2 * x)
    z = ctx.sqrt(qp * qm - y * y)
    moms = [
        (-rt, 0, 0, 0),
        (pp, pm, x, x),
        (0, -rt, 0, 0),
        (qp, qm, y + ctx.j * z, y - ctx.j * z),
        (cp, cm, -x - y - ctx.j * z, -x - y + ctx.j * z),
    ]
    ang, sq = [], []
    for p, m, tr, br in moms:
        if abs(p) > abs(m):
            r = ctx.sqrt(-p if p == -rt else p)
            ang.append((r, br * r / p))
            sq.append((p / r, tr / r))
        else:
            r = ctx.sqrt(-m if m == -rt else m)
            ang.append((tr * r / m, r))
            sq.append((br / r, m / r))
    inv = tuple(tuple(_bracket(a, c) * _bracket(b, d) for c, d in zip(ang, sq)) for a, b in zip(ang, sq))
    return inv, ang, sq


def _gamma_ratio(ctx, num, den):
    return ctx.exp(ctx.fsum(ctx.loggamma(z) for z in num) - ctx.fsum(ctx.loggamma(z) for z in den))


def _levin_u_3f2(ctx, a, b, c, d, e, order=24, audit=False):
    """Independent Levin u-transform evaluator for 3F2(a, b, c; d, e; 1) with integer-mantissa term stepping."""
    excess = d + e - a - b - c
    if excess.real <= 0:
        raise ArithmeticError("3F2(1) parametric excess is nonpositive")
    p = order + 8 if audit else order
    tol = ctx.mpf("1e-38" if audit else "1e-26")
    n0 = max(120 if not audit else 240, int((2.6 if audit else 1.8) * max(abs(a), abs(b), abs(c), abs(d), abs(e))))

    bits = ctx.prec + 28
    scale = 1 << bits

    def fix(z):
        return to_fixed(ctx.mpf(z.real)._mpf_, bits), to_fixed(ctx.mpf(z.imag)._mpf_, bits)

    def to_mpc(re_i, im_i, exp_i):
        return ctx.make_mpc((from_man_exp(re_i, exp_i), from_man_exp(im_i, exp_i)))

    (a2r, a2i), (a1r, a1i), (a0r, a0i) = fix(a + b + c), fix(a * b + a * c + b * c), fix(a * b * c)
    (b1r, b1i), (b0r, b0i) = fix(d + e), fix(d * e)

    tr, ti, exp_t = scale, 0, 0
    sr = si = 0

    def step_to(n_lo, n_hi, tr_, ti_, exp_, sr_, si_):
        for n in range(n_lo, n_hi):
            if exp_ < 0:
                sr_ += tr_ >> (-exp_)
                si_ += ti_ >> (-exp_)
            else:
                sr_ += tr_ << exp_
                si_ += ti_ << exp_
            nr = ((scale * n + a2r) * n + a1r) * n + a0r
            ni = (a2i * n + a1i) * n + a0i
            dr = ((scale * n + b1r) * n + b0r) * (n + 1)
            di = (b1i * n + b0i) * (n + 1)
            wr = tr_ * nr - ti_ * ni
            wi = tr_ * ni + ti_ * nr
            den = dr * dr + di * di
            tr_ = (wr * dr + wi * di) // den
            ti_ = (wi * dr - wr * di) // den
            sz = max(abs(tr_).bit_length(), abs(ti_).bit_length())
            sh = sz - bits
            if sh < -32:
                tr_ <<= (-sh)
                ti_ <<= (-sh)
                exp_ += sh
            elif sh > 32:
                tr_ >>= sh
                ti_ >>= sh
                exp_ += sh
        return tr_, ti_, exp_, sr_, si_

    def levin_estimate(n_start, tr_, ti_, exp_, sr_, si_):
        tc = to_mpc(tr_, ti_, exp_ - bits)
        sc = to_mpc(sr_, si_, -bits)
        num = ctx.zero
        den = ctx.zero
        for j in range(p + 1):
            sc_j = sc + tc
            nj = n_start + j
            omega = nj * tc
            coeff = ((-1) ** j) * math.comb(p, j) * (nj ** (p - 1))
            w = coeff / omega
            num += w * sc_j
            den += w
            if j < p:
                tc = tc * ((nj + a) * (nj + b) * (nj + c)) / ((nj + 1) * (nj + d) * (nj + e))
                sc = sc_j
        return num / den

    tr, ti, exp_t, sr, si = step_to(0, n0, tr, ti, exp_t, sr, si)
    est1 = levin_estimate(n0, tr, ti, exp_t, sr, si)
    n_cur = int(n0 * 1.45) + p + 4
    tr, ti, exp_t, sr, si = step_to(n0, n_cur, tr, ti, exp_t, sr, si)
    est2 = levin_estimate(n_cur, tr, ti, exp_t, sr, si)
    err = abs(est2 - est1)
    while err > tol * abs(est2):
        if n_cur >= 80000:
            raise ArithmeticError(f"Levin u-transform did not reach tolerance: rel={float(err / abs(est2)):.3e}")
        est1 = est2
        n_next = int(n_cur * 1.6) + p + 4
        tr, ti, exp_t, sr, si = step_to(n_cur, n_next, tr, ti, exp_t, sr, si)
        n_cur = n_next
        est2 = levin_estimate(n_cur, tr, ti, exp_t, sr, si)
        err = abs(est2 - est1)
    return est2, err, n_cur + p


def _open_disk_factors(ctx, v, audit=False):
    a, b, c, d, e = v
    offset, other = e - b - c, d - a - b
    vals, errs, total_terms = [], [], 0
    for shift, pre in ((0, a * c), (1, offset * other)):
        j, k, l = offset + shift, -a + shift, 1 - d
        m, n = 1 - a - b + shift, 1 - c - d + shift
        val, err, n_terms = _levin_u_3f2(ctx, j, k, l, m, n, audit=audit)
        fac = pre * _gamma_ratio(ctx, (k, m - k, l, n - l), (m, n))
        vals.append(fac * val)
        errs.append(abs(fac) * err)
        total_terms += n_terms
    return vals, errs, total_terms


class IndependentDiskEvaluator:
    def __init__(self, energy, dps=130):
        self.ctx = ctx = mp.mp.clone()
        ctx.dps = dps
        self.energy = energy
        self.inv, ang, sq = _kinematics(ctx, energy)
        self.orders = tuple(tuple(_central_gauge(o) for o in pair) for pair in PAIRS)
        builders = [
            tuple(_ym_component(ang, sq, legs, side) for side in (0, 1))
            for legs in STATES.values()
        ]
        self.opened = [
            tuple(
                tuple((ym(o), ym(_switched(o))) for o, ym in zip(pair, side_builders))
                for pair in self.orders
            )
            for side_builders in builders
        ]
        self.nodes = 0
        self.terms = 0
        self.worst_rel_err = ctx.zero

    def evaluate(self, tension, audit=False):
        ctx = self.ctx
        vals = [ctx.zero] * len(STATES)
        errs = [ctx.zero] * len(STATES)
        for i, (left, _) in enumerate(PAIRS):
            a, b, c, d, _ = left
            sine = (tension / ctx.pi) ** 2 * ctx.sinpi(self.inv[a][b] / tension) * ctx.sinpi(self.inv[c][d] / tension)
            factors = [
                _open_disk_factors(
                    ctx,
                    tuple(self.inv[u][w] / tension for u, w in _cycle(o)),
                    audit=audit,
                )
                for o in self.orders[i]
            ]
            self.terms += sum(t for _, _, t in factors)
            for k, opened in enumerate(self.opened):
                lv, rv = [
                    ca * col[0] + cb * col[1]
                    for (ca, cb), (col, _, _) in zip(opened[i], factors)
                ]
                le, re_ = [
                    abs(ca) * err[0] + abs(cb) * err[1]
                    for (ca, cb), (_, err, _) in zip(opened[i], factors)
                ]
                vals[k] += sine * lv * rv
                errs[k] += abs(sine) * (le * abs(rv) + re_ * abs(lv) + le * re_)
        rel = max(e / abs(v) for e, v in zip(errs, vals))
        if rel > ctx.mpf("1e-17"):
            raise ArithmeticError(f"Levin 3F2 error exceeds budget: {float(rel):.3e}")
        self.nodes += 1
        self.worst_rel_err = max(self.worst_rel_err, rel)
        return vals


def _tanh_sinh_nodes(ctx, h, t_max):
    """Return nested tanh-sinh nodes (u, w_base) on (-1, 1) with step h up to |t| <= t_max."""
    n_half = int(math.floor(t_max / float(h)))
    half_pi = ctx.pi / 2
    out = []
    for k in range(-n_half, n_half + 1):
        t = k * h
        sh = ctx.sinh(t)
        ch = ctx.cosh(t)
        arg = half_pi * sh
        u = ctx.tanh(arg)
        c_arg = ctx.cosh(arg)
        wt = h * half_pi * ch / (c_arg * c_arg)
        out.append((k, u, wt))
    return out


def _bump_norm(ctx):
    """Independent tanh-sinh evaluation of N = int_{-1}^1 exp(-1/(1-x^2)) dx."""
    nodes = _tanh_sinh_nodes(ctx, ctx.mpf("0.04"), 1.8)
    total = ctx.zero
    for _, x, w in nodes:
        omx2 = 1 - x * x
        if omx2 > 0:
            total += w * ctx.exp(-1 / omx2)
    return total


def _integrand_at_x(ev, x, depth, normal):
    ctx = ev.ctx
    disp = -ctx.j * depth
    z = x + disp * (1 - x * x)
    omz2 = 1 - z * z
    # Cutoff when bump < 10^{-160} (also guards exact endpoints x = +/-1 of Clenshaw-Curtis)
    if abs(omz2) < ctx.mpf("1e-5") or (1 / omz2).real > 370:
        return [ctx.zero] * len(STATES), False
    tension = (7 + 3 * z) / 4
    measure = (1 - 2 * disp * x) * ctx.exp(-1 / omz2) / normal
    vals = ev.evaluate(tension)
    return [measure * v for v in vals], True


def integrate_global_tanh_sinh(ev, depth, normal, h_init="0.08", t_max=1.75, min_levels=3, max_levels=6):
    """Nested global double-exponential tanh-sinh quadrature on [-1, 1] (displaced contours)."""
    ctx = ev.ctx
    before_nodes, before_terms = ev.nodes, ev.terms
    tol = ctx.mpf(str(MESH_TOLERANCE))
    h = ctx.mpf(h_init)
    half_pi = ctx.pi / 2

    # Level 0: evaluate all integer multiples k * h
    n_half = int(math.floor(t_max / float(h)))
    cache = {}
    level_sums = []
    history = []

    def eval_t(t_mp):
        sh = ctx.sinh(t_mp)
        ch = ctx.cosh(t_mp)
        arg = half_pi * sh
        x = ctx.tanh(arg)
        c_arg = ctx.cosh(arg)
        jac = half_pi * ch / (c_arg * c_arg)
        vals, active = _integrand_at_x(ev, x, depth, normal)
        return [jac * v for v in vals], active

    # Initial grid
    acc = [ctx.zero] * len(STATES)
    active_count = 0
    for k in range(-n_half, n_half + 1):
        vec, act = eval_t(k * h)
        cache[(0, k)] = vec
        if act:
            active_count += 1
            for s_i in range(len(STATES)):
                acc[s_i] += vec[s_i]
    prev_int = [h * v for v in acc]
    level_sums.append((active_count, prev_int))

    for lvl in range(1, max_levels):
        h_new = h / 2
        n_half_new = int(math.floor(t_max / float(h_new)))
        # Only evaluate ODD indices k (even indices were already computed at previous level!)
        odd_acc = [ctx.zero] * len(STATES)
        for k in range(-n_half_new, n_half_new + 1):
            if k % 2 == 0:
                continue
            vec, act = eval_t(k * h_new)
            if act:
                active_count += 1
                for s_i in range(len(STATES)):
                    odd_acc[s_i] += vec[s_i]
        # New integral = 0.5 * prev_int + h_new * odd_acc
        curr_int = [prev_int[s_i] / 2 + h_new * odd_acc[s_i] for s_i in range(len(STATES))]
        drifts = [abs(curr_int[s_i] - prev_int[s_i]) / abs(curr_int[s_i]) for s_i in range(len(STATES))]
        worst = float(max(drifts))
        history.append({
            "level": lvl,
            "step_h": float(h_new),
            "active_nodes": active_count,
            "worst_rel_drift": worst,
        })
        h = h_new
        prev_int = curr_int
        if lvl >= min_levels - 1 and max(drifts) < tol:
            break

    return {
        "amplitudes": dict(zip(STATES, [[float(z.real), float(z.imag)] for z in prev_int])),
        "log_abs": dict(zip(STATES, [float(ctx.log(abs(z))) for z in prev_int])),
        "quadrature_family": "nested_global_tanh_sinh",
        "peak_imag_tension": float(-3 * depth / 4),
        "final_step_h": float(h),
        "evaluated_nodes": ev.nodes - before_nodes,
        "series_terms": ev.terms - before_terms,
        "worst_mesh_drift": worst,
        "sector_drifts": dict(zip(STATES, [float(d) for d in drifts])),
        "mesh_converged": max(drifts) < tol,
        "history": history,
    }


@dataclass
class DEPanel:
    left: object
    right: object
    halves: tuple
    fine: list
    delta: list


def _clenshaw_curtis_mp(ctx, n):
    """High-precision Clenshaw-Curtis nodes and weights on [-1, 1] (n even)."""
    nodes = [ctx.cos(ctx.pi * k / n) for k in range(n + 1)]
    weights = [ctx.zero] * (n + 1)
    w_end = ctx.one / (n * n - 1)
    weights[0] = w_end
    weights[n] = w_end
    for j in range(1, n):
        th = ctx.pi * j / n
        v = ctx.one - ctx.cos(n * th) / (n * n - 1)
        for k in range(1, n // 2):
            v -= 2 * ctx.cos(2 * k * th) / (4 * k * k - 1)
        weights[j] = 2 * v / n
    return nodes, weights


def integrate_adaptive_real_tanh_sinh(ev, normal, max_panels=4096):
    """Adaptive half-panel-reusing Clenshaw-Curtis (N=16, 17 nodes/panel) quadrature on the real contour."""
    ctx = ev.ctx
    before_nodes, before_terms = ev.nodes, ev.terms
    tol = ctx.mpf(str(MESH_TOLERANCE))
    depth = ctx.zero
    cc_order = 16
    nodes_cc, weights_cc = _clenshaw_curtis_mp(ctx, cc_order)
    zero_vec = [ctx.zero] * len(STATES)
    point_cache = {}

    def eval_cached(x_val):
        key = ctx.nstr(x_val, 35)
        hit = point_cache.get(key)
        if hit is None:
            vals, _ = _integrand_at_x(ev, x_val, depth, normal)
            point_cache[key] = vals
            return vals
        return hit

    def cell(lo, hi):
        min_abs = min(abs(lo), abs(hi)) if lo * hi > 0 else ctx.zero
        if min_abs > ctx.mpf("0.9987"):
            return list(zero_vec)
        mid = (lo + hi) / 2
        half = (hi - lo) / 2
        acc = [ctx.zero] * len(STATES)
        for u, wt in zip(nodes_cc, weights_cc):
            vals = eval_cached(mid + half * u)
            fac = half * wt
            for s_i in range(len(STATES)):
                acc[s_i] += fac * vals[s_i]
        return acc

    def compare_panel(lo, hi, coarse=None):
        if coarse is None:
            coarse = cell(lo, hi)
        mid = (lo + hi) / 2
        left_h = cell(lo, mid)
        right_h = cell(mid, hi)
        fine = [a + b for a, b in zip(left_h, right_h)]
        delta = [b - a for a, b in zip(coarse, fine)]
        return DEPanel(lo, hi, (left_h, right_h), fine, delta)

    initial = max(6, math.ceil(3 * ev.energy / 36))
    ends = [(4 / (1 - ctx.mpf(3) * i / (5 * initial)) - 7) / 3 for i in range(initial + 1)]
    panels = [compare_panel(a, b) for a, b in zip(ends, ends[1:])]
    history = []

    while True:
        total = [ctx.fsum(p.fine[s_i] for p in panels) for s_i in range(len(STATES))]
        scales = [abs(v) for v in total]
        local_sum_drifts = [
            ctx.fsum(abs(p.delta[s_i]) for p in panels) / scales[s_i]
            for s_i in range(len(STATES))
        ]
        signed_drifts = [
            abs(ctx.fsum(p.delta[s_i] for p in panels)) / scales[s_i]
            for s_i in range(len(STATES))
        ]
        worst = float(max(local_sum_drifts))
        history.append({"panels": len(panels), "worst_local_sum_drift": worst})
        if max(local_sum_drifts) < tol or len(panels) >= max_panels:
            break

        priorities = sorted(
            ((max(abs(p.delta[s_i]) / scales[s_i] for s_i in range(len(STATES))), idx)
             for idx, p in enumerate(panels)),
            reverse=True,
        )
        score_sum = ctx.fsum(pr for pr, _ in priorities)
        selected = set()
        acc_pr = ctx.zero
        for pr, idx in priorities:
            selected.add(idx)
            acc_pr += pr
            if acc_pr >= score_sum / 2 or len(selected) >= max_panels - len(panels):
                break
        next_panels = []
        for idx, p in enumerate(panels):
            if idx in selected:
                mid = (p.left + p.right) / 2
                next_panels.append(compare_panel(p.left, mid, p.halves[0]))
                next_panels.append(compare_panel(mid, p.right, p.halves[1]))
            else:
                next_panels.append(p)
        panels = next_panels

    return {
        "amplitudes": dict(zip(STATES, [[float(z.real), float(z.imag)] for z in total])),
        "log_abs": dict(zip(STATES, [float(ctx.log(abs(z))) for z in total])),
        "quadrature_family": "adaptive_clenshaw_curtis_17_half_panel_reuse",
        "peak_imag_tension": 0.0,
        "panel_count": len(panels),
        "coarse_nodes_per_panel": cc_order + 1,
        "fine_nodes_per_panel": 2 * cc_order + 1,
        "evaluated_nodes": ev.nodes - before_nodes,
        "series_terms": ev.terms - before_terms,
        "local_sum_mesh_drift": dict(zip(STATES, [float(d) for d in local_sum_drifts])),
        "signed_mesh_drift": dict(zip(STATES, [float(d) for d in signed_drifts])),
        "worst_mesh_drift": worst,
        "mesh_converged": max(local_sum_drifts) < tol,
        "history": history,
    }


def run_disk_energy(energy, include_real=True):
    """Evaluate fixed controls + real & displaced (-0.15i, -0.20i) tanh-sinh integrals at energy S."""
    t0 = perf_counter()
    dps = 160 if energy >= 1000 else 130
    ev = IndependentDiskEvaluator(energy, dps=dps)
    ctx = ev.ctx
    normal = _bump_norm(ctx)

    fixed = {}
    for name, (re_s, im_s) in FIXED_TENSIONS.items():
        T = ctx.mpc(re_s, im_s)
        amp = ev.evaluate(T, audit=False)
        wit = ev.evaluate(T, audit=True)
        cc = max(abs(a / b - 1) for a, b in zip(amp, wit))
        if cc > ctx.mpf("1e-17"):
            raise ArithmeticError(f"Fixed-tension Levin audit mismatch: {float(cc):.3e}")
        fixed[name] = {
            "amplitudes": dict(zip(STATES, [[float(z.real), float(z.imag)] for z in wit])),
            "log_abs": dict(zip(STATES, [float(ctx.log(abs(z))) for z in wit])),
            "cutoff_crosscheck": float(cc),
        }

    contours = {}
    if include_real:
        contours["real"] = integrate_adaptive_real_tanh_sinh(ev, normal)
    h_init = "0.04" if energy >= 1000 else "0.08"
    max_lvls = 6 if energy >= 1000 else 5
    contours["displaced_015"] = integrate_global_tanh_sinh(ev, ctx.mpf(1) / 5, normal, h_init=h_init, max_levels=max_lvls)
    contours["displaced_020"] = integrate_global_tanh_sinh(ev, ctx.mpf(4) / 15, normal, h_init=h_init, max_levels=max_lvls)

    def rel_diff_pair(c1, c2):
        return {
            sec: abs(complex(*contours[c1]["amplitudes"][sec]) / complex(*contours[c2]["amplitudes"][sec]) - 1.0)
            for sec in STATES
        }

    pair_diffs = {"displaced_015_vs_020": rel_diff_pair("displaced_015", "displaced_020")}
    if include_real:
        pair_diffs["real_vs_displaced_015"] = rel_diff_pair("real", "displaced_015")
        pair_diffs["real_vs_displaced_020"] = rel_diff_pair("real", "displaced_020")

    return {
        "energy": energy,
        "dps": dps,
        "include_real": include_real,
        "contours": contours,
        "fixed": fixed,
        "pair_relative_contour_differences": pair_diffs,
        "max_contour_difference": max(max(d.values()) for d in pair_diffs.values()),
        "worst_mesh_drift": max(c["worst_mesh_drift"] for c in contours.values()),
        "mesh_converged": all(c["mesh_converged"] for c in contours.values()),
        "worst_solver_rel_err": float(ev.worst_rel_err),
        "total_evaluated_nodes": ev.nodes,
        "total_series_terms": ev.terms,
        "wall_seconds": perf_counter() - t0,
    }
