"""Complete consistent 2-loop threshold flow and unification shooter (Wave 51 Track 1)."""
from __future__ import annotations

from functools import lru_cache
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from model import C, D, HBAR, LHS, LS, M0_SQ, MP, MS, M_PQ_RADIAL, P, V_TRUE, digest
import tensor_rge as tr

# Per-component absolute tolerance vector for complete 67-state integration
def _atol_vec(rtol: float) -> np.ndarray:
    atol = np.full(tr.NSTATE, rtol * 1e-2, dtype=float)
    for nm in tr.TRIL_NAMES:
        atol[tr.IX[nm]] = 1e-16
    for nm in tr.MASS_NAMES:
        atol[tr.IX[nm]] = 1e-8
    for nm in tr.TAD_NAMES:
        atol[tr.IX[nm]] = 1e-8
    return atol


def _inv_alpha(g: np.ndarray) -> np.ndarray:
    return tr.FOURPI / (g * g)


def superk_floor(alpha_u: float) -> float:
    return 1e16 * (2.4 * (alpha_u / 0.04) ** 2) ** 0.25


def _margin_fn(eng: tr.PhaseEngine):
    y_ix = eng.active_yuk_ix
    q_ix = eng.active_quart_ix

    def m(_t, v):
        ma = max(v[0] * v[0], v[1] * v[1], v[2] * v[2]) / tr.FOURPI
        my = max(
            v[tr.IX["yt"]] ** 2 + v[tr.IX["yQ"]] ** 2,
            v[tr.IX["d11"]] ** 2 + v[tr.IX["d12"]] ** 2 + v[tr.IX["d21"]] ** 2 + v[tr.IX["d22"]] ** 2,
            max((v[i] * v[i] for i in y_ix), default=0.0),
        )
        mq = max((abs(v[i]) for i in q_ix), default=0.0)
        return min(1.0 - ma, tr.FOURPI - my, tr.FOURPI - mq)

    m.terminal = True
    m.direction = -1
    return m


class _Diag:
    def __init__(self) -> None:
        self.lH_min = math.inf
        self.lS_min = math.inf
        self.lPQ_min = math.inf
        self.max_alpha = 0.0
        self.max_yuk2 = 0.0
        self.max_quart = 0.0

    def update(self, eng: tr.PhaseEngine, ys: np.ndarray) -> None:
        if ys.ndim == 1:
            ys = ys.reshape(-1, 1)
        self.lH_min = min(self.lH_min, float(np.min(ys[tr.IX["lH"]])))
        if eng.has_S:
            self.lS_min = min(self.lS_min, float(np.min(ys[tr.IX["lS"]])))
        if eng.has_PQ:
            self.lPQ_min = min(self.lPQ_min, float(np.min(ys[tr.IX["lPQ"]])))
        self.max_alpha = max(self.max_alpha, float(np.max(ys[:3] ** 2)) / tr.FOURPI)
        u_norm2 = ys[tr.IX["yt"]] ** 2 + ys[tr.IX["yQ"]] ** 2
        d_norm2 = (
            ys[tr.IX["d11"]] ** 2 + ys[tr.IX["d12"]] ** 2
            + ys[tr.IX["d21"]] ** 2 + ys[tr.IX["d22"]] ** 2
        )
        my = max(float(np.max(u_norm2)), float(np.max(d_norm2)))
        for i in eng.active_yuk_ix:
            my = max(my, float(np.max(ys[i] ** 2)))
        self.max_yuk2 = max(self.max_yuk2, my)
        mq = max((float(np.max(np.abs(ys[i]))) for i in eng.active_quart_ix), default=0.0)
        self.max_quart = max(self.max_quart, mq)


class ThresholdFlow:
    """Piecewise complete 2-loop flow across all C1a-N1 thresholds."""

    def __init__(
        self,
        segments: list,
        diag: _Diag,
        perturbative: bool,
        t_end: float,
        threshold_matching_S: dict | None = None,
    ):
        self.segments = segments
        self.diag = diag
        self.perturbative = perturbative
        self.t_end = t_end
        self.threshold_matching_S = threshold_matching_S

    def state_at(self, t: float) -> tuple[np.ndarray, tuple]:
        for sol, ph in reversed(self.segments):
            if sol.t[0] - 1e-12 <= t <= sol.t[-1] + 1e-12:
                return sol.sol(t).copy(), ph
        raise ValueError(f"scale t={t} outside integrated range")


def active_state(flow: ThresholdFlow, mass: float) -> dict[str, float]:
    """Return above-threshold coupling dictionary at mu = mass."""
    x, _ = flow.state_at(math.log(mass))
    return dict(zip(tr.NAMES, map(float, x), strict=True))


def _apply_threshold(
    kind: str,
    ph: list,
    x: np.ndarray,
    *,
    m_d: float,
    y_mix: float,
    fa: float,
    kh: float,
    include_relevant: bool,
    sin_delta: float,
    m_phi1: float,
    m_phi2: float,
) -> dict | None:
    tm_out = None
    if kind == "S":
        tm_out = tr.singlet_threshold_matching(float(x[tr.IX["lH"]]), LHS, LS, MS, C, D)
        x[tr.IX["lH"]] += tm_out["delta_lambda_H_tree"] + tm_out["delta_lambda_H_1loop"]
        x[tr.IX["lHS"]] = LHS
        x[tr.IX["lS"]] = LS
        if include_relevant:
            mh = tr.HIGGS + tr.HIGGS_SIG * kh
            x[tr.IX["mu3"]] = C
            x[tr.IX["muHS"]] = D
            x[tr.IX["mS2"]] = -tm_out["m0_sq_GeV2"]
            x[tr.IX["mH2"]] = (
                -0.5 * LHS * V_TRUE ** 2 - D * V_TRUE - 0.5 * mh * mh + tm_out["delta_mH2_1loop"]
            )
            x[tr.IX["tS"]] = 0.0
        ph[0] = True
    elif kind == "D":
        ph[1] = 2
        # D_{2R}^c rotates into d_{rot}^c; D_{1R}^c stays explicit to carry the shared PQ portal!
        x[tr.IX["d11"]] = math.hypot(float(x[tr.IX["d11"]]), y_mix)
        x[tr.IX["d12"]] = y_mix
    elif kind == "Q":
        ph[2] = 2
        x[tr.IX["yQ"]] = math.sqrt(2.0) * y_mix
    elif kind == "PQ":
        ph[3] = True
        x[tr.IX["yPQ"]] = math.sqrt(2.0) * m_d / fa
        x[tr.IX["lPQ"]] = float(P["lambda_PQ"])
        if include_relevant:
            x[tr.IX["mP2"]] = -float(P["lambda_PQ"]) * fa * fa
    elif kind == "PHI1":
        ph[4] = True
        x[tr.IX["yu1_r"]] = float(P["y_u_Phi"][0])
        x[tr.IX["yn1_r"]] = float(P["y_nu_Phi"][0])
        x[tr.IX["lP1"]] = float(P["lambda_Phi_init"][0])
        if include_relevant:
            x[tr.IX["mP12"]] = m_phi1 * m_phi1
    elif kind == "PHI2":
        ph[5] = True
        delta_cp = math.asin(sin_delta)
        x[tr.IX["yu2_r"]] = float(P["y_u_Phi"][1])
        x[tr.IX["yn2_r"]] = float(P["y_nu_Phi"][1]) * math.cos(delta_cp)
        x[tr.IX["yn2_i"]] = float(P["y_nu_Phi"][1]) * math.sin(delta_cp)
        x[tr.IX["lP2"]] = float(P["lambda_Phi_init"][1])
        if include_relevant:
            x[tr.IX["mP22"]] = m_phi2 * m_phi2
    elif kind == "CHECKPOINT":
        pass
    else:
        raise ValueError(f"Unknown threshold {kind}")
    return tm_out


def _integrate_piecewise(
    x_start: np.ndarray,
    t_start: float,
    t_end: float,
    ph_start: list,
    events: list[tuple[float, str]],
    *,
    m_d: float,
    y_mix: float,
    fa: float,
    kh: float,
    include_relevant: bool,
    rtol: float,
    samples: int,
    sin_delta: float,
    m_phi1: float,
    m_phi2: float,
    base_segments: list | None = None,
    base_diag: _Diag | None = None,
    base_tm: dict | None = None,
    compute_diag: bool = True,
) -> ThresholdFlow:
    segments = list(base_segments) if base_segments else []
    diag = _Diag()
    if base_diag is not None:
        diag.lH_min = base_diag.lH_min
        diag.lS_min = base_diag.lS_min
        diag.lPQ_min = base_diag.lPQ_min
        diag.max_alpha = base_diag.max_alpha
        diag.max_yuk2 = base_diag.max_yuk2
        diag.max_quart = base_diag.max_quart

    ph = list(ph_start)
    x = x_start.copy()
    t = t_start
    atol = _atol_vec(rtol)
    tm_s = base_tm
    perturbative = True

    def _run_seg(t_a: float, t_b: float) -> bool:
        nonlocal x, t
        eng = tr.get_engine(tuple(ph), include_relevant=include_relevant)
        mfn = _margin_fn(eng)
        if mfn(t_a, x) <= 0.0:
            return False
        need_dense = compute_diag or (t_b >= math.log(1e12))
        with np.errstate(over="ignore", invalid="ignore"):
            sol = solve_ivp(
                eng.rhs, (t_a, t_b), x, method="DOP853",
                rtol=rtol, atol=atol, dense_output=need_dense, events=mfn,
            )
        if not sol.success or len(sol.t) < 2:
            return False
        segments.append((sol, tuple(ph)))
        if compute_diag:
            ts = np.linspace(sol.t[0], sol.t[-1], samples)
            diag.update(eng, sol.sol(ts))
        x = sol.y[:, -1].copy()
        if compute_diag:
            diag.update(eng, x)
        t = float(sol.t[-1])
        return sol.status != 1

    for te, kind in events:
        if te > t_end:
            break
        if te > t + 1e-12:
            if not _run_seg(t, te):
                perturbative = False
                break
        tm_res = _apply_threshold(
            kind, ph, x,
            m_d=m_d, y_mix=y_mix, fa=fa, kh=kh,
            include_relevant=include_relevant,
            sin_delta=sin_delta, m_phi1=m_phi1, m_phi2=m_phi2,
        )
        if tm_res is not None:
            tm_s = tm_res
        if compute_diag:
            diag.update(tr.get_engine(tuple(ph), include_relevant=include_relevant), x)

    if perturbative and t_end > t + 1e-12:
        if not _run_seg(t, t_end):
            perturbative = False

    perturbative = perturbative and abs(t - t_end) < 1e-9
    return ThresholdFlow(segments, diag, perturbative, t, tm_s)


@lru_cache(maxsize=64)
def _lower_base_flow(kt: float, ks: float, kh: float, include_relevant: bool, rtol: float) -> ThresholdFlow:
    """Cache the SM -> +S flow up to 1e11 GeV (independent of M_D, M_Q, y_mix)."""
    mt, x0 = tr.sm_initial_state(kt, ks, kh)
    x = x0.copy()
    if not include_relevant:
        x[tr.N_DIM4:] = 0.0
    events = [(math.log(MS), "S")]
    return _integrate_piecewise(
        x, math.log(mt), math.log(1e11), [False, 0, 0, False, False, False], events,
        m_d=1e9, y_mix=0.0, fa=float(P["f_a"]), kh=kh,
        include_relevant=include_relevant, rtol=rtol, samples=32,
        sin_delta=float(P["cp_phase_sin_delta_seed"]),
        m_phi1=float(P["M_Phi1"]), m_phi2=float(P["M_Phi2"]),
    )


def run_flow_at_md(
    offsets: tuple[float, float, float],
    m_d: float,
    *,
    r_qd: float | None = None,
    y_mix: float | None = None,
    fa: float | None = None,
    m_phi1: float | None = None,
    m_phi2: float | None = None,
    include_relevant: bool = False,
    rtol: float = 1e-10,
    samples: int = 48,
    sin_delta: float | None = None,
    t_end: float | None = None,
    checkpoint_t: float | None = None,
    compute_diag: bool = True,
) -> ThresholdFlow:
    """Run complete 2-loop flow from m_t to exp(t_end) (default M_P) at fixed M_D and M_Q = r_QD * M_D."""
    kt, ks, kh = offsets
    r_qd = float(P["r_QD"]) if r_qd is None else float(r_qd)
    y_mix = float(P["y_mix"]) if y_mix is None else float(y_mix)
    fa = float(P["f_a"]) if fa is None else float(fa)
    m_phi1 = float(P["M_Phi1"]) if m_phi1 is None else float(m_phi1)
    m_phi2 = float(P["M_Phi2"]) if m_phi2 is None else float(m_phi2)
    sin_delta = float(P["cp_phase_sin_delta_seed"]) if sin_delta is None else float(sin_delta)
    t_stop = math.log(MP) if t_end is None else float(t_end)

    m_q = r_qd * m_d
    m_pq = math.sqrt(2.0 * float(P["lambda_PQ"])) * fa
    t_vl = math.log(min(m_d, m_q))
    base = _lower_base_flow(kt, ks, kh, include_relevant, rtol)

    # Extract exact state just below min(M_D, M_Q) from cached base flow
    x_vl, ph_vl = base.state_at(t_vl)
    # Build sub-diagnostics strictly up to t_vl
    sub_segs = []
    sub_diag = _Diag()
    if compute_diag:
        for sol, ph in base.segments:
            if sol.t[0] >= t_vl - 1e-12:
                break
            eng = tr.get_engine(ph, include_relevant=include_relevant)
            t_hi = min(float(sol.t[-1]), t_vl)
            ts = np.linspace(float(sol.t[0]), t_hi, max(16, samples // 2))
            sub_diag.update(eng, sol.sol(ts))
            if sol.t[-1] <= t_vl + 1e-12:
                sub_segs.append((sol, ph))
            else:
                sub_segs.append((_ClippedSol(sol, float(sol.t[0]), t_vl), ph))

    ev_list = [
        (math.log(m_d), "D"),
        (math.log(m_q), "Q"),
        (math.log(m_phi1), "PHI1"),
        (math.log(m_pq), "PQ"),
        (math.log(m_phi2), "PHI2"),
    ]
    if checkpoint_t is not None and checkpoint_t < t_stop - 1e-9:
        ev_list.append((float(checkpoint_t), "CHECKPOINT"))
    upper_events = sorted(ev_list, key=lambda e: e[0])

    return _integrate_piecewise(
        x_vl, t_vl, t_stop, list(ph_vl), upper_events,
        m_d=m_d, y_mix=y_mix, fa=fa, kh=kh,
        include_relevant=include_relevant, rtol=rtol, samples=samples,
        sin_delta=sin_delta, m_phi1=m_phi1, m_phi2=m_phi2,
        base_segments=sub_segs, base_diag=sub_diag, base_tm=base.threshold_matching_S,
        compute_diag=compute_diag,
    )


class _ClippedSol:
    """Thin view restricting dense-output query interval to [t0, t1]."""

    def __init__(self, sol, t0: float, t1: float):
        self._sol = sol
        self.t = np.array([t0, t1], dtype=float)

    def sol(self, t):
        return self._sol.sol(t)


def _find_crossing(fl: ThresholdFlow) -> tuple[float, float] | None:
    """Locate exact 1/alpha_1 = 1/alpha_2 crossing; return (1/alpha_1 - 1/alpha_3, t_U)."""
    for sol, _ph in fl.segments:
        if sol.t[-1] < math.log(1e12):
            continue
        ts = np.linspace(float(sol.t[0]), float(sol.t[-1]), 32)
        gs = sol.sol(ts)
        d12 = _inv_alpha(gs[0]) - _inv_alpha(gs[1])
        for i in range(len(ts) - 1):
            if d12[i] == 0.0 or d12[i] * d12[i + 1] < 0.0:
                fn = lambda tt, s=sol: float(_inv_alpha(s.sol(tt)[0:1])[0] - _inv_alpha(s.sol(tt)[1:2])[0])  # noqa: E731
                tc = brentq(fn, float(ts[i]), float(ts[i + 1]), xtol=1e-13, rtol=1e-15)
                gc = sol.sol(tc)
                ia = _inv_alpha(gc[:3])
                return float(ia[0] - ia[2]), float(tc)
    return None


def solve(
    offsets: tuple[float, float, float] = (0, 0, 0),
    *,
    r_qd: float | None = None,
    y_mix: float | None = None,
    fa: float | None = None,
    m_phi1: float | None = None,
    m_phi2: float | None = None,
    include_relevant: bool = False,
    rtol: float = 1e-10,
    sin_delta: float | None = None,
    md_seed: float | None = None,
) -> tuple[dict, ThresholdFlow | None]:
    """Shoot M_D (with M_Q = r_QD * M_D) for exact complete 2-loop gauge unification."""
    r_qd = float(P["r_QD"]) if r_qd is None else float(r_qd)
    y_mix = float(P["y_mix"]) if y_mix is None else float(y_mix)
    fa = float(P["f_a"]) if fa is None else float(fa)
    m_phi1 = float(P["M_Phi1"]) if m_phi1 is None else float(m_phi1)
    m_phi2 = float(P["M_Phi2"]) if m_phi2 is None else float(m_phi2)

    # Calibrated 2-loop scaling seed around canonical C1a-N1 point (M_D ~ 6.086e8 at r_QD=4)
    if md_seed is None:
        md_seed = (
            6.086e8
            * ((r_qd / 4.0) ** -1.54)
            * ((m_phi1 / 4.0e10) ** -0.20)
            * math.exp(-0.105 * offsets[1])
        )
    t_shoot_end = math.log(1.0e17)

    def eval_mismatch(ln_md: float) -> float | None:
        fl = run_flow_at_md(
            offsets, math.exp(ln_md),
            r_qd=r_qd, y_mix=y_mix, fa=fa, m_phi1=m_phi1, m_phi2=m_phi2,
            include_relevant=include_relevant, rtol=rtol, samples=8,
            sin_delta=sin_delta, t_end=t_shoot_end, compute_diag=False,
        )
        if not fl.perturbative:
            return None
        cr = _find_crossing(fl)
        return None if cr is None else cr[0]

    # Fast 2-point tight bracket around calibrated seed, with automatic broad fallbacks
    lo_hi = None
    f_lo_hi = None
    z_a = math.log(max(2e7, md_seed * 0.78))
    z_b = math.log(min(5e10, md_seed * 1.28))
    fa_val = eval_mismatch(z_a)
    fb_val = eval_mismatch(z_b)
    if fa_val is not None and fb_val is not None and fa_val * fb_val <= 0.0:
        lo_hi = (z_a, z_b)
        f_lo_hi = (fa_val, fb_val)
    else:
        for grid in (
            np.linspace(math.log(max(2e7, md_seed * 0.25)), math.log(min(5e10, md_seed * 4.0)), 6),
            np.linspace(math.log(2e7), math.log(5e10), 16),
        ):
            prev = None
            for z in grid:
                mval = eval_mismatch(float(z))
                if mval is None:
                    prev = None
                    continue
                if prev is not None and prev[1] * mval <= 0.0:
                    lo_hi = (prev[0], float(z))
                    f_lo_hi = (prev[1], mval)
                    break
                prev = (float(z), mval)
            if lo_hi is not None:
                break

    if lo_hi is None:
        return {
            "offsets": list(offsets), "M_U": None, "M_D": None, "M_Q": None,
            "reason": "unification root not bracketed",
        }, None

    cache_val = {lo_hi[0]: f_lo_hi[0], lo_hi[1]: f_lo_hi[1]}

    def f_root(z: float) -> float:
        if z in cache_val:
            return cache_val[z]
        val = eval_mismatch(z)
        if val is None:
            raise ValueError("crossing lost")
        cache_val[z] = val
        return val

    z_star = brentq(f_root, lo_hi[0], lo_hi[1], xtol=1e-13, rtol=1e-14, maxiter=100)
    m_d = math.exp(z_star)
    m_q = r_qd * m_d
    # Use identical checkpoint_t = t_shoot_end so the mesh up to 1e17 GeV matches brentq bit-for-bit!
    fl = run_flow_at_md(
        offsets, m_d,
        r_qd=r_qd, y_mix=y_mix, fa=fa, m_phi1=m_phi1, m_phi2=m_phi2,
        include_relevant=include_relevant, rtol=rtol, samples=48, sin_delta=sin_delta,
        checkpoint_t=t_shoot_end, compute_diag=True,
    )
    cr = _find_crossing(fl)
    if cr is None or not fl.perturbative:
        return {
            "offsets": list(offsets), "M_U": None, "M_D": m_d, "M_Q": m_q,
            "reason": "flow nonperturbative or crossing lost at root",
        }, fl

    _, tu = cr
    x_u, _ = fl.state_at(tu)
    inv_a = _inv_alpha(x_u[:3])
    alpha_u = float(1.0 / inv_a[0])
    residual = float(np.max(np.abs(inv_a - inv_a[0])))
    d = fl.diag

    row = {
        "offsets": [int(offsets[0]), int(offsets[1]), int(offsets[2])],
        "M_U": math.exp(tu),
        "M_D": m_d,
        "M_Q": m_q,
        "r_QD": m_q / m_d,
        "alpha_U": alpha_u,
        "inverse_alpha_residual": residual,
        "proton_proxy_floor_GeV": superk_floor(alpha_u),
        "min_lambda_H": d.lH_min,
        "min_lambda_S": d.lS_min,
        "min_lambda_PQ": d.lPQ_min,
        "max_alpha": d.max_alpha,
        "max_yukawa_squared": d.max_yuk2,
        "max_abs_lambda": d.max_quart,
        "flow_end_GeV": math.exp(fl.t_end),
        "tau_Q_s": 32.0 * math.pi * HBAR / (y_mix ** 2 * m_q),
        "tau_D_s": 16.0 * math.pi * HBAR / (y_mix ** 2 * m_d),
    }
    return row, fl


def box_point(
    offsets: tuple[int, int, int],
    r_qd: float | None = None,
    m_phi1: float | None = None,
    m_phi2: float | None = None,
) -> dict:
    """Worker entrypoint for Spark 2-loop grid sweeps (returns serializable row dict)."""
    row, _ = solve(
        tuple(offsets),
        r_qd=r_qd,
        m_phi1=m_phi1,
        m_phi2=m_phi2,
        include_relevant=False,
        rtol=1e-10,
    )
    return row


def phi1_state_record(fl: ThresholdFlow) -> tuple[dict[str, float], str]:
    """Extract canonical above-threshold Phi_1 state and its SHA-256 binding."""
    st = active_state(fl, float(P["M_Phi1"]))
    rec = {
        "scale_GeV": float(P["M_Phi1"]),
        "g1": st["g1"],
        "g2": st["g2"],
        "g3": st["g3"],
        "gY": math.sqrt(3.0 / 5.0) * st["g1"],
        "y_nu1": math.hypot(st["yn1_r"], st["yn1_i"]),
        "y_u1": math.hypot(st["yu1_r"], st["yu1_i"]),
        "lH": st["lH"],
        "lP1": st["lP1"],
    }
    return rec, digest(rec)
