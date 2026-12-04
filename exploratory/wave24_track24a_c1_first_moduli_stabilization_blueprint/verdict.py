"""Frozen verdict code for Track 24A (erratum 51 A01).

Every gate grade that has a number is computed here from that number, and every
verdict is computed here from the per-gate grades.  Thresholds are read from
design_gate.json so the code and the frozen file cannot drift apart.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
GATES = ("G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8")
GRADES = ("PASS", "CONDITIONAL", "FAIL", "OPEN")
VERDICTS = ("GO", "HOLD", "NO-GO (scoped)")
EPS_KEYS = ("alpha_prime", "higher_instanton", "warping", "loop")


def load_gate() -> dict:
    return json.loads((HERE / "design_gate.json").read_text())


def load_rubric() -> dict:
    return json.loads((HERE / "rubric.json").read_text())


_GATE = load_gate()
_TH = {g: _GATE["gates"][g].get("thresholds", {}) for g in GATES}


# ---------------------------------------------------------------- G1-G4 grading
def grade_g1(g_s):
    """G1 from the string coupling at the vacuum (None = not fixed)."""
    if g_s is None:
        return "OPEN"
    th = _TH["G1"]
    if g_s >= th["fail_min"]:
        return "FAIL"
    if g_s <= th["pass_max"]:
        return "PASS"
    return "CONDITIONAL"


def grade_g2(t_min_str, series_route, eps):
    """G2 from the smallest string-frame curve volume, the series route and the
    four correction ratios (None = not computed)."""
    th = _TH["G2"]
    if series_route not in ("none", "computed_convergent", "computed_divergent"):
        raise ValueError(f"bad series_route {series_route!r}")
    if set(eps) != set(EPS_KEYS):
        raise ValueError(f"eps keys must be {EPS_KEYS}")
    if t_min_str is None and series_route == "none":
        return "OPEN"
    computed = [v for v in eps.values() if v is not None]
    if any(v > th["eps_fail_min"] for v in computed):
        return "FAIL"
    if series_route == "computed_divergent":
        return "FAIL"
    stretched = t_min_str is not None and t_min_str >= th["unit_stretch_t_min"]
    if not stretched and series_route != "computed_convergent":
        return "FAIL"
    if len(computed) == len(EPS_KEYS) and max(computed) <= th["eps_pass_max"]:
        return "PASS"
    return "CONDITIONAL"


def grade_g3(budget_margin, all_tadpoles_checked):
    if budget_margin is None:
        return "OPEN"
    if budget_margin < _TH["G3"]["margin_min"]:
        return "FAIL"
    return "PASS" if all_tadpoles_checked else "CONDITIONAL"


SECTOR_STATUS = ("computed", "mechanism_named", "flat_unlifted", "unknown")


def grade_g4(sectors):
    """sectors: {name: {"status": ..., "min_eig": float|None}}."""
    if not sectors:
        return "OPEN"
    for s in sectors.values():
        if s["status"] not in SECTOR_STATUS:
            raise ValueError(f"bad sector status {s['status']!r}")
    bound = _TH["G4"]["min_eig_pass_strictly_above"]
    for s in sectors.values():
        if s["status"] == "flat_unlifted":
            return "FAIL"
        if s["status"] == "computed" and (s["min_eig"] is None or s["min_eig"] <= bound):
            if s["min_eig"] is None:
                raise ValueError("computed sector needs min_eig")
            return "FAIL"
    statuses = [s["status"] for s in sectors.values()]
    if "computed" not in statuses or "unknown" in statuses:
        return "OPEN"
    if all(st == "computed" for st in statuses):
        return "PASS"
    return "CONDITIONAL"


# ---------------------------------------------------------------- verdicts
def verdict_for_grades(grades: dict, missing: dict | None = None):
    """Return (verdict, named_computation) from the eight gate grades.

    missing: optional {gate: text} naming the missing computation of each
    CONDITIONAL / OPEN / FAIL grade.  The named computation of a HOLD is the
    first OPEN item in G1..G5, else the first FAILing gate in G6..G8.
    """
    missing = missing or {}
    if set(grades) != set(GATES):
        raise ValueError("grades must cover G1..G8")
    for g, v in grades.items():
        if v not in GRADES:
            raise ValueError(f"bad grade {v!r} for {g}")
    core = GATES[:5]
    down = GATES[5:]
    if any(grades[g] == "FAIL" for g in core):
        first = next(g for g in core if grades[g] == "FAIL")
        return "NO-GO (scoped)", f"{first} FAIL: {missing.get(first, '')}".strip()
    if all(grades[g] in ("PASS", "CONDITIONAL") for g in core) and not any(
        grades[g] == "FAIL" for g in down
    ):
        firstc = next((g for g in GATES if grades[g] in ("CONDITIONAL", "OPEN")), None)
        named = f"{firstc}: {missing.get(firstc, '')}".strip() if firstc else ""
        return "GO", named
    firsto = next((g for g in core if grades[g] == "OPEN"), None)
    if firsto is None:
        firsto = next(g for g in down if grades[g] == "FAIL")
    return "HOLD", f"{firsto}: {missing.get(firsto, '')}".strip()


_ORDER = {"GO": 0, "HOLD": 1, "NO-GO (scoped)": 2}


def mechanism_verdict(verdicts):
    """Best candidate verdict in a family (GO > HOLD > NO-GO)."""
    vs = list(verdicts)
    if not vs:
        raise ValueError("empty family")
    return min(vs, key=lambda v: _ORDER[v])


def weighted_score(grades: dict) -> int:
    rub = load_rubric()
    return sum(rub["gate_weights"][g] * rub["grade_points"][grades[g]] for g in GATES)


def rank_key(cid: str, grades: dict):
    v, _ = verdict_for_grades(grades)
    return (_ORDER[v], -weighted_score(grades), cid)


# ---------------------------------------------------------------- KKLT toy (controls)
ZETA3 = 1.2020569031595942


def kklt_single_modulus(W0, A, c, g_s, kappa, chi, Q_D3, N_flux, dps=60):
    """Single-modulus KKLT, K = -3 ln(T + Tbar), W = W0 + A exp(-2 pi T / c).

    Returns the SUSY AdS point, its full (sigma, theta) Hessian and the G1-G4
    inputs.  Geometry: V = kappa t^3 / 6, tau = kappa t^2 / 2 (Einstein frame
    tau_E = Re T); string frame tau_str = g_s tau_E.
    """
    mp.mp.dps = dps
    W0m, Am, a = mp.mpf(W0), mp.mpf(A), 2 * mp.pi / mp.mpf(c)

    def susy(s):  # D_T W = 0 on the real line, theta = 0
        return -a * Am * mp.e ** (-a * s) - mp.mpf(3) / (2 * s) * (W0m + Am * mp.e ** (-a * s))

    x0 = mp.log(abs(Am / W0m)) / a
    sigma = mp.findroot(susy, x0)

    def W(T):
        return W0m + Am * mp.e ** (-a * T)

    def V(s, th):
        T = mp.mpc(s, th)
        K = -3 * mp.log(2 * s)
        KT = -mp.mpf(3) / (2 * s)
        Kinv = (2 * s) ** 2 / 3
        DW = -a * Am * mp.e ** (-a * T) + KT * W(T)
        return mp.e ** K * (Kinv * abs(DW) ** 2 - 3 * abs(W(T)) ** 2)

    V0 = V(sigma, mp.mpf(0))
    h = sigma * mp.mpf(10) ** -12
    f = lambda s, th: V(s, th) / abs(V0)  # noqa: E731
    fss = (f(sigma + h, 0) - 2 * f(sigma, 0) + f(sigma - h, 0)) / h**2
    ftt = (f(sigma, h) - 2 * f(sigma, 0) + f(sigma, -h)) / h**2
    fst = (f(sigma + h, h) - f(sigma + h, -h) - f(sigma - h, h) + f(sigma - h, -h)) / (4 * h**2)
    tr, det = fss + ftt, fss * ftt - fst**2
    disc = mp.sqrt(max(tr**2 - 4 * det, mp.mpf(0)))
    eig = sorted([float((tr - disc) / 2), float((tr + disc) / 2)])
    # first derivatives (critical-point check)
    fs = (f(sigma + h, 0) - f(sigma - h, 0)) / (2 * h)

    tau_E = float(sigma)
    tau_str = g_s * tau_E
    t_str = math.sqrt(2.0 * tau_str / kappa)
    V_str = kappa * t_str**3 / 6.0
    t_E = t_str / math.sqrt(g_s)
    V_E = V_str / g_s**1.5
    eps = {
        "alpha_prime": ZETA3 * abs(chi) / (4.0 * (2 * math.pi) ** 3) / V_str,
        "higher_instanton": float(mp.e ** (-a * sigma)),
        "warping": g_s * abs(Q_D3) / V_str ** (2.0 / 3.0),
        "loop": g_s * t_E / V_E,
    }
    m32_over_MP = math.sqrt(abs(float(V0)) / 3.0)
    sectors = {"kahler": {"status": "computed", "min_eig": eig[0]}}
    return {
        "sigma": tau_E,
        "a_sigma": float(a * sigma),
        "V0": float(V0),
        "grad_check": float(fs),
        "hessian_eigs_over_absV0": eig,
        "tau_str": tau_str,
        "t_min_str": t_str,
        "V_str": V_str,
        "V_E": V_E,
        "eps": eps,
        "budget_margin": Q_D3 - N_flux,
        "m32_over_MP": m32_over_MP,
        "sectors": sectors,
        "grades": {
            "G1": grade_g1(g_s),
            "G2": grade_g2(t_str, "none", eps),
            "G3": grade_g3(Q_D3 - N_flux, True),
            "G4": grade_g4(sectors),
        },
    }


def dp5_model_I_grade(g_s, tau_str, kappa):
    """Negative control: erratum 51 numbers, no alpha'-complete series."""
    t = math.sqrt(2.0 * tau_str / kappa)
    eps = {k: None for k in EPS_KEYS}
    return {"t_min_str": t, "G1": grade_g1(g_s), "G2": grade_g2(t, "none", eps)}


def controls():
    rc = _GATE["reachability_controls"]
    pos = kklt_single_modulus(**rc["positive_kklt_toy"]["inputs"])
    neg_w0 = kklt_single_modulus(**rc["negative_kklt_W0_order_one"]["inputs"])
    neg_dp5 = [dp5_model_I_grade(**x) for x in rc["negative_dp5_model_I"]["inputs"]]
    full = lambda g4: {**g4, "G5": "PASS", "G6": "PASS", "G7": "PASS", "G8": "PASS"}  # noqa: E731
    out = {
        "positive_kklt_toy": {**pos, "verdict": verdict_for_grades(full(pos["grades"]))[0]},
        "negative_kklt_W0_order_one": {
            **neg_w0,
            "verdict": verdict_for_grades(full(neg_w0["grades"]))[0],
        },
        "negative_dp5_model_I": [
            {**r, "verdict": verdict_for_grades(full({"G1": r["G1"], "G2": r["G2"], "G3": "PASS", "G4": "PASS"}))[0]}
            for r in neg_dp5
        ],
    }
    return out


if __name__ == "__main__":
    print(json.dumps(controls(), indent=1, allow_nan=False))
