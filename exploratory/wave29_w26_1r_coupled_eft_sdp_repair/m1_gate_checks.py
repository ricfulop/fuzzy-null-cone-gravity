"""M1: repaired UV gate checks (X26-1 probe, subnormal IR, overflow guards, fuzzing).

The fuzz oracle is an independent re-implementation of the gate contract:
  * parsing by string splitting and decimal.Decimal (the gate uses regular expressions);
  * margin coefficients rebuilt from design_gate.json, results/w2r_engine.json and the
    pinned Wave 25 handoffs (the gate reads results/gate_bounds.json);
  * graviton-pole constants from mps.gravity_constant (exact eta solve at each eps; the
    gate evaluates precomputed polynomials);
  * logarithms in mpmath at 60 digits (the gate uses correctly rounded decimal brackets).
A case whose oracle margin is within 1e-40 of zero relative to its terms is counted as
ambiguous and not compared (none is expected).

    python m1_gate_checks.py      write results/m1_gate.json
"""
from __future__ import annotations

import json
import math
import os
import random
import subprocess
import sys
import time
from decimal import Decimal
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from typing import Any

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import mpmath  # noqa: E402

import c2_finite_ir as C2  # noqa: E402
import mps as MP  # noqa: E402
import probe_gate as PG  # noqa: E402
import uv_eft_gate as G  # noqa: E402
import verdict as V  # noqa: E402
import w2r_core as C  # noqa: E402

RESULTS = LANE / "results"
SEED = 2912061
N_IN_PROCESS = 20000
N_ISOLATED = 600
W26 = REPO / "exploratory" / "wave26_1_coupled_multichannel_eft_sdp"
REQUIRED = ("M_s", "M_KK", "g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi")
OPTIONAL = ("c_R2F2", "c_hh", "c_4psi")
CONTROL = ("units", "M_P_GeV", "m_IR_over_M", "include_ir_const_c0")
SINGLE_NAMES = {"A5_single_g2", "A1c_pure_g2", "A1c_lin_beta", "A5_cartesian_rn_wgc", "A1c_gg_2x2_rn_wgc",
                "W26_1R_hgamma_beta2_univ"}


# ---------------------------------------------------------------------------
# Independent oracle
# ---------------------------------------------------------------------------
def o_parse(v: Any) -> Q | None:
    if type(v) is bool:
        return None
    if type(v) is int:
        if v.bit_length() > 600:
            return None
        q = Q(v)
    elif type(v) is float:
        if v != v or v in (float("inf"), float("-inf")):
            return None
        q = Q(Decimal(repr(v)))
    elif type(v) is str:
        s = v.strip()
        if not s or len(s) > 64 or any(ch not in "0123456789+-.eE/" for ch in s):
            return None
        if "/" in s:
            parts = s.split("/")
            if len(parts) != 2:
                return None
            a, b = parts
            a_digits = a[1:] if a[:1] in "+-" else a
            if not a_digits.isdigit() or not b.isdigit() or int(b) == 0:
                return None
            q = Q(int(a), int(b))
        else:
            low = s.replace("E", "e")
            if low.count("e") > 1:
                return None
            mant, _, expo = low.partition("e")
            if "e" in low:
                e_digits = expo[1:] if expo[:1] in "+-" else expo
                if not e_digits.isdigit() or abs(int(expo)) > 1000:
                    return None
            m_body = mant[1:] if mant[:1] in "+-" else mant
            if m_body.count(".") > 1 or not m_body.replace(".", "").isdigit():
                return None
            q = Q(Decimal(s))
    else:
        return None
    return q if abs(q) <= Q(10) ** 150 else None


class Oracle:
    def __init__(self) -> None:
        gate = V.load_strict_json(LANE / "design_gate.json")
        engine = V.load_strict_json(RESULTS / "w2r_engine.json")
        a5 = V.load_strict_json(W26 / "inputs" / "a5_handoff.json")
        a1c = V.load_strict_json(W26 / "inputs" / "a1c_handoff.json")["e2_summary"]["benchmarks"]
        w26_design = V.load_strict_json(W26 / "design_gate.json")
        self.M_P = Q(w26_design["conventions_and_constants"]["M_P_GeV_exact"])

        def beta_mom(scale: int, a: int, m: int) -> Q:     # int scale p^a (1-p)^6 p^(2m)
            n = a + 2 * m
            return Q(scale * factorial(n) * factorial(6), factorial(n + 7))
        mu2_5, mu4_5, mu4_4 = beta_mom(5544, 5, 1), beta_mom(5544, 5, 2), beta_mom(2310, 4, 2)
        assert (beta_mom(5544, 5, 0), beta_mom(2310, 4, 0)) == (1, 1)
        phi_u = [Q(0)] * 10
        for k, c in ((1, 23), (2, 30), (3, 395)):
            for j in range(7):
                phi_u[k + j] += Q(c) * (-1) ** j * math.comb(6, j)
        self.phis = {"univ": phi_u}
        for spec in ("coupled_pure_g2", "coupled_rn_wgc"):
            self.phis[spec] = C2.gg_phis(C.GG_COUPLED_SPECS[spec])["g"]
        beta2_per_w = Q(1759, 660)
        self.single: dict[str, dict[str, Any]] = {}
        a5c1 = Q(a5["c3_common_corridor_summary"]["common_c1"])
        lin = a1c["lin_beta_matrix"]
        self.single["A5_single_g2"] = {"t": {"g2": Q(1)}, "c1": a5c1, "c0": Q(0), "p": {}}
        self.single["A1c_pure_g2"] = {"t": {"g2": Q(1)}, "c1": Q(a1c["pure_g2_sharp"]["c1_eff_exact_rational"]),
                                      "c0": Q(a1c["pure_g2_sharp"]["c0_raw_exact_rational"]), "p": {}}
        self.single["A1c_lin_beta"] = {"t": {"abs_beta": Q(-1)}, "c1": Q(lin["c1_eff_exact_rational"]),
                                       "c0": Q(lin["c0_raw_exact_rational"]), "p": {}}
        rn = {"g2": Q(1), "abs_f2": Q(-1), "abs_beta": Q(-4)}
        self.single["A5_cartesian_rn_wgc"] = {"t": rn, "c1": a5c1 + 4 * Q(lin["c1_eff_exact_rational"]), "c0": Q(0), "p": {}}
        self.single["A1c_gg_2x2_rn_wgc"] = {"t": rn, "c1": Q(a1c["full_rn_wgc_matrix"]["c1_eff_exact_rational"]),
                                            "c0": Q(a1c["full_rn_wgc_matrix"]["c0_raw_exact_rational"]), "p": {}}
        self.single["W26_1R_hgamma_beta2_univ"] = {"t": {"beta2": Q(-1)}, "c1": 23 / beta2_per_w, "c0": Q(0),
                                                   "p": {"univ": 1 / beta2_per_w}}
        self.coupled: dict[str, dict[str, Any]] = {}
        for wid, ws in gate["witnesses"].items():
            w = {k: Q(v) for k, v in engine["witnesses"][wid]["weights_resolved"].items()}
            g = lambda k: w.get(k, Q(0))  # noqa: E731
            wsum = g("w_hg") + g("w_hh") + g("w_psipsi") + g("w_hpsi")
            t = {"g2": Q(1), "beta2": Q(ws["gamma_gg"]) - beta2_per_w * g("w_hg")}
            if ws["gg_spec"] == "coupled_rn_wgc":
                t["abs_f2"] = Q(-1)
                t["abs_beta"] = -4 - 2 * g("d_flip")
            if ws["block_dim"] >= 4:
                t.update(c_hh=g("w_hh"), abs_beta_g3=-g("d_13") * mu4_5, abs_c_R2F2=-g("d_24") * mu2_5,
                         abs_g3=-g("d_34") * mu2_5 / 2)
            if ws["block_dim"] == 5:
                t.update(c_4psi=g("w_psipsi"), abs_c_hpsi=-g("d_45") * mu4_4)
            self.coupled[f"W26_1R_witness_{wid}"] = {"t": t, "c1": Q(ws["c1_gg"]) + 23 * wsum, "c0": Q(0),
                                                     "p": {ws["gg_spec"]: Q(1), "univ": wsum}}
        # Corridor rows rebuilt from the C2 outputs (not from gate_bounds.json): grid rows carry an
        # exact rational B*, named-scale rows carry B* = 2^e with an exact rational exponent e.
        c2 = V.load_strict_json(RESULTS / "c2_finite_ir.json")
        table = V.load_strict_json(RESULTS / "c2_corridor_table.json")["entries"]
        self.rows: list[tuple[Q, str, Q]] = [(Q(e["eps_max"]), "rational", Q(e["B_star_min_lb"])) for e in table]
        for sname, eps in gate["ir_scales"]["named"].items():
            per_w = [c2["corridor"][w][sname] for w in c2["corridor"]]
            assert all(r["certified"] is True for r in per_w)
            self.rows.append((Q(eps), "pow2", min(Q(r["B_star_dyadic_exponent"]) for r in per_w)))

    @staticmethod
    def _row_value(kind: str, val: Q) -> Any:
        if kind == "rational":
            return mpmath.mpf(val.numerator) / val.denominator
        return mpmath.power(2, mpmath.mpf(val.numerator) / val.denominator)

    @staticmethod
    def _le_row(q: Q, kind: str, val: Q) -> bool:
        """Exact test q <= row value (for 2^(n/d): q^d <= 2^n)."""
        if kind == "rational":
            return q <= val
        if q <= 0:
            return True
        return q.numerator ** val.denominator <= (2 ** val.numerator) * q.denominator ** val.denominator

    def corridor_ok(self, eps: Q, corr: Any) -> list[str]:
        """The disclosed B* must be bounded by a certified row valid at eps (exact) and within 1e-12 of the
        best such row (tightness); the disclosed eps_max must be >= eps and a tabulated row."""
        if not (isinstance(corr, dict) and corr.get("evaluated") is True):
            return ["corridor not evaluated"]
        mpmath.mp.dps = 60
        q = Q(corr["B_star_lower_bound_exact"])
        e_max = Q(corr["certified_for_m_IR_over_M_le"])
        valid = [(k, v) for e, k, v in self.rows if e >= eps]
        bad = []
        if not (e_max >= eps and any(e == e_max for e, _, _ in self.rows)):
            bad.append("corridor eps_max not a tabulated row above eps")
        if not any(self._le_row(q, k, v) for k, v in valid):
            bad.append("corridor B* exceeds every certified row valid at eps")
        best = max(self._row_value(k, v) for k, v in valid)
        if mpmath.mpf(q.numerator) / q.denominator < best * (1 - mpmath.mpf(10) ** -12):
            bad.append("corridor B* not the best certified row")
        return bad

    def expect(self, params: Any) -> dict[str, Any]:
        if not isinstance(params, dict):
            return {"status": "FAIL_CLOSED_INVALID"}
        if any(type(k) is not str or k not in REQUIRED + OPTIONAL + CONTROL for k in params):
            return {"status": "FAIL_CLOSED_INVALID"}
        vals: dict[str, Q] = {}
        for k in REQUIRED + OPTIONAL:
            if k not in params:
                if k in REQUIRED:
                    return {"status": "FAIL_CLOSED_INVALID"}
                vals[k] = Q(0)
                continue
            q = o_parse(params[k])
            if q is None:
                return {"status": "FAIL_CLOSED_INVALID"}
            vals[k] = q
        units = params.get("units", "physical_GeV")
        if not (type(units) is str and units in ("physical_GeV", "dimensionless_M")):
            return {"status": "FAIL_CLOSED_INVALID"}
        M_P = o_parse(params["M_P_GeV"]) if "M_P_GeV" in params else self.M_P
        eps = o_parse(params["m_IR_over_M"]) if "m_IR_over_M" in params else Q(1, 10 ** 6)
        c0_on = params.get("include_ir_const_c0", True)
        if M_P is None or M_P <= 0 or eps is None or not (0 < eps <= Q(1, 100)) or type(c0_on) is not bool:
            return {"status": "FAIL_CLOSED_INVALID"}
        if vals["M_s"] <= 0 or vals["M_KK"] <= 0 or 2 * min(vals["M_s"], vals["M_KK"]) >= M_P:
            return {"status": "FAIL_CLOSED_INVALID"}
        M = min(vals["M_s"], vals["M_KK"])
        if units == "physical_GeV":
            s2, s4, s6, p2 = M ** 2, M ** 4, M ** 6, M_P ** 2
            h = {"g2": vals["g_2"] * s2 * p2, "f2": vals["f_2"] * s2 * p2, "g3": vals["g_3"] * s4, "beta": vals["beta"] * s2,
                 "c_hpsi": vals["c_hpsi"] * s6 * p2, "c_R2F2": vals["c_R2F2"] * s6 * p2, "c_hh": vals["c_hh"] * s2 * p2,
                 "c_4psi": vals["c_4psi"] * s2 * p2}
        else:
            h = {"g2": vals["g_2"], "f2": vals["f_2"], "g3": vals["g_3"], "beta": vals["beta"], "c_hpsi": vals["c_hpsi"],
                 "c_R2F2": vals["c_R2F2"], "c_hh": vals["c_hh"], "c_4psi": vals["c_4psi"]}
        lim = Q(10) ** 300
        t = {"g2": h["g2"], "abs_f2": abs(h["f2"]), "abs_beta": abs(h["beta"]), "beta2": h["beta"] ** 2,
             "c_hh": h["c_hh"], "abs_beta_g3": abs(h["beta"] * h["g3"]), "abs_c_R2F2": abs(h["c_R2F2"]),
             "abs_g3": abs(h["g3"]), "c_4psi": h["c_4psi"], "abs_c_hpsi": abs(h["c_hpsi"])}
        if any(abs(v) > lim for v in h.values()) or any(abs(v) > lim for v in t.values()):
            return {"status": "FAIL_CLOSED_INVALID"}
        mpmath.mp.dps = 60
        L = mpmath.log(eps.denominator) - mpmath.log(eps.numerator)
        ln2 = mpmath.log(2)
        pole = {}
        for name, phi in self.phis.items():
            A, B = MP.gravity_constant(phi, eps)
            pole[name] = (A, B)
        c0m = 1 if c0_on else 0

        def margin(spec: dict[str, Any]) -> tuple[Any, Any]:
            R = sum((c * t[k] for k, c in spec["t"].items()), Q(0)) + c0m * spec["c0"]
            Bsum = Q(0)
            for name, scale in spec["p"].items():
                R += c0m * scale * pole[name][0]
                Bsum += c0m * scale * pole[name][1]
            val = mpmath.mpf(R.numerator) / R.denominator + spec["c1"].numerator * L / spec["c1"].denominator \
                + mpmath.mpf(Bsum.numerator) / Bsum.denominator * ln2
            size = 1 + sum(abs(c * t[k]) for k, c in spec["t"].items()) + abs(spec["c1"]) * 3000 + abs(Bsum) + abs(R)
            return val, mpmath.mpf(size.numerator) / size.denominator

        sm = {k: margin(s) for k, s in self.single.items()}
        cm = {k: margin(s) for k, s in self.coupled.items()}
        ambiguous = any(abs(v) <= mpmath.mpf(10) ** -40 * sz for v, sz in list(sm.values()) + list(cm.values()))
        s_fail = sorted(k for k, (v, _) in sm.items() if v < 0)
        c_fail = sorted(k for k, (v, _) in cm.items() if v < 0)
        status = "REJECT_SINGLE_CHANNEL" if s_fail else ("REJECT_COUPLED_SDP" if c_fail else "ADMISSIBLE")
        return {"status": status, "failed": sorted(s_fail + c_fail), "ambiguous": ambiguous, "eps": eps}


# ---------------------------------------------------------------------------
# Fuzz generator
# ---------------------------------------------------------------------------
def _num(rng: random.Random, x: float, allow_objects: bool) -> Any:
    """Represent the float x in a random accepted form."""
    r = rng.random()
    if r < 0.3:
        return x
    if r < 0.5:
        return repr(x)
    if r < 0.65 and x == int(x) and abs(x) < 1e15:
        return int(x)
    if r < 0.8:
        m = rng.randint(1, 10 ** rng.randint(1, 15)) * (1 if x >= 0 else -1)
        if x == 0:
            return "0"
        e = math.floor(math.log10(abs(x))) - len(str(abs(m))) + 1
        return f"{m}e{e}"
    q = Q(x).limit_denominator(10 ** rng.randint(1, 12)) if math.isfinite(x) else Q(0)
    return f"{q.numerator}/{q.denominator}"


BAD_VALUES_JSON = [True, False, None, "NaN", "nan", "Infinity", "-inf", "1/0", "abc", "", " ", "1_000", "0x10", "1e",
                   ".", "e5", "1.2.3", "--1", "1/-2", "١٢", "1e1001", "9" * 65, [1], {"a": 1}, 10 ** 700,
                   "1e151", -(10 ** 151), "1e400", 1e300, "12 34"]


def gen_case(rng: random.Random, oracle: Oracle, allow_objects: bool) -> dict[str, Any] | Any:
    units = rng.choice(["physical_GeV", "dimensionless_M"])
    params: dict[str, Any] = {}
    if rng.random() < 0.3:
        params["M_P_GeV"] = _num(rng, 10 ** rng.uniform(2, 20), allow_objects)
    MP_val = float(o_parse(params["M_P_GeV"]) or oracle.M_P) if "M_P_GeV" in params else float(oracle.M_P)
    Ms = 10 ** rng.uniform(-2, math.log10(MP_val) + 0.5)
    MKK = 10 ** rng.uniform(-2, math.log10(MP_val) + 0.5)
    params["M_s"], params["M_KK"] = _num(rng, Ms, allow_objects), _num(rng, MKK, allow_objects)
    r = rng.random()
    if r < 0.15:
        pass
    elif r < 0.2:
        params["m_IR_over_M"] = rng.choice(["1/1000", "1/1000000", "1/10000000000", "0.01", "1/100", 5e-324, 2.5e-320])
    elif r < 0.6:
        params["m_IR_over_M"] = 10 ** -rng.uniform(2, 300)
    elif r < 0.8:
        params["m_IR_over_M"] = f"1e-{rng.randint(2, 1000)}"
    else:
        params["m_IR_over_M"] = f"{rng.randint(1, 99)}/{rng.randint(10 ** 4, 10 ** 18)}"
    if rng.random() < 0.2:
        params["include_ir_const_c0"] = rng.random() < 0.5
    # Dimensionless targets; magnitudes straddle the margins.
    def sgn() -> int:
        return rng.choice((-1, 1))
    hat = {"g_2": sgn() * 10 ** rng.uniform(-2, 4.5), "f_2": sgn() * 10 ** rng.uniform(-2, 4),
           "beta": sgn() * 10 ** rng.uniform(-3, 2.5), "g_3": sgn() * 10 ** rng.uniform(-3, 9),
           "c_hpsi": sgn() * 10 ** rng.uniform(-3, 9), "c_R2F2": sgn() * 10 ** rng.uniform(-3, 9),
           "c_hh": sgn() * 10 ** rng.uniform(-3, 5), "c_4psi": sgn() * 10 ** rng.uniform(-3, 6),
           "c_R2": sgn() * 10 ** rng.uniform(-3, 3)}
    if rng.random() < 0.5:
        for k in ("f_2", "beta", "g_3", "c_hpsi", "c_R2F2", "c_hh", "c_4psi"):
            if rng.random() < 0.5:
                hat[k] = 0.0
    if units == "physical_GeV":
        M = min(Ms, MKK)
        scale = {"g_2": M * M * MP_val * MP_val, "f_2": M * M * MP_val * MP_val, "g_3": M ** 4, "beta": M * M,
                 "c_hpsi": M ** 6 * MP_val ** 2, "c_R2F2": M ** 6 * MP_val ** 2, "c_hh": M * M * MP_val * MP_val,
                 "c_4psi": M * M * MP_val * MP_val, "c_R2": 1.0}
        vals = {k: (v / scale[k] if scale[k] not in (0.0, float("inf")) else v) for k, v in hat.items()}
    else:
        vals = dict(hat)
    for k in ("g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi"):
        params[k] = _num(rng, vals[k], allow_objects)
    for k in ("c_R2F2", "c_hh", "c_4psi"):
        if rng.random() < 0.7:
            params[k] = _num(rng, vals[k], allow_objects)
    if rng.random() < 0.8:
        params["units"] = units
    elif units == "dimensionless_M":
        params["units"] = units
    # Near-threshold g_2 for the pure witness (exercises exact sign decisions).
    if rng.random() < 0.1 and params.get("units") == "dimensionless_M":
        exp = oracle.expect(dict(params, g_2=0, f_2=0, beta=0))
        if exp["status"] != "FAIL_CLOSED_INVALID":
            spec = oracle.coupled["W26_1R_witness_pure_g2"]
            eps = exp["eps"]
            mpmath.mp.dps = 40
            c0 = sum(spec["p"][n] * (MP.gravity_constant(oracle.phis[n], eps)[0]
                                     + MP.gravity_constant(oracle.phis[n], eps)[1] * mpmath.log(2)) for n in spec["p"])
            thr = -(spec["c1"].numerator * (mpmath.log(eps.denominator) - mpmath.log(eps.numerator)) / spec["c1"].denominator
                    + (c0 if params.get("include_ir_const_c0", True) else 0))
            rel = mpmath.mpf(10) ** -rng.randint(6, 20) * rng.choice((-1, 1))
            params["g_2"] = mpmath.nstr(thr * (1 + rel), 30, strip_zeros=False).replace(" ", "")
            for k in ("f_2", "beta", "g_3", "c_hpsi", "c_R2F2", "c_hh", "c_4psi"):
                params[k] = 0
    # Corruptions.
    if rng.random() < 0.3:
        kind = rng.random()
        if kind < 0.55:
            params[rng.choice(REQUIRED + OPTIONAL + ("M_P_GeV", "m_IR_over_M"))] = rng.choice(BAD_VALUES_JSON)
        elif kind < 0.65:
            params.pop(rng.choice(REQUIRED), None)
        elif kind < 0.72:
            params["unexpected_" + str(rng.randint(0, 9))] = 1
        elif kind < 0.8:
            params["units"] = rng.choice(["hats", "GeV", None, 1, ["dimensionless_M"]])
        elif kind < 0.86:
            params["include_ir_const_c0"] = rng.choice([1, 0, "true", None])
        elif kind < 0.92:
            params[rng.choice(("M_s", "M_KK"))] = rng.choice([0, -1, "-1e3", "0/7"])
        elif allow_objects:
            obj = rng.choice([float("nan"), float("inf"), Q(1, 3), Decimal("1.5"), (1,), object()])
            params[rng.choice(REQUIRED)] = obj
        else:
            params["m_IR_over_M"] = rng.choice(["0.0100001", "1/99", 0.02, "-1e-6", 0])
    if allow_objects and rng.random() < 0.01:
        return rng.choice([[], "params", 7, None, (1, 2), {1: 2} | params])
    return params


# ---------------------------------------------------------------------------
# Checks
# ---------------------------------------------------------------------------
def _strict(resp: Any) -> bool:
    try:
        json.dumps(resp, allow_nan=False)
    except (TypeError, ValueError):
        return False
    return True


def compare(resp: dict[str, Any], exp: dict[str, Any], oracle: Oracle) -> list[str]:
    bad = []
    if resp.get("status") != exp["status"]:
        bad.append(f"status {resp.get('status')} != {exp['status']}")
    elif exp["status"] != "FAIL_CLOSED_INVALID":
        if sorted(resp["failed_bounds"]) != exp["failed"]:
            bad.append(f"failed_bounds {sorted(resp['failed_bounds'])} != {exp['failed']}")
        bad += oracle.corridor_ok(exp["eps"], resp["finite_ir_corridor"])
        if resp["undecided_bounds"]:
            bad.append("undecided bound")
    elif resp.get("finite_ir_corridor", {}).get("evaluated") is not False:
        bad.append("invalid input but corridor marked evaluated")
    return bad


def run_fuzz(oracle: Oracle, n: int, seed: int) -> dict[str, Any]:
    rng = random.Random(seed)
    stats = {"cases": 0, "by_status": {}, "mismatches": [], "ambiguous": 0, "non_strict_json": 0,
             "exceptions": 0, "corridor_missing": 0, "max_seconds": 0.0, "near_threshold": 0}
    for i in range(n):
        params = gen_case(rng, oracle, allow_objects=True)
        t0 = time.perf_counter()
        try:
            resp = G.evaluate_uv_vacuum(params)
        except Exception as exc:  # pragma: no cover - reported
            stats["exceptions"] += 1
            stats["mismatches"].append({"case": i, "error": type(exc).__name__})
            continue
        stats["max_seconds"] = max(stats["max_seconds"], time.perf_counter() - t0)
        stats["cases"] += 1
        stats["by_status"][resp["status"]] = stats["by_status"].get(resp["status"], 0) + 1
        if not _strict(resp):
            stats["non_strict_json"] += 1
        corr = resp.get("finite_ir_corridor")
        if not (isinstance(corr, dict) and "statement" in corr):
            stats["corridor_missing"] += 1
        exp = oracle.expect(params)
        if exp.get("ambiguous"):
            stats["ambiguous"] += 1
            continue
        if isinstance(params, dict) and isinstance(params.get("g_2"), str) and len(params["g_2"]) > 25:
            stats["near_threshold"] += 1
        bad = compare(resp, exp, oracle)
        if bad and len(stats["mismatches"]) < 20:
            stats["mismatches"].append({"case": i, "why": bad, "params": repr(params)[:300]})
        elif bad:
            stats["mismatches"].append({"case": i})
    stats["clean"] = (stats["cases"] == n and not stats["mismatches"] and stats["non_strict_json"] == 0
                      and stats["exceptions"] == 0 and stats["corridor_missing"] == 0)
    stats["mismatch_count"] = len(stats["mismatches"])
    return stats


ISOLATED_CHILD = """
import json, runpy, sys
from pathlib import Path
p = Path(sys.argv[1])
sys.path.insert(0, str(p.parent))
gate = runpy.run_path(str(p))
for params in json.load(sys.stdin):
    try:
        r = gate['evaluate_uv_vacuum'](params)
        json.dumps(r, allow_nan=False)
        c = r.get('finite_ir_corridor')
        print(json.dumps({'status': r['status'], 'failed_bounds': r['failed_bounds'], 'undecided_bounds': r['undecided_bounds'],
                          'finite_ir_corridor': c, 'ok_corridor': isinstance(c, dict) and 'statement' in c}))
    except Exception as e:
        print(json.dumps({'error': type(e).__name__}))
"""


def _mutated_bounds(kind: str) -> dict[str, Any]:
    b = dict(G.load_certified_bounds())
    if kind == "pure_witness_c1_plus_1_over_100":
        cm = {k: dict(v) for k, v in b["coupled_multichannel"].items()}
        cm["W26_1R_witness_pure_g2"]["c1"] = cm["W26_1R_witness_pure_g2"]["c1"] + Q(1, 100)
        b["coupled_multichannel"] = cm
    elif kind == "hgamma_beta2_term_dropped":
        sc = {k: dict(v) for k, v in b["single_channel"].items()}
        sc["W26_1R_hgamma_beta2_univ"]["terms"] = {}
        b["single_channel"] = sc
    elif kind == "corridor_lookup_off_by_one":
        ent = list(b["corridor_entries_asc"])
        b["corridor_entries_asc"] = ent[:1] + ent[:-1]
    else:
        raise ValueError(kind)
    return b


def oracle_sensitivity(oracle: Oracle, n: int, seed: int) -> dict[str, Any]:
    """Each deliberate gate mutation must produce oracle mismatches on the same generator."""
    out = {}
    for kind in ("pure_witness_c1_plus_1_over_100", "hgamma_beta2_term_dropped", "corridor_lookup_off_by_one"):
        bounds = _mutated_bounds(kind)
        rng = random.Random(seed + 7)
        mism = 0
        for _ in range(n):
            params = gen_case(rng, oracle, allow_objects=True)
            resp = G.evaluate_uv_vacuum(params, bounds=bounds)
            exp = oracle.expect(params)
            if not exp.get("ambiguous") and compare(resp, exp, oracle):
                mism += 1
        out[kind] = {"cases": n, "mismatches": mism, "detected": mism > 0}
    return {"mutations": out, "all_detected": all(v["detected"] for v in out.values())}


def run_isolated(oracle: Oracle, n: int, seed: int) -> dict[str, Any]:
    rng = random.Random(seed + 1)
    cases = [gen_case(rng, oracle, allow_objects=False) for _ in range(n)]
    payload = json.dumps(cases)
    proc = subprocess.run(["python3", "-I", "-B", "-c", ISOLATED_CHILD, str(LANE / "uv_eft_gate.py")],
                          input=payload, capture_output=True, text=True, check=True, timeout=3600)
    out = [json.loads(line) for line in proc.stdout.splitlines()]
    mism = []
    ok_corr = 0
    amb = 0
    for i, (params, resp) in enumerate(zip(json.loads(payload), out)):
        if "error" in resp:
            mism.append({"case": i, "error": resp["error"]})
            continue
        ok_corr += bool(resp["ok_corridor"])
        exp = oracle.expect(params)
        if exp.get("ambiguous"):
            amb += 1
            continue
        bad = compare(resp, exp, oracle)
        if bad:
            mism.append({"case": i, "why": bad})
    statuses: dict[str, int] = {}
    for r in out:
        statuses[r.get("status", "error")] = statuses.get(r.get("status", "error"), 0) + 1
    return {"cases": len(out), "requested": n, "by_status": statuses, "mismatches": mism[:20],
            "mismatch_count": len(mism), "ambiguous": amb, "corridor_disclosed": ok_corr,
            "interpreter": "python3 -I -B (stdlib only)",
            "clean": len(out) == n and not mism and ok_corr == n}


def guard_cases() -> list[tuple[str, dict[str, Any], str, str | None]]:
    base = dict(M_s=10 ** 4, M_KK=10 ** 5, g_2=0, f_2=0, g_3=0, beta=0, c_R2=0, c_hpsi=0, units="dimensionless_M")
    inv = "FAIL_CLOSED_INVALID"
    return [
        ("int_10_400", base | {"g_2": 10 ** 400}, inv, "magnitude_guard"),
        ("int_10_100000", base | {"g_2": 10 ** 100000}, inv, "magnitude_guard"),
        ("float_products_1e308", base | {"beta": 1e308, "g_3": 1e308}, inv, "magnitude_guard"),
        ("string_exponent_huge", base | {"g_2": "1e999999999"}, inv, "magnitude_guard"),
        ("string_very_long", base | {"g_2": "1" * 1000000}, inv, "string_too_long"),
        ("string_rational_zero_den", base | {"c_hh": "1/0"}, inv, "zero_denominator"),
        ("physical_hat_overflow", base | {"units": "physical_GeV", "M_P_GeV": "1e150", "M_s": "1e140", "M_KK": "1e141",
                                          "g_2": "1e150"}, inv, "term_magnitude_guard"),
        ("product_at_guard_edge", base | {"beta": "1e150", "g_3": "1e150"}, "REJECT_SINGLE_CHANNEL", None),
        ("input_just_above_guard", base | {"beta": "1.0000000001e150"}, inv, "magnitude_guard"),
        ("subnormal_float_ir", base | {"m_IR_over_M": 5e-324}, "ADMISSIBLE", None),
        ("tiny_string_ir", base | {"m_IR_over_M": "1e-1000"}, "ADMISSIBLE", None),
        ("ir_exponent_beyond_bound", base | {"m_IR_over_M": "1e-1001"}, inv, "magnitude_guard"),
        ("ir_float_one_percent", base | {"m_IR_over_M": 0.01}, "ADMISSIBLE", None),
        ("ir_just_above_one_percent", base | {"m_IR_over_M": "0.0100000000000000001"}, inv, None),
        ("unknown_key", base | {"c_hhh": -5}, inv, "unknown_key"),
        ("unicode_digits", base | {"g_2": "١٢"}, inv, "not_a_number"),
        ("underscored_digits", base | {"g_2": "1_000"}, inv, "not_a_number"),
        ("nan_float", base | {"g_2": float("nan")}, inv, "non_finite"),
        ("inf_float", base | {"g_2": float("-inf")}, inv, "non_finite"),
        ("fraction_object", base | {"g_2": Q(1, 3)}, inv, "unsupported_type"),
        ("non_string_key", {**base, 7: 1}, inv, "non_string_key"),
    ]


def run_guards() -> dict[str, Any]:
    rows = []
    ok_all = True
    for name, params, expected, code in guard_cases():
        t0 = time.perf_counter()
        resp = G.evaluate_uv_vacuum(params)
        dt = time.perf_counter() - t0
        ok = resp["status"] == expected and _strict(resp) and dt < 2.0 and "statement" in resp["finite_ir_corridor"]
        if code is not None:
            ok &= any(code in e for e in resp["validation_errors"])
        ok_all &= ok
        rows.append({"case": name, "status": resp["status"], "expected": expected, "errors": resp["validation_errors"][:3],
                     "seconds": round(dt, 4), "passed": bool(ok)})
    return {"cases": rows, "all_passed": ok_all}


def subnormal_checks() -> dict[str, Any]:
    base = dict(M_s=10 ** 4, M_KK=10 ** 5, g_2=0, f_2=0, g_3=0, beta=0, c_R2=0, c_hpsi=0, units="dimensionless_M")
    out = []
    ok = True
    mpmath.mp.dps = 50
    for eps in (5e-324, 1e-320, 2.2250738585072014e-308, 1e-300):
        for g2, expected in ((0, "ADMISSIBLE"), (-1e6, "REJECT_SINGLE_CHANNEL")):
            r = G.evaluate_uv_vacuum(base | {"m_IR_over_M": eps, "g_2": g2})
            q, L, mar = Q(Decimal(repr(eps))), r.get("log_M_over_m_IR"), r.get("single_channel_margins")
            L_ref = mpmath.log(q.denominator) - mpmath.log(q.numerator)     # a fail-closed response has no L: recorded as failed
            good = (r["status"] == expected and isinstance(L, float) and math.isfinite(L) and isinstance(mar, dict)
                    and abs(mpmath.mpf(L) - L_ref) < mpmath.mpf(10) ** -9
                    and all(math.isfinite(v) for v in mar.values()))
            ok &= good
            out.append({"m_IR_over_M": repr(eps), "g_2": g2, "status": r["status"], "log_M_over_m_IR": L,
                        "reference_log": mpmath.nstr(L_ref, 15), "passed": bool(good)})
    return {"rows": out, "all_passed": ok}


def repaired_bounds_only(oracle: Oracle) -> dict[str, Any]:
    gb = V.load_strict_json(RESULTS / "gate_bounds.json")
    src = (LANE / "uv_eft_gate.py").read_text(encoding="utf-8")
    loaded = G.load_certified_bounds()
    names_single = set(loaded["single_channel"])
    names_coupled = set(loaded["coupled_multichannel"])
    same_coeffs = all(loaded["coupled_multichannel"][k]["c1"] == oracle.coupled[k]["c1"]
                      and loaded["coupled_multichannel"][k]["terms"] == {t: c for t, c in oracle.coupled[k]["t"].items()}
                      for k in oracle.coupled)
    same_single = all(loaded["single_channel"][k]["c1"] == oracle.single[k]["c1"]
                      and loaded["single_channel"][k]["terms"] == oracle.single[k]["t"] for k in oracle.single)
    checks = {
        "builder_reads_no_refuted_results": gb["checks"]["no_refuted_results_read"] is True,
        "gate_source_names_no_refuted_file": not any(s in src for s in ("w1_hgamma_g2_g3_sm", "w2_coupled_multichannel_sdp",
                                                                          "phi84", "phi_84")),
        "margin_names_exact": names_single == SINGLE_NAMES and names_coupled == set(oracle.coupled),
        "coupled_coefficients_match_oracle": same_coeffs,
        "single_coefficients_match_oracle": same_single,
        "hgamma_log_coefficient_15180_over_1759": loaded["single_channel"]["W26_1R_hgamma_beta2_univ"]["c1"] == Q(15180, 1759),
    }
    return {"checks": checks, "ok": all(checks.values())}


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    quick = "--quick" in argv          # trial sizes for development; never written to results/
    n_in, n_iso = (400, 40) if quick else (N_IN_PROCESS, N_ISOLATED)
    t0 = time.time()
    oracle = Oracle()
    probe = PG.probe(PG.THIS_GATE, require_corridor=True)
    refuted = PG.probe(PG.REFUTED_GATE, require_corridor=False)
    guards = run_guards()
    sub = subnormal_checks()
    print(f"probe {probe['passed']}/{probe['total']}; guards {guards['all_passed']}; subnormal {sub['all_passed']}", flush=True)
    fz = run_fuzz(oracle, n_in, SEED)
    print(f"in-process fuzz: {fz['cases']} cases, mismatches {fz['mismatch_count']}, statuses {fz['by_status']}, "
          f"near-threshold {fz['near_threshold']}, ambiguous {fz['ambiguous']}, max {fz['max_seconds']:.3f}s", flush=True)
    iso = run_isolated(oracle, n_iso, SEED)
    print(f"isolated fuzz: {iso['cases']} cases, mismatches {iso['mismatch_count']}, statuses {iso['by_status']}", flush=True)
    rb = repaired_bounds_only(oracle)
    sens = oracle_sensitivity(oracle, 200 if quick else 1500, SEED)
    print(f"oracle sensitivity: {sens}", flush=True)
    checks = {
        "M1.subnormal_ir_finite_log": sub["all_passed"],
        "M1.x26_probe_21_of_21": probe["passed"] == probe["total"] == 21 and PG.expected_statuses_match_frozen_gate(),
        "M1.overflow_guards": guards["all_passed"],
        "M1.fuzz_in_process_clean": sens["all_detected"] and fz["clean"] and fz["cases"] >= (n_in if quick else 20000),
        "M1.fuzz_isolated_clean": iso["clean"] and iso["cases"] >= (n_iso if quick else 500),
        "M1.uses_only_repaired_bounds": rb["ok"],
        "M1.corridor_disclosed_every_response": (fz["corridor_missing"] == 0 and iso["corridor_disclosed"] == iso["cases"]
                                                 and all(c.get("corridor_disclosed") for c in probe["cases"])),
        "REG.probe_gate_adapted": probe["passed"] == 21 and refuted["passed"] == 18,
    }
    fz_small = dict(fz)
    doc = {
        "checks": checks,
        "probe": {"repaired": probe, "pinned_refuted_gate": {"passed": refuted["passed"], "total": refuted["total"],
                                                              "failed_cases": [r["case"] for r in refuted["cases"] if not r["passed"]]}},
        "guards": guards,
        "subnormal": sub,
        "fuzz_in_process": fz_small,
        "fuzz_isolated": iso,
        "repaired_bounds_only": rb,
        "oracle_sensitivity": sens,
        "seed": SEED,
        "runtime_seconds": round(time.time() - t0, 1),
    }
    if not quick:
        (RESULTS / "m1_gate.json").write_text(V.dump_strict_json(doc), encoding="utf-8")
    for k, v in checks.items():
        print(f"{k}: {v}")
    return 0 if all(checks.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
