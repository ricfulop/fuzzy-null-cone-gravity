"""Fuzz the patched gate against independent oracles and the pinned W26-1R gate.

Generators (design_gate.json, fuzz.generators):
  * w26_1r_replay: W26-1R's own generator m1_gate_checks.gen_case (2d7ad976, read-only) with its seed
    2912061 and allow_objects=True, 20,000 cases, the same stream W26-1R fuzzed its gate with;
  * boundary: this lane's generator, seed 4326107, 20,000 cases in nine families aimed at the
    contract boundaries (product terms at 1e300, inputs at 1e150, raw string length 64, exponents
    at 1000, control values of every type, dict containers, non-finite values) plus random valid input;
  * isolated: 600 JSON-serialisable cases (300 from each generator, seed 4326108) plus six oversized-
    integer cases built inside the child, each evaluated in a `python -I -B` child.

Expected result of a case:
  * contract_oracle.validate (independent validity oracle) decides admitted or FAIL_CLOSED_INVALID;
  * for an admitted input, W26-1R's independent margin oracle (m1_gate_checks.Oracle) gives the
    status and failed bounds, and its corridor_ok test checks the disclosed corridor;
  * for an admitted input, the patched response must equal the pinned gate's response on a plain
    copy of the stored items (differential, JSON with sorted keys).
A case is a mismatch if anything differs, the response is not strict JSON, an exception escapes, a
response carries internal_error, or the corridor statement is missing.

    python fuzz_gate.py            write results/fuzz.json (about 30 CPU-minutes, single-threaded)
    python fuzz_gate.py --quick    trial sizes, printed only, never written to results/
    python fuzz_gate.py --out F    write the full record to F instead (reproduce.py --full compares bytes)
"""
from __future__ import annotations

import json
import math
import random
import subprocess
import sys
import time
from collections import OrderedDict, defaultdict
from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path
from types import MappingProxyType
from typing import Any, Callable

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import adversarial as A  # noqa: E402
import contract_oracle as CO  # noqa: E402
import w43_common as W  # noqa: E402

OUT = W.RESULTS / "fuzz.json"
INV = "FAIL_CLOSED_INVALID"
SEED_W26, SEED_BOUNDARY, SEED_ISOLATED = 2912061, 4326107, 4326108
N_W26, N_BOUNDARY, N_ISOLATED_EACH = 20000, 20000, 300
NUMERIC = ("M_s", "M_KK", "g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi", "c_R2F2", "c_hh", "c_4psi")
WHITESPACE = [chr(c) for c in range(0x110000) if chr(c).isspace()]
LOOKALIKE = ["​", "﻿", "⁠", "᠎"]          # not whitespace for str.strip()
FAMILIES = ("term_boundary_physical", "term_boundary_dimensionless", "input_boundary", "raw_length", "exponent",
            "control_values", "params_container", "non_finite", "random_valid")
CONSTRUCTED = ("units_10_5000", "c0_switch_10_5000", "M_P_10_5000", "g_2_10_100000", "int_key_10_5000",
               "ir_minus_10_5000")


def base(units: str = "dimensionless_M") -> dict[str, Any]:
    return {"M_s": 10 ** 4, "M_KK": 10 ** 5, "g_2": 0, "f_2": 0, "g_3": 0, "beta": 0, "c_R2": 0, "c_hpsi": 0,
            "units": units}


# ---------------------------------------------------------------------------
# Number representations
# ---------------------------------------------------------------------------
def dec_string(q: Q) -> str | None:
    """Exact scientific string m e k of q when its denominator has only the factors 2 and 5."""
    d = q.denominator
    a = b = 0
    while d % 2 == 0:
        d //= 2
        a += 1
    while d % 5 == 0:
        d //= 5
        b += 1
    if d != 1:
        return None
    k = max(a, b)
    m = q.numerator * 10 ** k // q.denominator
    while m != 0 and m % 10 == 0:
        m //= 10
        k -= 1
    if m == 0:
        return "0"
    return f"{m}e{-k}"


def represent(rng: random.Random, q: Q) -> Any:
    """A random admissible-looking representation of the exact value q (it may exceed 64 characters)."""
    forms = []
    s = dec_string(q)
    if s is not None:
        forms.append(s)
        m, _, k = s.partition("e")
        if k and len(m.lstrip("-")) > 1:                       # also as d.ddd e k'
            neg, digits = m.startswith("-"), m.lstrip("-")
            forms.append(f"{'-' if neg else ''}{digits[0]}.{digits[1:]}e{int(k) + len(digits) - 1}")
    if q.denominator == 1 and q.numerator.bit_length() <= 700:
        forms.append(int(q.numerator))
    forms.append(f"{q.numerator}/{q.denominator}")
    try:
        f = float(q)
    except OverflowError:
        f = math.inf
    if math.isfinite(f) and f != 0.0:
        forms.append(f)
    return rng.choice(forms)


def perturbation(rng: random.Random) -> Q:
    r = rng.random()
    if r < 0.4:
        return Q(0)
    j = rng.randint(1, 40)
    return Q(rng.choice((-1, 1)) * rng.choice((1, 3, 7)), 10 ** j)


# ---------------------------------------------------------------------------
# Boundary generator families
# ---------------------------------------------------------------------------
def fam_term_physical(rng: random.Random) -> dict[str, Any]:
    key = rng.choice(("g_2", "f_2", "c_hh", "c_4psi", "c_hpsi", "c_R2F2", "g_3", "beta"))
    m1, m2 = rng.choice((1, 2, 5)), rng.choice((1, 2, 5))
    for _ in range(200):
        if key in ("g_2", "f_2", "c_hh", "c_4psi"):
            a = rng.randint(-50, 140)
            b = rng.randint(max(a + 1, 75 - a), 150)
        elif key == "g_3":
            a = rng.randint(38, 149)
            b = rng.randint(a + 1, 150)
        elif key == "beta":
            a = rng.randint(0, 149)
            b = rng.randint(a + 1, 150)
        else:
            a = rng.randint(0, 140)
            b = rng.randint(max(a + 1, (151 - 6 * a + 1) // 2), 150)
        if a < b:
            break
    M, MP = Q(m1) * Q(10) ** a, Q(m2) * Q(10) ** b
    if M >= MP / 2:
        MP = MP * 10
    scale = {"g_2": M ** 2 * MP ** 2, "f_2": M ** 2 * MP ** 2, "c_hh": M ** 2 * MP ** 2, "c_4psi": M ** 2 * MP ** 2,
             "g_3": M ** 4, "beta": M ** 2, "c_hpsi": M ** 6 * MP ** 2, "c_R2F2": M ** 6 * MP ** 2}[key]
    target = Q(10) ** (150 if key == "beta" else 300)
    value = rng.choice((-1, 1)) * target * (1 + perturbation(rng)) / scale
    p = base("physical_GeV")
    p.update(M_s=represent(rng, M), M_KK=represent(rng, M * rng.choice((1, 1, 3))), M_P_GeV=represent(rng, MP))
    p[key] = represent(rng, value)
    if rng.random() < 0.3:
        p["g_2"] = represent(rng, Q(rng.randint(1, 10 ** 6)) / scale if key != "g_2" else value)
    return p


def fam_term_dimensionless(rng: random.Random) -> dict[str, Any]:
    p = base()
    lim = Q(10) ** 150
    beta = rng.choice((-1, 1)) * lim * (1 - abs(perturbation(rng)))
    p["beta"] = represent(rng, beta)
    if rng.random() < 0.6:
        p["g_3"] = represent(rng, rng.choice((-1, 1)) * lim * (1 - abs(perturbation(rng))))
    if rng.random() < 0.4:
        p["g_2"] = represent(rng, Q(rng.randint(-10 ** 6, 10 ** 6)))
    return p


def fam_input(rng: random.Random) -> dict[str, Any]:
    units = rng.choice(("dimensionless_M", "physical_GeV"))
    p = base(units)
    if units == "physical_GeV":
        p.update(M_s=1, M_KK=1)
    key = rng.choice(NUMERIC + ("M_P_GeV", "m_IR_over_M"))
    q = Q(10) ** 150 * (1 + perturbation(rng))
    if key not in ("M_s", "M_KK", "M_P_GeV", "m_IR_over_M"):
        q *= rng.choice((-1, 1))
    r = rng.random()
    if r < 0.15:
        value: Any = rng.choice((10 ** 150, 10 ** 150 + 1, 10 ** 150 - 1, -(10 ** 150), -(10 ** 150) - 1))
    elif r < 0.3:
        value = rng.choice((1e150, math.nextafter(1e150, math.inf), math.nextafter(1e150, 0.0), -1e150))
    else:
        value = represent(rng, q)
    p[key] = value
    if key == "M_s" or key == "M_KK":
        p["M_P_GeV"] = rng.choice(("1e150", "3e150", 10 ** 150))
    return p


def _valid_core(rng: random.Random, key: str) -> str:
    if key == "m_IR_over_M":
        return rng.choice(("1e-6", "1/1000", "0.001", "1e-300", "5e-324", "3/1000000", "1e-1000"))
    if key in ("M_s", "M_KK"):
        return rng.choice(("1e4", "10000", "2.5e3", "100000/7"))
    if key == "M_P_GeV":
        return rng.choice(("1e18", "2.43536e18", "1e20"))
    return rng.choice(("12", "-3.5e-7", "7/3", "0", "1e-6", "-1000", "0.5", "+.25", "1.", "1e+2"))


def fam_raw_length(rng: random.Random) -> dict[str, Any]:
    p = base()
    key = rng.choice(NUMERIC + ("M_P_GeV", "m_IR_over_M"))
    core = _valid_core(rng, key)
    total = rng.randint(max(len(core), 55), 75)
    pad = total - len(core)
    pool = WHITESPACE if rng.random() < 0.9 else WHITESPACE + LOOKALIKE
    chars = [rng.choice(pool) for _ in range(pad)]
    lead = rng.randint(0, pad)
    p[key] = "".join(chars[:lead]) + core + "".join(chars[lead:])
    if key in ("M_s", "M_KK"):
        p["M_P_GeV"] = "1e30"
    return p


def fam_exponent(rng: random.Random) -> dict[str, Any]:
    p = base()
    key = rng.choice(("m_IR_over_M", "m_IR_over_M", "g_2", "f_2", "c_R2", "c_hh", "beta", "M_P_GeV"))
    k = rng.randint(990, 1010)
    m = rng.choice(("1", "5", "9.99", "0", "3.0", "12"))
    sign = "-" if (key == "m_IR_over_M" or rng.random() < 0.7) else rng.choice(("", "+"))
    p[key] = f"{rng.choice(('', '-')) if key not in ('m_IR_over_M', 'M_P_GeV') else ''}{m}{rng.choice('eE')}{sign}{k}"
    return p


def _control_value(rng: random.Random) -> Any:
    r = rng.randrange(22)
    if r == 0:
        return rng.choice((1, -1)) * 10 ** rng.randint(4300, 20000)
    if r == 1:
        return 2 ** rng.randint(14300, 70000)
    if r == 2:
        return A.RaisingObject()
    if r == 3:
        return A.nested_list(rng.randint(1000, 50000))
    if r == 4:
        return b"dimensionless_M"
    if r == 5:
        return bytearray(b"physical_GeV")
    if r == 6:
        return A.StrSub(rng.choice(("dimensionless_M", "physical_GeV", "12")))
    if r == 7:
        return A.IntSub(rng.randint(-5, 5))
    if r == 8:
        return A.FloatSub(1.5)
    if r == 9:
        return complex(1, 2)
    if r == 10:
        return Decimal(rng.choice(("1.5", "NaN", "Infinity", "-0")))
    if r == 11:
        return Q(1, 3)
    if r == 12:
        return (1, 2)
    if r == 13:
        return frozenset({1, 2})
    if r == 14:
        return {"units": "dimensionless_M"}
    if r == 15:
        return None
    if r == 16:
        return Ellipsis
    if r == 17:
        return range(10 ** 6)
    if r == 18:
        return int
    if r == 19:
        return "x" * rng.randint(10 ** 5, 10 ** 6)
    if r == 20:
        return memoryview(b"1e-6")
    return lambda: 1


def fam_control(rng: random.Random) -> Any:
    p = base()
    where = rng.randrange(7)
    value = _control_value(rng)
    if where == 0:
        p["units"] = value
    elif where == 1:
        p["include_ir_const_c0"] = value
    elif where == 2:
        p["M_P_GeV"] = value
    elif where == 3:
        p["m_IR_over_M"] = value
    elif where == 4:
        p[rng.choice(NUMERIC)] = value
    elif where == 5:
        p["unknown_" + "z" * rng.randint(1, 10 ** 5)] = value
    else:
        key = rng.choice((10 ** rng.randint(4300, 6000), A.RaisingObject(hashable=True), A.StrSub("g_2"), 3.5, None,
                          (1, "units"), b"units"))
        p[key] = 1
    return p


def fam_container(rng: random.Random) -> Any:
    r = rng.randrange(11)
    good = base(rng.choice(("dimensionless_M", "physical_GeV")))
    if rng.random() < 0.5:
        good["g_2"] = rng.choice((-1000, 5, "1e-3", "-7/3"))
    if r == 0:
        return OrderedDict(good)
    if r == 1:
        return defaultdict(int, good)
    if r == 2:
        return A.RaisingDict(good)
    if r == 3:
        return A.LyingDict(good)
    if r == 4:
        return A.FakeDict()
    if r == 5:
        return MappingProxyType(good)
    if r == 6:
        return list(good.items())
    if r == 7:
        return rng.choice((None, "params", 7, 10 ** 5000, b"{}", (1, 2)))
    if r == 8:
        return A.RaisingObject()
    if r == 9:
        d = A.RaisingDict(good)
        dict.__setitem__(d, 10 ** 5000, 1)
        return d
    return {**good, "units": rng.choice(("hats", "GeV", "dimensionless_m", "physical_GeV "))}


def fam_non_finite(rng: random.Random) -> dict[str, Any]:
    p = base()
    key = rng.choice(NUMERIC + ("M_P_GeV", "m_IR_over_M", "units"))
    p[key] = rng.choice((math.nan, math.inf, -math.inf, "nan", "NaN", "inf", "-inf", "+Infinity", "Infinity",
                         "1e999999", "-1e1001", Decimal("NaN"), Decimal("-Infinity"), "0x1p3", "1_0"))
    return p


def fam_valid(rng: random.Random) -> dict[str, Any]:
    units = rng.choice(("physical_GeV", "dimensionless_M"))
    p: dict[str, Any] = {}
    MP = Q(10) ** rng.randint(3, 40) * rng.choice((1, 2, 5))
    if rng.random() < 0.5:
        p["M_P_GeV"] = represent(rng, MP)
    else:
        MP = Q("2.43536e18")
    M = MP / Q(rng.choice((3, 10, 1000, 10 ** 6, 10 ** 12)))
    p["M_s"], p["M_KK"] = represent(rng, M), represent(rng, M * rng.choice((1, 2, 10)))
    if rng.random() < 0.7:
        p["m_IR_over_M"] = rng.choice(("1/100", "1/1000", "1e-6", "1e-10", "1e-50", "1e-1000", 5e-324,
                                       f"{rng.randint(1, 99)}/{rng.randint(10 ** 4, 10 ** 18)}"))
    if rng.random() < 0.2:
        p["include_ir_const_c0"] = rng.random() < 0.5
    hat = {"g_2": 10 ** rng.uniform(-2, 4.5), "f_2": 10 ** rng.uniform(-2, 4), "beta": 10 ** rng.uniform(-3, 2.5),
           "g_3": 10 ** rng.uniform(-3, 9), "c_hpsi": 10 ** rng.uniform(-3, 9), "c_R2F2": 10 ** rng.uniform(-3, 9),
           "c_hh": 10 ** rng.uniform(-3, 5), "c_4psi": 10 ** rng.uniform(-3, 6), "c_R2": 10 ** rng.uniform(-3, 3)}
    for k in hat:
        hat[k] *= rng.choice((-1, 1)) if rng.random() < 0.6 else 1
        if k != "g_2" and rng.random() < 0.4:
            hat[k] = 0.0
    Mf = M if units == "physical_GeV" else Q(1)
    MPf = MP if units == "physical_GeV" else Q(1)
    sc = {"g_2": Mf ** 2 * MPf ** 2, "f_2": Mf ** 2 * MPf ** 2, "g_3": Mf ** 4, "beta": Mf ** 2,
          "c_hpsi": Mf ** 6 * MPf ** 2, "c_R2F2": Mf ** 6 * MPf ** 2, "c_hh": Mf ** 2 * MPf ** 2,
          "c_4psi": Mf ** 2 * MPf ** 2, "c_R2": Q(1)}
    for k, v in hat.items():
        if k in ("c_R2F2", "c_hh", "c_4psi") and rng.random() < 0.3:
            continue
        p[k] = represent(rng, Q(v) / sc[k])
    if units == "dimensionless_M" or rng.random() < 0.8:
        p["units"] = units
    return p


GENERATORS: dict[str, Callable[[random.Random], Any]] = {
    "term_boundary_physical": fam_term_physical, "term_boundary_dimensionless": fam_term_dimensionless,
    "input_boundary": fam_input, "raw_length": fam_raw_length, "exponent": fam_exponent,
    "control_values": fam_control, "params_container": fam_container, "non_finite": fam_non_finite,
    "random_valid": fam_valid,
}


def boundary_case(rng: random.Random, weights: dict[str, float]) -> tuple[str, Any]:
    fam = rng.choices(FAMILIES, weights=[weights[f] for f in FAMILIES])[0]
    return fam, GENERATORS[fam](rng)


# ---------------------------------------------------------------------------
# Judge
# ---------------------------------------------------------------------------
class Harness:
    def __init__(self) -> None:
        self.P = W.load_patched_gate()
        sys.path.insert(0, str(W.W29_LANE))
        import m1_gate_checks as M29  # noqa: PLC0415 - the W26-1R lane, read-only
        self.M29 = M29
        self.O = M29.G                                   # the pinned W26-1R gate
        self.oracle = M29.Oracle()                       # W26-1R's independent margin oracle
        self.M_P_default = Q(W.load_strict_json(W.LANE / "results" / "gate_bounds.json")["M_P_GeV_default"])
        self.oracle_M_P_matches = self.oracle.M_P == self.M_P_default

    def evaluate(self, params: Any) -> tuple[Any, str | None]:
        try:
            return self.P.evaluate_uv_vacuum(params), None
        except Exception as exc:  # noqa: BLE001 - counted as a mismatch
            return None, A.type_name(exc)

    def pinned_status(self, params: Any) -> str:
        try:
            return self.O.evaluate_uv_vacuum(params)["status"]
        except Exception as exc:  # noqa: BLE001 - the pinned gate's crash is recorded
            return "EXCEPTION:" + A.type_name(exc)

    def judge(self, params: Any, resp: Any, escaped: str | None) -> dict[str, Any]:
        v = CO.validate(params, self.M_P_default)
        problems: list[str] = []
        out: dict[str, Any] = {"valid": v["valid"], "ambiguous": False, "differential": None}
        if escaped is not None or not isinstance(resp, dict):
            problems.append(f"exception:{escaped}")
            out.update(expected=INV if not v["valid"] else "?", problems=problems, status="EXCEPTION")
            return out
        status = resp.get("status")
        out["status"] = status
        errors = resp.get("validation_errors")
        corridor = resp.get("finite_ir_corridor")
        if not W.is_strict_json(resp):
            problems.append("non_strict_json")
        if not (isinstance(corridor, dict) and corridor.get("statement")):
            problems.append("corridor_statement_missing")
        if isinstance(errors, list) and any(type(e) is str and e.startswith("internal_error") for e in errors):
            problems.append("internal_error")
        if v["valid"]:
            snap = dict(v["snapshot"])
            exp = self.oracle.expect(snap)
            out["expected"] = exp["status"]
            if exp["status"] == INV:
                problems.append("oracles_disagree_on_validity")
            elif exp.get("ambiguous"):
                out["ambiguous"] = True
            elif status != exp["status"]:
                problems.append(f"status {status} != {exp['status']}")
            else:
                if sorted(resp["failed_bounds"]) != exp["failed"]:
                    problems.append("failed_bounds")
                if resp["undecided_bounds"]:
                    problems.append("undecided_bound")
                problems += self.oracle.corridor_ok(exp["eps"], corridor)
                if (status == "REJECT_COUPLED_SDP") is not (resp.get("excluded_only_by_coupled_sdp") is True):
                    problems.append("coupled_only_flag")
            same = W.canonical(self.O.evaluate_uv_vacuum(snap)) == W.canonical(resp)
            out["differential"] = same
            if not same:
                problems.append("differential")
        else:
            out["expected"] = INV
            if status != INV:
                problems.append(f"status {status} != {INV}")
            if not (isinstance(errors, list) and errors and all(type(e) is str for e in errors)):
                problems.append("validation_errors_empty")
            if not (isinstance(corridor, dict) and corridor.get("evaluated") is False):
                problems.append("rejected_but_corridor_evaluated")
        out["problems"] = problems
        out["reasons"] = v["reasons"][:2]
        return out


class Stats:
    def __init__(self) -> None:
        self.cases = 0
        self.by_status: dict[str, int] = {}
        self.by_expected: dict[str, int] = {}
        self.mismatches: list[dict[str, Any]] = []
        self.mismatch_count = 0
        self.ambiguous = 0
        self.exceptions = 0
        self.internal_errors = 0
        self.non_strict_json = 0
        self.corridor_missing = 0
        self.differential_compared = 0
        self.differential_identical = 0
        self.pinned_divergence: dict[str, int] = {}
        self.families: dict[str, dict[str, int]] = {}
        self.near_threshold = 0

    def add(self, j: dict[str, Any], params: Any, label: str, family: str | None, pinned: str | None) -> None:
        self.cases += 1
        st, ex = str(j.get("status")), str(j.get("expected"))
        self.by_status[st] = self.by_status.get(st, 0) + 1
        self.by_expected[ex] = self.by_expected.get(ex, 0) + 1
        self.ambiguous += int(j["ambiguous"])
        probs = j["problems"]
        self.exceptions += int(any(p.startswith("exception") for p in probs))
        self.internal_errors += int("internal_error" in probs)
        self.non_strict_json += int("non_strict_json" in probs)
        self.corridor_missing += int("corridor_statement_missing" in probs)
        if j["differential"] is not None:
            self.differential_compared += 1
            self.differential_identical += int(j["differential"])
        if probs:
            self.mismatch_count += 1
            if len(self.mismatches) < 20:
                self.mismatches.append({"case": label, "family": family, "problems": probs[:4],
                                        "params": A.describe(params)[:400]})
        if pinned is not None and pinned != st and not j["valid"]:
            key = f"{pinned} | {(j['reasons'] or ['?'])[0]}"
            self.pinned_divergence[key] = self.pinned_divergence.get(key, 0) + 1
        if family is not None:
            f = self.families.setdefault(family, {"cases": 0, "admitted": 0, "rejected_invalid": 0, "mismatches": 0})
            f["cases"] += 1
            f["admitted"] += int(j["valid"])
            f["rejected_invalid"] += int(not j["valid"])
            f["mismatches"] += int(bool(probs))
        g2 = dict.get(params, "g_2") if issubclass(type(params), dict) else None   # no overridden method runs
        if type(g2) is str and len(g2) > 25:
            self.near_threshold += 1

    def doc(self) -> dict[str, Any]:
        d = dict(self.__dict__)
        d["by_status"] = dict(sorted(self.by_status.items()))
        d["by_expected"] = dict(sorted(self.by_expected.items()))
        d["pinned_divergence"] = dict(sorted(self.pinned_divergence.items()))
        d["families"] = dict(sorted(self.families.items()))
        d["clean"] = (self.mismatch_count == 0 and self.exceptions == 0 and self.internal_errors == 0
                      and self.non_strict_json == 0 and self.corridor_missing == 0)
        return d


def run_w26(h: Harness, n: int) -> dict[str, Any]:
    rng = random.Random(SEED_W26)
    st = Stats()
    for i in range(n):
        params = h.M29.gen_case(rng, h.oracle, allow_objects=True)
        resp, escaped = h.evaluate(params)
        j = h.judge(params, resp, escaped)
        pinned = h.pinned_status(params) if not j["valid"] else None
        st.add(j, params, f"w26_{i:05d}", None, pinned)
    return st.doc()


def run_boundary(h: Harness, n: int, weights: dict[str, float]) -> dict[str, Any]:
    rng = random.Random(SEED_BOUNDARY)
    st = Stats()
    for i in range(n):
        fam, params = boundary_case(rng, weights)
        resp, escaped = h.evaluate(params)
        j = h.judge(params, resp, escaped)
        pinned = h.pinned_status(params) if not j["valid"] else None
        st.add(j, params, f"boundary_{i:05d}", fam, pinned)
    doc = st.doc()
    doc["every_family_exercised"] = all(doc["families"].get(f, {}).get("cases", 0) > 0 for f in FAMILIES)
    return doc


ISOLATED_CHILD = r"""
import json, runpy, sys
p = sys.argv[1]
sys.path.insert(0, p.rsplit('/', 1)[0])
gate = runpy.run_path(p)
def construct(name):
    base = {'M_s': 10 ** 4, 'M_KK': 10 ** 5, 'g_2': 0, 'f_2': 0, 'g_3': 0, 'beta': 0, 'c_R2': 0, 'c_hpsi': 0,
            'units': 'dimensionless_M'}
    if name == 'units_10_5000': base['units'] = 10 ** 5000
    elif name == 'c0_switch_10_5000': base['include_ir_const_c0'] = 10 ** 5000
    elif name == 'M_P_10_5000': base['M_P_GeV'] = 10 ** 5000
    elif name == 'g_2_10_100000': base['g_2'] = 10 ** 100000
    elif name == 'int_key_10_5000': base[10 ** 5000] = 1
    elif name == 'ir_minus_10_5000': base['m_IR_over_M'] = -(10 ** 5000)
    return base
for label, raw in json.load(sys.stdin):
    try:
        params = construct(raw[len('__construct__:'):]) if raw.startswith('__construct__:') else json.loads(raw)
        r = gate['evaluate_uv_vacuum'](params)
        print(json.dumps({'label': label, 'response': r}, allow_nan=False, sort_keys=True))
    except Exception as e:
        print(json.dumps({'label': label, 'error': type(e).__name__}))
"""


def construct(name: str) -> dict[str, Any]:
    p: dict[Any, Any] = base()
    if name == "units_10_5000":
        p["units"] = 10 ** 5000
    elif name == "c0_switch_10_5000":
        p["include_ir_const_c0"] = 10 ** 5000
    elif name == "M_P_10_5000":
        p["M_P_GeV"] = 10 ** 5000
    elif name == "g_2_10_100000":
        p["g_2"] = 10 ** 100000
    elif name == "int_key_10_5000":
        p[10 ** 5000] = 1
    elif name == "ir_minus_10_5000":
        p["m_IR_over_M"] = -(10 ** 5000)
    return p


def _json_payload(params: Any) -> str | None:
    if not isinstance(params, dict) or type(params) is not dict:
        return None
    try:
        text = json.dumps(params)
    except (TypeError, ValueError, OverflowError, RecursionError):
        return None
    return text


def run_isolated(h: Harness, n_each: int, weights: dict[str, float]) -> dict[str, Any]:
    rng = random.Random(SEED_ISOLATED)
    cases: list[tuple[str, str, Any, str | None]] = []
    while sum(1 for c in cases if c[0].startswith("w26")) < n_each:
        params = h.M29.gen_case(rng, h.oracle, allow_objects=False)
        text = _json_payload(params)
        if text is not None:
            cases.append((f"w26_{len(cases):04d}", text, json.loads(text), None))
    count = 0
    while count < n_each:
        fam, params = boundary_case(rng, weights)
        text = _json_payload(params)
        if text is not None:
            cases.append((f"boundary_{count:04d}", text, json.loads(text), fam))
            count += 1
    for name in CONSTRUCTED:
        cases.append((f"constructed_{name}", "__construct__:" + name, construct(name), "constructed"))
    payload = json.dumps([(label, raw) for label, raw, _, _ in cases])
    proc = subprocess.run([sys.executable, "-I", "-B", "-c", ISOLATED_CHILD, str(W.PATCHED_GATE)], input=payload,
                          capture_output=True, text=True, check=True, timeout=7200, env=W.child_env())
    lines = [json.loads(line) for line in proc.stdout.splitlines()]
    st = Stats()
    for (label, _, params, fam), line in zip(cases, lines):
        if line.get("label") != label:
            raise RuntimeError("isolated child output out of order")
        resp, escaped = (line["response"], None) if "response" in line else (None, line.get("error", "?"))
        j = h.judge(params, resp, escaped)
        st.add(j, params, label, fam, None)
    doc = st.doc()
    doc["requested"] = len(cases)
    doc["returned"] = len(lines)
    doc["constructed_cases"] = len(CONSTRUCTED)
    doc["interpreter"] = "python -I -B (stdlib only)"
    doc["clean"] = doc["clean"] and len(lines) == len(cases)
    return doc


def main(argv: list[str]) -> int:
    quick = "--quick" in argv
    n_w26, n_bd, n_iso = (300, 600, 40) if quick else (N_W26, N_BOUNDARY, N_ISOLATED_EACH)
    gate = W.load_strict_json(W.LANE / "design_gate.json")
    weights = gate["fuzz"]["generators"]["boundary"]["families"]
    t0 = time.time()
    h = Harness()
    w26 = run_w26(h, n_w26)
    print(f"w26_1r_replay: {w26['cases']} cases, mismatches {w26['mismatch_count']}, statuses {w26['by_status']}, "
          f"ambiguous {w26['ambiguous']}, differential {w26['differential_identical']}/{w26['differential_compared']} "
          f"[{time.time() - t0:.0f}s]", flush=True)
    bd = run_boundary(h, n_bd, weights)
    print(f"boundary: {bd['cases']} cases, mismatches {bd['mismatch_count']}, statuses {bd['by_status']}, "
          f"differential {bd['differential_identical']}/{bd['differential_compared']} [{time.time() - t0:.0f}s]", flush=True)
    for fam, f in bd["families"].items():
        print(f"  {fam}: {f}", flush=True)
    iso = run_isolated(h, n_iso, weights)
    print(f"isolated: {iso['cases']} cases, mismatches {iso['mismatch_count']}, statuses {iso['by_status']} "
          f"[{time.time() - t0:.0f}s]", flush=True)
    for m in (w26["mismatches"] + bd["mismatches"] + iso["mismatches"])[:10]:
        print("MISMATCH", m)
    checks = {
        "P.fuzz_w26_1r_generator_clean": w26["clean"] and w26["cases"] >= N_W26,
        "P.fuzz_boundary_generator_clean": bd["clean"] and bd["cases"] >= N_BOUNDARY and bd["every_family_exercised"],
        "P.fuzz_isolated_clean": iso["clean"] and iso["cases"] >= 2 * N_ISOLATED_EACH,
        "differential_all_identical": all(d["differential_identical"] == d["differential_compared"] for d in (w26, bd, iso)),
        "no_exception_or_internal_error": all(d["exceptions"] == 0 and d["internal_errors"] == 0 for d in (w26, bd, iso)),
        "oracle_M_P_default_matches_bounds": h.oracle_M_P_matches,
    }
    doc = {
        "seeds": {"w26_1r_replay": SEED_W26, "boundary": SEED_BOUNDARY, "isolated": SEED_ISOLATED},
        "oracles": {"validity": "contract_oracle.py (this lane)",
                    "margins": f"{W.W29_REL}/m1_gate_checks.py Oracle at {W.TARGET_COMMIT}",
                    "differential": f"{W.W29_REL}/uv_eft_gate.py at {W.TARGET_COMMIT}"},
        "w26_1r_replay": w26, "boundary": bd, "isolated": iso,
        "total_cases": w26["cases"] + bd["cases"] + iso["cases"],
        "checks": checks,
    }
    print(f"total {doc['total_cases']} cases; checks {checks}; {time.time() - t0:.0f}s", flush=True)
    if not quick:
        out = Path(argv[argv.index("--out") + 1]) if "--out" in argv else OUT
        W.write_json(out, doc)
    return 0 if all(checks.values()) or quick else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
