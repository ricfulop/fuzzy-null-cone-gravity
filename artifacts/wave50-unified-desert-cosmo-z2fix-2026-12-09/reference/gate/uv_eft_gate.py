"""Repaired fail-closed Link-3 UV-matching gate for Track W26-1R.

Grades a candidate UV vacuum's Wilson coefficients and cutoff scales
(M_s, M_KK, g_2, f_2, g_3, beta, c_R2, c_hpsi; optional c_R2F2, c_hh, c_4psi)
against two layers of dispersive bounds:

  1. single channel: the Wave 25 A5 and A1c bounds (pinned handoffs, inherited
     unchanged) and this lane's h-gamma bound with the Compton residue weight
     a(p) = (3/4)(1 - p^2), beta^2 coefficient 1759/660 per unit weight;
  2. coupled multi-channel: this lane's four repaired witnesses (resolved
     weights, every spin block certified at zero cutoff and on the finite-IR
     corridor).

Repairs relative to the refuted Wave 26 gate:

  * exact arithmetic: inputs become Fractions (a float is read as its shortest
    round-trip decimal), log(1/eps) = log(den) - log(num) is bracketed with
    correctly rounded decimal logarithms, so a subnormal m_IR / M gives a finite
    log (2^-1074 gives 744.44) and never an infinite margin;
  * guards: integers above 600 bits, strings over 64 characters, decimal
    exponents over 1000 and inputs above 1e150 are rejected; every product term
    must stay below 1e300; unknown keys are rejected;
  * every margin sign is decided exactly.  A margin whose log brackets cannot
    decide its sign is listed in undecided_bounds and counts as failing;
  * the graviton-pole constant is the exact MPS(3, 2) value c0(eps) at the given
    m_IR / M, and every response discloses the certified finite-IR corridor.

Input-validation patch W43-W26-1R2 (Wave 43).  The bounds, margins, logarithm
brackets and corridor are unchanged; the gate still pins results/gate_bounds.json
with SHA-256 eef277c3...  The patch closes the three defects found by the X26-1R
audit and hardens the validation layer:

  * product terms: a term is admitted only if |t| < 1e300, as documented ("every
    product term must stay below 1e300"); the pinned gate compared with > and
    admitted |t| = 1e300 exactly (X26-1R limits_positive_exact, beta_squared_exact);
  * inputs: unchanged, |x| <= 1e150 is admitted and |x| > 1e150 rejected ("inputs
    above 1e150 are rejected"; X26-1R huge_scale_ratio needs exactly 1e150);
  * strings: the 64-character limit applies to the raw string, before whitespace
    is trimmed (X26-1R guard_trim_length);
  * control values: an error message describes an untrusted value without
    converting a large integer or any container to text, so any value of any type
    in units, include_ir_const_c0 or a key gives a structured rejection
    (X26-1R direct_oversize_units);
  * params is read once through a snapshot of its stored items, so a dict subclass
    cannot redirect a lookup; the bounds file is parsed from the bytes that were
    hashed; any unexpected exception becomes FAIL_CLOSED_INVALID with
    internal_error:<type>, so no exception escapes evaluate_uv_vacuum.

Stdlib only.  Reads results/gate_bounds.json (pinned by SHA-256 below).
"""
from __future__ import annotations

import bisect
import hashlib
import json
import math
import re
from decimal import ROUND_HALF_EVEN, Decimal, localcontext
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
BOUNDS_RELPATH = Path("results") / "gate_bounds.json"
BOUNDS_SHA256 = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"

REQUIRED_KEYS = ("M_s", "M_KK", "g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi")
OPTIONAL_NUMERIC_KEYS = ("c_R2F2", "c_hh", "c_4psi")
CONTROL_KEYS = ("units", "M_P_GeV", "m_IR_over_M", "include_ir_const_c0")
ALLOWED_KEYS = frozenset(REQUIRED_KEYS + OPTIONAL_NUMERIC_KEYS + CONTROL_KEYS)
UNITS = ("physical_GeV", "dimensionless_M")

INT_BIT_LENGTH_MAX = 600
MAX_STRING_LENGTH = 64
MAX_DECIMAL_EXPONENT = 1000
INPUT_MAGNITUDE_MAX = Q(10) ** 150
TERM_MAGNITUDE_MAX = Q(10) ** 300
EPS_MAX = Q(1, 100)
DEFAULT_M_IR_OVER_M = Q(1, 10 ** 6)
LOG_PRECISIONS = (50, 200, 1000, 4000)
MAX_REPORTED_ERRORS = 12
# An int of at most 2000 bits has at most 603 decimal digits, below the smallest int-to-str
# limit CPython allows (640), so repr of such an int can never raise.
SHORT_INT_BITS_MAX = 2000
SHORT_STR_CHARS_MAX = 1024

_DEC_RE = re.compile(r"([+-]?)([0-9]*)(?:\.([0-9]*))?(?:[eE]([+-]?[0-9]+))?")
_RAT_RE = re.compile(r"([+-]?[0-9]+)/([0-9]+)")

CORRIDOR_STATEMENT = (
    "The coupled witnesses and the single-channel h-gamma diagonals of this lane are certified positive only for "
    "heavy states with B = (2J+1) sqrt(x) <= B_star at this m_IR/M, i.e. below an impact-parameter scale set by the "
    "IR cutoff. No finite-IR prescription is positive at every spin (c2_nogo_theorem.md). The inherited Wave 25 "
    "A5 and A1c single-channel bounds keep the IR treatment of their own lanes."
)

HONEST_OPEN_ASSUMPTIONS: dict[str, Any] = {
    "weak_coupling_M_ll_MP": True,
    "tree_level_regge_lt_s2": True,
    "finite_ir_corridor_only": True,
    "metric_signature": "(-,+,+,+) MTW mostly-plus (Erratum E1 / HMRV 2203.08164v2)",
    "c_R2_4d_topological_note": (
        "In pure 4D gravity, the Gauss-Bonnet combination R^2 - 4 R_{mn}^2 + R_{mnrs}^2 is "
        "topological and does not enter 4-pt pure-graviton scattering; physical dispersive "
        "sensitivity enters via dilaton/modulus mixing or mixed curvature-photon operators (c_R2F2)."
    ),
    "single_channel_A5_A1c_inherited_unchanged": True,
    "low_energy_map_inherited": (
        "The map from Wilson coefficients to each witness's low-energy side (g2, |f2|, 4|beta|, the flip, hh, "
        "psi-psi and off-diagonal sensitivities) is inherited from the pinned Wave 26 composition with this "
        "lane's resolved weights and recomputed off-diagonal moments 3/13, 9/130 and 2/39."
    ),
    "open_items_outside_scope": [
        "L1-OPEN-03: 4-subtracted R^4 g_0 smeared continuum positivity beyond flat-space tree-level B_4^{(1)}",
        "Non-perturbative QCD hadronic light-by-light below mu_IR = 1 GeV",
        "Strong-coupling / Planckian (M ~ M_P) gravitational loop corrections",
        "Heavy spectral weight beyond the certified finite-IR corridor B > B_star",
    ],
    "full_gravitational_consistency_claimed": False,
    "link1_full_pass_claimed": False,
    "link1_full_pass_granted": False,
}


# ---------------------------------------------------------------------------
# Exact parsing
# ---------------------------------------------------------------------------
def parse_exact(value: Any) -> tuple[Q | None, str | None]:
    """Exact rational from an int, a finite float or a numeric string; (None, reason) otherwise."""
    kind = type(value)
    if kind is bool:
        return None, "boolean"
    if kind is int:
        if value.bit_length() > INT_BIT_LENGTH_MAX:
            return None, "magnitude_guard"
        q = Q(value)
    elif kind is float:
        if not math.isfinite(value):
            return None, "non_finite"
        q = _parse_decimal_string(repr(value))
        if q is None:
            return None, "not_a_number"
    elif kind is str:
        if len(value) > MAX_STRING_LENGTH:  # W43 patch: the raw length, before trimming
            return None, "string_too_long"
        text = value.strip()
        if not text:
            return None, "empty_string"
        m = _RAT_RE.fullmatch(text)
        if m:
            den = int(m.group(2))
            if den == 0:
                return None, "zero_denominator"
            q = Q(int(m.group(1)), den)
        else:
            m = _DEC_RE.fullmatch(text)
            if m is None or not (m.group(2) or m.group(3)):
                return None, "not_a_number"
            if m.group(4) is not None and abs(int(m.group(4))) > MAX_DECIMAL_EXPONENT:
                return None, "magnitude_guard"
            q = _parse_decimal_string(text)
            if q is None:
                return None, "not_a_number"
    else:
        return None, "unsupported_type"
    if abs(q) > INPUT_MAGNITUDE_MAX:
        return None, "magnitude_guard"
    return q, None


def _parse_decimal_string(text: str) -> Q | None:
    m = _DEC_RE.fullmatch(text)
    if m is None or not (m.group(2) or m.group(3)):
        return None
    sign, ipart, fpart, epart = m.group(1), m.group(2) or "", m.group(3) or "", m.group(4)
    exp = int(epart) if epart is not None else 0
    if abs(exp) > MAX_DECIMAL_EXPONENT:
        return None
    q = Q(int(ipart + fpart or "0"), 10 ** len(fpart))
    q = q * Q(10) ** exp
    return -q if sign == "-" else q


# ---------------------------------------------------------------------------
# Rigorous logarithm brackets (decimal ln is correctly rounded)
# ---------------------------------------------------------------------------
@lru_cache(maxsize=4096)
def _ln_int(n: int, prec: int) -> tuple[Q, Q]:
    if n == 1:
        return Q(0), Q(0)
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_HALF_EVEN
        ctx.Emax = 10 ** 6
        ctx.Emin = -(10 ** 6)
        r = Decimal(n).ln()
    ulp = Q(10) ** (r.adjusted() - prec + 1)
    q = Q(r)
    return q - ulp, q + ulp


def _odd_part(n: int) -> tuple[int, int]:
    k = (n & -n).bit_length() - 1
    return k, n >> k


def _decide(R: Q, alpha: Q, c1: Q, eps: Q) -> tuple[str, Q, Q]:
    """Sign of R + alpha log 2 + c1 log(1/eps), exactly.

    Writing eps = 2^a n' / (2^b d') with n', d' odd gives log(1/eps) = (b - a) log 2 + log d' - log n'.
    If the log 2 and log(d'/n') coefficients vanish the margin is the rational R.  Otherwise it is
    nonzero (Baker: 1, log 2, log(d'/n') are linearly independent over the rationals when d'/n' != 1),
    so refining the brackets decides it; if the finest bracket still straddles 0 it is 'undecided'.
    """
    a, n_odd = _odd_part(eps.numerator)
    b, d_odd = _odd_part(eps.denominator)
    al = alpha + c1 * (b - a)
    be = c1 if (n_odd, d_odd) != (1, 1) else Q(0)
    if al == 0 and be == 0:
        return ("pass" if R >= 0 else "fail"), R, R
    lo = hi = R
    for prec in LOG_PRECISIONS:
        l2lo, l2hi = _ln_int(2, prec)
        dlo, dhi = _ln_int(d_odd, prec)
        nlo, nhi = _ln_int(n_odd, prec)
        rlo, rhi = dlo - nhi, dhi - nlo
        t1 = (al * l2lo, al * l2hi) if al >= 0 else (al * l2hi, al * l2lo)
        t2 = (be * rlo, be * rhi) if be >= 0 else (be * rhi, be * rlo)
        lo, hi = R + t1[0] + t2[0], R + t1[1] + t2[1]
        if lo >= 0:
            return "pass", lo, hi
        if hi < 0:
            return "fail", lo, hi
    return "undecided", lo, hi


def log_inverse_bracket(eps: Q, prec: int = 50) -> tuple[Q, Q]:
    a, n_odd = _odd_part(eps.numerator)
    b, d_odd = _odd_part(eps.denominator)
    l2lo, l2hi = _ln_int(2, prec)
    dlo, dhi = _ln_int(d_odd, prec)
    nlo, nhi = _ln_int(n_odd, prec)
    k = b - a
    lo = (k * l2lo if k >= 0 else k * l2hi) + dlo - nhi
    hi = (k * l2hi if k >= 0 else k * l2lo) + dhi - nlo
    return lo, hi


# ---------------------------------------------------------------------------
# Certified bounds
# ---------------------------------------------------------------------------
def _poly(coeffs: list[str]) -> list[Q]:
    return [Q(c) for c in coeffs]


def _margin_spec(raw: dict[str, Any]) -> dict[str, Any]:
    return {"terms": {k: Q(v) for k, v in raw["terms"].items()}, "c1": Q(raw["c1"]),
            "c0_const": Q(raw["c0_const"]), "c0_polys": {k: Q(v) for k, v in raw["c0_polys"].items()}}


def _reject_json_constant(token: str) -> Any:
    raise ValueError(f"non-finite JSON constant {token!r}")


def _json_object_no_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key {key!r}")
        out[key] = value
    return out


def _strict_json_from_bytes(raw_bytes: bytes) -> Any:
    """RFC 8259 JSON (no NaN or Infinity, no duplicate keys), decoded from the given bytes."""
    return json.loads(raw_bytes.decode("utf-8"), parse_constant=_reject_json_constant,
                      object_pairs_hook=_json_object_no_duplicates)


@lru_cache(maxsize=8)
def _load(lane: str) -> dict[str, Any]:
    path = Path(lane) / BOUNDS_RELPATH
    raw_bytes = path.read_bytes()
    digest = hashlib.sha256(raw_bytes).hexdigest()
    if digest != BOUNDS_SHA256:
        raise RuntimeError(f"gate_bounds.json SHA-256 mismatch ({digest})")
    doc = _strict_json_from_bytes(raw_bytes)  # W43 patch: parse the bytes that were hashed
    if doc.get("schema") != "w26_1r_gate_bounds_v1" or not all(v is True for v in doc["checks"].values()):
        raise RuntimeError("gate_bounds.json is not fully certified")
    table = [(Q(e["eps_max"]), e) for e in doc["corridor_table"]]
    if any(table[i][0] <= table[i + 1][0] for i in range(len(table) - 1)) or table[0][0] != EPS_MAX:
        raise RuntimeError("corridor table is not strictly descending from 1/100")
    asc = list(reversed(table))
    return {
        "M_P_GeV_default": Q(doc["M_P_GeV_default"]),
        "polys": {k: (_poly(v["A"]), _poly(v["B_log2"])) for k, v in doc["pole_constants"].items()},
        "single_channel": {k: _margin_spec(v) for k, v in doc["single_channel"].items()},
        "coupled_multichannel": {f"W26_1R_witness_{k}": _margin_spec(v["margin"]) for k, v in doc["coupled_multichannel"].items()},
        "corridor_eps_asc": [t[0] for t in asc],
        "corridor_entries_asc": [t[1] for t in asc],
        "sha256": digest,
    }


def load_certified_bounds(lane_dir: Path | None = None) -> dict[str, Any]:
    return _load(str(Path(LANE if lane_dir is None else lane_dir).resolve()))


def _decimal_text(q: Q, digits: int = 8) -> str:
    with localcontext() as ctx:
        ctx.prec = digits
        ctx.Emax = 10 ** 6
        ctx.Emin = -(10 ** 6)
        return f"{Decimal(q.numerator) / Decimal(q.denominator):.{digits - 1}E}"


def _corridor(bounds: dict[str, Any], eps: Q) -> dict[str, Any]:
    """Certified corridor of the smallest tabulated eps_max >= eps (the bound is monotone in eps)."""
    eps_asc = bounds["corridor_eps_asc"]
    i = bisect.bisect_left(eps_asc, eps)
    if i == len(eps_asc):
        return {"evaluated": False, "reason": "m_IR_over_M above the certified range", "statement": CORRIDOR_STATEMENT}
    e = bounds["corridor_entries_asc"][i]
    return {
        "evaluated": True,
        "prescription": "MPS(3, 2)",
        "m_IR_over_M_decimal": _decimal_text(eps),
        "certified_for_m_IR_over_M_le": e["eps_max"],
        "B_star_lower_bound": e["B_star_min_decimal"],
        "B_star_lower_bound_exact": e["B_star_min_lb"],
        "spins_fully_covered_J_le": e["J_full_max"],
        "statement": CORRIDOR_STATEMENT,
    }


def _bounds_source(bounds: dict[str, Any] | None) -> dict[str, Any]:
    return {
        "single_channel_inherited": "Wave 25 A5 and A1c handoffs, SHA-256 pinned, inherited unchanged",
        "single_channel_hgamma": "this lane: a(p) = (3/4)(1 - p^2), beta^2 per unit weight 1759/660, MPS(3, 2) c0(eps)",
        "coupled_multichannel": "this lane: resolved weights, zero-cutoff certificates, MPS(3, 2) c0(eps)",
        "gate_bounds_sha256": None if bounds is None else bounds["sha256"],
    }


def _invalid_response(reasons: list[str], bounds: dict[str, Any] | None = None) -> dict[str, Any]:
    if len(reasons) > MAX_REPORTED_ERRORS:
        reasons = reasons[:MAX_REPORTED_ERRORS] + [f"more_errors:{len(reasons) - MAX_REPORTED_ERRORS}"]
    return {
        "status": "FAIL_CLOSED_INVALID",
        "admissible": False,
        "single_channel_pass": False,
        "coupled_multichannel_pass": False,
        "excluded_only_by_coupled_sdp": False,
        "validation_errors": reasons,
        "single_channel_margins": {},
        "coupled_multichannel_margins": {},
        "failed_bounds": [],
        "undecided_bounds": [],
        "finite_ir_corridor": {"evaluated": False, "reason": "invalid input", "statement": CORRIDOR_STATEMENT},
        "ir_prescription": "MPS(3, 2)",
        "bounds_source": _bounds_source(bounds),
        "honest_open_assumptions": dict(HONEST_OPEN_ASSUMPTIONS),
    }


_TYPE_NAME_GETTER = type.__dict__["__name__"]


def _type_name(value: Any) -> str:
    """Name of the value's class, read from the type object itself, so no user code runs (W43 patch)."""
    try:
        name = _TYPE_NAME_GETTER.__get__(type(value))
    except Exception:  # noqa: BLE001 - a description must never fail
        return "unknown"
    return name if type(name) is str else "unknown"


def _short(value: Any) -> str:
    """Bounded description of an untrusted value (W43 patch).

    Never raises, never converts an int above SHORT_INT_BITS_MAX bits or any container
    to text, and calls repr only on exact str, int, float, bool and None values."""
    try:
        kind = type(value)
        if kind is str:
            text = repr(value) if len(value) <= SHORT_STR_CHARS_MAX else repr(value[:40])
        elif kind is int:
            bits = value.bit_length()
            text = repr(value) if bits <= SHORT_INT_BITS_MAX else f"<int with {bits} bits>"
        elif kind is float or kind is bool or value is None:
            text = repr(value)
        else:
            text = "<" + _type_name(value) + ">"
    except Exception:  # noqa: BLE001 - a description must never fail
        text = "<unrepresentable>"
    return text if len(text) <= 40 else text[:37] + "..."


# ---------------------------------------------------------------------------
# Evaluator
# ---------------------------------------------------------------------------
def evaluate_uv_vacuum(params: Any, *, bounds: dict[str, Any] | None = None, lane_dir: Path | None = None) -> dict[str, Any]:
    """Fail-closed Link-3 UV-matching evaluator.

    params: dict with the required keys M_s, M_KK, g_2, f_2, g_3, beta, c_R2, c_hpsi and optionally
      units ('physical_GeV' default, or 'dimensionless_M'), M_P_GeV (default 2.43536e18),
      m_IR_over_M in (0, 1/100] (default 1/10^6), c_R2F2, c_hh, c_4psi (default 0),
      include_ir_const_c0 (bool, default True).
    Numbers may be ints, finite floats (read as their shortest round-trip decimal) or strings
    ('12', '-3.5e-7', '7/3').  Unknown keys are rejected.

    Guards (W43 patch): |input| <= 1e150, every product term |t| < 1e300, strings of at most
    64 raw characters, integers of at most 600 bits, decimal exponents |e| <= 1000.  Any other
    value, of any type, gives a structured FAIL_CLOSED_INVALID response; no exception escapes.
    """
    try:
        return _evaluate(params, bounds, lane_dir)
    except Exception as exc:  # noqa: BLE001 - W43 patch: fail closed on anything unexpected
        reasons = [f"internal_error:{_type_name(exc)}"]
        try:
            return _invalid_response(reasons, bounds)
        except Exception:  # noqa: BLE001 - caller-supplied bounds without a usable sha256
            return _invalid_response(reasons)


def _evaluate(params: Any, bounds: dict[str, Any] | None, lane_dir: Path | None) -> dict[str, Any]:
    if bounds is None:
        try:
            bounds = load_certified_bounds(lane_dir)
        except Exception as exc:  # fail closed: no certified bounds, no admission
            return _invalid_response([f"certified_bounds_unavailable:{type(exc).__name__}"])
    if not issubclass(type(params), dict):  # W43 patch: the real type, not a spoofed __class__
        return _invalid_response(["params_not_dict"], bounds)

    errors: list[str] = []
    snapshot: dict[str, Any] = {}
    for k, v in dict.items(params):  # W43 patch: stored items, read once, no overridden method
        if type(k) is not str:
            errors.append("non_string_key")
        elif k not in ALLOWED_KEYS:
            errors.append(f"unknown_key:{_short(k)}")
        else:
            snapshot[k] = v
    params = snapshot
    parsed: dict[str, Q] = {}
    for k in REQUIRED_KEYS + OPTIONAL_NUMERIC_KEYS:
        if k not in params:
            if k in REQUIRED_KEYS:
                errors.append(f"missing_required_key:{k}")
            else:
                parsed[k] = Q(0)
            continue
        q, why = parse_exact(params[k])
        if q is None:
            errors.append(f"invalid_numeric:{k}:{why}")
        else:
            parsed[k] = q

    units = params.get("units", "physical_GeV")
    if type(units) is not str or units not in UNITS:
        errors.append(f"invalid_units:{_short(units)}")
    M_P, why = parse_exact(params["M_P_GeV"]) if "M_P_GeV" in params else (bounds["M_P_GeV_default"], None)
    if M_P is None or M_P <= 0:
        errors.append(f"invalid_M_P_GeV:{why or 'not_positive'}")
    eps, why = parse_exact(params["m_IR_over_M"]) if "m_IR_over_M" in params else (DEFAULT_M_IR_OVER_M, None)
    if eps is None or not (0 < eps <= EPS_MAX):
        errors.append(f"invalid_m_IR_over_M_must_be_in_(0,1/100]:{why or 'out_of_range'}")
    inc_c0 = params.get("include_ir_const_c0", True)
    if type(inc_c0) is not bool:
        errors.append("invalid_include_ir_const_c0_not_bool")

    if not errors:
        if parsed["M_s"] <= 0:
            errors.append("M_s_must_be_positive")
        if parsed["M_KK"] <= 0:
            errors.append("M_KK_must_be_positive")
        if not errors and min(parsed["M_s"], parsed["M_KK"]) >= M_P / 2:
            errors.append("weak_coupling_scope_violated:M_eff_ge_0.5_M_P")
    if errors:
        return _invalid_response(errors, bounds)

    M_eff = min(parsed["M_s"], parsed["M_KK"])
    if units == "physical_GeV":
        M2 = M_eff * M_eff
        MP2 = M_P * M_P
        hat = {
            "g2": parsed["g_2"] * M2 * MP2, "f2": parsed["f_2"] * M2 * MP2, "g3": parsed["g_3"] * M2 * M2,
            "beta": parsed["beta"] * M2, "c_hpsi": parsed["c_hpsi"] * M2 * M2 * M2 * MP2,
            "c_R2F2": parsed["c_R2F2"] * M2 * M2 * M2 * MP2, "c_hh": parsed["c_hh"] * M2 * MP2,
            "c_4psi": parsed["c_4psi"] * M2 * MP2,
        }
    else:
        hat = {"g2": parsed["g_2"], "f2": parsed["f_2"], "g3": parsed["g_3"], "beta": parsed["beta"],
               "c_hpsi": parsed["c_hpsi"], "c_R2F2": parsed["c_R2F2"], "c_hh": parsed["c_hh"], "c_4psi": parsed["c_4psi"]}
    guard = [k for k, v in hat.items() if abs(v) >= TERM_MAGNITUDE_MAX]  # W43 patch: admit only |t| < 1e300
    if guard:
        return _invalid_response([f"term_magnitude_guard:{k}" for k in guard], bounds)
    terms = {
        "g2": hat["g2"], "abs_f2": abs(hat["f2"]), "abs_beta": abs(hat["beta"]), "beta2": hat["beta"] * hat["beta"],
        "c_hh": hat["c_hh"], "abs_beta_g3": abs(hat["beta"] * hat["g3"]), "abs_c_R2F2": abs(hat["c_R2F2"]),
        "abs_g3": abs(hat["g3"]), "c_4psi": hat["c_4psi"], "abs_c_hpsi": abs(hat["c_hpsi"]),
    }
    guard = [k for k, v in terms.items() if abs(v) >= TERM_MAGNITUDE_MAX]  # W43 patch: admit only |t| < 1e300
    if guard:
        return _invalid_response([f"term_magnitude_guard:{k}" for k in guard], bounds)

    c0m = Q(1) if inc_c0 else Q(0)
    pole = {k: (_peval(A, eps), _peval(B, eps)) for k, (A, B) in bounds["polys"].items()}

    def margin(spec: dict[str, Any]) -> tuple[str, float]:
        R = sum((c * terms[t] for t, c in spec["terms"].items()), Q(0))
        alpha = Q(0)
        R += c0m * spec["c0_const"]
        for name, scale in spec["c0_polys"].items():
            a_val, b_val = pole[name]
            R += c0m * scale * a_val
            alpha += c0m * scale * b_val
        state, lo, hi = _decide(R, alpha, spec["c1"], eps)
        return state, float((lo + hi) / 2)

    sc_state = {k: margin(s) for k, s in bounds["single_channel"].items()}
    cm_state = {k: margin(s) for k, s in bounds["coupled_multichannel"].items()}
    sc_failed = [k for k, (st, _) in sc_state.items() if st != "pass"]
    cm_failed = [k for k, (st, _) in cm_state.items() if st != "pass"]
    undecided = [k for k, (st, _) in list(sc_state.items()) + list(cm_state.items()) if st == "undecided"]
    sc_pass, cm_pass = not sc_failed, not cm_failed
    status = "REJECT_SINGLE_CHANNEL" if not sc_pass else ("REJECT_COUPLED_SDP" if not cm_pass else "ADMISSIBLE")
    L_lo, L_hi = log_inverse_bracket(eps)
    sc_margins = {k: v for k, (_, v) in sc_state.items()}
    cm_margins = {k: v for k, (_, v) in cm_state.items()}
    return {
        "status": status,
        "admissible": status == "ADMISSIBLE",
        "single_channel_pass": sc_pass,
        "coupled_multichannel_pass": cm_pass,
        "excluded_only_by_coupled_sdp": sc_pass and not cm_pass,
        "validation_errors": [],
        "effective_scale_M_GeV": float(M_eff),
        "binding_uv_scale_source": "M_s" if parsed["M_s"] <= parsed["M_KK"] else "M_KK",
        "log_M_over_m_IR": float((L_lo + L_hi) / 2),
        "dimensionless_couplings": {
            "g2_M2_MP2": float(hat["g2"]), "f2_M2_MP2": float(hat["f2"]), "g3_M4": float(hat["g3"]),
            "beta_M2": float(hat["beta"]), "c_R2": float(parsed["c_R2"]), "c_hpsi_M6_MP2": float(hat["c_hpsi"]),
            "c_R2F2_M6_MP2": float(hat["c_R2F2"]), "c_hh_M2_MP2": float(hat["c_hh"]), "c_4psi_M2_MP2": float(hat["c_4psi"]),
        },
        "single_channel_margins": sc_margins,
        "coupled_multichannel_margins": cm_margins,
        "failed_bounds": sc_failed + cm_failed,
        "undecided_bounds": undecided,
        "min_single_channel_margin": min(sc_margins.values()),
        "min_coupled_margin": min(cm_margins.values()),
        "finite_ir_corridor": _corridor(bounds, eps),
        "ir_prescription": "MPS(3, 2)",
        "bounds_source": _bounds_source(bounds),
        "honest_open_assumptions": dict(HONEST_OPEN_ASSUMPTIONS),
    }


def _peval(coeffs: list[Q], x: Q) -> Q:
    acc = Q(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc
