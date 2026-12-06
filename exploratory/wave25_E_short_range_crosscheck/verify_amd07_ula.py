"""Differential probe of the AMD-07 ULA upgrade against the frozen owner (7887dd4).

Owner: evaluate_ula in verdict.py at 7887dd4, with design_gate.json. It compares binary64
values, accepts a mass within 1e-9 relative of a Table 2 grid point, and takes scalar masses only.
Matrix: classify_axiverse_ula in classifier.py at e8927e35 (decision D27). It uses exact Decimal
grid membership and ceilings with no tolerance, accepts [m, m], returns OPEN for a non-degenerate
mass, rejects bool and non-bool flags, and with strict_decimal=True rejects binary64 inputs.

Questions:
  Q1 Do the matrix's grid and ceiling constants equal the gate's Table 2 values?
  Q2 On the owner's domain (grid masses; float, Decimal or ulp-neighbour omega intervals),
     do the raw verdicts agree?
  Q3 Off the exact grid, where the owner's 1e-9 tolerance matches and the matrix does not,
     is the matrix fail-closed (OPEN) and never contrary?
  Q4 Are the other stated behaviours present: [m, m] equals the owner's scalar verdict,
     non-degenerate mass gives OPEN, bool and non-bool flags raise, strict_decimal rejects binary64,
     and no residual tolerance is left in the ULA function?

Sources are read with git show; nothing is written beside them; 0 tracked runs.
Run from anywhere inside the repository:  python3 -I -B verify_amd07_ula.py
"""

from __future__ import annotations

import ast
import hashlib
import json
import math
import random
import subprocess
import sys
import types
from collections import Counter
from decimal import Decimal
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
OWNER_COMMIT = "7887dd4"
OWNER_VERDICT = "exploratory/wave25_E_axiverse_fa_superradiance/verdict.py"
OWNER_GATE = "exploratory/wave25_E_axiverse_fa_superradiance/design_gate.json"
MATRIX_COMMIT = "e8927e35"
MATRIX_CLASSIFIER = "exploratory/wave25_E_link4_inverse_filter_matrix/classifier.py"
SEED = 20261204
RANDOM_PER_MASS = 200
TOL_OFFSETS = (5e-10, -5e-10, 2e-9, -2e-9)
FLAG_CLASSES = ("contrary", "matrix_more_decisive")
MAX_FLAGS = 25
_DEFAULT = object()


def git_show(commit: str, rel: str) -> bytes:
    return subprocess.run(
        ["git", "-C", str(LANE), "show", f"{commit}:{rel}"],
        check=True,
        capture_output=True,
    ).stdout


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_source(name: str, commit: str, rel: str) -> types.ModuleType:
    data = git_show(commit, rel)
    module = types.ModuleType(name)
    module.__file__ = f"{commit}:{rel}"
    sys.modules[name] = module
    exec(compile(data.decode("utf-8"), module.__file__, "exec"), module.__dict__)
    return module


def ulp_shift(x: float, k: int) -> float:
    toward = math.inf if k > 0 else 0.0
    for _ in range(abs(k)):
        x = math.nextafter(x, toward)
    return x


def base_cfg(m: Any, omega: Any, **over: Any) -> dict[str, Any]:
    cfg: dict[str, Any] = {"applicable": True, "scope_verified": True, "m_a_eV": m, "omega_a_h2": omega}
    cfg.update(over)
    return cfg


def sample_interval(rng: random.Random, limit: float) -> tuple[float, float]:
    if rng.random() < 0.5:
        centre = limit * (1.0 + rng.uniform(-0.5, 0.5))
        half = limit * rng.uniform(0.0, 0.5)
        return max(0.0, centre - half), centre + half * rng.random()
    lo = limit * 10.0 ** rng.uniform(-3.0, 1.0)
    return lo, lo * (1.0 + 3.0 * rng.random())


def owner_raw(owner: types.ModuleType, gate: dict[str, Any], cfg: dict[str, Any]) -> str:
    try:
        return owner.evaluate_ula(cfg, gate)["status"]
    except Exception as exc:  # recorded as an outcome, never dropped
        return f"EXC:{type(exc).__name__}"


def matrix_raw(cl: types.ModuleType, cfg: dict[str, Any], strict: Any = _DEFAULT) -> tuple[str, str]:
    try:
        if strict is _DEFAULT:
            res = cl.classify_axiverse_ula(cfg)
        else:
            res = cl.classify_axiverse_ula(cfg, strict_decimal=strict)
        return res["raw_7887dd4_status"], str(res.get("reason", ""))
    except Exception as exc:
        return f"EXC:{type(exc).__name__}", str(exc)[:160]


def classify(o: str, m: str) -> str:
    o_exc, m_exc = o.startswith("EXC:"), m.startswith("EXC:")
    if o_exc and m_exc:
        return "both_raise"
    if m_exc:
        return "matrix_raises"
    if o_exc:
        return "owner_raises_matrix_open" if m == "OPEN" else "owner_raises_matrix_verdict"
    if o == m:
        return "agree"
    if m == "OPEN":
        return "matrix_open"
    if o == "OPEN":
        return "matrix_more_decisive"
    return "contrary"


class Tally:
    def __init__(self) -> None:
        self.counts: dict[str, Counter[str]] = {}
        self.verdicts: dict[str, Counter[str]] = {}
        self.rows: dict[str, list[dict[str, Any]]] = {}
        self.flags: list[dict[str, Any]] = []

    def add(self, section: str, row: dict[str, Any], keep: bool) -> None:
        self.counts.setdefault(section, Counter())[row["class"]] += 1
        dist = self.verdicts.setdefault(section, Counter())
        if row["owner"] is not None:
            dist[f"owner:{row['owner']}"] += 1
        dist[f"matrix:{row['matrix']}"] += 1
        if keep:
            self.rows.setdefault(section, []).append(row)
        if row["class"] in FLAG_CLASSES and len(self.flags) < MAX_FLAGS:
            self.flags.append({"section": section, **row})


def case(
    t: Tally,
    owner: types.ModuleType,
    gate: dict[str, Any],
    cl: types.ModuleType,
    section: str,
    label: str,
    owner_cfg: dict[str, Any],
    matrix_cfg: dict[str, Any],
    *,
    strict: Any = _DEFAULT,
    keep: bool = False,
) -> str:
    o = owner_raw(owner, gate, owner_cfg)
    m, reason = matrix_raw(cl, matrix_cfg, strict)
    cls = classify(o, m)
    row: dict[str, Any] = {"label": label, "owner": o, "matrix": m, "class": cls}
    if m == "OPEN" or m.startswith("EXC:"):
        row["matrix_reason"] = reason
    t.add(section, row, keep)
    return cls


def matrix_only(t: Tally, cl: types.ModuleType, section: str, label: str, cfg: dict[str, Any], strict: Any) -> None:
    m, reason = matrix_raw(cl, cfg, strict)
    t.add(section, {"label": label, "owner": None, "matrix": m, "class": "matrix_only", "matrix_reason": reason}, True)


def run_boundary_and_random(t, owner, gate, cl, masses, limits, rng) -> None:
    for i, (m, lim) in enumerate(zip(masses, limits)):
        for k in range(-3, 4):
            x = ulp_shift(lim, k)
            for tag, lo, hi in (("point", x, x), ("zero_to", 0.0, x), ("span", x, 2.0 * lim)):
                label = f"m{i}_ulp{k:+d}_{tag}"
                case(t, owner, gate, cl, "boundary_float", label, base_cfg(m, [lo, hi]), base_cfg(m, [lo, hi]))
                case(
                    t, owner, gate, cl, "boundary_decimal_strict", label,
                    base_cfg(m, [lo, hi]),
                    base_cfg(Decimal(str(m)), [Decimal(repr(lo)), Decimal(repr(hi))]),
                    strict=True,
                )
        for j in range(RANDOM_PER_MASS):
            lo, hi = sample_interval(rng, lim)
            label = f"m{i}_rand{j}"
            case(t, owner, gate, cl, "random_float", label, base_cfg(m, [lo, hi]), base_cfg(m, [lo, hi]))
            case(
                t, owner, gate, cl, "random_decimal_strict", label,
                base_cfg(m, [lo, hi]),
                base_cfg(Decimal(str(m)), [Decimal(repr(lo)), Decimal(repr(hi))]),
                strict=True,
            )


def run_tolerance_and_lists(t, owner, gate, cl, masses, limits) -> None:
    for i, (m, lim) in enumerate(zip(masses, limits)):
        for off in TOL_OFFSETS:
            m2 = m * (1.0 + off)
            for tag, w in (("half", 0.5 * lim), ("double", 2.0 * lim), ("equal", lim)):
                case(
                    t, owner, gate, cl, "tolerance_split", f"m{i}_off{off:+.0e}_{tag}",
                    base_cfg(m2, [w, w]), base_cfg(m2, [w, w]), keep=True,
                )
        for tag, w in (("half", 0.5 * lim), ("double", 2.0 * lim), ("equal", lim)):
            case(
                t, owner, gate, cl, "degenerate_list_vs_owner_scalar", f"m{i}_{tag}",
                base_cfg(m, [w, w]), base_cfg([m, m], [w, w]), keep=True,
            )
            case(
                t, owner, gate, cl, "owner_refuses_degenerate_list", f"m{i}_{tag}",
                base_cfg([m, m], [w, w]), base_cfg([m, m], [w, w]),
            )
            case(
                t, owner, gate, cl, "nondegenerate_list", f"m{i}_{tag}",
                base_cfg([m, 2.0 * m], [w, w]), base_cfg([m, 2.0 * m], [w, w]), keep=True,
            )


def run_shapes_bool_strict_nonfinite(t, owner, gate, cl, masses, limits) -> None:
    m6, w6 = masses[6], 0.5 * limits[6]
    shape_cases = (
        ("inverted_mass", base_cfg([2.0 * m6, m6], [w6, w6])),
        ("tuple_mass_degenerate", base_cfg((m6, m6), [w6, w6])),
        ("length3_mass", base_cfg([m6, m6, m6], [w6, w6])),
        ("omega_tuple_degenerate", base_cfg(m6, (w6, w6))),
    )
    for label, cfg in shape_cases:
        case(t, owner, gate, cl, "list_shape", label, cfg, cfg, keep=True)

    bool_cases = (
        ("applicable_True_baseline", dict(applicable=True)),
        ("applicable_False", dict(applicable=False)),
        ("applicable_None", dict(applicable=None)),
        ("applicable_int0", dict(applicable=0)),
        ("applicable_int1", dict(applicable=1)),
        ("applicable_str", dict(applicable="True")),
        ("scope_int1", dict(scope_verified=1)),
        ("scope_str", dict(scope_verified="True")),
        ("scope_None", dict(scope_verified=None)),
        ("mass_True", dict(m_a_eV=True)),
        ("mass_list_True", dict(m_a_eV=[True, True])),
        ("mass_None", dict(m_a_eV=None)),
        ("omega_True", dict(omega_a_h2=True)),
        ("omega_list_False", dict(omega_a_h2=[False, 0.1])),
        ("omega_None", dict(omega_a_h2=None)),
    )
    for label, over in bool_cases:
        case(
            t, owner, gate, cl, "bool_and_flags", label,
            base_cfg(m6, [w6, w6], **over), base_cfg(m6, [w6, w6], **over), keep=True,
        )

    dec6 = Decimal(str(m6))
    matrix_only(t, cl, "strict_decimal", "float_mass_strict_True", base_cfg(m6, [w6, w6]), True)
    matrix_only(t, cl, "strict_decimal", "float_omega_strict_True", base_cfg(dec6, [w6, w6]), True)
    matrix_only(t, cl, "strict_decimal", "strict_int_flag", base_cfg(dec6, [Decimal(repr(w6))] * 2), 1)
    matrix_only(t, cl, "strict_decimal", "strict_None", base_cfg(dec6, [Decimal(repr(w6))] * 2), None)
    matrix_only(t, cl, "strict_decimal", "float_mass_strict_False", base_cfg(m6, [w6, w6]), False)
    matrix_only(t, cl, "strict_decimal", "int_omega_zero_strict_True", base_cfg(dec6, 0), True)
    case(
        t, owner, gate, cl, "strict_decimal_vs_owner", "int_omega_zero",
        base_cfg(m6, 0), base_cfg(dec6, 0), strict=True, keep=True,
    )
    case(
        t, owner, gate, cl, "strict_decimal_vs_owner", "decimal_half_ceiling",
        base_cfg(m6, [w6, w6]), base_cfg(dec6, [Decimal(repr(w6))] * 2), strict=True, keep=True,
    )

    nan, inf = float("nan"), float("inf")
    nonfinite_cases = (
        ("mass_nan", base_cfg(nan, [w6, w6])),
        ("mass_inf", base_cfg(inf, [w6, w6])),
        ("mass_zero", base_cfg(0.0, [w6, w6])),
        ("mass_negative", base_cfg(-m6, [w6, w6])),
        ("omega_negative_scalar", base_cfg(m6, -1e-3)),
        ("omega_inverted", base_cfg(m6, [0.1, 0.01])),
        ("omega_nan", base_cfg(m6, nan)),
    )
    for label, cfg in nonfinite_cases:
        case(t, owner, gate, cl, "nonfinite_and_order", label, cfg, cfg, keep=True)


def constants_check(gate: dict[str, Any], cl: types.ModuleType) -> dict[str, Any]:
    ula = gate["primary_sources"]["ula_structure_corridor"]
    grid_gate = [Decimal(str(float(x))) for x in ula["masses_eV"]]
    lim_gate = [Decimal(str(float(x))) for x in ula["planck_plus_boss_omega_a_h2_upper_95"]]
    return {
        "grid_points": len(grid_gate),
        "masses_equal": list(cl.AXIVERSE_7887DD4_ULA_MASSES_D) == grid_gate,
        "limits_equal": list(cl.AXIVERSE_7887DD4_ULA_LIMITS_D) == lim_gate,
        "masses_eV": [str(d) for d in grid_gate],
        "limits": [str(d) for d in lim_gate],
    }


def static_checks(src: str) -> dict[str, Any]:
    tree = ast.parse(src)
    fns = {n.name: n for n in tree.body if isinstance(n, ast.FunctionDef)}
    ula = fns["classify_axiverse_ula"]
    seg = ast.get_source_segment(src, ula) or ""
    floats = sorted({repr(n.value) for n in ast.walk(ula) if isinstance(n, ast.Constant) and isinstance(n.value, float)})
    calls = [
        n
        for n in ast.walk(fns["evaluate_axiverse_7887dd4_bundle"])
        if isinstance(n, ast.Call) and getattr(n.func, "id", "") == "classify_axiverse_ula"
    ]
    return {
        "ula_has_1e-9_literal": "1e-9" in seg,
        "ula_has_abs_call": "abs(" in seg,
        "ula_float_literals": floats,
        "bundle_ula_call_count": len(calls),
        "bundle_ula_call_keywords": sorted(k.arg for c in calls for k in c.keywords),
    }


def build_report() -> dict[str, Any]:
    owner_bytes = git_show(OWNER_COMMIT, OWNER_VERDICT)
    gate_bytes = git_show(OWNER_COMMIT, OWNER_GATE)
    matrix_bytes = git_show(MATRIX_COMMIT, MATRIX_CLASSIFIER)
    owner = load_source("owner_verdict_7887dd4", OWNER_COMMIT, OWNER_VERDICT)
    cl = load_source("matrix_classifier_e8927e35", MATRIX_COMMIT, MATRIX_CLASSIFIER)
    gate = json.loads(gate_bytes.decode("utf-8"))
    ula = gate["primary_sources"]["ula_structure_corridor"]
    masses = [float(x) for x in ula["masses_eV"]]
    limits = [float(x) for x in ula["planck_plus_boss_omega_a_h2_upper_95"]]
    t = Tally()
    rng = random.Random(SEED)
    run_boundary_and_random(t, owner, gate, cl, masses, limits, rng)
    run_tolerance_and_lists(t, owner, gate, cl, masses, limits)
    run_shapes_bool_strict_nonfinite(t, owner, gate, cl, masses, limits)
    return {
        "pins": {
            "owner_verdict_sha256": sha256(owner_bytes),
            "owner_gate_sha256": sha256(gate_bytes),
            "matrix_classifier_sha256": sha256(matrix_bytes),
        },
        "constants": constants_check(gate, cl),
        "static": static_checks(matrix_bytes.decode("utf-8")),
        "counts": {k: dict(sorted(v.items())) for k, v in t.counts.items()},
        "verdicts": {k: dict(sorted(v.items())) for k, v in t.verdicts.items()},
        "flags": t.flags,
        "rows": t.rows,
    }


def main() -> int:
    print(json.dumps(build_report(), indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
