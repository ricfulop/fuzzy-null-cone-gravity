"""Frozen Task-0 Schema v5 v4 fail-closed verdict classifier for Wave 56 Track 1."""
from __future__ import annotations

import argparse
from decimal import Decimal, InvalidOperation
from hashlib import sha256
import json
import math
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
HEX64_RE = re.compile(r"^[a-f0-9]{64}$")
RFC8259_NUM_RE = re.compile(r"^-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?$")
BANNED_TOKEN = bytes((111, 114, 120))
PRIVATE_PREFIXES = tuple(
    b"/" + seg + b"/" for seg in (b"Users", b"home", b"private/tmp", b"Volumes", b"mnt")
)

TOP_KEYS = frozenset({
    "schema",
    "schema_version",
    "track",
    "baseline_commit",
    "custody",
    "pillars",
    "metrics",
    "counts",
    "digests",
})

METRIC_SECTIONS = {
    "inv1_baseline": frozenset({
        "dimension",
        "gauss_violations",
        "flux0_dim",
        "flux1_dim",
        "stress_norm",
        "t_even_norm",
        "t_odd_norm",
        "t_even_max_sector_norm",
    }),
    "e1_edge_modes": frozenset({
        "t_even_norm_floor_min_ratio",
        "t_even_qcorner_violating_deform_ratio",
        "t_odd_same_sector_norm_ratio",
        "t_odd_covariant_edge_rotboost_rel",
        "t_odd_covariant_edge_boostboost_rel",
        "u1_control_t_even_floor_ratio",
        "u1_control_t_odd_covariant_rotboost_rel",
    }),
    "e2_matter_covariant": frozenset({
        "scalar_active_LM_full_shell_ratio",
        "entangling_full_shell_ratio",
        "entangling_interior_edge_amplification_min",
        "vector_rotboost_max_rel",
        "vector_hermitian_trunc_boostboost_rel",
        "vector_nonhermitian_coboundary_all15_rel",
        "vector_nonhermitian_noncoboundary_boostboost_rel",
    }),
    "e3a_clock_1d": frozenset({
        "commutator_interior_err",
        "commutator_boundary_spike_ratio",
        "full_op_norm_at_K128_over_lamT",
        "headroom_single_rel_min_rel",
        "so3_breaking_norm",
        "so3_exact_fixed_axis_floor_ratio",
    }),
    "e3b_clock_3d_covariant": frozenset({
        "so3_closure_err",
        "hermiticity_err",
        "headroom_all15_max_rel",
        "headroom_exp_decay_ratio",
        "full_op_norm_max_rel",
        "fixed_axis_scalar_so3_exact_floor_ratio",
    }),
}

INV1_INT_KEYS = frozenset({"dimension", "gauss_violations", "flux0_dim", "flux1_dim"})

COUNT_KEYS = frozenset({
    "lean_theorems",
    "lean_mutations_killed",
    "lean_axioms",
    "lean_imports",
    "lean_sorry",
    "lean_warnings",
    "gigalean_pins_checked",
    "gigalean_sorry_total",
    "gigalean_axiom_total",
    "gigalean_vbm_writes",
    "figures_rendered",
    "figure_raster_images_total",
    "gate_tamper_fixtures_total",
    "gate_tamper_fixtures_rejected",
    "paid_compute_usd_cents",
    "spark_jobs_launched",
})


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def digest(blob: bytes) -> str:
    return sha256(blob).hexdigest()


def is_ascii_printable_key(key: object) -> bool:
    return (
        type(key) is str
        and len(key) > 0
        and key.isascii()
        and all(32 <= ord(ch) <= 126 for ch in key)
    )


def _reject_constant(token: str) -> None:
    raise ValueError(f"nonfinite JSON constant: {token}")


def _unique_pairs(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for key, value in pairs:
        require(key not in out, f"duplicate JSON key: {key}")
        out[key] = value
    return out


def scan_raw_json_numbers(text: str) -> None:
    """Strict RFC-8259 raw JSON token scanner rejecting BOM, NUL, NaN/Inf, and float64 overflow."""
    require("\x00" not in text, "NUL byte in JSON input")
    require(not text.startswith("\ufeff"), "UTF-8 BOM disallowed in JSON input")
    n = len(text)
    i = 0
    while i < n:
        ch = text[i]
        if ch in " \t\r\n{}[],:":
            i += 1
            continue
        if ch == '"':
            i += 1
            while i < n:
                c = text[i]
                if c == "\\":
                    i += 2
                    continue
                if c == '"':
                    i += 1
                    break
                i += 1
            else:
                raise ValueError("unterminated JSON string")
            continue
        start = i
        while i < n and text[i] not in ' \t\r\n{}[],:"':
            i += 1
        tok = text[start:i]
        if tok in ("true", "false", "null"):
            continue
        if tok in ("NaN", "Infinity", "-Infinity", "+Infinity", "+NaN", "-NaN"):
            raise ValueError("nonfinite value")
        if not RFC8259_NUM_RE.fullmatch(tok):
            raise ValueError(f"invalid JSON token: {tok!r}")
        if "." in tok or "e" in tok or "E" in tok:
            try:
                dec = Decimal(tok)
            except InvalidOperation as exc:
                raise ValueError("nonfinite value") from exc
            require(dec.is_finite(), "nonfinite value")
            try:
                fval = float(dec)
            except OverflowError as exc:
                raise ValueError("nonfinite value") from exc
            require(math.isfinite(fval), "nonfinite value")


def finite_tree(value: object, *, no_null: bool = False) -> None:
    if isinstance(value, dict):
        for k, item in value.items():
            require(is_ascii_printable_key(k), f"non-ASCII or non-printable key: {k!r}")
            finite_tree(item, no_null=no_null)
    elif isinstance(value, list):
        for item in value:
            finite_tree(item, no_null=no_null)
    elif isinstance(value, Decimal):
        require(value.is_finite(), "nonfinite Decimal")
        try:
            fval = float(value)
        except OverflowError as exc:
            raise ValueError("Decimal overflows binary64") from exc
        require(math.isfinite(fval), "nonfinite float conversion")
    elif isinstance(value, float):
        require(math.isfinite(value), "nonfinite float")
    elif value is None:
        require(not no_null, "null value disallowed")


def parse(blob: bytes | str) -> object:
    """Strict exact-Decimal JSON parser enforcing duplicate-key and RFC-8259 hygiene."""
    if isinstance(blob, (bytes, bytearray)):
        text = bytes(blob).decode("utf-8", errors="strict")
    elif isinstance(blob, str):
        text = blob
    else:
        raise ValueError(f"JSON input must be bytes or str, got {type(blob).__name__}")
    scan_raw_json_numbers(text)
    value = json.loads(
        text,
        parse_float=Decimal,
        parse_int=int,
        parse_constant=_reject_constant,
        object_pairs_hook=_unique_pairs,
    )
    finite_tree(value)
    return value


def _to_json_obj(value: object) -> object:
    if isinstance(value, dict):
        return {k: _to_json_obj(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_to_json_obj(item) for item in value]
    if isinstance(value, Decimal):
        require(value.is_finite(), "nonfinite Decimal")
        fval = float(value)
        require(math.isfinite(fval), "nonfinite float")
        return fval
    if isinstance(value, float):
        require(math.isfinite(value), "nonfinite float")
        return value
    return value


def canonical(value: object) -> bytes:
    return json.dumps(
        _to_json_obj(value),
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode("utf-8")


def dump_json(value: object, *, indent: int = 2) -> bytes:
    return (
        json.dumps(
            _to_json_obj(value),
            indent=indent,
            sort_keys=True,
            allow_nan=False,
        )
        + "\n"
    ).encode("utf-8")


def hygiene(root: Path) -> None:
    """Verify zero bytecode caches, zero reserved 3-letter tokens, and zero private host paths."""
    for path in sorted(root.rglob("*")):
        rel = str(path.relative_to(root))
        require("__pycache__" not in path.parts and not rel.endswith(".pyc"), f"bytecode present: {rel}")
        if not path.is_file():
            continue
        raw = path.read_bytes()
        require(BANNED_TOKEN not in raw.lower(), f"reserved token present in {rel}")
        for pref in PRIVATE_PREFIXES:
            require(pref not in raw, f"private host path {pref!r} present in {rel}")


def to_decimal(value: object, label: str = "number") -> Decimal:
    """Convert exact int, Decimal, or finite float into finite Decimal, strictly rejecting bool."""
    if type(value) is bool:
        raise ValueError(f"{label}: bool rejected in numeric field")
    if type(value) is Decimal:
        require(value.is_finite(), f"{label}: nonfinite Decimal")
        try:
            fval = float(value)
        except OverflowError as exc:
            raise ValueError(f"{label}: binary64 overflow") from exc
        require(math.isfinite(fval), f"{label}: nonfinite float")
        return value
    if type(value) is int:
        dec = Decimal(value)
        try:
            fval = float(dec)
        except OverflowError as exc:
            raise ValueError(f"{label}: binary64 overflow") from exc
        require(math.isfinite(fval), f"{label}: nonfinite float")
        return dec
    if type(value) is float:
        require(math.isfinite(value), f"{label}: nonfinite float")
        return Decimal(repr(value))
    raise ValueError(f"{label}: expected finite real number, got {type(value).__name__}")


def _to_nonneg_decimal(value: object, label: str) -> Decimal:
    dec = to_decimal(value, label)
    require(dec >= 0, f"{label}: negative value {dec}")
    return dec


def _to_nonneg_int(value: object, label: str) -> int:
    require(type(value) is int, f"{label}: expected exact int, got {type(value).__name__}")
    require(value >= 0, f"{label}: negative int {value}")
    return value


DESIGN = parse((HERE / "design_gate.json").read_bytes())
assert isinstance(DESIGN, dict)
CUSTODY_KEYS = frozenset(DESIGN["custody_keys"])
PILLAR_KEYS = frozenset(DESIGN["pillar_keys"])
DIGEST_FILES = dict(DESIGN["digest_files"])
DIGEST_KEYS = frozenset(DIGEST_FILES)
THRESHOLDS = {k: to_decimal(v, f"threshold.{k}") for k, v in DESIGN["thresholds"].items()}
MIN_COUNTS = {k: _to_nonneg_int(v, f"minimum_counts.{k}") for k, v in DESIGN["minimum_counts"].items()}


def _validate_status_map(record: object, expected_keys: frozenset[str], label: str) -> dict[str, str]:
    require(type(record) is dict, f"{label}: must be dict")
    require(frozenset(record) == expected_keys, f"{label}: key mismatch")
    out: dict[str, str] = {}
    for k, v in record.items():
        require(is_ascii_printable_key(k), f"{label}: invalid key {k!r}")
        require(type(v) is str and v in ("pass", "fail", "unresolved"), f"{label}.{k}: bad status {v!r}")
        out[k] = v
    return out


def verify_file_digests(digests: dict[str, str], base_dir: Path) -> None:
    """Verify every required source/evidence file exists and matches its SHA-256 digest."""
    for dkey, relpath in DIGEST_FILES.items():
        target = base_dir / relpath
        require(target.is_file(), f"missing evidence/source file: {relpath}")
        actual = digest(target.read_bytes())
        require(actual == digests[dkey], f"SHA-256 mismatch for {relpath}: {actual} != {digests[dkey]}")


def validate_evidence(evidence: object, *, base_dir: Path | None = None) -> dict[str, object]:
    """Validate full Wave 56 Track 1 evidence tree; raise ValueError on any defect."""
    require(type(evidence) is dict, "evidence root must be dict")
    finite_tree(evidence, no_null=True)
    require(frozenset(evidence) == TOP_KEYS, "top-level key mismatch")

    require(evidence["schema"] == DESIGN["schema"], "schema identifier mismatch")
    require(
        type(evidence["schema_version"]) is int and evidence["schema_version"] == DESIGN["schema_version"],
        "schema_version mismatch",
    )
    require(evidence["track"] == DESIGN["track"], "track mismatch")
    require(evidence["baseline_commit"] == DESIGN["baseline_commit"], "baseline_commit mismatch")

    custody = _validate_status_map(evidence["custody"], CUSTODY_KEYS, "custody")
    pillars = _validate_status_map(evidence["pillars"], PILLAR_KEYS, "pillars")

    raw_metrics = evidence["metrics"]
    require(type(raw_metrics) is dict, "metrics must be dict")
    require(frozenset(raw_metrics) == frozenset(METRIC_SECTIONS), "metrics section key mismatch")

    parsed_metrics: dict[str, dict[str, Decimal | int]] = {}
    for sec_name, expected_keys in METRIC_SECTIONS.items():
        sec = raw_metrics[sec_name]
        require(type(sec) is dict, f"metrics.{sec_name} must be dict")
        require(frozenset(sec) == expected_keys, f"metrics.{sec_name} key mismatch")
        parsed_sec: dict[str, Decimal | int] = {}
        for k, v in sec.items():
            if sec_name == "inv1_baseline" and k in INV1_INT_KEYS:
                parsed_sec[k] = _to_nonneg_int(v, f"metrics.{sec_name}.{k}")
            else:
                parsed_sec[k] = _to_nonneg_decimal(v, f"metrics.{sec_name}.{k}")
        parsed_metrics[sec_name] = parsed_sec

    raw_counts = evidence["counts"]
    require(type(raw_counts) is dict, "counts must be dict")
    require(frozenset(raw_counts) == COUNT_KEYS, "counts key mismatch")
    counts = {k: _to_nonneg_int(v, f"counts.{k}") for k, v in raw_counts.items()}

    raw_digests = evidence["digests"]
    require(type(raw_digests) is dict, "digests must be dict")
    require(frozenset(raw_digests) == DIGEST_KEYS, "digests key mismatch")
    digests: dict[str, str] = {}
    for k, v in raw_digests.items():
        require(type(v) is str and bool(HEX64_RE.fullmatch(v)), f"digests.{k}: invalid 64-hex SHA-256")
        digests[k] = v

    if base_dir is not None:
        verify_file_digests(digests, base_dir)

    # Hard fail-closed custody, pillar, budget, and proof-integrity invariants.
    require(all(v == "pass" for v in custody.values()), "custody gate not all pass")
    require(all(v == "pass" for v in pillars.values()), "pillar gate not all pass")

    inv1 = parsed_metrics["inv1_baseline"]
    require(inv1["dimension"] == MIN_COUNTS["inv1_dimension"], "INV-1 dimension mismatch")
    require(inv1["gauss_violations"] == 0, "INV-1 nonzero Gauss violations")
    require(inv1["flux0_dim"] >= 1 and inv1["flux1_dim"] >= 1, "INV-1 empty flux sector")
    require(inv1["flux0_dim"] + inv1["flux1_dim"] == inv1["dimension"], "INV-1 flux sector sum mismatch")
    require(
        abs(inv1["stress_norm"] - THRESHOLDS["inv1_stress_norm_target"]) <= THRESHOLDS["inv1_stress_norm_abs_tol"],
        "INV-1 stress norm outside tolerance",
    )
    require(inv1["t_even_norm"] > 0 and inv1["t_odd_norm"] > 0, "INV-1 even/odd norms must be positive")
    require(
        inv1["t_even_max_sector_norm"] > 0 and inv1["t_even_max_sector_norm"] <= inv1["t_even_norm"] + Decimal("1e-9"),
        "INV-1 sector norm inconsistent with t_even_norm",
    )

    e3a = parsed_metrics["e3a_clock_1d"]
    require(
        e3a["commutator_interior_err"] <= THRESHOLDS["commutator_interior_tol"],
        "E3a interior commutator error above tolerance",
    )
    require(
        abs(e3a["commutator_boundary_spike_ratio"] - Decimal("1")) <= THRESHOLDS["commutator_spike_ratio_tol"],
        "E3a boundary spike ratio inconsistent with (K_cl - 1)",
    )

    require(counts["paid_compute_usd_cents"] == 0, "nonzero paid spend")
    require(counts["spark_jobs_launched"] == 0, "Spark launches disallowed in Wave 56 Track 1")
    require(counts["gigalean_vbm_writes"] == 0, "nonzero GigaLean VBM writes")
    require(counts["gigalean_pins_checked"] >= MIN_COUNTS["gigalean_pins_checked"], "insufficient GigaLean pins")
    require(counts["gigalean_sorry_total"] == 0 and counts["gigalean_axiom_total"] == 0, "GigaLean sorry/axiom nonzero")
    require(counts["lean_theorems"] >= MIN_COUNTS["lean_theorems"], "insufficient Lean theorems")
    require(counts["lean_mutations_killed"] == counts["lean_theorems"], "incomplete Lean mutation kill")
    require(
        counts["lean_axioms"] == 0
        and counts["lean_imports"] == 0
        and counts["lean_sorry"] == 0
        and counts["lean_warnings"] == 0,
        "Lean Pure-Init hygiene violated",
    )
    require(
        MIN_COUNTS["figures_rendered_min"] <= counts["figures_rendered"] <= MIN_COUNTS["figures_rendered_max"],
        "figures_rendered outside [2, 3]",
    )
    require(counts["figure_raster_images_total"] == 0, "raster images embedded in vector PDFs")
    require(
        counts["gate_tamper_fixtures_total"] >= MIN_COUNTS["gate_tamper_fixtures_total"],
        "insufficient gate tamper fixtures",
    )
    require(
        counts["gate_tamper_fixtures_rejected"] == counts["gate_tamper_fixtures_total"],
        "unrejected gate tamper fixture",
    )

    return {
        "custody": custody,
        "pillars": pillars,
        "metrics": parsed_metrics,
        "counts": counts,
        "digests": digests,
    }


def classify(evidence: object, *, base_dir: Path | None = None) -> str:
    """Return one of the 3 physics verdicts or fail closed to INVALID_FAIL_CLOSED."""
    try:
        validated = validate_evidence(evidence, base_dir=base_dir)
    except ValueError:
        return "INVALID_FAIL_CLOSED"

    metrics = validated["metrics"]
    e1 = metrics["e1_edge_modes"]
    e2 = metrics["e2_matter_covariant"]
    e3a = metrics["e3a_clock_1d"]
    e3b = metrics["e3b_clock_3d_covariant"]

    esc = THRESHOLDS["escape_rel_tol"]
    sym = THRESHOLDS["exact_symmetry_tol"]
    exp_max = THRESHOLDS["exp_decay_ratio_max"]

    # Full escape requires all-15 closure < 1e-6, exact SO(3) & Hermiticity < 1e-12,
    # exponential boundary suppression (< 1e-4), and zero hidden algebraic/boundary blowup.
    full_escape_e3b = (
        e3b["headroom_all15_max_rel"] < esc
        and e3b["so3_closure_err"] < sym
        and e3b["hermiticity_err"] < sym
        and e3b["headroom_exp_decay_ratio"] < exp_max
        and e3b["full_op_norm_max_rel"] < esc
        and e3b["fixed_axis_scalar_so3_exact_floor_ratio"] < esc
    )
    full_escape_e1 = (
        e1["t_even_norm_floor_min_ratio"] < esc
        and e1["t_odd_covariant_edge_rotboost_rel"] < esc
        and e1["t_odd_covariant_edge_boostboost_rel"] < esc
    )
    full_escape_e2 = (
        e2["scalar_active_LM_full_shell_ratio"] < esc
        and e2["entangling_full_shell_ratio"] < esc
        and e2["vector_rotboost_max_rel"] < esc
        and e2["vector_hermitian_trunc_boostboost_rel"] < esc
    )
    if full_escape_e3b or full_escape_e1 or full_escape_e2:
        return "EDGE_MODE_LORENTZ_ESCAPE_VERIFIED"

    selective_e1_t_odd = e1["t_odd_covariant_edge_rotboost_rel"] < esc
    selective_e2_vector_rotboost = e2["vector_rotboost_max_rel"] < esc
    selective_e3a_single = e3a["headroom_single_rel_min_rel"] < esc
    selective_e3b_headroom = (
        e3b["headroom_all15_max_rel"] < esc
        and e3b["so3_closure_err"] < sym
        and e3b["hermiticity_err"] < sym
        and e3b["headroom_exp_decay_ratio"] < exp_max
    )
    if selective_e1_t_odd or selective_e2_vector_rotboost or selective_e3a_single or selective_e3b_headroom:
        return "PARTIAL_ESCAPE_WITH_BOUNDARY_COST"

    return "OBSTRUCTED_NONFACTORIZED_NO_GO"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path, help="Path to evidence.json")
    parser.add_argument(
        "--base-dir",
        type=Path,
        default=None,
        help="Directory against which SHA-256 evidence/source digests are verified",
    )
    parser.add_argument(
        "--schema-only",
        action="store_true",
        help="Skip on-disk digest file lookup (for synthetic schema unit tests only)",
    )
    args = parser.parse_args()
    try:
        payload = parse(args.evidence.read_bytes())
    except (OSError, ValueError, UnicodeDecodeError):
        print("INVALID_FAIL_CLOSED")
        return

    base_dir = None
    if not args.schema_only:
        if args.base_dir is not None:
            base_dir = args.base_dir.resolve()
        else:
            ev_path = args.evidence.resolve()
            base_dir = ev_path.parent.parent if ev_path.parent.name == "results" else ev_path.parent
    print(classify(payload, base_dir=base_dir))


if __name__ == "__main__":
    main()
