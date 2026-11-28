"""Replay persisted radial-stencil evidence without importing a solver.

Run from paper2, supplying terminal result JSON (plain or gzip). Exit zero
means the saved records are internally consistent, even if their scientific
gate failed or historical stencil operands are unavailable. The output keeps
those three conclusions separate. No field, source, inverse or control is run.
"""

import argparse
from fractions import Fraction as F
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import platform
import sys


FIELDS = ("u3", "V2_0", "V2_1", "V2_2", "chi2")
MAX_INPUT_BYTES = 512 * 1024 * 1024
MAX_ROWS_PER_FIELD = 20000
PROBES = (F(3, 16), F(37, 128), F(25, 64), F(73, 128), F(91, 128), F(53, 64))


def _reject_constant(value):
    raise ValueError("Nonfinite JSON constant: " + value)


def _unique_object(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError("Duplicate JSON key: " + key)
        obj[key] = value
    return obj


def _load(path):
    path = Path(path).resolve()
    if path.stat().st_size > MAX_INPUT_BYTES:
        raise ValueError("Input exceeds byte limit")
    stored = path.read_bytes()
    if path.suffix == ".gz":
        with gzip.GzipFile(fileobj=io.BytesIO(stored), mode="rb") as handle:
            payload = handle.read(MAX_INPUT_BYTES + 1)
    else:
        payload = stored
    if len(payload) > MAX_INPUT_BYTES:
        raise ValueError("Decoded input exceeds byte limit")
    data = json.loads(payload, parse_constant=_reject_constant,
                      object_pairs_hook=_unique_object)
    if not isinstance(data, dict):
        raise ValueError("Expected a result object")
    return data, {"path": str(path), "stored_bytes": len(stored),
                  "stored_sha256": hashlib.sha256(stored).hexdigest(),
                  "payload_bytes": len(payload),
                  "payload_sha256": hashlib.sha256(payload).hexdigest()}


def _number(value):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError("Expected a real JSON number")
    value = float(value)
    if not math.isfinite(value):
        raise ValueError("Expected a finite number")
    return value


def _integer(value, low=0):
    if type(value) is not int or value < low:
        raise ValueError("Expected an integer at least " + str(low))
    return value


def _upward(value):
    """Smallest binary64 upper bound for a nonnegative exact rational."""
    if value < 0:
        raise ValueError("Expected a nonnegative rational")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError("Rational display overflow")
    if F.from_float(result) < value:
        result = math.nextafter(result, math.inf)
    if not math.isfinite(result):
        raise ValueError("Upward rational display overflow")
    return result


def _rational(value):
    return str(value.numerator) + "/" + str(value.denominator)


def _mode(mode):
    if not isinstance(mode, list) or len(mode) != 2:
        raise ValueError("Expected a two-integer mode")
    ell = _integer(mode[0])
    m = mode[1]
    if type(m) is not int or abs(m) > ell:
        raise ValueError("Invalid harmonic index")
    return ell, m


def _key(row):
    ell, m = _mode(row["mode"])
    return ell, m, F.from_float(_number(row["radius"]))


def _base_record(data, field):
    second = data.get("second_fields", {})
    if field == "u3":
        record = second.get("u3", {})
    elif field == "chi2":
        record = second.get("W2", {}).get("second_inverse", {})
    else:
        records = second.get("W2", {}).get("first_inverse", [])
        index = int(field[-1])
        record = records[index] if len(records) > index else {}
    return record.get("base")


def _replay_operands(row, ell, r, h, alpha):
    vals = row["stencil_raw_values"]
    if not isinstance(vals, list) or len(vals) != 5:
        raise ValueError("Expected exactly five raw stencil values")
    v = tuple(_number(x) for x in vals)
    source = _number(row["source"])
    first = (v[0] - 8*v[1] + 8*v[3] - v[4]) / (12*h)
    second = (-v[0] + 16*v[1] - 30*v[2] + 16*v[3] - v[4]) / (12*h*h)
    residual = math.fsum((second, 2*first/r, -ell*(ell+1)*v[2]/(r*r), alpha*source))
    native = math.fsum(((1/h**2 - 1/(r*h))*v[1],
                        (-2/h**2 - ell*(ell+1)/r**2)*v[2],
                        (1/h**2 + 1/(r*h))*v[3], alpha*source))
    floating = {"raw_value": v[2], "first_derivative": first,
                "second_derivative": second, "residual": residual,
                "scaled_error": abs(residual)/max(1.0, abs(alpha*source)),
                "native_three_point_residual": native,
                "native_three_point_scaled_error": abs(native)/max(1.0, abs(alpha*source))}

    # Independent rational coefficient forms on exactly the serialized inputs.
    x = tuple(F.from_float(a) for a in v)
    rr, hh = F.from_float(r), F.from_float(h)
    potential = F(ell*(ell+1), 1)/(rr*rr)
    fourth_weights = (-F(1, 12)/(hh*hh) + F(1, 6)/(rr*hh),
                      F(4, 3)/(hh*hh) - F(4, 3)/(rr*hh),
                      -F(5, 2)/(hh*hh) - potential,
                      F(4, 3)/(hh*hh) + F(4, 3)/(rr*hh),
                      -F(1, 12)/(hh*hh) - F(1, 6)/(rr*hh))
    native_weights = (F(0), 1/(hh*hh) - 1/(rr*hh),
                      -2/(hh*hh) - potential,
                      1/(hh*hh) + 1/(rr*hh), F(0))
    forcing = F.from_float(alpha)*F.from_float(source)
    exact_fourth = sum((a*b for a, b in zip(fourth_weights, x)), forcing)
    exact_native = sum((a*b for a, b in zip(native_weights, x)), forcing)
    defect = -(x[0]-4*x[1]+6*x[2]-4*x[3]+x[4])/(12*hh*hh)
    defect += (x[0]-2*x[1]+2*x[3]-x[4])/(6*rr*hh)
    exact_identity = exact_fourth-exact_native == defect
    if not exact_identity:
        raise ArithmeticError("Independent exact stencil identity failed")
    fourth_roundoff = abs(F.from_float(residual)-exact_fourth)
    native_roundoff = abs(F.from_float(native)-exact_native)
    return floating, {"exact_stencil_identity": exact_identity,
                      "exact_fourth_minus_native": _rational(defect),
                      "fourth_roundoff_upper": _upward(fourth_roundoff),
                      "native_roundoff_upper": _upward(native_roundoff),
                      "difference_roundoff_upper": _upward(fourth_roundoff+native_roundoff)}


def audit_result(data, provenance):
    config = data["configuration"]
    intervals = _integer(config["source_intervals"], 1)
    outer = _number(config["radius"])
    tolerance = _number(config["raw_pde_tolerance"])
    if outer <= 0 or tolerance < 0 or intervals % 128:
        raise ValueError("Unsupported radial grid or tolerance")
    expected_h = outer/intervals
    found = {}
    for check in data["checks"]:
        name = check.get("name", "")
        if name.startswith("raw_PDE_"):
            field = name[len("raw_PDE_"):]
            if field not in FIELDS or field in found:
                raise ValueError("Unknown or duplicate raw PDE field")
            found[field] = check
    issues, fields, lookup = [], [], {}
    for field in FIELDS:
        if field not in found:
            issues.append({"field": field, "issue": "missing_field_diagnostic"})
            continue
        gate = found[field]
        alpha = 0.125 if field == "u3" else 1.0
        h = _number(gate.get("grid_spacing", expected_h))
        for key, actual, expected in (
            ("grid_spacing", h, expected_h),
            ("grid_intervals", gate.get("grid_intervals", intervals), intervals),
            ("inverse_alpha", gate.get("inverse_alpha", alpha), alpha),
            ("tolerance", _number(gate["tolerance"]), tolerance),
        ):
            if actual != expected:
                issues.append({"field": field, "issue": "metadata_mismatch", "key": key})
        if h <= 0:
            raise ValueError("Grid spacing must be positive")
        base = _base_record(data, field)
        if base is None:
            expected_modes = None
            issues.append({"field": field, "issue": "retained_mode_coverage_unavailable"})
        else:
            base_rows = base["rows"]
            if not isinstance(base_rows, list) or not 0 < len(base_rows) <= MAX_ROWS_PER_FIELD:
                raise ValueError("Invalid or excessive retained mode count")
            expected_modes = {_mode(item["mode"]) for item in base_rows}
            if len(expected_modes) != len(base_rows) or len(expected_modes) != _integer(base["mode_count"], 1):
                raise ValueError("Inconsistent retained base-mode records")
            if (_number(base["radius"]) != outer or base["intervals"] != intervals
                    or base["inverse"] != ("C" if field == "u3" else "P")):
                issues.append({"field": field, "issue": "retained_base_metadata_mismatch"})
        rows = gate["rows"]
        if not isinstance(rows, list) or not 0 < len(rows) <= MAX_ROWS_PER_FIELD:
            raise ValueError("Invalid or excessive diagnostic row count")
        seen, replayed, missing, failed, details = set(), 0, 0, [], []
        for row in rows:
            ell, m, exact_r = key = _key(row)
            if key in seen:
                raise ValueError("Duplicate physical probe")
            seen.add(key)
            r = float(exact_r)
            index = _integer(row["index"], 2)
            context = {"field": field, "mode": [ell, m], "radius": r}
            if exact_r != index*F.from_float(h) or exact_r/F.from_float(outer) not in PROBES:
                issues.append({**context, "issue": "probe_location_mismatch"})
            source, residual = _number(row["source"]), _number(row["residual"])
            _number(row["raw_value"])
            scaled = abs(residual)/max(1.0, abs(alpha*source))
            if scaled != _number(row["scaled_error"]):
                issues.append({**context, "issue": "normalization_mismatch"})
            if scaled > tolerance:
                failed.append({**context, "scaled_error": scaled})
            detail = {"mode": [ell, m], "radius": r, "scaled_error": scaled}
            if "stencil_raw_values" not in row:
                missing += 1
                detail["operand_replay"] = "unavailable"
            else:
                if row.get("stencil_indices") != list(range(index-2, index+3)):
                    issues.append({**context, "issue": "stencil_indices_mismatch"})
                floating, exact = _replay_operands(row, ell, r, h, alpha)
                mismatches = [name for name, value in floating.items()
                              if _number(row[name]) != value]
                if mismatches:
                    issues.append({**context, "issue": "floating_replay_mismatch", "keys": mismatches})
                detail.update(exact)
                detail["operand_replay"] = "consistent" if not mismatches else "mismatch"
                replayed += 1
            details.append(detail)
            lookup[(field, ell, m, exact_r)] = row
        expected_keys = None if expected_modes is None else {
            (ell, m, F.from_float(outer)*fraction)
            for ell, m in expected_modes for fraction in PROBES}
        coverage = expected_keys is not None and seen == expected_keys
        if not coverage:
            issues.append({"field": field, "issue": "incomplete_mode_probe_coverage"})
        maximum = max(_number(row["scaled_error"]) for row in rows)
        if _number(gate["maximum"]) != maximum:
            issues.append({"field": field, "issue": "maximum_mismatch"})
        if type(gate["passed"]) is not bool or gate["passed"] != (maximum <= tolerance):
            issues.append({"field": field, "issue": "gate_mismatch"})
        if replayed:
            native_max = max(_number(row["native_three_point_scaled_error"])
                             for row in rows if "stencil_raw_values" in row)
            if (gate.get("native_three_point_maximum") != native_max
                    or gate.get("native_three_point_is_diagnostic_only") is not True):
                issues.append({"field": field, "issue": "native_summary_mismatch"})
        else:
            native_max = None
        fields.append({"field": field, "row_count": len(rows), "maximum": maximum,
                       "retained_mode_count": None if expected_modes is None else len(expected_modes),
                       "mode_probe_coverage_complete": coverage,
                       "recorded_gate_passed": gate["passed"], "tolerance": tolerance,
                       "native_maximum": native_max, "operand_rows_replayed": replayed,
                       "operand_rows_unavailable": missing, "failed_samples": failed,
                       "row_replay": details})
    return {"run": data.get("run"), "source_commit": data.get("source_commit"),
            "recorded_status": data.get("status"), "input": provenance,
            "source_intervals": intervals, "radius": outer,
            "record_integrity_passed": not issues,
            "operand_replay_complete": len(fields) == len(FIELDS)
                and all(item["mode_probe_coverage_complete"] and not item["operand_rows_unavailable"]
                        for item in fields),
            "recorded_raw_gate_passed": len(fields) == len(FIELDS)
                and all(item["recorded_gate_passed"] for item in fields),
            "issues": issues, "fields": fields}, lookup


def compare_results(current, previous):
    current_keys, previous_keys = set(current), set(previous)
    rows = []
    for key in sorted(current_keys & previous_keys):
        now, old = current[key], previous[key]
        old_scaled, new_scaled = _number(old["scaled_error"]), _number(now["scaled_error"])
        rows.append({"field": key[0], "mode": list(key[1:3]), "radius": float(key[3]),
                     "parent_scaled_residual": old_scaled, "current_scaled_residual": new_scaled,
                     "current_over_parent": new_scaled/old_scaled if old_scaled else None,
                     "stored_source_identical": now["source"] == old["source"],
                     "raw_value_difference": _number(now["raw_value"])-_number(old["raw_value"])})
    return {"physical_probe_sets_equal": current_keys == previous_keys,
            "matched_rows": len(rows), "current_only_rows": len(current_keys-previous_keys),
            "parent_only_rows": len(previous_keys-current_keys), "rows": rows,
            "convergence_established": False,
            "scope": "Two-grid saved diagnostic comparison; no solution-error bound or convergence order. chi2 forcing may change with the grid."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result", required=True, type=Path)
    parser.add_argument("--parent", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Output already exists; preserve earlier audits and choose a new path")
    current, provenance = _load(args.result)
    audit, current_rows = audit_result(current, provenance)
    output = {"schema": "saved-raw-grid-replay-v1", "python": sys.version,
              "platform": platform.platform(),
              "utility_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "scope": "Arithmetic on serialized binary64 inputs only. Exact rational roundoff differences exclude all field, source, truncation and physical uncertainty. Missing historical operands do not count as a successful stencil replay.",
              "difference_roundoff_scope": "Bounds Fraction(replayed_fourth)-Fraction(replayed_native)-exact_defect. It excludes any additional rounded binary64 subtraction of the two replayed outputs.",
              "scientific_functions_called": False, "current": audit}
    if args.parent:
        previous, previous_provenance = _load(args.parent)
        parent_audit, previous_rows = audit_result(previous, previous_provenance)
        output["parent"] = parent_audit
        output["comparison"] = compare_results(current_rows, previous_rows)
    output["record_integrity_passed"] = (audit["record_integrity_passed"]
                                           and output.get("parent", audit)["record_integrity_passed"])
    text = json.dumps(output, indent=2, allow_nan=False) + "\n"
    with args.output.open("x") as handle:
        handle.write(text)
    print(json.dumps({"output": str(args.output.resolve()),
                      "record_integrity_passed": output["record_integrity_passed"],
                      "current_record_integrity_passed": audit["record_integrity_passed"],
                      "parent_record_integrity_passed": output.get("parent", {}).get("record_integrity_passed"),
                      "operand_replay_complete": audit["operand_replay_complete"],
                      "recorded_raw_gate_passed": audit["recorded_raw_gate_passed"]}))
    return 0 if output["record_integrity_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
