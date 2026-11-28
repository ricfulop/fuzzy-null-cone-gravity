"""Authenticated complete parent-moment replay; no numerical method changes.

The only production payload is the five complete queries from failed run c8.
The failed run stays failed. No partial sum, field, source evaluation, inherited
error, or finite-difference result is imported. Loading and attachment belong
inside the tracked runner; importing this module does not load a fixture.

Wire format: ``collected-moment-replay-v1``. Canonical hashes use sorted JSON
keys, separators (',', ':'), ensure_ascii=True, allow_nan=False, UTF-8. The
source binding contains the complete catalogue and collector snapshot, minus
ONLY snapshot.statistics and snapshot.catalogue_provenance.calculation.
The configuration excludes ONLY its new top-level collected_moment_replay.
All other metadata, including caps, deadline and grid, is bound exactly.

Twenty immutable numerical/physics inputs are independently pinned below.
The new wrapper, adapter and this import codec are separate reviewed inputs.
The caller authenticates the complete fixture bytes by an external SHA256.
Every shape, directed interval, nominal and arithmetic gate is revalidated.
Attachment validates all five queries before installing any of them.

Private coupling: the unchanged provider's _moments cache stores
{mode: {name: {interval, center, record}}}; _completed is logical coverage.
An archived _Interval is reconstructed directly from its Decimal endpoints
and attached to the fresh engine. This performs no interval arithmetic and
does not recreate endpoints from a rounded binary64 error display.
Historical counters are evidence, never charged as new work. Subsequent
responses and the three missing queries use the unchanged inherited code.
"""

from collections.abc import Mapping
from copy import deepcopy
from decimal import Decimal as D, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as F
from hashlib import sha256
from math import inf, isfinite, nextafter
from pathlib import Path
from types import MappingProxyType
import json
import re
import traceback

from collected_simpson_reference import CollectedSimpsonExteriorTail
import localized_exterior_reference as _legacy


SCHEMA = "collected-moment-replay-v1"
MOMENTS = ("B", "C", "T", "T1")
FAMILIES = ("F3", "r0", "r1", "r2")
QUERY_KEYS = (("F3", "4"), ("F3", "5"), ("r0", "4"), ("r1", "4"), ("r2", "4"))
MODE_COUNTS = {"F3": 63, "r0": 92, "r1": 92, "r2": 84}
MAX_BYTES = 33_554_432
MAX_JSON_NODES = 1_000_000
MAX_JSON_DEPTH = 64
CONTROL_GROUPS = ("saved_query_roundtrip_and_poisoned_callbacks",
                  "strict_payload_and_gate_rejections",
                  "atomic_binding_and_duplicate_import_guards")
PARENT = {
    "run_id": "c8f535ba-fd40-4a7e-b4d1-c94a87fad89c",
    "source_commit": "48b31d6556714795deecc7e879dcacc9c4e1a15c", "status": "failed",
    "terminal_sha256": {
        "result": "0c8c8ed4992532ed12bead6a60985221117a8a63bdb53fed511fe371325b6654",
        "ledger": "f81561da69c28172ae6ec67edc37e8816f9b00fb75725105374a632984ffc3d8",
        "log": "8288d50428c96c491594dbb56bdebcc192e68757bc27eb0ae37b1aa0fe7565bc"}}
DEPENDENCY_SHA256 = {
    "third_response_check.py": "43228b433d305a246bce8405a7d706b655c4e3fe77639f68db0852c07bae86d9",
    "third_response_diagnostics.py": "2fe7b31dda38b8b3ebd2f11cad85f3c7995d6fba2d4083386248d40b21c4e31e",
    "sixth_reference_points.py": "17d0771f908f8e679df71bc3896ef98b525bdad2882ae28dc99f96473fa4848a",
    "sixth_unreduced_algebra.py": "233fb101ba5e10fff711b65194221536911507ab325b8b9a0e73624993942dcd",
    "spherical_origin_reference.py": "ac7322527d5b4d51861d22e89fc04c87ad509a6078f49192005e7eac09ead441",
    "unreduced_third_sources.py": "707c54189b294846a8b29d98f2a1015c4a1d58819a9a3beb4f3146c6d787f755",
    "localized_exterior_reference.py": "ea21df71b375b8e17957a107df5ede7035251a7998f63ea1bbd9fd95702421eb",
    "gaussian_radial_reference.py": "873a6327fda07d9f8b829e20f53c4f437cb9716b070dad2b6db716844d69f1ef",
    "spherical_york_reference.py": "366580b9321461ace0ce613f185e06b39ad615cd0698f544ca8cc745ed40b1eb",
    "spherical_green_reference.py": "daecd88439af4a41734c968c77ab842f04a1bc58d07742cec7f29626b572fc2e",
    "solid_harmonic_reference.py": "756d1bfd162af2faed2fa71166e5e335f1fc8f06db645d1c3d4bfd51d9b04722",
    "kelvin_exterior_reference.py": "5d995c6bdcded5b0d5e1920427596a20cbc756068427c4184395261be8594175",
    "higher_local_geometry.py": "beb2b9a7c00f414d675719f690929a6364025e2ad201adf421aef7631c47075a",
    "reduced_gaunt_exact.py": "7eeac1165a7fccc10d17a5b414d0ca1e91ae2be14a106a731f713e857ec004b4",
    "reduced_gaunt_vertices.py": "cd768efe6797f9aed892a41700e50fc55ea048d46a9694be9a373741653d5758",
    "york_operator_fields.py": "b622d7996c197a28c46085ceb0f980cdb4fe3d8a5339354155abbfc8b7f463d1",
    "third_response_first_reference.json": "f8f97e778d2caecce417a6e1cc55a1f122abb1894b425ed545c719dacb4c37cb",
    "collected_simpson_reference.py": "50c0f33c4511737d5b52148e9a7ef23cc4c0959e0b51a981e10f2585f73556e2",
    "collected_third_exterior.py": "4c0ad4e6f375df15ef06045ac26b86a3ad1823461b98af4c271a2970a42e58fc",
    "collected_exterior_feasibility.py": "1a775ef579569f0a888cb8fbc90afd3e85570a5cfca38fddd3900a020052279c"}


def _require(condition, message):
    if not condition:
        raise ValueError("Moment replay: " + message)


def _json(value):
    if isinstance(value, F):
        return str(value)
    if isinstance(value, Mapping):
        if all(isinstance(k, str) for k in value):
            return {k: _json(v) for k, v in value.items()}
        return [{"key": _json(k), "value": _json(v)} for k, v in value.items()]
    if isinstance(value, (tuple, list)):
        return [_json(v) for v in value]
    if type(value) is float:
        _require(isfinite(value), "nonfinite JSON float")
    if value is None or type(value) in (str, int, float, bool):
        return value
    raise TypeError("Moment replay unsupported metadata: " + type(value).__name__)


def canonical_sha256(value):
    return sha256(json.dumps(_json(value), sort_keys=True, separators=(",", ":"),
                             ensure_ascii=True, allow_nan=False).encode()).hexdigest()


def source_binding(collection_snapshot, catalogue):
    """Pure metadata conversion; no source/derivative compilation or calls."""
    collection = _json(collection_snapshot)
    _require(isinstance(collection, dict), "collection snapshot must be a mapping")
    collection.pop("statistics", None)
    _require(isinstance(collection.get("catalogue_provenance"), dict), "missing catalogue provenance")
    collection["catalogue_provenance"].pop("calculation", None)
    return {"catalogue": _json(catalogue), "collection": collection}


def scientific_config_binding(config):
    result = _json(config)
    _require(isinstance(result, dict), "scientific config must be a mapping")
    result.pop("collected_moment_replay", None)
    return result


def _freeze(value):
    if isinstance(value, dict):
        return MappingProxyType({k: _freeze(v) for k, v in value.items()})
    if isinstance(value, list):
        return tuple(_freeze(v) for v in value)
    return value


def _strict_pairs(pairs):
    result = {}
    for key, value in pairs:
        _require(key not in result, "duplicate JSON object key: " + key)
        result[key] = value
    return result


def _parse_int(text):
    _require(len(text) <= 4096, "JSON integer digit cap")
    return int(text)


def _parse_float(text):
    _require(len(text) <= 1024, "JSON float digit cap")
    value = float(text)
    _require(isfinite(value), "nonfinite JSON number")
    return value


def _reject_constant(text):
    raise ValueError("Moment replay nonfinite JSON constant: " + text)


def _json_limits(value):
    pending, nodes = [(value, 0)], 0
    while pending:
        item, depth = pending.pop()
        nodes += 1
        _require(nodes <= MAX_JSON_NODES and depth <= MAX_JSON_DEPTH, "JSON structural cap")
        if isinstance(item, dict):
            _require(all(len(k) <= 1024 for k in item), "JSON key length cap")
            pending.extend((v, depth+1) for v in item.values())
        elif isinstance(item, list):
            pending.extend((v, depth+1) for v in item)
        elif isinstance(item, str):
            _require(len(item) <= 20_000, "JSON string length cap")
    return nodes


def _decimal(value, name, nonnegative=False):
    _require(isinstance(value, str) and len(value) <= 1024, name+" must be a bounded Decimal string")
    out = D(value)
    _require(out.is_finite() and len(out.as_tuple().digits) <= 256
             and abs(out.as_tuple().exponent) <= 10000, name+" Decimal range")
    _require(not nonnegative or out >= 0, name+" must be nonnegative")
    return out


def _fraction(value):
    _require(type(value) in (int, float, str) or isinstance(value, F), "invalid exact numeric setting")
    if isinstance(value, str):
        _require(len(value) <= 1024, "numeric setting digit cap")
        if "/" not in value:
            number = D(value)
            _require(number.is_finite() and abs(number.as_tuple().exponent) <= 4096,
                     "numeric setting exponent cap")
    result = F(value)
    _require(max(abs(result.numerator).bit_length(), result.denominator.bit_length()) <= 16384,
             "numeric setting bit cap")
    return result


def _settings(config):
    values = config["collected_simpson"]
    _require(values.get("precision", 64) == 64 and values["panels"] == 8192
             and values.get("bounding_panels", 128) == 128, "saved precision/panel schedule mismatch")
    _require(tuple(values.get("mills_orders", (0, 4, 8))) == (0, 4, 8), "Mills schedule mismatch")
    _require(tuple(_fraction(r) for r in values["allowed_moment_radii"]) == (F(4), F(5))
             and _fraction(values["upper"]) == 12, "saved radius schedule mismatch")
    output = {}
    for key, target in (("absolute_tolerance", F(1, 100_000_000)),
                        ("relative_tolerance", F(1, 100_000_000)),
                        ("arithmetic_reserves", F(1, 10_000_000_000))):
        item = values[key]
        table = item if isinstance(item, Mapping) else {n: item for n in MOMENTS}
        _require(set(table) == set(MOMENTS), "incomplete moment settings")
        output[key] = {n: _fraction(v) for n, v in table.items()}
        _require(all(v == target for v in output[key].values()), "changed tolerance or arithmetic reserve")
    return output


def _pins(provided):
    _require(dict(provided) == DEPENDENCY_SHA256, "dependency manifest differs from archived pins")
    directory = Path(__file__).resolve().parent
    total = 0
    for name, expected in DEPENDENCY_SHA256.items():
        raw = (directory/name).read_bytes()
        total += len(raw)
        _require(sha256(raw).hexdigest() == expected, "current dependency source pin differs: " + name)
    return total


def _lower(number):
    with localcontext() as context:
        context.prec, context.rounding = 64, ROUND_FLOOR
        return D(number.numerator)/D(number.denominator)


def _mode(value):
    _require(isinstance(value, (list, tuple)) and len(value) == 2, "invalid mode shape")
    ell, magnetic = value
    _require(type(ell) is int and type(magnetic) is int and 0 <= ell <= 16 and abs(magnetic) <= ell,
             "invalid complete angular mode")
    return ell, magnetic


def _row(row, selected, name, settings):
    _require(isinstance(row, Mapping), "moment must be an object")
    _require(type(row.get("value")) is float and isfinite(row["value"]), "center must be finite binary64")
    center = D.from_float(row["value"])
    lo, hi = (_decimal(row[k], k) for k in ("lower_decimal", "upper_decimal"))
    _require(lo <= hi and lo <= center <= hi, "reversed interval or center outside interval")
    keys = ("absolute_error_decimal", "arithmetic_error_including_assembly_decimal",
            "arithmetic_reserve_lower_decimal", "arithmetic_reserve_ratio_upper_decimal",
            "point_arithmetic_error_bound_decimal", "sum_and_conversion_error_bound_decimal",
            "simpson_error_bound_decimal", "tail_bound_decimal", "allowance_lower_decimal")
    numbers = {k: _decimal(row[k], k, True) for k in keys}
    error, arithmetic = numbers[keys[0]], numbers[keys[1]]
    with localcontext() as context:
        context.prec, context.rounding = 64, ROUND_CEILING
        _require(error == max(center-lo, hi-center, D(0)), "directed absolute error mismatch")
        ratio = arithmetic/numbers["arithmetic_reserve_lower_decimal"]
        assembly = error-numbers["simpson_error_bound_decimal"]-numbers["tail_bound_decimal"]
    _require(arithmetic >= max(assembly, numbers["point_arithmetic_error_bound_decimal"],
                              numbers["sum_and_conversion_error_bound_decimal"]), "arithmetic decomposition mismatch")
    _require(numbers["arithmetic_reserve_ratio_upper_decimal"] == ratio, "arithmetic ratio mismatch")
    reserve = _lower(settings["arithmetic_reserves"][name])
    with localcontext() as context:
        context.prec, context.rounding = 64, ROUND_FLOOR
        center_lower = _lower(F(abs(row["value"])))
        allowance = _lower(settings["absolute_tolerance"][name]) + (
            _lower(settings["relative_tolerance"][name])*center_lower)
    _require(numbers["arithmetic_reserve_lower_decimal"] == reserve
             and numbers["allowance_lower_decimal"] == allowance, "stored tolerance or reserve mismatch")
    _require(arithmetic <= reserve and error <= allowance, "nominal or arithmetic gate rejected")
    for flag in ("accepted", "full_moment_tolerance_met", "arithmetic_reserve_verified"):
        _require(row.get(flag) is True, "missing successful acceptance flag: "+flag)
    for flag in ("inherited_coefficient_errors_included", "core_fd_errors_included"):
        _require(row.get(flag) is False, "invalid nominal-only scope: "+flag)
    _require(row.get("quadrature") == "composite Simpson; explicit fourth-derivative envelope", "quadrature label mismatch")
    upper = float(error)
    _require(isfinite(upper), "bound outside binary64 range")
    if D.from_float(upper) < error:
        upper = nextafter(upper, inf)
    _require(type(row.get("absolute_error_bound")) is float and row["absolute_error_bound"] == upper,
             "upward binary64 error display mismatch")
    _require(numbers["simpson_error_bound_decimal"] == _decimal(selected["simpson_remainder_bound_decimal"], "selected remainder", True)
             and numbers["tail_bound_decimal"] == _decimal(selected["tail_bound_decimal"], "selected tail", True)
             and row["mills_retained_terms"] == selected["mills_retained_terms"], "selected bound mismatch")
    # Exact Decimal-to-Fraction addition avoids suppressing an assembly excess.
    _require(F(arithmetic)+F(numbers["simpson_error_bound_decimal"])+F(numbers["tail_bound_decimal"]) >= F(error),
             "full component sum does not cover the interval")
    return lo, hi, arithmetic, ratio


def _bound(record, mode, name):
    _require(_mode(record["mode"]) == mode and record["moment"] == name, "bound mode/moment mismatch")
    expected_weight = dict(zip(MOMENTS, (1, 3, 2*mode[0]+2, 2*mode[0]+4)))[name]
    _require(record["radial_weight"] == expected_weight, "weighted moment power mismatch")
    for key in ("weighted_integrand_fingerprint", "weighted_fourth_derivative_fingerprint"):
        _require(isinstance(record[key], str) and re.fullmatch("[0-9a-f]{64}", record[key]), "invalid weighted-source fingerprint")
    choices = record["candidates"]
    _require(isinstance(choices, (list, tuple)) and len(choices) == 3, "incomplete Mills candidates")
    totals = []
    for candidate, n in zip(choices, (0, 4, 8)):
        _require(candidate["mills_retained_terms"] == n and candidate["base_panels"] == 4096
                 and candidate["actual_panels"] == 8192 and candidate["remainder_scale_exact"] == "1/16",
                 "candidate schedule mismatch")
        base = _decimal(candidate["base_remainder_upper_decimal"], "base remainder", True)
        remainder = _decimal(candidate["simpson_remainder_bound_decimal"], "remainder", True)
        tail = _decimal(candidate["tail_bound_decimal"], "tail", True)
        total = _decimal(candidate["remainder_plus_tail_bound_decimal"], "bound total", True)
        with localcontext() as context:
            context.prec, context.rounding = 64, ROUND_CEILING
            _require(remainder == base/16 and total == remainder+tail, "directed bound scaling or sum mismatch")
        totals.append(total)
    best = choices[min(range(3), key=lambda index: totals[index])]
    _require(dict(record["selected"]) == dict(best), "selected candidate is not the saved minimum")
    return best


def _validate_query(query, modes, settings):
    _require(set(query) == {"moment_result", "bounds_result", "plan_result", "ledger_line", "payload_sha256"},
             "query schema mismatch or partial query data")
    payload = {k: query[k] for k in ("moment_result", "bounds_result", "plan_result")}
    _require(canonical_sha256(payload) == query["payload_sha256"], "query payload hash mismatch")
    _require(type(query["ledger_line"]) is int and 1 <= query["ledger_line"] <= 16450, "invalid parent ledger line")
    moment, bounds, plan = (query[k] for k in ("moment_result", "bounds_result", "plan_result"))
    family, radius = moment["family"], moment["radius_exact"]
    _require((family, radius) in QUERY_KEYS, "query is not one of the five complete parent queries")
    count = 4*len(modes)
    for record in (moment, bounds, plan):
        _require(record["family"] == family and record["radius_exact"] == radius
                 and record["upper_exact"] == "12" and record["panels"] == 8192
                 and record["bounding_panels"] == 128, "query header mismatch")
    for key in ("expected_moment_count", "completed_moment_count", "accepted_moment_count", "arithmetic_reserve_verified_count"):
        _require(type(moment[key]) is int and moment[key] == count, "incomplete accepted query count")
    _require(moment["mode_count"] == len(modes) and plan["mode_count"] == len(modes)
             and plan["moment_records"] == count and plan["quadrature_nodes"] == 16385, "query plan coverage mismatch")
    powers = {power for ell, _ in modes for power in (1, 3, 2*ell+2, 2*ell+4)}
    factor_cost = sum(8+2*(p.bit_count()+p.bit_length()-1) for p in powers)
    _require(plan["quadrature_interval_operations"] == 144*len(modes)+16385*(8*len(modes)+factor_cost),
             "planned helper count mismatch")
    for flag in ("accepted", "arithmetic_reserve_verified"):
        _require(moment.get(flag) is True, "query acceptance missing")
    for flag in ("derived_response_acceptance_established", "inherited_coefficient_errors_included", "core_fd_errors_included"):
        _require(moment.get(flag) is False, "query scope exceeds parent moments")
    _require(moment["moment_units"] == "B,C,T,T1; unnormalized regular H_lm; inverse alpha excluded", "moment units mismatch")
    _require(bounds.get("actual_interval_bounds") is True and bounds.get("arithmetic_reserve_verified") is False,
             "bound-planning evidence is not actual arithmetic evidence")
    _require(len(bounds["moments"]) == count and len(moment["moments"]) == len(modes), "incomplete moment/bound rows")
    bound_map = {}
    for item in bounds["moments"]:
        key = (_mode(item["mode"]), item["moment"])
        _require(key not in bound_map, "duplicate bound mode/moment")
        bound_map[key] = item
    _require(set(bound_map) == {(m, n) for m in modes for n in MOMENTS}, "bound support mismatch")
    maximum, ratio_maximum, seen = D(0), D(0), set()
    for group in moment["moments"]:
        _require(set(group) == {"mode", *MOMENTS}, "moment mode group schema mismatch")
        mode = _mode(group["mode"])
        _require(mode in modes and mode not in seen, "duplicate or undeclared moment mode")
        seen.add(mode)
        for name in MOMENTS:
            selected = _bound(bound_map[mode, name], mode, name)
            _, _, arithmetic, ratio = _row(group[name], selected, name, settings)
            maximum, ratio_maximum = max(maximum, arithmetic), max(ratio_maximum, ratio)
    _require(seen == set(modes), "missing moment modes")
    _require(_decimal(moment["actual_arithmetic_maximum_decimal"], "query arithmetic maximum", True) == maximum
             and _decimal(moment["maximum_arithmetic_reserve_ratio_upper_decimal"], "query reserve ratio maximum", True) == ratio_maximum,
             "query arithmetic summary mismatch")
    return count


class ReplayedCollectedSimpsonExteriorTail(CollectedSimpsonExteriorTail):
    """Same provider arithmetic; imported logical coverage is separately named."""
    def __init__(self, *args, **kwargs):
        self._replay_imports = []
        self._replay_identity = None
        super().__init__(*args, **kwargs)

    def statistics(self):
        result = super().statistics()
        imported = len(self._replay_imports)
        result.update({"imported_queries": imported,
            "imported_moment_records": sum(r["accepted_moment_count"] for r in self._replay_imports),
            "imported_query_keys": [[r["family"], r["radius_exact"]] for r in self._replay_imports],
            "new_query_attempts": result["query_attempts"],
            "new_queries_completed": result["queries_completed"],
            "new_accepted_queries": result["accepted_queries"]-imported,
            "queries_completed": result["queries_completed"]+imported,
            "historical_work_not_charged": True,
            "imported_historical_work": _json(self._replay_imports),
            "replay_identity": _json(self._replay_identity),
            "actual_arithmetic_maximum_scope": "newly computed queries only; historical maxima retained per import",
            "simpson_and_bound_work_scope": "current process only; imported historical counters excluded"})
        return result

    def provenance(self):
        result = super().provenance()
        result["accepted_moment_replay"] = {"identity": _json(self._replay_identity),
            "imported_query_keys": [[r["family"], r["radius_exact"]] for r in self._replay_imports],
            "no_partial_queries_imported": True, "no_fields_or_source_evaluations_imported": True,
            "base_numerical_provider_sha256": DEPENDENCY_SHA256["collected_simpson_reference.py"]}
        return result


class AcceptedMomentReplay:
    """Immutable validated fixture plus one production attachment lifecycle."""
    def __init__(self, *args, **kwargs):
        raise TypeError("Use AcceptedMomentReplay.from_json_bytes")

    @classmethod
    def from_json_bytes(cls, data, *, expected_sha256, max_bytes=MAX_BYTES, progress=None):
        work = {"bytes": 0, "json_nodes": 0, "validated_queries": 0,
                "validated_moment_rows": 0, "dependency_bytes_hashed": 0,
                "source_or_quadrature_calls": 0}
        try:
            _require(type(data) is bytes and type(max_bytes) is int and 1 <= max_bytes <= MAX_BYTES,
                     "byte input or max_bytes declaration invalid")
            work["bytes"] = len(data)
            _require(len(data) <= max_bytes, "fixture byte cap exceeded")
            _require(isinstance(expected_sha256, str) and re.fullmatch("[0-9a-f]{64}", expected_sha256), "invalid expected fixture digest")
            digest = sha256(data).hexdigest()
            _require(digest == expected_sha256, "external fixture SHA256 mismatch")
            document = json.loads(data, object_pairs_hook=_strict_pairs, parse_int=_parse_int,
                                  parse_float=_parse_float, parse_constant=_reject_constant)
            work["json_nodes"] = _json_limits(document)
            _require(set(document) == {"schema", "parent", "source_binding", "source_binding_sha256",
                "scientific_config", "scientific_config_sha256", "dependency_sha256", "queries"}, "bundle schema mismatch")
            _require(document["schema"] == SCHEMA and document["parent"] == PARENT, "parent lineage mismatch")
            binding, config = document["source_binding"], document["scientific_config"]
            _require(set(binding) == {"catalogue", "collection"}, "source binding schema mismatch")
            _require(canonical_sha256(binding) == document["source_binding_sha256"], "source binding hash mismatch")
            _require(canonical_sha256(config) == document["scientific_config_sha256"]
                     and "collected_moment_replay" not in config, "scientific config hash mismatch")
            _require(config.get("source_intervals") == 256, "parent radial grid mismatch")
            settings = _settings(config)
            work["dependency_bytes_hashed"] = _pins(document["dependency_sha256"])
            families = binding["collection"]["families"]
            _require(set(families) == set(FAMILIES), "source binding requires all four families")
            mode_map = {}
            for family in FAMILIES:
                modes = tuple(_mode(m) for m in families[family]["mode_keys"])
                _require(len(modes) == MODE_COUNTS[family] and len(set(modes)) == len(modes), "source binding mode coverage")
                mode_map[family] = modes
            queries, seen, lines = document["queries"], set(), set()
            _require(isinstance(queries, list) and len(queries) == 5, "exactly five complete queries required")
            for query in queries:
                key = query["moment_result"]["family"], query["moment_result"]["radius_exact"]
                _require(key in QUERY_KEYS and key not in seen, "duplicate or unexpected complete query")
                _require(query["ledger_line"] not in lines, "duplicate completion ledger line")
                rows = _validate_query(query, mode_map[key[0]], settings)
                work["validated_queries"] += 1
                work["validated_moment_rows"] += rows
                seen.add(key)
                lines.add(query["ledger_line"])
            _require(seen == set(QUERY_KEYS) and work["validated_moment_rows"] == 1576, "incomplete imported coverage")
            result = object.__new__(cls)
            result._document, result._digest, result._work = _freeze(document), digest, _freeze(work)
            result._attached = False
            if progress:
                progress({"stage": "collected_moment_replay_validated", "validation_result": result.summary()})
            return result
        except Exception as exc:
            if progress:
                try:
                    progress({"stage": "collected_moment_replay_validation_failure", "failure_result": {
                        "exception": type(exc).__name__, "message": str(exc), "work": work,
                        "source_or_quadrature_calls": 0}})
                except Exception:
                    pass  # Preserve the original validation failure.
            raise

    def summary(self):
        return {"passed": True, "schema": SCHEMA, "bundle_sha256": self._digest,
                "parent": _json(self._document["parent"]), "queries": 5, "moment_records": 1576,
                "source_binding_sha256": self._document["source_binding_sha256"],
                "scientific_config_sha256": self._document["scientific_config_sha256"],
                "dependency_sha256": _json(self._document["dependency_sha256"]),
                "validation_work": _json(self._work), "attached": self._attached}

    def attach(self, providers, *, collection_snapshot, catalogue, scientific_config, progress=None):
        """Validate all bindings first, then install complete immutable evidence."""
        try:
            _require(not self._attached, "replay object already attached")
            _require(isinstance(providers, Mapping) and set(providers) == set(FAMILIES), "attachment requires exactly four providers")
            binding = source_binding(collection_snapshot, catalogue)
            _require(canonical_sha256(binding) == self._document["source_binding_sha256"], "fresh source/catalogue fingerprint mismatch")
            config = scientific_config_binding(scientific_config)
            _require(canonical_sha256(config) == self._document["scientific_config_sha256"], "fresh scientific config fingerprint mismatch")
            dependency_bytes = _pins(self._document["dependency_sha256"])
            settings = _settings(config)
            for name, provider in providers.items():
                _require(type(provider) is ReplayedCollectedSimpsonExteriorTail and provider.family_name == name,
                         "attachment requires typed replay providers")
                _require(not provider._moments and not provider._completed and not provider._query_summaries
                         and not provider._replay_imports and provider._active_query is None,
                         "provider has existing or partial query state")
                _require(all(provider._simpson_work.counts[key] == 0 for key in (
                    "moment_queries", "quadrature_nodes", "callback_calls", "source_jet_calls", "moment_records")),
                    "provider has already attempted numerical queries")
                expected_modes = tuple(_mode(m) for m in binding["collection"]["families"][name]["mode_keys"])
                _require(tuple(provider.mode_keys) == expected_modes and provider.radius_exact == 4
                         and provider.allowed_moment_radii == (F(4), F(5)) and provider.upper_exact == 12
                         and provider.panels == 8192 and provider.bounding_panels == 128
                         and provider.engine.precision == 64 and provider.mills_orders == (0, 4, 8),
                         "fresh provider modes/anchor/numerical schedule mismatch")
                _require(dict(provider.atol) == settings["absolute_tolerance"]
                         and dict(provider.rtol) == settings["relative_tolerance"]
                         and dict(provider.reserves) == settings["arithmetic_reserves"], "fresh provider tolerances mismatch")
                options = config["collected_simpson"]
                _require(provider._simpson_work.limits == options["caps"]
                         and all(provider._bound_work.limits.get(k) == v for k, v in options["bounds_caps"].items())
                         and all(provider.work.limits.get(k) == v for k, v in options["provider_caps"].items()),
                         "fresh provider resource declaration mismatch")
            # Build all exact cache objects before changing any provider. No
            # source/engine helper is called: _Interval only validates endpoints.
            staged, imports = [], []
            for query in self._document["queries"]:
                record = query["moment_result"]
                family, radius = record["family"], F(record["radius_exact"])
                provider, values = providers[family], {}
                for group in record["moments"]:
                    mode = tuple(group["mode"])
                    values[mode] = {}
                    for name in MOMENTS:
                        row = group[name]
                        interval = _legacy._Interval(D(row["lower_decimal"]), D(row["upper_decimal"]), provider.engine)
                        values[mode][name] = {"interval": interval, "center": row["value"], "record": _json(row)}
                imported = {"family": family, "radius_exact": str(radius), "mode_count": record["mode_count"],
                    "accepted_moment_count": record["accepted_moment_count"], "accepted": True,
                    "arithmetic_reserve_verified": True, "origin": "authenticated_complete_parent_query",
                    "payload_sha256": query["payload_sha256"], "ledger_line": query["ledger_line"],
                    "parent_run": PARENT["run_id"], "parent_source_commit": PARENT["source_commit"],
                    "bundle_sha256": self._digest, "historical_work_not_charged": True,
                    "actual_arithmetic_maximum_decimal": record["actual_arithmetic_maximum_decimal"],
                    "maximum_arithmetic_reserve_ratio_upper_decimal": record["maximum_arithmetic_reserve_ratio_upper_decimal"],
                    "historical_work": _json(record["work"]),
                    "historical_bound_work": _json(query["bounds_result"]["work"]),
                    "source_or_quadrature_calls": 0}
                staged.append((provider, radius, values, imported))
                imports.append(imported)
            identity = {"bundle_sha256": self._digest, "source_binding_sha256": self._document["source_binding_sha256"],
                        "scientific_config_sha256": self._document["scientific_config_sha256"],
                        "parent_run": PARENT["run_id"], "parent_source_commit": PARENT["source_commit"]}
            for provider, radius, values, imported in staged:
                provider._moments[radius] = values
                provider._completed.append({"radius_exact": str(radius), "panels": 8192,
                    "upper_exact": "12", "arithmetic_reserve_verified": True,
                    "origin": "imported", "parent_run": PARENT["run_id"], "payload_sha256": imported["payload_sha256"]})
                provider._replay_imports.append(deepcopy(imported))
                provider._replay_identity = dict(identity)
            self._attached = True
            result = {"passed": True, "imported_queries": 5, "imported_moment_records": 1576,
                "newly_computed_queries": 0, "source_or_quadrature_calls": 0,
                "historical_work_not_charged": True, **identity,
                "dependency_sha256": _json(self._document["dependency_sha256"]),
                "queries": [{k: r[k] for k in ("family", "radius_exact", "mode_count", "accepted_moment_count", "payload_sha256", "ledger_line")} for r in imports],
                "import_validation_work": {"dependency_bytes_hashed": dependency_bytes,
                    "interval_objects_restored": 1576, "validated_complete_queries": 5,
                    "validated_moment_rows_at_load": self._work["validated_moment_rows"],
                    "source_or_quadrature_calls": 0}}
            if progress:
                for imported in imports:
                    progress({"stage": "collected_moment_replay_query_imported", "import_result": _json(imported)})
                progress({"stage": "collected_moment_replay_attached", "replay_result": deepcopy(result)})
            return result
        except Exception as exc:
            if progress:
                try:
                    progress({"stage": "collected_moment_replay_attachment_failure", "failure_result": {
                        "exception": type(exc).__name__, "message": str(exc), "attached": self._attached,
                        "source_or_quadrature_calls": 0}})
                except Exception:
                    pass  # Preserve the original attachment failure.
            raise


class _PoisonedFamily:
    """Control fixture: any attempted evaluation/derivative is a hard error."""
    def __init__(self, name, modes, counts):
        self.name, self.mode_keys, self.radius_exact = name, modes, F(4)
        self.counts = counts

    def source_regular_jets(self, *args, **kwargs):
        self.counts["poisoned_source_calls"] += 1
        raise AssertionError("Replay control attempted a source callback")

    def weighted_derivative(self, *args, **kwargs):
        self.counts["poisoned_derivative_calls"] += 1
        raise AssertionError("Replay control attempted derivative compilation")


class _ControlHarness:
    def __init__(self, replay, progress):
        self.original, self.progress = replay, progress
        self.original_before = replay.summary()
        self.work = {"provider_objects": 0, "validation_attempts": 0,
            "reserved_validation_rows": 0, "actual_validated_rows": 0,
            "public_cache_record_queries": 0, "expected_rejections": 0,
            "poisoned_source_calls": 0, "poisoned_derivative_calls": 0}
        self.limits = {"provider_objects": 16, "validation_attempts": 24,
                       "reserved_validation_rows": 40_000, "expected_rejections": 32}
        self.levels, self.groups, self.expected_name = [], [], None
        self.providers = []
        self.successful_validation_summaries = []

    def charge(self, key, amount=1):
        _require(self.work[key]+amount <= self.limits.get(key, 2**63-1), "control work cap: "+key)
        self.work[key] += amount

    def forward(self, event):
        row = deepcopy(event)
        row["replay_control_only"] = True
        if self.expected_name:
            row["expected_rejection"] = True
            row["expected_rejection_name"] = self.expected_name
        if self.progress:
            self.progress(row)

    def snapshot(self):
        return {"counts": dict(self.work), "limits": dict(self.limits),
                "actual_validated_rows_meaning": "rows in fully validated queries; not attempted row visits within a rejected query",
                "reserved_validation_rows_meaning": "1576 per parsing/validation attempt bounds partial-query visits; preparse byte-cap probe reserves zero rows",
                "provider_work": [provider.statistics() for provider in self.providers],
                "validation_summaries": deepcopy(self.successful_validation_summaries),
                "original_replay_attached": self.original._attached}

    def check(self, name, condition, **details):
        record = {"name": name, "passed": bool(condition), **details}
        self.levels.append(record)
        self.forward({"stage": "collected_moment_replay_control_level_completed", "level_result": record})
        if not condition:
            raise AssertionError("Replay control failed: "+name)

    def validate(self, document=None, raw=None):
        self.charge("validation_attempts")
        self.charge("reserved_validation_rows", 1576)
        if raw is None:
            raw = json.dumps(document, sort_keys=True, separators=(",", ":"),
                             ensure_ascii=True, allow_nan=False).encode()
        def progress(event):
            if "validation_result" in event:
                self.work["actual_validated_rows"] += event["validation_result"]["validation_work"]["validated_moment_rows"]
            elif "failure_result" in event:
                self.work["actual_validated_rows"] += event["failure_result"]["work"]["validated_moment_rows"]
            self.forward(event)
        result = AcceptedMomentReplay.from_json_bytes(raw, expected_sha256=sha256(raw).hexdigest(), progress=progress)
        self.successful_validation_summaries.append(result.summary())
        return result

    def clone(self):
        return self.validate(_json(self.original._document))

    def make_providers(self, replay):
        document = replay._document
        options = _json(document["scientific_config"]["collected_simpson"])
        options["allowed_moment_radii"] = tuple(F(r) for r in options["allowed_moment_radii"])
        options["upper"] = F(options["upper"])
        output = {}
        for name in FAMILIES:
            self.charge("provider_objects")
            modes = tuple(tuple(m) for m in document["source_binding"]["collection"]["families"][name]["mode_keys"])
            # These zero declarations are fixture-only. The source methods are
            # poisoned; no claim is made that they represent the physical source.
            envelopes = {m: tuple(_legacy.GaussianEnvelope({}) for _ in range(3)) for m in modes}
            provider = ReplayedCollectedSimpsonExteriorTail(
                _PoisonedFamily(name, modes, self.work), envelopes,
                source_provenance={"fixture_only": True, "all_evaluation_methods_poisoned": True},
                progress=self.forward, **options)
            self.providers.append(provider)
            output[name] = provider
        return output

    def attach(self, replay, providers, *, binding=None, config=None):
        binding = _json(replay._document["source_binding"]) if binding is None else binding
        config = _json(replay._document["scientific_config"]) if config is None else config
        return replay.attach(providers, collection_snapshot=binding["collection"],
                             catalogue=binding["catalogue"], scientific_config=config, progress=self.forward)

    def expect(self, name, action, fragment):
        self.charge("expected_rejections")
        previous, self.expected_name = self.expected_name, name
        try:
            try:
                action()
            except (ValueError, TypeError, ArithmeticError) as exc:
                self.check(name, fragment in str(exc), expected_rejection=True,
                           exception=type(exc).__name__, message=str(exc), required_fragment=fragment)
            else:
                self.check(name, False, expected_rejection=True, required_fragment=fragment)
        finally:
            self.expected_name = previous


def _control_roundtrip(h):
    replay = h.clone()
    providers = h.make_providers(replay)
    before = {name: (dict(p._simpson_work.counts), p._bound_work.snapshot()) for name, p in providers.items()}
    summary = h.attach(replay, providers)
    h.check("complete_import_counts", summary["imported_queries"] == 5
            and summary["imported_moment_records"] == 1576 and summary["newly_computed_queries"] == 0)
    rows, keys = 0, []
    for query in replay._document["queries"]:
        saved = query["moment_result"]
        provider, radius = providers[saved["family"]], F(saved["radius_exact"])
        keys.append((saved["family"], str(radius)))
        for group in saved["moments"]:
            mode = tuple(group["mode"])
            records = provider.moment_records(*mode, radius)
            h.charge("public_cache_record_queries")
            for name in MOMENTS:
                row, cached = group[name], provider._moments[radius][mode][name]
                h.check("roundtrip_"+saved["family"]+"_"+str(radius)+"_"+str(mode)+"_"+name,
                    records["moments"][name] == _json(row)
                    and cached["center"].hex() == row["value"].hex()
                    and cached["interval"].lo == D(row["lower_decimal"])
                    and cached["interval"].hi == D(row["upper_decimal"])
                    and str(cached["interval"].lo) == row["lower_decimal"]
                    and str(cached["interval"].hi) == row["upper_decimal"],
                    family=saved["family"], radius_exact=str(radius), mode=list(mode), moment=name)
                rows += 1
    h.check("exact_5_query_1576_record_coverage", set(keys) == set(QUERY_KEYS) and rows == 1576)
    for name, provider in providers.items():
        stats = provider.statistics()
        expected = 2 if name == "F3" else 1
        current = dict(provider._simpson_work.counts)
        current["cache_hits"] = before[name][0]["cache_hits"]
        h.check("new_historical_work_separation_"+name,
            current == before[name][0] and provider._bound_work.snapshot() == before[name][1]
            and stats["imported_queries"] == expected and stats["new_accepted_queries"] == 0
            and stats["accepted_queries"] == expected and stats["queries_completed"] == expected
            and stats["new_queries_completed"] == 0 and stats["query_attempts"] == 0,
            imported_queries=stats["imported_queries"], actual_new_simpson_work=stats["simpson_work"])
    h.check("callbacks_and_derivatives_poisoned_but_unreached", h.work["poisoned_source_calls"] == 0
            and h.work["poisoned_derivative_calls"] == 0)


def _rehash_queries(document):
    for query in document["queries"]:
        query["payload_sha256"] = canonical_sha256({k: query[k] for k in ("moment_result", "bounds_result", "plan_result")})


def _control_rejections(h):
    h.expect("duplicate_JSON_key", lambda: h.validate(raw=b'{"schema":1,"schema":2}'), "duplicate JSON")
    def mutated(name, change, fragment):
        doc = _json(h.original._document)
        change(doc)
        _rehash_queries(doc)
        h.expect(name, lambda: h.validate(doc), fragment)
    mutated("duplicate_query", lambda d: d["queries"].__setitem__(1, deepcopy(d["queries"][0])), "duplicate or unexpected")
    mutated("partial_query_coverage", lambda d: d["queries"][0]["moment_result"].__setitem__("completed_moment_count", 251), "incomplete accepted")
    mutated("missing_mode", lambda d: d["queries"][0]["moment_result"]["moments"].pop(), "incomplete moment/bound")
    def reverse(doc):
        row = doc["queries"][0]["moment_result"]["moments"][0]["B"]
        row["lower_decimal"], row["upper_decimal"] = row["upper_decimal"], row["lower_decimal"]
    mutated("reversed_interval", reverse, "reversed interval")
    mutated("false_acceptance_flag", lambda d: d["queries"][0]["moment_result"]["moments"][0]["B"].__setitem__("accepted", False), "missing successful")
    mutated("arithmetic_error_mutation", lambda d: d["queries"][0]["moment_result"]["moments"][0]["B"].__setitem__("arithmetic_error_including_assembly_decimal", "1"), "arithmetic ratio")
    mutated("full_error_mutation", lambda d: d["queries"][0]["moment_result"]["moments"][0]["B"].__setitem__("absolute_error_decimal", "1"), "directed absolute error")
    mutated("dependency_pin_mutation", lambda d: d["dependency_sha256"].__setitem__("collected_simpson_reference.py", "0"*64), "dependency manifest")
    mutated("source_binding_mutation", lambda d: d["source_binding"]["collection"].__setitem__("radius_exact", "5"), "source binding hash")
    h.charge("validation_attempts")  # Preparse rejection: no row work reserved.
    h.expect("fixture_byte_cap", lambda: AcceptedMomentReplay.from_json_bytes(b"{}", expected_sha256=sha256(b"{}").hexdigest(), max_bytes=1), "byte cap")


def _control_atomic(h):
    replay = h.clone()
    providers = h.make_providers(replay)
    original = _json(replay._document["source_binding"])
    changed = deepcopy(original)
    changed["collection"]["basis"][0] += " changed"
    h.expect("fresh_source_binding_rejection", lambda: h.attach(replay, providers, binding=changed), "fresh source/catalogue fingerprint")
    config = _json(replay._document["scientific_config"])
    config["source_intervals"] = 128
    h.expect("fresh_scientific_config_rejection", lambda: h.attach(replay, providers, config=config), "fresh scientific config fingerprint")
    h.expect("missing_family_rejection", lambda: h.attach(replay, {k: v for k, v in providers.items() if k != "r2"}), "exactly four providers")
    # The final provider fails after the first three have been validated.
    providers["r2"]._active_query = {"fixture_only": True}
    try:
        h.expect("last_provider_partial_state_rejection", lambda: h.attach(replay, providers), "existing or partial query state")
    finally:
        providers["r2"]._active_query = None
    h.check("all_failed_attaches_leave_every_provider_empty", not replay._attached
            and all(not p._moments and not p._completed and not p._replay_imports for p in providers.values()))
    result = h.attach(replay, providers)
    before = {k: p.completed_moment_records() for k, p in providers.items()}
    h.expect("duplicate_single_use_attach", lambda: h.attach(replay, providers), "already attached")
    h.check("duplicate_attach_preserves_all_cached_payloads", before == {k: p.completed_moment_records() for k, p in providers.items()}
            and result["source_or_quadrature_calls"] == 0)


def run_replay_controls(replay, config, progress=None):
    """Three fixed inline groups; no quadrature, inverse, or source call.

    Uses fresh validated clones. The supplied production replay object is
    never attached, mutated, or reset. All stub providers have poisoned
    source and derivative methods. The fixed ceilings permit at most16
    providers,24 validation attempts,40000 reserved rows and32 rejections.
    """
    _require(type(replay) is AcceptedMomentReplay and not replay._attached, "controls need a pristine typed replay")
    _require(canonical_sha256(scientific_config_binding(config)) == replay._document["scientific_config_sha256"],
             "control scientific config mismatch")
    h = _ControlHarness(replay, progress)
    functions = (_control_roundtrip, _control_rejections, _control_atomic)
    for name, function in zip(CONTROL_GROUPS, functions):
        start = len(h.levels)
        try:
            function(h)
            h.check("production_replay_pristine_after_"+name, replay.summary() == h.original_before
                    and not replay._attached)
            result = {"name": name, "passed": True, "levels": deepcopy(h.levels[start:]), "work": h.snapshot(),
                      "source_or_quadrature_calls": 0, "scope": "authenticated stored-moment replay controls only"}
            h.groups.append(result)
            h.forward({"stage": "collected_moment_replay_control_completed", "control_result": result})
        except Exception as exc:
            result = {"name": name, "passed": False, "levels": deepcopy(h.levels[start:]),
                      "exception": type(exc).__name__, "message": str(exc), "traceback": traceback.format_exc(),
                      "work": h.snapshot(), "source_or_quadrature_calls": h.work["poisoned_source_calls"]}
            h.forward({"stage": "collected_moment_replay_control_exception", "control_result": result})
            raise
    return {"passed": True, "groups": h.groups, "control_groups": list(CONTROL_GROUPS),
            "required_group_count": 3, "work": h.snapshot(), "production_replay_pristine": True,
            "source_or_quadrature_calls": 0, "accuracy_certified": False}
