"""Replay unchanged PR #113 verification boundaries on local fixtures."""
from collections import Counter
from copy import deepcopy
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
LANE = Path("exploratory/wave53_hardening_schema_v5_r2")
GATE = json.loads((ROOT / "design_gate.json").read_bytes())
ENV = os.environ | {
    "PYTHONDONTWRITEBYTECODE": "1", "PYTEST_DISABLE_PLUGIN_AUTOLOAD": "1",
    "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
    "PATH": os.pathsep.join((str(Path.home() / ".elan/bin"), os.environ["PATH"])),
}
PASS = "SCHEMA_V5_R2_VERIFIED"


def process(args, *, cwd, input=None, timeout=180):
    return subprocess.run(args, cwd=cwd, input=input, capture_output=True,
                          text=True, env=ENV, timeout=timeout)


def clean_module(repo):
    lane = repo / LANE
    sys.path.insert(0, str(lane))
    import verdict
    import schema_v5_verifier_v2 as schema
    if Path(verdict.__file__).resolve().parent != lane.resolve():
        raise ValueError("wrong verdict module")
    return verdict, schema


def read(path):
    return json.loads(path.read_bytes())


def native(repo, v, schema):
    lane = repo / LANE
    filenames = {
        "record": "wave53_record", "card": "toe_parameter_card_v5", "gigalean": "gigalean_pins_v5",
        "lean_audit": "lean_audit", "figure_data": "figure_data",
    }
    options = {k: read(lane / "results" / f"{f}.json") for k, f in filenames.items()}
    options["lean_source_bytes"] = (lane / v.DESIGN["lean"]["source_relpath"]).read_bytes()
    for key in ("b4a", "b4b", "b4c"):
        options[key] = v.parse(v.read_pinned_blob(repo, "pr107_pr109_pins", "pr107_" + key))
    _, options["fresh"] = schema._read_pr103_fresh_reheating(repo)
    return v.read_sources(repo), schema._read_pr103_transport(repo), options


def replace(doc, path, value):
    for segment in path[:-1]:
        doc = doc[segment]
    doc[path[-1]] = value


def get(doc, path):
    for segment in path:
        doc = doc[segment]
    return doc


def fixture_rows(options):
    mutations = options["lean_audit"]["mutations"]
    name, other = list(mutations)[:2]
    advanced = next(i for i, r in enumerate(options["gigalean"]["records"])
                    if r["head_status"] == "advanced_signature_preserved")
    pin = options["gigalean"]["records"][advanced]
    fig = "04_b4c_6pt_klt_multiregge"
    cases = []

    def add(label, target, path, value, *, mode="value", invariant="", boundary="bundle"):
        cases.append({"id": f"L6-{len(cases) + 1:02d}", "label": label, "target": target, "path": list(path),
                      "new": value, "mode": mode, "invariant": invariant, "boundary": boundary})

    add("IEEE negative zero in a nonnegative real norm", "record", ("pillar_B4c", "ward_diffeo_max"), "-0.0",
        mode="literal", boundary="record_cli")
    add("IEEE negative zero in an exact integer field", "record", ("spark_custody", "paid_usd"), "-0.0",
        mode="literal", boundary="record_cli")
    add("JSON negative integer zero normalizes to zero", "record", ("spark_custody", "paid_usd"), "-0",
        mode="literal", boundary="record_cli")
    add("Scientific notation for an exact integer", "record", ("pillar_B4b", "total_rotated_pairs"), "5.12e2",
        mode="literal", boundary="record_cli")
    add("Equivalent noncanonical exponent for a real norm", "record", ("pillar_B4c", "ward_u1_max"), "0E+09",
        mode="literal", boundary="record_cli")
    add("Leading zero in an integer token", "record", ("spark_custody", "paid_usd"), "00",
        mode="literal", boundary="record_cli")
    add("Overflowing exponent in a nested norm", "record", ("pillar_B4b", "max_spreads", "spectrum"), "1e9999",
        mode="literal", invariant="PARSER", boundary="record_cli")
    add("Boolean inside B4b numeric spread map", "record", ("pillar_B4b", "max_spreads", "trace_distance"), False,
        invariant="PARSER", boundary="record_cli")
    add("Boolean substituted for pinned integer PQ charge", "card", ("canonical_parameters", "PQ_charges", "D1L"),
        True, invariant="PARSER")
    add("Boolean in figure certificate integer axiom count", "figure_data",
        ("03_gigalean_and_lean_audit", "lean_certificates", 0, "axioms"), False, invariant="PARSER")
    add("Leading-space canonical record key", "record", ("pillar_B4a", "areas_checked"), " areas_checked",
        mode="rename", invariant="PARSER", boundary="record_cli")
    add("Trailing-space key in a card provenance object", "card", ("provenance", "107", "commit"), "commit ",
        mode="rename", invariant="PARSER")
    add("Cyrillic homoglyph key added to a deep native figure row", "figure_data",
        ("01_rejection_matrix_71", "level5_rows", 0, "v2_rejected"), "v2_rejеcted",
        mode="extra", invariant="PARSER")
    add("Greek homoglyph key added to a deep card object", "card",
        ("pillars", "1_INV1", "exact_proton", "Weyl_components"), "Weyl_cοmponents",
        mode="extra", invariant="PARSER")
    add("Duplicate JSON key in record spread map", "record", ("pillar_B4b", "max_spreads", "spectrum"), False,
        mode="duplicate", invariant="PARSER", boundary="record_cli")
    add("Duplicate JSON key in card PQ charges", "card", ("canonical_parameters", "PQ_charges", "D1R"), 9,
        mode="duplicate", invariant="PARSER")
    add("Duplicate JSON key in nested figure row", "figure_data",
        ("01_rejection_matrix_71", "level5_rows", 0, "v2_rejected"), False, mode="duplicate", invariant="PARSER")
    add("Escaped duplicate declaration-name key in a pin", "gigalean",
        ("records", advanced, "declarations", 0, "name"), "forged", mode="escaped_duplicate",
        invariant="PARSER", boundary="pin_cli")
    add("Permute the two existing theorem mutation entries", "lean_audit", ("mutations", name), other,
        mode="swap", invariant="LEAN")
    add("Claim a semantic kill for the true well-typed expression true", "lean_audit",
        ("mutations", name, "mutation"), "true", invariant="LEAN")
    add("False original expression with correct Lean source digest", "lean_audit",
        ("mutations", name, "original"), "false", invariant="LEAN")
    add("Extra whitespace theorem key in mutation map", "lean_audit", ("mutations", name), name + " ",
        mode="rename", invariant="LEAN")
    add("Record embeds a changed mutation while separate audit is clean", "record",
        ("lean_certificate", "mutations", name, "mutation"), "true", invariant="LEAN")
    add("Real advanced head with altered theorem-name list", "gigalean",
        ("records", advanced, "theorem_names"), list(reversed(pin["theorem_names"])),
        invariant="PIN", boundary="pin_cli")
    add("Real advanced head with a declaration digest replaced by a raw signature digest", "gigalean",
        ("records", advanced, "declarations_sha256"), pin["declarations"][0]["signature_sha256"],
        invariant="PIN", boundary="pin_cli")
    add("Real advanced head with changed signature and recomputed declaration digest", "gigalean",
        ("records", advanced, "declarations", 0, "signature_sha256"),
        sha256(b"alternate raw signature").hexdigest(), mode="rehash", invariant="PIN", boundary="pin_cli")
    add("Index disclosure cites a real unrelated head", "gigalean",
        ("own_repo_index_disclosure", "indexed_head_sha"), [GATE["baseline"]], boundary="pin_cli")
    add("Pin metadata claims a different comparison baseline", "gigalean",
        ("own_repo_index_disclosure", "target_baseline_sha"), GATE["baseline"], boundary="pin_cli")
    add("Native figure slope breaks the explicit PR107 B4c bind", "figure_data", (fig, "mrk_max_slope"), 1.98,
        invariant="CROSS_BIND")
    add("Native figure PR109 slope replaced by an unrelated in-range value", "figure_data",
        (fig, "mrk_max_slope_pr109"), 1.98)
    add("Native record B4a cross-driver norm conflicts with unchanged source", "record",
        ("pillar_B4a", "unified_max_evr_vs_evx"), 4e-16)
    add("Native record B4b trace distance conflicts with unchanged source", "record",
        ("pillar_B4b", "min_trace_distance_ablation"), 0.3)
    add("Native record B4c slope conflicts with unchanged figure and source", "record",
        ("pillar_B4c", "multi_regge_max_slope"), 1.98)
    add("Card changes the recorded pin-file digest while intact ledger is supplied", "card",
        ("gigalean_v5_summary", "pins_file_sha256"), sha256(b"other pin ledger").hexdigest())
    add("Tamper supplied PR107 B4a JSON summary while native record is intact", "b4a",
        ("unified_max_evr_vs_evx",), 4e-16)
    add("Tamper supplied PR107 B4b JSON summary while native record is intact", "b4b",
        ("min_trace_distance_ablation",), 0.3)
    add("Tamper supplied PR107 B4c JSON summary while native figure is intact", "b4c",
        ("multi_regge_max_slope",), 1.98, invariant="CROSS_BIND")
    add("Couple forged PR107 B4c summary and figure so they agree", "b4c",
        ("multi_regge_max_slope",), 1.98, mode="coupled")
    add("Record reports 47 B4c rows with unchanged 48-row figure and upstream data", "record",
        ("pillar_B4c", "multi_regge_rows"), 47)
    return cases


def make_bytes(options, case):
    target, path, value, mode = [case[k] for k in ("target", "path", "new", "mode")]
    doc = deepcopy(options[target])
    old = get(doc, path)
    if mode == "rename" or mode == "extra":
        parent = get(doc, path[:-1])
        parent[value] = old
        if mode == "rename":
            del parent[path[-1]]
    elif mode == "swap":
        parent = get(doc, path[:-1])
        parent[path[-1]], parent[value] = parent[value], old
    elif mode in {"literal", "duplicate", "escaped_duplicate"}:
        sentinel = "__FIXTURE_TOKEN__"
        replace(doc, path, sentinel)
        if mode == "literal":
            return json.dumps(doc).replace(json.dumps(sentinel), value).encode(), old
        key = path[-1]
        duplicate = json.dumps(key)
        if mode == "escaped_duplicate":
            duplicate = '"\\u%04x%s"' % (ord(key[0]), key[1:])
        return json.dumps(doc).replace(
            f"{json.dumps(key)}: {json.dumps(sentinel)}",
            f"{duplicate}: {json.dumps(value)}, {json.dumps(key)}: {json.dumps(old)}",
        ).encode(), old
    else:
        replace(doc, path, value)
        if mode == "rehash":
            row = get(doc, path[:2])
            hashed = json.dumps(row["declarations"], sort_keys=True, separators=(",", ":")).encode()
            row["declarations_sha256"] = sha256(hashed).hexdigest()
    return json.dumps(doc, allow_nan=False).encode(), old


def cli(repo, mode, raw):
    lane = repo / LANE
    with TemporaryDirectory(prefix="w53-vector-") as temp:
        fixture = Path(temp) / "fixture.json"
        fixture.write_bytes(raw)
        if mode == "pin_cli":
            response = process([sys.executable, "-B", "gigalean_pin_verifier_v2.py", "--verify-file", fixture],
                               cwd=lane)
            if response.returncode:
                tail = response.stderr.splitlines()[-1]
                if not tail.startswith("ValueError:"):
                    raise RuntimeError(tail)
            else:
                tail = "verified"
            return {"verdict": PASS if response.returncode == 0 else "INVALID_FAIL_CLOSED", "reason": tail}
        response = process([sys.executable, "-B", "verdict.py", fixture], cwd=lane)
        if response.returncode != 0:
            raise RuntimeError(response.stderr)
        result = json.loads(response.stdout)
        reason = result["schema_errors"] + result["obstructions"] + result["incomplete"]
        return {"verdict": result["verdict"], "reason": "; ".join(reason) or "verified"}


def level6(repo):
    v, schema = clean_module(repo)
    sources, transport, options = native(repo, v, schema)
    control = {
        "bundle": v.evaluate_schema_v5_r2(sources, transport, **options)["verdict"],
        "record_cli": cli(repo, "record_cli", json.dumps(options["record"]).encode())["verdict"],
        "pin_cli": cli(repo, "pin_cli", json.dumps(options["gigalean"]).encode())["verdict"],
    }
    if set(control.values()) != {PASS}:
        raise ValueError(control)
    rows = []
    for case in fixture_rows(options):
        target, boundary = case["target"], case["boundary"]
        raw, old = make_bytes(options, case)
        if boundary == "bundle":
            try:
                trial = options | {target: v.parse(raw)}
                if case["mode"] == "coupled":
                    figure = deepcopy(trial["figure_data"])
                    figure["04_b4c_6pt_klt_multiregge"]["mrk_max_slope"] = case["new"]
                    trial["figure_data"] = figure
                result = v.evaluate_schema_v5_r2(sources, transport, **trial)
            except ValueError as exc:
                result = {"verdict": "INVALID_FAIL_CLOSED", "reason": str(exc)}
        else:
            result = cli(repo, boundary, raw)
        rows.append(case | {"old": old, "result": result, "accepted": result["verdict"] == PASS})
    return {"controls": control, "rows": rows}


def lean_claims(options):
    from lean_probe import semantic_trial
    source = options["lean_source_bytes"].decode()
    theorem, other = list(options["lean_audit"]["mutations"])[:2]
    original_rows = options["lean_audit"]["mutations"]
    return {
        "theorem": theorem, "other": other,
        "swapped_original_differs": original_rows[theorem]["original"] != original_rows[other]["original"],
        "original_digest": sha256(options["lean_source_bytes"]).hexdigest(),
        "flipped_claim": semantic_trial(source, theorem, "true"),
        "genuine_negative_control": semantic_trial(source, theorem, original_rows[theorem]["mutation"]),
    }


def counterfactuals(repo):
    v, schema = clean_module(repo)
    target = repo / LANE / "results"
    primary = read(target / "wave53_record.json")
    ledger = read(target / "schema_v5_r2_audit.json")
    archive = v.parse(v.read_pinned_blob(repo, "pr107_pr109_pins", "pr109_counterfactuals"))
    independent = schema.build_upgraded_record(
        repo, source="pr109", lean_audit=primary["lean_certificate"],
        gl_summary=ledger["gigalean_summary"], figures=primary["figures"],
    )
    documented, synthetic = {}, []
    for name, item in archive["cases"].items():
        doc = deepcopy(primary)
        for digit in item["independent_pillars"]:
            key = "pillar_B4" + "abc"[int(digit) - 1]
            doc[key] = independent[key]
        count = item["strict_live_heads"]
        doc["pillar_H"].update(gigalean_pins_verified=count,
                               gigalean_advanced_heads_preserved=count - doc["pillar_H"]["gigalean_exact_heads"])
        expected = PASS if count == 12 else "PARTIAL_R2"
        documented[name] = {"expected": expected, "observed": cli(repo, "record_cli", json.dumps(doc).encode()),
                            "independent_pillars": item["independent_pillars"], "pins_credited": count}
    tol = v.DESIGN["tolerances"]
    invalid, obstructed, partial = "INVALID_FAIL_CLOSED", "OBSTRUCTED", "PARTIAL_R2"
    a, b, c = ("pillar_B4" + suffix for suffix in "abc")
    ev = tol["b4a_unified_cross_driver_max"]
    spread = tol["b4b_invariant_max_spread"]
    ward = tol["b4c_ward_max"]
    slopes = tol["b4c_multi_regge_slope_ceiling"]
    cases = [
        ((a, "unified_max_evr_vs_evx"), math.nextafter(ev, 0), PASS),
        ((a, "unified_max_evr_vs_evx"), ev, obstructed),
        ((a, "mpmath_dps"), 60.0, invalid),
        ((a, "unified_max_evr_vs_evx"), -1e-300, invalid),
        ((b, "min_trace_distance_ablation"), tol["b4b_ablation_signal_min"], PASS),
        ((b, "min_trace_distance_ablation"), 0, obstructed),
        ((b, "min_trace_distance_ablation"), 2, PASS),
        ((b, "min_trace_distance_ablation"), math.nextafter(2, math.inf), invalid),
        ((b, "total_rotated_pairs"), 511, invalid),
        ((b, "max_spreads", "trace_distance"), spread, obstructed),
        ((c, "multi_regge_max_slope"), math.nextafter(slopes, 0), PASS),
        ((c, "multi_regge_max_slope"), slopes, obstructed),
        ((c, "multi_regge_max_slope"), 0, invalid),
        ((c, "ward_diffeo_max"), ward, PASS),
        ((c, "ward_diffeo_max"), math.nextafter(ward, math.inf), obstructed),
    ]

    def score(doc, mask, path, value, expected):
        actual = cli(repo, "record_cli", json.dumps(doc).encode())
        synthetic.append({"id": f"S{len(synthetic):03d}", "b4_source_mask": mask, "path": list(path),
                          "value": value, "expected": expected, "observed": actual})

    for mask in range(8):
        doc = deepcopy(primary)
        for bit, key in enumerate((a, b, c)):
            if mask & (1 << bit):
                doc[key] = independent[key]
        for path, value, expected in cases:
            trial = deepcopy(doc)
            replace(trial, path, value)
            score(trial, mask, path, value, expected)
    for path, value, expected in [
        ((c, "multi_regge_rows"), tol["b4c_multi_regge_min_rows"] - 1, partial),
        (("figures", "visually_inspected"), False, partial),
        (("spark_custody", "paid_usd"), 1, partial),
        (("pillar_H", "gigalean_total_declarations"), 319, partial),
    ]:
        doc = deepcopy(primary)
        replace(doc, path, value)
        score(doc, 0, path, value, expected)
    return {"documented": documented, "synthetic": synthetic}


ISOLATED_EVALUATOR = """
import json, sys
from verdict import evaluate_schema_v5_r2
s, transport, opts = json.load(sys.stdin)
if 'lean_source_bytes' in opts:
    opts['lean_source_bytes'] = bytes.fromhex(opts['lean_source_bytes'])
print(json.dumps(evaluate_schema_v5_r2(s, bytes.fromhex(transport), **opts)))
"""


def regress_clone(repo):
    v, schema = clean_module(repo)
    lane = repo / LANE
    counter = Counter()
    pinned_optimizer = schema.evaluate_schema_v5_r2

    def isolated(sources, transport, **options):
        opts = dict(options)
        if "lean_source_bytes" in opts:
            opts["lean_source_bytes"] = opts["lean_source_bytes"].hex()
        child = process([sys.executable, "-B", "-c", ISOLATED_EVALUATOR], cwd=lane,
                        input=json.dumps([sources, transport.hex(), opts]))
        if child.returncode != 0:
            raise RuntimeError(child.stderr)
        actual = json.loads(child.stdout)
        counter[actual["verdict"]] += 1
        return actual

    # Child processes already exist upstream for L5 and the pin CLI vectors.
    # Dispatch every Level-4 and PR103 evaluator call to its own child as well.
    schema.evaluate_schema_v5_r2 = isolated
    try:
        _, _, evidence = schema.run_schema_v5_r2(repo, checking=True)
    finally:
        schema.evaluate_schema_v5_r2 = pinned_optimizer
    bonus = evidence["g02_and_level5_pin_tests"]["G02f_unapproved_advanced_head"]
    return {
        "matrix": evidence["rejection_matrix"],
        "clean_pr107": evidence["clean_physics_verification"]["pr107_b4_verdict"],
        "clean_pr109": evidence["clean_physics_verification"]["pr109_b4_verdict"],
        "separately_dispatched_verdict_counts": dict(counter),
        "level4": evidence["level4_closure"]["vectors"],
        "pr103": evidence["pr103_38_tamper_closure"]["vectors"],
        "level5": evidence["level5_closure"]["rows"],
        "pin_vectors": evidence["g02_pin_closure"],
        "pin_bonus": bonus,
    }


def replay(repo):
    with TemporaryDirectory(prefix="w53-regression-") as temp:
        clone = Path(temp) / "clone"
        subprocess.run(["git", "clone", "--quiet", "--no-local", "--single-branch",
                        "--branch", "main", str(repo), str(clone)], check=True, env=ENV)
        subprocess.run(["git", "checkout", "--quiet", "--detach", GATE["baseline"]], cwd=clone, check=True, env=ENV)
        lane = clone / LANE
        result = {}
        cmds = {
            "reproduce": [sys.executable, "-B", "reproduce.py", "--check"],
            "pytest": [sys.executable, "-B", "-m", "pytest", "-W", "error", "-p", "no:cacheprovider", "-q"],
        }
        for name, args in cmds.items():
            proc = process(args, cwd=lane, timeout=300)
            if proc.returncode:
                raise RuntimeError(proc.stdout + proc.stderr)
            result[name] = {"returncode": proc.returncode, "milestones": [
                line for line in proc.stdout.splitlines() if not re.search(r"\d+ passed in ", line)
            ], "tests_passed": sum(int(x) for x in re.findall(r"(\d+) passed in ", proc.stdout))}
        child = process([sys.executable, "-B", str(ROOT / "target_probe.py"), "regress_clone", clone],
                        cwd=lane, timeout=300)
        if child.returncode:
            raise RuntimeError(child.stdout + child.stderr)
        result["isolated"] = json.loads(child.stdout)
        return result


def main():
    name = sys.argv[1]
    repo = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else ROOT.parents[1]
    if name == "level6":
        result = level6(repo)
        v, schema = clean_module(repo)
        _, _, options = native(repo, v, schema)
        result["live_lean_claims"] = lean_claims(options)
    else:
        result = {"counterfactuals": counterfactuals, "regress_clone": regress_clone, "replay": replay}[name](repo)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
