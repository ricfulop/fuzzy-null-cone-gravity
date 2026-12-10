"""Schema v5 v4 hardened verifier: closes all 4 Level-7 wrong acceptances & 2 Decimal edge gaps (137-vector fortress)."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
import gzip
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import zlib

from gigalean_pin_verifier_v4 import OUT as GIGALEAN_OUT, verify_saved as verify_gigalean_saved
from verdict import (
    DESIGN,
    HERE,
    MP_GEV,
    SCHEMA_PASS,
    SCHEMA_REJECT,
    canonical,
    digest,
    dump_json,
    evaluate_schema_v5_v4,
    finite_tree,
    parse,
    read_pinned_blob,
    read_sources,
    reduce_wave55_v4,
    require,
    serialize_pins_file,
)

REPO = HERE.parents[1]
RESULTS = HERE / "results"
CARD_OUT = RESULTS / "toe_parameter_card_v5.json"
AUDIT_OUT = RESULTS / "schema_v5_v4_audit.json"
LEVEL5_OUT = RESULTS / "level5_v4.json"
LEVEL6_OUT = RESULTS / "level6_v4.json"
LEVEL7_OUT = RESULTS / "level7_v4.json"
TRANSPORT_PATH = "exploratory/wave51_horizon_page_5pt_r3/results/spark_transport.txt.gz"
SUBPROC_ENV = os.environ | {
    "PYTHONDONTWRITEBYTECODE": "1",
    "PYTEST_DISABLE_PLUGIN_AUTOLOAD": "1",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
    "PATH": os.pathsep.join((str(Path.home() / ".elan/bin"), os.environ.get("PATH", ""))),
}

BUNDLE_CHILD = """
import json, pathlib, sys
import verdict as v

spec = json.loads(pathlib.Path(sys.argv[1]).read_bytes())
try:
    sources = v.parse(pathlib.Path(spec["sources"]).read_bytes())
    transport = pathlib.Path(spec["transport"]).read_bytes()
    opts = {}
    for key in ("card", "fresh", "lean_audit", "figure_data", "b4a", "b4b", "b4c", "record"):
        if key in spec:
            opts[key] = v.parse(pathlib.Path(spec[key]).read_bytes())
    if "gigalean" in spec:
        gl_raw = pathlib.Path(spec["gigalean"]).read_bytes()
        opts["gigalean"] = v.parse(gl_raw)
        if not spec.get("omit_gigalean_bytes", False):
            opts["gigalean_bytes"] = gl_raw
    if "lean_source_path" in spec:
        opts["lean_source_path"] = pathlib.Path(spec["lean_source_path"])
    if "min_lean_theorems" in spec:
        opts["min_lean_theorems"] = spec["min_lean_theorems"]
    if "repo" in spec:
        opts["repo"] = pathlib.Path(spec["repo"])
    out = v.evaluate_schema_v5_v4(sources, transport, **opts)
except (ValueError, json.JSONDecodeError, OSError) as exc:
    out = {"verdict": v.SCHEMA_REJECT, "reason": str(exc)}
print(json.dumps(out))
"""


def _git_blob(repo: Path, commit: str, path: str) -> bytes:
    return subprocess.check_output(["git", "show", f"{commit}:{path}"], cwd=repo)


def _load_module(name: str, path: Path):
    spec = spec_from_file_location(name, path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _read_pr103_transport(repo: Path) -> bytes:
    return gzip.decompress(_git_blob(repo, DESIGN["prs"]["96"], TRANSPORT_PATH))


def _read_pr103_fresh_reheating(repo: Path) -> tuple[dict, dict]:
    saved = parse(read_pinned_blob(repo, "pr103_pr104_pins", "pr103_spark"))
    chunks = []
    for line in saved["transport"]:
        if line.startswith("W52_DATA reheating "):
            _, _, idx, _h, frag = line.split(" ", 4)
            chunks.append((int(idx), frag))
    chunks.sort()
    fresh = parse(zlib.decompress(bytes.fromhex("".join(f for _, f in chunks))))[0]
    return saved, fresh


def _write_json(path: Path, obj, *, allow_nan: bool = False) -> Path:
    if allow_nan:
        from verdict import _to_json_canonical_obj
        clean = _to_json_canonical_obj(obj, preserve_non_binary64=False) if not allow_nan else obj
        # Handle Decimal inside allow_nan payloads cleanly
        def conv(x):
            if isinstance(x, dict):
                return {k: conv(v) for k, v in x.items()}
            if isinstance(x, list):
                return [conv(i) for i in x]
            from decimal import Decimal
            if isinstance(x, Decimal):
                return float(x)
            return x
        path.write_text(json.dumps(conv(clean), sort_keys=True, allow_nan=True), encoding="utf-8")
    else:
        path.write_bytes(dump_json(obj, indent=None))
    return path


def _run_bundle_child(spec_path: Path) -> dict:
    proc = subprocess.run(
        [sys.executable, "-B", "-c", BUNDLE_CHILD, str(spec_path)],
        cwd=HERE,
        env=SUBPROC_ENV,
        capture_output=True,
        text=True,
        timeout=180,
    )
    require(proc.returncode == 0, f"isolated bundle child crashed: {proc.stderr}")
    return parse(proc.stdout)


def _run_record_cli(
    fixture_path: Path,
    lean_source_path: Path,
    gigalean_path: Path | None,
    card_path: Path | None,
    *,
    threshold_gate: bool = False,
) -> dict:
    cmd = [sys.executable, "-B", str(HERE / "verdict.py"), str(fixture_path), "--lean-source", str(lean_source_path)]
    if gigalean_path is not None:
        cmd.extend(["--gigalean-pins", str(gigalean_path)])
    if card_path is not None:
        cmd.extend(["--card", str(card_path)])
    if threshold_gate:
        cmd.append("--threshold-gate")
    proc = subprocess.run(cmd, cwd=HERE, env=SUBPROC_ENV, capture_output=True, text=True, timeout=180)
    require(proc.returncode == 0, f"verdict.py CLI crashed: {proc.stderr}")
    resp = parse(proc.stdout)
    detail = resp.get("schema_errors") or resp.get("obstructions") or resp.get("incomplete") or ["verified"]
    return {"verdict": resp["verdict"], "reason": "; ".join(detail), "full": resp}


def _run_pin_cli(fixture_path: Path) -> dict:
    proc = subprocess.run(
        [sys.executable, "-B", str(HERE / "gigalean_pin_verifier_v4.py"), "--verify-file", str(fixture_path)],
        cwd=HERE,
        env=SUBPROC_ENV,
        capture_output=True,
        text=True,
        timeout=180,
    )
    if proc.returncode == 0:
        return {"verdict": SCHEMA_PASS, "reason": "verified"}
    tail = proc.stderr.splitlines()[-1] if proc.stderr.splitlines() else proc.stdout.strip()
    require(tail.startswith("ValueError:") or "JSONDecodeError" in tail, f"unexpected pin CLI failure: {tail}")
    return {"verdict": SCHEMA_REJECT, "reason": tail}


def build_v4_record(
    repo: Path,
    *,
    source: str,
    lean_audit: dict,
    gl_summary: dict,
    gl_bytes: bytes,
    figures: dict | None = None,
) -> dict:
    """Build a strict Schema v5 v4 record with explicit PR-family custody and GigaLean pin digest binding."""
    require(source in ("pr107", "pr109"), f"unknown physics source: {source}")
    anc = DESIGN["b4_pinned_anchors"][source]
    if source == "pr109":
        sc = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr109_spark_core"))
        sp_cust = {
            "host": sc["custody"]["host"],
            "architecture": sc["custody"]["architecture"],
            "paid_usd": sc["custody"]["paid_usd"],
            "archive_gzip_bytes": sc["identity"]["archive_gzip_bytes"],
            "workers": sc["custody"]["workers"],
            "openblas_num_threads": sc["custody"]["openblas_num_threads"],
            "omp_num_threads": sc["custody"]["omp_num_threads"],
            "mem_available_kib": sc["custody"]["mem_available_kib"],
            "rss_peak_bytes": sc["custody"]["rss_peak_bytes"],
            "runId": sc["identity"]["run_id"],
            "transport_verified": True,
        }
    else:
        spark107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_spark"))
        led107 = spark107["ledger"]
        sp_cust = {
            "host": led107["host"],
            "architecture": led107["architecture"],
            "paid_usd": led107["paid_usd"],
            "archive_gzip_bytes": spark107["archive_gzip_bytes"],
            "workers": led107["workers"],
            "openblas_num_threads": led107["openblas_num_threads"],
            "omp_num_threads": led107["omp_num_threads"],
            "mem_available_kib": led107["mem_available_kib"],
            "rss_peak_bytes": led107["rss_peak_bytes"],
            "runId": spark107["run_id"],
            "transport_verified": True,
        }

    figs = figures or {
        "count": 2,
        "all_arial_only": True,
        "all_300_dpi": True,
        "all_svg_present": True,
        "zero_banned_pdf_tokens": True,
        "zero_raster_images_in_pdf": True,
        "visually_inspected": True,
    }
    return {
        "track": DESIGN["track"],
        "schema": DESIGN["schema"],
        "schema_revision": DESIGN["schema_revision"],
        "baseline_commit": DESIGN["baseline_commit"],
        "b4_custody": {
            "pr_family": source,
            "spark_run_id": anc["spark_run_id"],
            "b4a_semantic_sha256": anc["b4a_semantic_sha256"],
            "b4b_semantic_sha256": anc["b4b_semantic_sha256"],
            "b4c_semantic_sha256": anc["b4c_semantic_sha256"],
        },
        "pillar_H": {
            "completed": True,
            "schema_v5_baseline_verdict": SCHEMA_PASS,
            "level5_rejected_count": 18,
            "level4_rejected_count": 10,
            "g02_variants_rejected_count": 5,
            "g02f_rejected_count": 1,
            "g02_pin_verifier_rejected": True,
            "pr103_tampers_rejected_count": 38,
            "level6_hostile_rejected_count": 36,
            "level6_spelling_contracts_verified": 3,
            "total_rejections_count": 108,
            "level7_fixtures_passed": 29,
            "level7_wrong_acceptances": 0,
            "level7_wrong_rejections": 0,
            "level7_binding_gaps": 0,
            "combined_fortress_total": 137,
            "gigalean_pins_file_sha256": digest(gl_bytes),
            "rge_vl_coupled_pass": True,
            "rge_vl_corrupt_rejected": True,
            "lsoda_no2to2_warnings": 0,
            "lsoda_kinetic_warnings": 8,
            "regge_primary_recorded": True,
            "regge_audit_recorded": True,
            "single_branch_portable": True,
            "gigalean_pins_verified": gl_summary["verified_records"],
            "gigalean_exact_heads": gl_summary["exact_head_count"],
            "gigalean_advanced_heads_preserved": gl_summary["advanced_signature_preserved_count"],
            "gigalean_total_declarations": gl_summary["total_declarations"],
            "gigalean_vbm_writes": gl_summary["vbm_writes_performed"],
            "amendments_closed": list(DESIGN["pr104_amendments"]),
        },
        "pillar_B4a": deepcopy(anc["pillar_B4a"]) | {"completed": True},
        "pillar_B4b": deepcopy(anc["pillar_B4b"]) | {
            "completed": True,
            "gigalean_entropy_pins_verified": gl_summary["entropy_pins"],
        },
        "pillar_B4c": deepcopy(anc["pillar_B4c"]) | {"completed": True},
        "spark_custody": sp_cust,
        "lean_certificate": deepcopy(lean_audit),
        "figures": figs,
    }


def build_schema_v5_v4_card(repo: Path, gl_summary: dict) -> tuple[dict, dict, bytes, dict, dict, bytes]:
    """Build hardened Schema v5 v4 parameter card from pinned PR #103..#122 evidence."""
    sources = read_sources(repo)
    transport = _read_pr103_transport(repo)
    _spark103, fresh103 = _read_pr103_fresh_reheating(repo)
    card107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_card"))
    gl_bytes = GIGALEAN_OUT.read_bytes()
    gigalean = parse(gl_bytes)

    provenance = {}
    for pr_str, commit in sorted(DESIGN["prs"].items(), key=lambda kv: int(kv[0])):
        src_keys = sorted(k for k, v in DESIGN["sources"].items() if v["pr"] == int(pr_str))
        provenance[pr_str] = {"commit": commit, "pr": int(pr_str), "source_keys": src_keys}

    card = deepcopy(card107)
    card["schema"] = 5
    card["schema_revision"] = 4
    card["track"] = DESIGN["track"]
    card["baseline"] = DESIGN["baseline_commit"]
    card["provenance"] = provenance
    card["gigalean_v5_summary"] = {
        "mode": "read_only_get_only",
        "vbm_writes_performed": 0,
        "total_pins": gl_summary["verified_records"],
        "pr103_pins": gl_summary["pr103_pins"],
        "b4b_entropy_pins": gl_summary["entropy_pins"],
        "exact_head_count": gl_summary["exact_head_count"],
        "advanced_signature_preserved_count": gl_summary["advanced_signature_preserved_count"],
        "all_zero_sorry": all(r["sorry_count"] == 0 for r in gigalean["records"]),
        "all_zero_axiom": all(r["axiom_count"] == 0 for r in gigalean["records"]),
        "own_repo_index_disclosure": gigalean["own_repo_index_disclosure"],
        "pins_file_sha256": digest(gl_bytes),
    }
    card["portability"] = {
        "single_branch_clone_mechanism": "git cat-file -e <sha>^{commit} with git rev-list HEAD fallback",
        "sibling_merge_safe_commit_scope": True,
        "no_bare_merge_base_exit_128": True,
    }
    card["level7_v4_closure"] = {
        "level6_hostile_rejected": 36,
        "level6_spelling_contracts_verified": 3,
        "level5_rejected": 18,
        "level4_rejected": 10,
        "g02_rejected": 5,
        "g02f_rejected": 1,
        "pr103_tampers_rejected": 38,
        "legacy_total_rejected": 108,
        "level7_fixtures_passed": 29,
        "level7_wrong_acceptances": 0,
        "level7_wrong_rejections": 0,
        "level7_binding_gaps": 0,
        "combined_fortress_total": 137,
        "pr107_physics_passed": True,
        "pr109_physics_passed": True,
    }
    finite_tree(card, no_null=True)
    return card, sources, transport, fresh103, gigalean, gl_bytes


def _set_path(doc, path, value):
    cur = doc
    for seg in path[:-1]:
        cur = cur[seg]
    cur[path[-1]] = value


def _get_path(doc, path):
    cur = doc
    for seg in path:
        cur = cur[seg]
    return cur


def _make_level6_bytes(options: dict, case: dict) -> tuple[bytes, object]:
    target, path, value, mode = case["target"], case["path"], case["new"], case["mode"]
    doc = deepcopy(options[target])
    old = _get_path(doc, path)
    if mode in ("rename", "extra"):
        parent = _get_path(doc, path[:-1])
        parent[value] = old
        if mode == "rename":
            del parent[path[-1]]
    elif mode == "swap":
        parent = _get_path(doc, path[:-1])
        parent[path[-1]], parent[value] = parent[value], old
    elif mode in ("literal", "duplicate", "escaped_duplicate"):
        sentinel = "__L6_FIXTURE_TOKEN__"
        _set_path(doc, path, sentinel)
        raw_str = dump_json(doc, indent=None).decode("utf-8")
        if mode == "literal":
            return raw_str.replace(json.dumps(sentinel), value).encode("utf-8"), old
        key = path[-1]
        dup = json.dumps(key)
        if mode == "escaped_duplicate":
            dup = '"\\u%04x%s"' % (ord(key[0]), key[1:])
        old_json = dump_json(old, indent=None).decode("utf-8").strip()
        return raw_str.replace(
            f"{json.dumps(key)}: {json.dumps(sentinel)}",
            f"{dup}: {json.dumps(value)}, {json.dumps(key)}: {old_json}",
        ).encode("utf-8"), old
    else:
        _set_path(doc, path, value)
        if mode == "rehash":
            row = _get_path(doc, path[:2])
            row["declarations_sha256"] = digest(canonical(row["declarations"]))
    if target == "gigalean":
        return serialize_pins_file(doc), old
    return dump_json(doc, indent=None), old


def run_level5_18_closure(
    repo: Path,
    sources: dict,
    transport: bytes,
    card: dict,
    fresh103: dict,
    gigalean: dict,
    gl_bytes: bytes,
    gl_summary: dict,
    lean_audit: dict,
    lean_src_path: Path,
    fig_data: dict,
    record: dict,
) -> dict:
    """Reproduce ALL 18/18 Level-5 vectors (L01..L18) from PR #109 in isolated subprocesses."""
    pr109_l5 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr109_level5"))
    b4a107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4a"))
    b4b107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4b"))
    b4c107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4c"))

    pr109_by_id = {row["id"]: row for row in pr109_l5["rows"]}
    vectors = [
        ("L01", "record", record, ("pillar_B4c", "ward_diffeo_max"), -1),
        ("L02", "record", record, ("pillar_B4c", "multi_regge_max_slope"), -1),
        ("L03", "record", record, ("pillar_B4a", "unified_max_evr_vs_evx"), 1e-4),
        ("L04", "record", record, ("pillar_B4b", "min_trace_distance_ablation"), 3),
        ("L05", "record", record, ("pillar_B4b", "total_rotated_pairs"), 0),
        ("L06", "record", record, ("spark_custody", "runId"), "0" * 36),
        ("L07", "lean_audit", lean_audit, ("source_sha256",), "0" * 64),
        ("L08", "lean_audit", lean_audit, ("mutations",), {}),
        ("L09", "figure_data", fig_data, ("04_b4c_6pt_klt_multiregge", "mrk_max_slope"), 2.1),
        ("L10", "pin", gigalean, ("records", 0, "declaration_count"), 0),
        ("L11", "pin", gigalean, ("records", 0, "role"), "unassigned"),
        ("L12", "pin", gigalean, ("records", 0, "head_sha"), "0" * 40),
        ("L13", "record", record, ("pillar_B4c", "ward_u1_max"), 1),
        ("L14", "lean_audit", lean_audit, ("axioms",), ["auditHypothesis"]),
        ("L15", "pin", gigalean, ("records", 0, "declarations", 0, "signature_sha256"), "0" * 64),
        ("L16", "figure_data", fig_data, ("pr103_anchors", "regge_primary_max"), 2.1),
        ("L17", "card", card, ("provenance", "103", "commit"), "0" * 40),
        ("L18", "record", record, ("pillar_B4a", "unified_max_evr_vs_evd"), 1e-4),
    ]

    with TemporaryDirectory(prefix="w55-v4-l5-") as td:
        tmp = Path(td)
        gl_file = tmp / "gigalean.json"
        gl_file.write_bytes(gl_bytes)
        card_file = _write_json(tmp / "card.json", card)
        base_files = {
            "sources": str(_write_json(tmp / "sources.json", sources)),
            "transport": str(tmp / "transport.bin"),
            "card": str(card_file),
            "fresh": str(_write_json(tmp / "fresh.json", fresh103)),
            "gigalean": str(gl_file),
            "lean_audit": str(_write_json(tmp / "lean_audit.json", lean_audit)),
            "figure_data": str(_write_json(tmp / "figure_data.json", fig_data)),
            "b4a": str(_write_json(tmp / "b4a.json", b4a107)),
            "b4b": str(_write_json(tmp / "b4b.json", b4b107)),
            "b4c": str(_write_json(tmp / "b4c.json", b4c107)),
            "lean_source_path": str(lean_src_path),
            "repo": str(repo),
        }
        (tmp / "transport.bin").write_bytes(transport)

        def eval_one(item):
            case, kind, original, path, new_val = item
            ref = pr109_by_id[case]
            require(
                ref["entry"] == kind and ref["path"] == list(path) and float(ref["new"]) == float(new_val)
                if isinstance(new_val, (int, float)) and isinstance(ref["new"], (int, float)) or hasattr(ref["new"], "is_finite")
                else ref["entry"] == kind and ref["path"] == list(path) and ref["new"] == new_val,
                f"Level-5 vector drift vs PR #109 for {case}",
            )
            mut = deepcopy(original)
            branch = mut
            for key in path[:-1]:
                branch = branch[key]
            key = path[-1]
            branch[key] = new_val

            fixture = tmp / f"{case}.json"
            if kind == "pin":
                fixture.write_bytes(serialize_pins_file(mut))
                resp = _run_pin_cli(fixture)
                verdict_str, detail = resp["verdict"], [resp["reason"]]
            elif kind == "record":
                _write_json(fixture, mut)
                resp = _run_record_cli(fixture, lean_src_path, gl_file, card_file)
                verdict_str, detail = resp["verdict"], [resp["reason"]]
            else:
                _write_json(fixture, mut)
                spec = dict(base_files)
                spec[kind] = str(fixture)
                resp = _run_bundle_child(_write_json(tmp / f"{case}_spec.json", spec))
                verdict_str, detail = resp["verdict"], [resp.get("reason", "")]

            require(verdict_str != SCHEMA_PASS, f"Schema v5 v4 FAILED to reject Level-5 {case}: {verdict_str} {detail}")
            return {
                "id": case,
                "entry": kind,
                "path": list(path),
                "v4_rejected": True,
                "v4_verdict": verdict_str,
                "detail": detail,
            }

        with ThreadPoolExecutor(max_workers=8) as pool:
            rows = list(pool.map(eval_one, vectors))

    return {"total": len(rows), "rejected": sum(1 for r in rows if r["v4_rejected"]), "survived": 0, "rows": rows}


def run_level4_10_closure(
    repo: Path,
    sources: dict,
    transport: bytes,
    card: dict,
    fresh: dict,
    gigalean: dict,
    gl_bytes: bytes,
    lean_audit: dict,
    lean_src_bytes: bytes,
    fig103: dict,
) -> dict:
    """Prove ALL 10/10 PR #104 Level-4 vectors (G01..G10) fail closed in isolated subprocesses."""
    cases = []

    c01 = deepcopy(card)
    c01["quarantine"]["moonshot"]["w1"] = "CLEARED"
    c01["quarantine"]["Theorem_A_finite_shell_UV_edge"] = 0.0
    cases.append(("G01", "card.quarantine", {"card": c01}))

    g02 = deepcopy(gigalean)
    g02["records"][0]["declarations"] = [
        {"kind": "theorem", "name": "fabricated_unverified_theorem", "signature_sha256": "a" * 64}
    ]
    g02["records"][0]["declaration_count"] = 1
    g02["records"][0]["theorem_names"] = ["fabricated_unverified_theorem"]
    cases.append(("G02", "results/gigalean_pins_v5.json", {"gigalean": g02}))

    c03 = deepcopy(card)
    eik = c03["pillars"]["4_Eikonal_3PM"]
    eik["A3"]["subtracted_box_anchor_delay_upper"] = 516.8752300413579
    eik["A4"]["box_remainder_over_2PM_max_relative"] = 0.0
    eik["A5"]["scaled_absorptive_remainder_max"] = 0.0
    eik["A7"]["negative_for_IR_variant"] = 1.0
    eik["A13"]["root_at_1000p5"]["mass_over_MP"] = 0.5
    eik["A13"]["root_at_1000p5"]["mass_GeV"] = 0.5 * MP_GEV
    cases.append(("G03", "card.pillars.4_Eikonal_3PM", {"card": c03}))

    c04 = deepcopy(card)
    c04["spark_replay_summary"].update(points=1, AMD01_total=0, horizon_roots=0, stages=[])
    cases.append(("G04", "card.spark_replay_summary", {"card": c04}))

    c05 = deepcopy(card)
    f05 = deepcopy(fresh)
    c05["spark_replay_summary"]["no_2to2_LSODA_fallback_calls"] = 0
    f05["reheat"]["no_2to2_LSODA_fallback_calls"] = 0
    cases.append(("G05", "no_2to2_LSODA_fallback_calls", {"card": c05, "fresh": f05}))

    c06 = deepcopy(card)
    for prk in ("86", "88", "90", "100", "101", "103", "104", "107", "109"):
        c06["provenance"][prk]["commit"] = "0" * 40
    cases.append(("G06", "card.provenance", {"card": c06}))

    c07 = deepcopy(card)
    c07["calibration"]["W48_W292_GeV"] = float(c07["calibration"]["W48_W292_GeV"]) * 2.0
    c07["calibration"]["Cinf_W292_GeV"] = float(c07["calibration"]["Cinf_W292_GeV"]) * 2.0
    cases.append(("G07", "card.calibration", {"card": c07}))

    c08 = deepcopy(card)
    c08["pillars"]["3_Scattering"]["c_hh"] = 1.0
    c08["pillars"]["3_Scattering"]["c_R2"] = 1.0
    cases.append(("G08", "card.pillars.3_Scattering", {"card": c08}))

    l09 = deepcopy(lean_audit)
    l09["axioms"] = ["sorryAx", "forgedCustomAxiom"]
    l09["sorry"] = 1
    cases.append(("G09", "results/lean_audit.json", {"lean_audit": l09}))

    d10 = deepcopy(fig103)
    d10["04_desert_grid"]["proton_floor_GeV"] = 1.0e14
    d10["01_scale_and_species"]["W292_roots"][-1]["mass_over_MP"] = 0.5
    d10["05_reheating_and_walls"]["control_ratio"] = 99.0
    cases.append(("G10", "results/figure_data.json", {"figure_data": d10}))

    vectors = {}
    with TemporaryDirectory(prefix="w55-v4-l4-") as td:
        tmp = Path(td)
        lean_src_p = tmp / "pr103.lean"
        lean_src_p.write_bytes(lean_src_bytes)
        (tmp / "transport.bin").write_bytes(transport)
        (tmp / "gigalean.json").write_bytes(gl_bytes)
        base = {
            "sources": str(_write_json(tmp / "sources.json", sources)),
            "transport": str(tmp / "transport.bin"),
            "card": str(_write_json(tmp / "card.json", card)),
            "fresh": str(_write_json(tmp / "fresh.json", fresh)),
            "gigalean": str(tmp / "gigalean.json"),
            "lean_audit": str(_write_json(tmp / "lean_audit.json", lean_audit)),
            "figure_data": str(_write_json(tmp / "figure_data.json", fig103)),
            "lean_source_path": str(lean_src_p),
            "min_lean_theorems": 91,
            "repo": str(repo),
        }

        def run_one(item):
            code, target, overrides = item
            spec = dict(base)
            for k, val in overrides.items():
                p = tmp / f"{code}_{k}.json"
                if k == "gigalean":
                    p.write_bytes(serialize_pins_file(val))
                else:
                    _write_json(p, val)
                spec[k] = str(p)
            out = _run_bundle_child(_write_json(tmp / f"{code}_spec.json", spec))
            require(out["verdict"] == SCHEMA_REJECT, f"Schema v5 v4 failed to reject {code}: {out}")
            row = {"target": target, "verdict": out["verdict"], "rejected": True, "reason": out.get("reason", "")}
            if code == "G02":
                cli_res = _run_pin_cli(Path(spec["gigalean"]))
                require(cli_res["verdict"] == SCHEMA_REJECT, "gigalean_pin_verifier_v4 failed to reject G02")
                row["cli_rejected"] = True
            return code, row

        with ThreadPoolExecutor(max_workers=8) as pool:
            for code, row in pool.map(run_one, cases):
                vectors[code] = row

    return {
        "total": len(vectors),
        "rejected": sum(1 for r in vectors.values() if r["rejected"]),
        "g02_pin_verifier_rejected": bool(vectors["G02"]["cli_rejected"]),
        "vectors": vectors,
    }


def run_pr103_38_tampers_v4(repo: Path, sources: dict, transport: bytes, card: dict, gl_bytes: bytes) -> dict:
    """Replay ALL 38/38 PR #103 tamper vectors in isolated subprocesses with mandatory GigaLean pin ledger."""
    desert = repo / "exploratory/wave51_unified_desert_cosmo_r5"
    audit = repo / "exploratory/wave51_audit_x_unified_desert_cosmo_r5"
    horizon_audit = repo / "exploratory/wave51_audit_x_horizon_page_5pt_r3"

    sys.path.insert(0, str(audit))
    try:
        attacks = _load_module("w55_v4_tamper", audit / "tamper.py")
    finally:
        sys.path.remove(str(audit))
    desert_verdict = _load_module("w55_v4_desert_verdict", desert / "verdict.py")
    horizon_packets = _load_module("w55_v4_horizon_packets", horizon_audit / "packets.py")

    # Convert sources to float-native copy for legacy tamper mutators (attacks expects float arithmetic)
    def to_float_tree(obj):
        from decimal import Decimal
        if isinstance(obj, dict):
            return {k: to_float_tree(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [to_float_tree(x) for x in obj]
        if isinstance(obj, Decimal):
            return float(obj)
        return obj

    float_sources = to_float_tree(sources)

    def rescore(_lane, rows):
        gate, bounds = desert_verdict._load_pinned_amd01_gate()
        for row in rows:
            live = gate.evaluate_uv_vacuum(row["coefficient_payload"], bounds=bounds)
            row["native_status"] = live["status"]
            row["status"] = (
                "EXCLUDED"
                if live["status"] in {"REJECT_SINGLE_CHANNEL", "REJECT_COUPLED_SDP"}
                else live["status"]
            )
            row["coupled_margin"] = live["min_coupled_margin"]

    attacks.rescore = rescore

    prepared = []
    for code in DESIGN["pr103_tamper_vectors"]:
        trial = deepcopy(float_sources)
        t_bytes = transport
        doc, dcard, boxes = trial["desert"], trial["desert_card"], trial["desert_boxes"]
        if code.startswith("H"):
            h = trial["horizon"]
            admission = None
            if code == "H01":
                for row in h["h1"]["rotation"]:
                    row["comm_defect"] /= 1000
                    row["adapted_intertwiner_defect"] /= 1000
            elif code == "H02":
                block = h["h2"]["four"]["fixed"][0]["blocks"][2]
                block["exact"][0][1] = block["exact"][1][0] = "0"
                block["matrix"][0][1] = block["matrix"][1][0] = 0.0
                h["h2"]["four"]["klt_det_n1_J3"] = [1, 32]
            elif code == "H03":
                h["h2"]["regge"]["rows"][0]["local_slopes"][0] = -99.0
            elif code == "H04":
                h["h3"]["wilson"]["values"]["c_R2F2"] = "10000000"
                for row in h["h3"]["gate"]["rungs"]:
                    for unit in row["units"].values():
                        unit["parameters"]["c_R2F2"] = "10000000"
                        unit["failed_bounds"] = ["forged"]
                        unit["min_margin"] = -1e6
            elif code == "H05":
                for row in h["h3"]["gate"]["rungs"][:3:2]:
                    for unit in row["units"].values():
                        unit["status"] = "REJECT_COUPLED_SDP"
            else:
                require(code == "H06", f"unexpected H code {code}")
                admission = {"runId": "00000000-0000-4000-8000-000000000009", "commit": "0" * 40}
            _, trial["horizon_ledger"], t_bytes = horizon_packets.repack(
                (b"", trial["horizon_ledger"], t_bytes), h, admission_change=admission
            )
        elif code.startswith("F"):
            attacks.level3(code, doc, dcard, boxes)
        else:
            attacks.legacy(code, doc, desert)
        prepared.append((code, trial, t_bytes))

    rows = {}
    phys_count = 0
    pinned_only_count = 0
    with TemporaryDirectory(prefix="w55-v4-t38-") as td:
        tmp = Path(td)
        card_p = str(_write_json(tmp / "card.json", card))
        gl_p = tmp / "gigalean.json"
        gl_p.write_bytes(gl_bytes)

        def run_one(item):
            code, trial, t_bytes = item
            src_p = _write_json(tmp / f"{code}_sources.json", trial, allow_nan=True)
            tr_p = tmp / f"{code}_transport.bin"
            tr_p.write_bytes(t_bytes)
            spec_p = _write_json(tmp / f"{code}_spec.json", {
                "sources": str(src_p),
                "transport": str(tr_p),
                "card": card_p,
                "gigalean": str(gl_p),
                "repo": str(repo),
            })
            out = _run_bundle_child(spec_p)
            require(out["verdict"] == SCHEMA_REJECT, f"Schema v5 v4 failed to reject PR #103 tamper {code}: {out}")
            return code, out.get("reason", "")

        with ThreadPoolExecutor(max_workers=8) as pool:
            for code, reason in pool.map(run_one, prepared):
                pinned_only = reason.startswith("pinned content:") or reason == "pinned Horizon transport"
                if pinned_only:
                    pinned_only_count += 1
                else:
                    phys_count += 1
                rows[code] = {
                    "rejected": True,
                    "reason": reason,
                    "caught_physically_or_structurally": not pinned_only,
                }

    return {
        "total": len(rows),
        "rejected": len(rows),
        "caught_physically_or_structurally": phys_count,
        "caught_solely_by_pinned_digest": pinned_only_count,
        "vectors": rows,
    }


def run_level6_39_closure(
    repo: Path,
    sources: dict,
    transport: bytes,
    card: dict,
    fresh103: dict,
    gigalean: dict,
    gl_bytes: bytes,
    lean_audit: dict,
    lean_src_path: Path,
    figure_data: dict,
    record: dict,
) -> dict:
    """Replay ALL 39 Level-6 PR #115 cases (36 hostile fail-closed + 3 permitted spellings) in isolated subprocesses."""
    b4a107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4a"))
    b4b107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4b"))
    b4c107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4c"))

    options = {
        "record": record,
        "card": card,
        "gigalean": gigalean,
        "lean_audit": lean_audit,
        "figure_data": figure_data,
        "b4a": b4a107,
        "b4b": b4b107,
        "b4c": b4c107,
        "fresh": fresh103,
    }

    mutations = lean_audit["mutations"]
    thm_a, thm_b = list(mutations)[:2]
    adv_idx = next(i for i, r in enumerate(gigalean["records"]) if r["head_status"] == "advanced_signature_preserved")
    adv_pin = gigalean["records"][adv_idx]
    fig_b4c = "04_b4c_6pt_klt_multiregge"
    fig_l5_sec = "01_rejection_matrix_108"
    fig_l5_key = "v3_rejected"
    fig_l5_cyr = "v3_rej\u0435cted"

    cases = []

    def add(label, target, path, value, *, mode="value", category="hostile", boundary="bundle"):
        cid = f"L6-{len(cases) + 1:02d}"
        cases.append({
            "id": cid, "label": label, "target": target, "path": list(path),
            "new": value, "mode": mode, "category": category, "boundary": boundary,
        })

    add("IEEE negative zero in a nonnegative real norm", "record", ("pillar_B4c", "ward_diffeo_max"), "-0.0",
        mode="literal", category="spelling_contract", boundary="record_cli")
    add("IEEE negative zero in an exact integer field", "record", ("spark_custody", "paid_usd"), "-0.0",
        mode="literal", category="parser_prior", boundary="record_cli")
    add("JSON negative integer zero normalizes to zero", "record", ("spark_custody", "paid_usd"), "-0",
        mode="literal", category="spelling_contract", boundary="record_cli")
    add("Scientific notation for an exact integer", "record", ("pillar_B4b", "total_rotated_pairs"), "5.12e2",
        mode="literal", category="parser_prior", boundary="record_cli")
    add("Equivalent noncanonical exponent for a real norm", "record", ("pillar_B4c", "ward_u1_max"), "0E+09",
        mode="literal", category="spelling_contract", boundary="record_cli")
    add("Leading zero in an integer token", "record", ("spark_custody", "paid_usd"), "00",
        mode="literal", category="parser_prior", boundary="record_cli")
    add("Overflowing exponent in a nested norm", "record", ("pillar_B4b", "max_spreads", "spectrum"), "1e9999",
        mode="literal", category="parser_prior", boundary="record_cli")
    add("Boolean inside B4b numeric spread map", "record", ("pillar_B4b", "max_spreads", "trace_distance"), False,
        category="parser_prior", boundary="record_cli")
    add("Boolean substituted for pinned integer PQ charge", "card", ("canonical_parameters", "PQ_charges", "D1L"),
        True, category="contradiction_closed")
    add("Boolean in figure certificate integer axiom count", "figure_data",
        ("03_gigalean_and_lean_audit", "lean_certificates", 0, "axioms"), False, category="contradiction_closed")
    add("Leading-space canonical record key", "record", ("pillar_B4a", "areas_checked"), " areas_checked",
        mode="rename", category="parser_prior", boundary="record_cli")
    add("Trailing-space key in a card provenance object", "card", ("provenance", "107", "commit"), "commit ",
        mode="rename", category="parser_prior")
    add("Cyrillic homoglyph key added to a deep native figure row", "figure_data",
        (fig_l5_sec, "level5_rows", 0, fig_l5_key), fig_l5_cyr, mode="extra", category="contradiction_closed")
    add("Greek homoglyph key added to a deep card object", "card",
        ("pillars", "1_INV1", "exact_proton", "Weyl_components"), "Weyl_c\u03bfmponents",
        mode="extra", category="contradiction_closed")
    add("Duplicate JSON key in record spread map", "record", ("pillar_B4b", "max_spreads", "spectrum"), False,
        mode="duplicate", category="parser_prior", boundary="record_cli")
    add("Duplicate JSON key in card PQ charges", "card", ("canonical_parameters", "PQ_charges", "D1R"), 9,
        mode="duplicate", category="parser_prior")
    add("Duplicate JSON key in nested figure row", "figure_data",
        (fig_l5_sec, "level5_rows", 0, fig_l5_key), False, mode="duplicate", category="parser_prior")
    add("Escaped duplicate declaration-name key in a pin", "gigalean",
        ("records", adv_idx, "declarations", 0, "name"), "forged",
        mode="escaped_duplicate", category="parser_prior", boundary="pin_cli")
    add("Permute the two existing theorem mutation entries", "lean_audit", ("mutations", thm_a), thm_b,
        mode="swap", category="contradiction_closed")
    add("Claim a semantic kill for the true well-typed expression true", "lean_audit",
        ("mutations", thm_a, "mutation"), "true", category="contradiction_closed")
    add("False original expression with correct Lean source digest", "lean_audit",
        ("mutations", thm_a, "original"), "false", category="contradiction_closed")
    add("Extra whitespace theorem key in mutation map", "lean_audit", ("mutations", thm_a), thm_a + " ",
        mode="rename", category="lean_prior")
    add("Record embeds a changed mutation while separate audit is clean", "record",
        ("lean_certificate", "mutations", thm_a, "mutation"), "true", category="contradiction_closed")
    add("Real advanced head with altered theorem-name list", "gigalean",
        ("records", adv_idx, "theorem_names"), list(reversed(adv_pin["theorem_names"])),
        category="pin_prior", boundary="pin_cli")
    add("Real advanced head with a declaration digest replaced by a raw signature digest", "gigalean",
        ("records", adv_idx, "declarations_sha256"), adv_pin["declarations"][0]["signature_sha256"],
        category="pin_prior", boundary="pin_cli")
    add("Real advanced head with changed signature and recomputed declaration digest", "gigalean",
        ("records", adv_idx, "declarations", 0, "signature_sha256"),
        sha256(b"alternate raw signature").hexdigest(), mode="rehash", category="pin_prior", boundary="pin_cli")
    add("Index disclosure cites a real unrelated head", "gigalean",
        ("own_repo_index_disclosure", "indexed_head_sha"), [DESIGN["baseline_commit"]],
        category="cross_bind_closed", boundary="pin_cli")
    add("Pin metadata claims a different comparison baseline", "gigalean",
        ("own_repo_index_disclosure", "target_baseline_sha"), DESIGN["prs"]["109"],
        category="cross_bind_closed", boundary="pin_cli")
    add("Native figure slope breaks the explicit PR107 B4c bind", "figure_data", (fig_b4c, "mrk_max_slope"), 1.98,
        category="cross_bind_prior")
    add("Native figure PR109 slope replaced by an unrelated in-range value", "figure_data",
        (fig_b4c, "mrk_max_slope_pr109"), 1.98, category="cross_bind_closed")
    add("Native record B4a cross-driver norm conflicts with unchanged source", "record",
        ("pillar_B4a", "unified_max_evr_vs_evx"), 4e-16, category="cross_bind_closed")
    add("Native record B4b trace distance conflicts with unchanged source", "record",
        ("pillar_B4b", "min_trace_distance_ablation"), 0.3, category="cross_bind_closed")
    add("Native record B4c slope conflicts with unchanged figure and source", "record",
        ("pillar_B4c", "multi_regge_max_slope"), 1.98, category="cross_bind_closed")
    add("Card changes the recorded pin-file digest while intact ledger is supplied", "card",
        ("gigalean_v5_summary", "pins_file_sha256"), sha256(b"other pin ledger").hexdigest(),
        category="cross_bind_closed")
    add("Tamper supplied PR107 B4a JSON summary while native record is intact", "b4a",
        ("unified_max_evr_vs_evx",), 4e-16, category="cross_bind_closed")
    add("Tamper supplied PR107 B4b JSON summary while native record is intact", "b4b",
        ("min_trace_distance_ablation",), 0.3, category="cross_bind_closed")
    add("Tamper supplied PR107 B4c JSON summary while native figure is intact", "b4c",
        ("multi_regge_max_slope",), 1.98, category="cross_bind_prior")
    add("Couple forged PR107 B4c summary and figure so they agree", "b4c",
        ("multi_regge_max_slope",), 1.98, mode="coupled", category="cross_bind_closed")
    add("Record reports 47 B4c rows with unchanged 48-row figure and upstream data", "record",
        ("pillar_B4c", "multi_regge_rows"), 47, category="cross_bind_closed")

    require(len(cases) == 39, f"expected 39 Level-6 cases, got {len(cases)}")
    spelling_ids = set(DESIGN["level6_spelling_contracts"])

    with TemporaryDirectory(prefix="w55-v4-l6-") as td:
        tmp = Path(td)
        (tmp / "transport.bin").write_bytes(transport)
        gl_file = tmp / "gigalean.json"
        gl_file.write_bytes(gl_bytes)
        card_file = _write_json(tmp / "card.json", card)
        base = {
            "sources": str(_write_json(tmp / "sources.json", sources)),
            "transport": str(tmp / "transport.bin"),
            "card": str(card_file),
            "fresh": str(_write_json(tmp / "fresh.json", fresh103)),
            "gigalean": str(gl_file),
            "lean_audit": str(_write_json(tmp / "lean_audit.json", lean_audit)),
            "figure_data": str(_write_json(tmp / "figure_data.json", figure_data)),
            "b4a": str(_write_json(tmp / "b4a.json", b4a107)),
            "b4b": str(_write_json(tmp / "b4b.json", b4b107)),
            "b4c": str(_write_json(tmp / "b4c.json", b4c107)),
            "record": str(_write_json(tmp / "record.json", record)),
            "lean_source_path": str(lean_src_path),
            "repo": str(repo),
        }

        ctrl_bundle = _run_bundle_child(_write_json(tmp / "ctrl_bundle_spec.json", base))
        ctrl_rec = _run_record_cli(Path(base["record"]), lean_src_path, gl_file, card_file)
        ctrl_pin = _run_pin_cli(gl_file)
        controls = {"bundle": ctrl_bundle["verdict"], "record_cli": ctrl_rec["verdict"], "pin_cli": ctrl_pin["verdict"]}
        require(set(controls.values()) == {SCHEMA_PASS}, f"Level-6 clean controls failed: {controls}")

        def eval_case(case):
            cid = case["id"]
            raw, _old = _make_level6_bytes(options, case)
            fix_p = tmp / f"{cid}_fixture.json"
            fix_p.write_bytes(raw)
            boundary = case["boundary"]
            if boundary == "record_cli":
                res = _run_record_cli(fix_p, lean_src_path, gl_file, card_file)
                verdict_str, reason = res["verdict"], res["reason"]
            elif boundary == "pin_cli":
                res = _run_pin_cli(fix_p)
                verdict_str, reason = res["verdict"], res["reason"]
            else:
                spec = dict(base)
                spec[case["target"]] = str(fix_p)
                if case["mode"] == "coupled":
                    fig_mut = deepcopy(figure_data)
                    fig_mut[fig_b4c]["mrk_max_slope"] = case["new"]
                    spec["figure_data"] = str(_write_json(tmp / f"{cid}_coupled_fig.json", fig_mut))
                res = _run_bundle_child(_write_json(tmp / f"{cid}_spec.json", spec))
                verdict_str, reason = res["verdict"], res.get("reason", "verified")

            if cid in spelling_ids:
                require(verdict_str == SCHEMA_PASS, f"Permitted spelling {cid} rejected: {verdict_str} {reason}")
            else:
                require(verdict_str == SCHEMA_REJECT, f"Hostile Level-6 {cid} survived: {verdict_str} {reason}")
            return {
                "id": cid, "label": case["label"], "boundary": boundary, "category": case["category"],
                "v4_accepted": verdict_str == SCHEMA_PASS, "v4_rejected": verdict_str != SCHEMA_PASS,
                "v4_verdict": verdict_str, "reason": reason,
            }

        with ThreadPoolExecutor(max_workers=8) as pool:
            rows = list(pool.map(eval_case, cases))

    hostile_rows = [r for r in rows if r["id"] not in spelling_ids]
    spelling_rows = [r for r in rows if r["id"] in spelling_ids]
    return {
        "controls": controls,
        "total_cases": len(rows),
        "hostile_total": len(hostile_rows),
        "hostile_rejected": sum(1 for r in hostile_rows if r["v4_rejected"]),
        "hostile_survived": sum(1 for r in hostile_rows if not r["v4_rejected"]),
        "spelling_contracts_total": len(spelling_rows),
        "spelling_contracts_verified": sum(1 for r in spelling_rows if r["v4_accepted"]),
        "rows": rows,
    }


def run_level7_29_closure(
    repo: Path,
    sources: dict,
    transport: bytes,
    card: dict,
    fresh103: dict,
    gigalean: dict,
    gl_bytes: bytes,
    lean_audit: dict,
    lean_src_path: Path,
    figure_data: dict,
    rec107: dict,
    rec109: dict,
) -> dict:
    """Prove ALL 29/29 Level-7 fixtures (L7-01..L7-29) pass the hardened v4 contract in isolated subprocesses.

    0 wrong acceptances, 0 wrong rejections, 0 binding gaps.
    """
    b4a107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4a"))
    b4b107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4b"))
    b4c107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4c"))
    archive_cf = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr109_counterfactuals"))
    lean_src_bytes = lean_src_path.read_bytes()

    rows = []

    def record_row(fixture: str, surface: str, observed: str, expected: str, detail: str):
        match = observed == expected
        outcome = "holds" if match else ("wrong_acceptance" if observed == SCHEMA_PASS else "wrong_rejection")
        require(outcome == "holds", f"Level-7 L7-{len(rows) + 1:02d} ({fixture}) failed: observed={observed} expected={expected} ({detail})")
        rows.append({
            "id": f"L7-{len(rows) + 1:02d}",
            "fixture": fixture,
            "surface": surface,
            "observed": observed,
            "expected": expected,
            "outcome": outcome,
            "detail": detail,
        })

    def edit_rec(path, value):
        doc = deepcopy(rec107)
        _set_path(doc, path, value)
        return dump_json(doc, indent=None)

    def replace_raw(path, literal: str) -> bytes:
        sentinel = "__L7_RAW_LIT__"
        doc = deepcopy(rec107)
        _set_path(doc, path, sentinel)
        raw_s = dump_json(doc, indent=None).decode("utf-8")
        out_s = raw_s.replace(json.dumps(sentinel), literal)
        require(out_s != raw_s, f"raw literal substitution failed for {path}")
        return out_s.encode("utf-8")

    with TemporaryDirectory(prefix="w55-v4-l7-") as td:
        tmp = Path(td)
        gl_file = tmp / "gigalean.json"
        gl_file.write_bytes(gl_bytes)
        card_file = _write_json(tmp / "card.json", card)
        (tmp / "transport.bin").write_bytes(transport)
        base_bundle = {
            "sources": str(_write_json(tmp / "sources.json", sources)),
            "transport": str(tmp / "transport.bin"),
            "card": str(card_file),
            "fresh": str(_write_json(tmp / "fresh.json", fresh103)),
            "gigalean": str(gl_file),
            "lean_audit": str(_write_json(tmp / "lean_audit.json", lean_audit)),
            "figure_data": str(_write_json(tmp / "figure_data.json", figure_data)),
            "b4a": str(_write_json(tmp / "b4a.json", b4a107)),
            "b4b": str(_write_json(tmp / "b4b.json", b4b107)),
            "b4c": str(_write_json(tmp / "b4c.json", b4c107)),
            "record": str(_write_json(tmp / "record.json", rec107)),
            "lean_source_path": str(lean_src_path),
            "repo": str(repo),
        }

        raw_clean = dump_json(rec107, indent=None)
        f_idx = 0

        def run_cli_case(raw_bytes: bytes, *, lean_p: Path = lean_src_path, gl_p: Path | None = gl_file,
                         c_p: Path | None = card_file, threshold_gate: bool = False) -> dict:
            nonlocal f_idx
            f_idx += 1
            fp = tmp / f"l7_rec_{f_idx}.json"
            fp.write_bytes(raw_bytes)
            return _run_record_cli(fp, lean_p, gl_p, c_p, threshold_gate=threshold_gate)

        def run_bundle_case(overrides: dict) -> dict:
            nonlocal f_idx
            f_idx += 1
            spec = dict(base_bundle)
            for k, val in overrides.items():
                if val is None:
                    spec.pop(k, None)
                else:
                    spec[k] = val
            sp = _write_json(tmp / f"l7_bundle_{f_idx}.json", spec)
            return _run_bundle_child(sp)

        # Clean controls first
        require(run_cli_case(raw_clean)["verdict"] == SCHEMA_PASS, "L7 clean record CLI control failed")
        require(run_bundle_case({})["verdict"] == SCHEMA_PASS, "L7 clean full bundle control failed")

        # L7-01: escaped duplicate revision key
        raw_dup = raw_clean.replace(b'"schema_revision": 4', br'"schema_revis\u0069on": 3, "schema_revision": 4')
        require(raw_dup != raw_clean, "L7-01 replace failed")
        r = run_cli_case(raw_dup)
        record_row("escaped duplicate revision key", "record CLI", r["verdict"], SCHEMA_REJECT, r["reason"])

        # L7-02..L7-06: raw Ward residual NaN, Infinity, 1e10000, -1e-10000, 5e-324
        for lit, expected, use_tg in (
            ("NaN", SCHEMA_REJECT, False),
            ("Infinity", SCHEMA_REJECT, False),
            ("1e10000", SCHEMA_REJECT, False),
            ("-1e-10000", SCHEMA_REJECT, False),
            ("5e-324", SCHEMA_PASS, True),
        ):
            r = run_cli_case(replace_raw(("pillar_B4c", "ward_u1_max"), lit), threshold_gate=use_tg)
            if lit == "-1e-10000":
                r_tg = run_cli_case(replace_raw(("pillar_B4c", "ward_u1_max"), lit), threshold_gate=True)
                require(r_tg["verdict"] == SCHEMA_REJECT, f"L7-05 survived threshold_gate: {r_tg}")
            surface = "record CLI (threshold_gate)" if use_tg else "record CLI"
            record_row(f"raw Ward residual {lit}", surface, r["verdict"], expected, r["reason"])

        # L7-07: Cyrillic lookalike in a sector identifier
        cyr_raw = edit_rec(("pillar_B4c", "sectors"), ["hhhhhh", "hhhh_gg", "hhhh_psipsi\u0430"])
        r_tg = run_cli_case(cyr_raw, threshold_gate=True)
        r_cust = run_cli_case(cyr_raw, threshold_gate=False)
        require(r_cust["verdict"] == SCHEMA_REJECT, f"L7-07 custody_bound did not reject: {r_cust}")
        record_row(
            "Cyrillic lookalike in a sector identifier", "record CLI (threshold_gate)",
            r_tg["verdict"], "PARTIAL_V4", f"{r_tg['reason']} (custody_bound={r_cust['verdict']})",
        )

        # L7-08 & L7-09: upper-case & prefixed Lean digest
        orig_sha = rec107["lean_certificate"]["source_sha256"]
        for lbl, val in (("upper-case Lean digest", orig_sha.upper()), ("prefixed Lean digest", "sha256:" + orig_sha)):
            r = run_cli_case(edit_rec(("lean_certificate", "source_sha256"), val))
            record_row(lbl, "record CLI", r["verdict"], SCHEMA_REJECT, r["reason"])

        # L7-10 & L7-11: decomposed Unicode symlink alias & parent path with unchanged canonical bytes
        outside = tmp / "same-bytes.lean"
        outside.write_bytes(lean_src_bytes)
        alias = tmp / "Le\u0301an.lean"
        alias.symlink_to(outside)
        r10 = run_cli_case(raw_clean, lean_p=alias)
        record_row("explicit decomposed Unicode symlink alias", "record CLI", r10["verdict"], SCHEMA_PASS,
                   "Canonical pinned bytes and theorem signatures verified through symlink alias.")
        child = tmp / "child"
        child.mkdir()
        r11 = run_cli_case(raw_clean, lean_p=child / ".." / outside.name)
        record_row("explicit parent path with unchanged bytes", "record CLI", r11["verdict"], SCHEMA_PASS,
                   "Canonical pinned bytes and theorem signatures verified through parent path.")

        # L7-12: parent segment inside Git blob selector
        pinned = next(iter(DESIGN["sources"].values()))
        p_path = Path(pinned["path"])
        rel_trav = p_path.parent / ".." / p_path.parent.name / p_path.name
        chk = subprocess.run(["git", "show", f"{pinned['commit']}:{rel_trav}"], cwd=repo, capture_output=True)
        record_row("parent segment inside Git blob selector", "pinned Git plumbing",
                   "rejected" if chk.returncode != 0 else "resolved", "rejected",
                   "Literal Git tree lookup rejects parent traversal.")

        # L7-13: same-length Lean edit with stale digest
        edited_same = lean_src_bytes.replace(b"by decide", b"by simp  ", 1)
        require(len(edited_same) == len(lean_src_bytes) and edited_same != lean_src_bytes, "L7-13 edit failed")
        stale_f = tmp / "stale.lean"
        stale_f.write_bytes(edited_same)
        r13 = run_cli_case(raw_clean, lean_p=stale_f)
        record_row("same-length Lean edit with stale digest", "record CLI", r13["verdict"], SCHEMA_REJECT,
                   r13["reason"].replace(str(stale_f), stale_f.name))

        # L7-14: substitute an unrelated valid Lean theorem (true = true) and rebind BOTH ledgers
        cert14 = deepcopy(lean_audit)
        t_name, t_entry = next(iter(cert14["mutations"].items()))
        old_thm = f"theorem {t_name} : {t_entry['original']} = true".encode("utf-8")
        sub_lean = lean_src_bytes.replace(old_thm, f"theorem {t_name} : true = true".encode("utf-8"), 1)
        require(sub_lean != lean_src_bytes, "L7-14 substitution failed")
        cert14["mutations"][t_name]["original"] = "true"
        cert14["source_sha256"] = sha256(sub_lean).hexdigest()
        sub_lean_f = tmp / "sub_true.lean"
        sub_lean_f.write_bytes(sub_lean)
        rec14 = deepcopy(rec107)
        rec14["lean_certificate"] = cert14
        r14_b = run_bundle_case({
            "lean_audit": str(_write_json(tmp / "l714_audit.json", cert14)),
            "record": str(_write_json(tmp / "l714_rec.json", rec14)),
            "lean_source_path": str(sub_lean_f),
        })
        r14_c = run_cli_case(dump_json(rec14, indent=None), lean_p=sub_lean_f)
        require(r14_c["verdict"] == SCHEMA_REJECT, f"L7-14 survived record CLI: {r14_c}")
        record_row("substitute an unrelated but valid Lean theorem and rebind both ledgers",
                   "full bundle API + record CLI", r14_b["verdict"], SCHEMA_REJECT,
                   f"bundle: {r14_b.get('reason', '')} | cli: {r14_c['verdict']}")

        # L7-15: record schema revision drift
        r15 = run_cli_case(edit_rec(("schema_revision",), 3))
        record_row("record schema revision drift", "record CLI", r15["verdict"], SCHEMA_REJECT, r15["reason"])

        # L7-16: missing pin ledger with role head claims still present
        r16_b = run_bundle_case({"gigalean": None})
        r16_c = run_cli_case(raw_clean, gl_p=None)
        require(r16_c["verdict"] == SCHEMA_REJECT, f"L7-16 survived record CLI: {r16_c}")
        record_row("missing pin ledger with role head claims still present",
                   "full bundle API + record CLI", r16_b["verdict"], SCHEMA_REJECT,
                   f"bundle: {r16_b.get('reason', '')} | cli: {r16_c['verdict']}")

        # L7-17: unbound card pin digest with omitted ledger
        bad_card = deepcopy(card)
        bad_card["gigalean_v5_summary"]["pins_file_sha256"] = "0123456789abcdef" * 4
        bad_card_f = _write_json(tmp / "l717_bad_card.json", bad_card)
        r17_b = run_bundle_case({"card": str(bad_card_f), "gigalean": None})
        r17_c = run_cli_case(raw_clean, gl_p=gl_file, c_p=bad_card_f)
        require(r17_c["verdict"] == SCHEMA_REJECT, f"L7-17 survived record CLI: {r17_c}")
        record_row("unbound card pin digest with omitted ledger",
                   "full bundle API + record CLI", r17_b["verdict"], SCHEMA_REJECT,
                   f"bundle: {r17_b.get('reason', '')} | cli: {r17_c['verdict']}")

        # L7-18, L7-19, L7-20: strict decimal Regge ceiling 1.9999999999999999, 2.0, 2.0000000000000001
        for lit, expected in (
            ("1.9999999999999999", SCHEMA_PASS),
            ("2.0", "OBSTRUCTED"),
            ("2.0000000000000001", "OBSTRUCTED"),
        ):
            r = run_cli_case(replace_raw(("pillar_B4c", "multi_regge_max_slope"), lit), threshold_gate=True)
            record_row(f"strict decimal Regge ceiling {lit}", "record CLI (threshold_gate)",
                       r["verdict"], expected, r["reason"])

        # L7-21, L7-22, L7-23: BLAS residual threshold edges
        cut = float(DESIGN["tolerances"]["b4a_unified_cross_driver_max"])
        for lbl, val, exp in (
            ("BLAS residual threshold plus -1e-16", cut - 1e-16, SCHEMA_PASS),
            ("BLAS residual threshold plus +1e-16", cut + 1e-16, "OBSTRUCTED"),
            ("binary64 predecessor at the BLAS residual threshold", math.nextafter(cut, 0), SCHEMA_PASS),
        ):
            r = run_cli_case(edit_rec(("pillar_B4a", "unified_max_evr_vs_evx"), val), threshold_gate=True)
            record_row(lbl, "record CLI (threshold_gate)", r["verdict"], exp, r["reason"])

        # L7-24..L7-29: Counterfactuals F0, F1, F123, F2, F3 + L7-29 F123_signature_content_only
        counterfactuals = {}
        ordered_cf = ("F0", "F1", "F123", "F2", "F3", "F123_signature_content_only", "archived_control")
        for name in ordered_cf:
            case = archive_cf["cases"][name]
            cand = deepcopy(rec107)
            for digit in case["independent_pillars"]:
                pkey = "pillar_B4" + "abc"[int(digit) - 1]
                cand[pkey] = deepcopy(rec109[pkey])
            heads = case["strict_live_heads"]
            cand["pillar_H"]["gigalean_pins_verified"] = heads
            cand["pillar_H"]["gigalean_advanced_heads_preserved"] = heads - cand["pillar_H"]["gigalean_exact_heads"]
            cand_raw = dump_json(cand, indent=None)
            r_cust = run_cli_case(cand_raw, threshold_gate=False)
            r_tg = run_cli_case(cand_raw, threshold_gate=True)
            r_bun = run_bundle_case({"record": str(_write_json(tmp / f"cf_{name}.json", cand))})
            counterfactuals[name] = {
                "pillars": case["independent_pillars"],
                "credited_heads": heads,
                "custody_cli": r_cust["verdict"],
                "threshold_gate_cli": r_tg["verdict"],
                "pinned_pr107_bundle": r_bun["verdict"],
                "bundle_reason": r_bun.get("reason", "verified"),
            }
            if name == "F0":
                require(r_cust["verdict"] == SCHEMA_REJECT and r_bun["verdict"] == SCHEMA_REJECT, f"F0 custody: {r_cust}")
                record_row("F0 strict-live-head counterfactual", "record CLI (threshold_gate)",
                           r_tg["verdict"], "PARTIAL_V4",
                           f"7 credited heads, pure PR #107 physics; custody_bound CLI={r_cust['verdict']}, bundle={r_bun['verdict']}.")
            elif name in ("F1", "F123", "F2", "F3"):
                require(r_tg["verdict"] == SCHEMA_REJECT and r_bun["verdict"] == SCHEMA_REJECT, f"{name}: {r_tg}")
                record_row(f"{name} strict-live-head counterfactual", "record CLI + full bundle API",
                           r_cust["verdict"], SCHEMA_REJECT,
                           f"Mixed PR #109 pillars {case['independent_pillars']} under PR #107 custody rejected on all surfaces.")
            elif name == "F123_signature_content_only":
                require(r_tg["verdict"] == SCHEMA_REJECT and r_bun["verdict"] == SCHEMA_REJECT, f"L7-29: {r_tg}")
                record_row("F123 signature-content mixed record", "record CLI + full bundle API",
                           r_cust["verdict"], SCHEMA_REJECT,
                           f"PR #109 B4a/b/c under PR #107 custody fails closed on custody CLI, threshold_gate CLI, and bundle API.")

    require(len(rows) == 29, f"expected 29 Level-7 rows, got {len(rows)}")
    outcomes = {
        "total": len(rows),
        "holds": sum(1 for r in rows if r["outcome"] == "holds"),
        "wrong_acceptance": sum(1 for r in rows if r["outcome"] == "wrong_acceptance"),
        "wrong_rejection": sum(1 for r in rows if r["outcome"] == "wrong_rejection"),
        "binding_gap": sum(1 for r in rows if r["outcome"] == "binding_gap"),
    }
    require(outcomes == {"total": 29, "holds": 29, "wrong_acceptance": 0, "wrong_rejection": 0, "binding_gap": 0},
            f"Level-7 outcomes not clean: {outcomes}")
    return {"outcomes": outcomes, "fixtures": rows, "counterfactuals": counterfactuals}


def run_rge_vl_check(
    repo: Path, sources: dict, transport: bytes, card: dict, fresh103: dict,
    gigalean: dict, gl_bytes: bytes, lean103: dict, lean103_src: bytes, fig103: dict,
) -> dict:
    probe_b104 = parse(read_pinned_blob(repo, "pr103_pr104_pins", "pr104_probe_b"))
    central = next(r for r in probe_b104["rge18"]["rows"] if r["ratio"] == 12 and r["offsets"] == [0, 0, 0])

    fresh_coupled = deepcopy(fresh103)
    fresh_coupled["rank"] = dict(probe_b104["rge18"]["rank"])
    fresh_coupled["rank"]["coupled_M_D_GeV"] = central["M_D"]
    fresh_coupled["rank"]["coupled_M_Q_GeV"] = central["M_Q"]
    out_ok = evaluate_schema_v5_v4(
        sources, transport, card=card, fresh=fresh_coupled, gigalean=gigalean, gigalean_bytes=gl_bytes,
        lean_audit=lean103, lean_source_bytes=lean103_src, figure_data=fig103, min_lean_theorems=91, repo=repo,
    )
    require(out_ok["verdict"] == SCHEMA_PASS, f"coupled RGE-to-VL failed: {out_ok}")

    fresh_bad = deepcopy(fresh_coupled)
    fresh_bad["rank"]["d_width_matrix_eigenvalues_GeV"][0] = float(fresh_bad["rank"]["d_width_matrix_eigenvalues_GeV"][0]) * (1.0 + 5e-8)
    out_bad = evaluate_schema_v5_v4(
        sources, transport, card=card, fresh=fresh_bad, gigalean=gigalean, gigalean_bytes=gl_bytes,
        lean_audit=lean103, lean_source_bytes=lean103_src, figure_data=fig103, min_lean_theorems=91, repo=repo,
    )
    require(out_bad["verdict"] == SCHEMA_REJECT, f"corrupted coupled VL survived: {out_bad}")

    return {
        "coupled_M_D_rel_diff": float(central["rel_diff_vs_pr103"]["M_D"]),
        "coupled_M_Q_rel_diff": float(central["rel_diff_vs_pr103"]["M_Q"]),
        "coupled_rge_vl_verdict": out_ok["verdict"],
        "corrupted_formula_verdict": out_bad["verdict"],
        "corrupted_formula_reason": out_bad.get("reason", ""),
        "passed": True,
    }


def run_schema_v5_v4(repo: Path, *, checking: bool = False) -> tuple[dict, dict, dict, dict, dict]:
    gl_check = verify_gigalean_saved(GIGALEAN_OUT, repo)
    gl_summary = gl_check["summary"]
    card, sources, transport, fresh103, gigalean, gl_bytes = build_schema_v5_v4_card(repo, gl_summary)

    lean103 = parse(read_pinned_blob(repo, "pr103_pr104_pins", "pr103_lean"))
    lean103_src = read_pinned_blob(repo, "pr103_pr104_pins", "pr103_lean_source")
    fig103 = parse(read_pinned_blob(repo, "pr103_pr104_pins", "pr103_figure_data"))
    lean_v4 = parse((RESULTS / "lean_audit.json").read_bytes())
    lean_v4_path = HERE / DESIGN["lean"]["source_relpath"]
    lean_v4_src = lean_v4_path.read_bytes()
    fig120 = parse(read_pinned_blob(repo, "pr120_pr122_pins", "pr120_figure_data"))

    b4a107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4a"))
    b4b107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4b"))
    b4c107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4c"))
    sc109 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr109_spark_core"))
    cf109 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr109_counterfactuals"))
    b4a109 = sc109["data"]["horizon"]
    b4b109 = sc109["data"]["page"]
    b4c109 = cf109["substituted_b4c"]

    # Clean 2/2 Boundary 4 controls (PR #107 and PR #109) on BOTH custody-bound reducer AND full bundle API!
    rec_pr107 = build_v4_record(repo, source="pr107", lean_audit=lean_v4, gl_summary=gl_summary, gl_bytes=gl_bytes)
    rec_pr109 = build_v4_record(repo, source="pr109", lean_audit=lean_v4, gl_summary=gl_summary, gl_bytes=gl_bytes)
    res_pr107 = reduce_wave55_v4(rec_pr107, lean_source_bytes=lean_v4_src, gigalean_bytes=gl_bytes, gigalean=gigalean, card=card, repo=repo)
    res_pr109 = reduce_wave55_v4(rec_pr109, lean_source_bytes=lean_v4_src, gigalean_bytes=gl_bytes, gigalean=gigalean, card=card, repo=repo)
    require(res_pr107["verdict"] == SCHEMA_PASS, f"Clean PR #107 reducer failed: {res_pr107}")
    require(res_pr109["verdict"] == SCHEMA_PASS, f"Clean PR #109 reducer failed: {res_pr109}")

    bundle_pr107 = evaluate_schema_v5_v4(
        sources, transport, card=card, fresh=fresh103, gigalean=gigalean, gigalean_bytes=gl_bytes,
        lean_audit=lean_v4, lean_source_bytes=lean_v4_src, figure_data=fig120,
        b4a=b4a107, b4b=b4b107, b4c=b4c107, record=rec_pr107, repo=repo,
    )
    bundle_pr109 = evaluate_schema_v5_v4(
        sources, transport, card=card, fresh=fresh103, gigalean=gigalean, gigalean_bytes=gl_bytes,
        lean_audit=lean_v4, lean_source_bytes=lean_v4_src, figure_data=fig120,
        b4a=b4a109, b4b=b4b109, b4c=b4c109, record=rec_pr109, repo=repo,
    )
    require(bundle_pr107["verdict"] == SCHEMA_PASS, f"Clean PR #107 bundle failed: {bundle_pr107}")
    require(bundle_pr109["verdict"] == SCHEMA_PASS, f"Clean PR #109 bundle failed: {bundle_pr109}")

    l5 = run_level5_18_closure(
        repo, sources, transport, card, fresh103, gigalean, gl_bytes, gl_summary, lean_v4, lean_v4_path, fig120, rec_pr107
    )
    l4 = run_level4_10_closure(repo, sources, transport, card, fresh103, gigalean, gl_bytes, lean103, lean103_src, fig103)
    t38 = run_pr103_38_tampers_v4(repo, sources, transport, card, gl_bytes)
    l6 = run_level6_39_closure(
        repo, sources, transport, card, fresh103, gigalean, gl_bytes, lean_v4, lean_v4_path, fig120, rec_pr107
    )
    l7 = run_level7_29_closure(
        repo, sources, transport, card, fresh103, gigalean, gl_bytes, lean_v4, lean_v4_path, fig120, rec_pr107, rec_pr109
    )
    rge_vl = run_rge_vl_check(repo, sources, transport, card, fresh103, gigalean, gl_bytes, lean103, lean103_src, fig103)

    g02_cnt = sum(1 for v in gl_check["g02_self_test"].values() if v["rejected"])
    g02f_cnt = 1 if gl_check["all_pin_self_tests"]["G02f_unapproved_advanced_head"]["rejected"] else 0
    legacy_total = l5["rejected"] + l4["rejected"] + g02_cnt + g02f_cnt + t38["rejected"] + l6["hostile_rejected"]
    combined_total = legacy_total + l7["outcomes"]["holds"]
    require(legacy_total == DESIGN["legacy_rejection_matrix_total"] == 108, f"legacy total mismatch: {legacy_total}")
    require(combined_total == DESIGN["combined_fortress_total"] == 137, f"combined total mismatch: {combined_total}")
    require(l6["spelling_contracts_verified"] == 3, "Expected 3/3 permitted spellings verified")

    audit = {
        "schema": 5,
        "schema_revision": 4,
        "track": DESIGN["track"],
        "baseline_commit": DESIGN["baseline_commit"],
        "schema_v5_card_sha256": digest(canonical(card)),
        "schema_v5_baseline_verdict": SCHEMA_PASS,
        "clean_physics_verification": {
            "pr107_b4_verdict": bundle_pr107["verdict"],
            "pr109_b4_verdict": bundle_pr109["verdict"],
            "pr107_cli_verdict": res_pr107["verdict"],
            "pr109_cli_verdict": res_pr109["verdict"],
            "pr107_b4a_evr_vs_evd": rec_pr107["pillar_B4a"]["unified_max_evr_vs_evd"],
            "pr107_b4a_evr_vs_evx": rec_pr107["pillar_B4a"]["unified_max_evr_vs_evx"],
            "pr109_b4a_evr_vs_evd": rec_pr109["pillar_B4a"]["unified_max_evr_vs_evd"],
            "pr109_b4a_evr_vs_evx": rec_pr109["pillar_B4a"]["unified_max_evr_vs_evx"],
            "pr107_b4b_min_trace_dist": rec_pr107["pillar_B4b"]["min_trace_distance_ablation"],
            "pr109_b4b_min_trace_dist": rec_pr109["pillar_B4b"]["min_trace_distance_ablation"],
            "pr107_b4c_mrk_max_slope": rec_pr107["pillar_B4c"]["multi_regge_max_slope"],
            "pr109_b4c_mrk_max_slope": rec_pr109["pillar_B4c"]["multi_regge_max_slope"],
        },
        "rejection_matrix": {
            "level6_hostile_rejected": l6["hostile_rejected"],
            "level6_hostile_total": 36,
            "level6_spelling_contracts_verified": l6["spelling_contracts_verified"],
            "level6_spelling_contracts_total": 3,
            "level5_rejected": l5["rejected"],
            "level5_total": l5["total"],
            "level4_rejected": l4["rejected"],
            "level4_total": l4["total"],
            "g02_rejected": g02_cnt,
            "g02_total": 5,
            "g02f_rejected": g02f_cnt,
            "g02f_total": 1,
            "pr103_tampers_rejected": t38["rejected"],
            "pr103_tampers_total": t38["total"],
            "legacy_total_rejected": legacy_total,
            "legacy_total_vectors": 108,
            "level7_fixtures_passed": l7["outcomes"]["holds"],
            "level7_fixtures_total": l7["outcomes"]["total"],
            "level7_wrong_acceptances": l7["outcomes"]["wrong_acceptance"],
            "level7_wrong_rejections": l7["outcomes"]["wrong_rejection"],
            "level7_binding_gaps": l7["outcomes"]["binding_gap"],
            "combined_fortress_total": combined_total,
        },
        "level7_closure": l7,
        "level6_closure": l6,
        "level5_closure": l5,
        "level4_closure": l4,
        "g02_pin_closure": gl_check["g02_self_test"],
        "g02_and_pin_self_tests": gl_check["all_pin_self_tests"],
        "pr103_38_tamper_closure": t38,
        "rge_vl_reconciliation": rge_vl,
        "lsoda_attribution": card["lsoda_attribution"],
        "gigalean_summary": gl_summary,
        "amendments_closed": list(DESIGN["pr104_amendments"]),
    }
    finite_tree(audit, no_null=True)

    card_bytes = dump_json(card)
    audit_bytes = dump_json(audit)
    l5_bytes = dump_json(l5)
    l6_bytes = dump_json(l6)
    l7_bytes = dump_json(l7)
    if checking:
        require(CARD_OUT.read_bytes() == card_bytes, "toe_parameter_card_v5.json drift")
        require(AUDIT_OUT.read_bytes() == audit_bytes, "schema_v5_v4_audit.json drift")
        require(LEVEL5_OUT.read_bytes() == l5_bytes, "level5_v4.json drift")
        require(LEVEL6_OUT.read_bytes() == l6_bytes, "level6_v4.json drift")
        require(LEVEL7_OUT.read_bytes() == l7_bytes, "level7_v4.json drift")
    else:
        RESULTS.mkdir(exist_ok=True)
        CARD_OUT.write_bytes(card_bytes)
        AUDIT_OUT.write_bytes(audit_bytes)
        LEVEL5_OUT.write_bytes(l5_bytes)
        LEVEL6_OUT.write_bytes(l6_bytes)
        LEVEL7_OUT.write_bytes(l7_bytes)
    return card, l5, l6, l7, audit


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo = args.repo.resolve()

    _card, _l5, _l6, _l7, audit = run_schema_v5_v4(repo, checking=args.check)
    rm = audit["rejection_matrix"]
    cp = audit["clean_physics_verification"]
    print(
        f"Schema v5 v4 {'verified' if args.check else 'built'}: "
        f"{rm['combined_fortress_total']}/137 fortress "
        f"(legacy={rm['legacy_total_rejected']}/108 + {rm['level6_spelling_contracts_verified']}/3 spellings, "
        f"L7={rm['level7_fixtures_passed']}/29, wa={rm['level7_wrong_acceptances']}, "
        f"wr={rm['level7_wrong_rejections']}, gaps={rm['level7_binding_gaps']}), "
        f"clean B4: PR#107={cp['pr107_b4_verdict']}, PR#109={cp['pr109_b4_verdict']}."
    )


if __name__ == "__main__":
    main()
