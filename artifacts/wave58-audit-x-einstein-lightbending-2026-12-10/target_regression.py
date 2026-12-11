"""Isolated PR #153 regression harness. Solvers never import this module."""
import ast
from contextlib import redirect_stdout
from copy import deepcopy
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from urllib.parse import urlencode


ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
BASE = "dcb589b52578da2f167aea38dc118fdf794c2d74"
TARGET_LANE = "exploratory/wave58_einstein_lightbending_1loop_dispersion"
TARGET_MIRROR = "artifacts/wave58-einstein-lightbending-1loop-dispersion-2026-12-10"
TARGET = REPO / TARGET_LANE
RESULTS = ROOT / "results"


def read(path):
    return json.loads(path.read_bytes())


def write(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def git(repo, *args, capture=False):
    return subprocess.run(
        ["git", "-c", "user.name=Local Audit", "-c", "user.email=audit@example.invalid", *args],
        cwd=repo, text=True, check=True, stdout=subprocess.PIPE if capture else subprocess.DEVNULL,
    ).stdout


def command(*args, cwd):
    return subprocess.run([sys.executable, "-B", *args], cwd=cwd, capture_output=True, text=True)


def captured(probe):
    try:
        with redirect_stdout(io.StringIO()):
            value = probe()
        return True, value
    except (ValueError, TypeError, KeyError, subprocess.SubprocessError, AssertionError) as e:
        return False, type(e).__name__


def live_pins():
    def get(endpoint, args):
        url = "https://api.gigalean.org/api/v1/" + endpoint + "?" + urlencode(args)
        # curl does not follow redirects. The only protocol enabled is HTTPS.
        response = subprocess.run(["curl", "--proto", "=https", "--max-time", "25", "-fsS",
                                   "--write-out", "\n%{http_code}", url], check=True, capture_output=True)
        raw, status = response.stdout.rsplit(b"\n", 1)
        if status != b"200":
            raise ValueError("GigaLean did not return HTTP 200")
        return raw

    prior = read(TARGET / "results/gigalean_pins.json")["records"]
    extra = {"repo": "leanprover-community/mathlib4", "path": "Mathlib/LinearAlgebra/Matrix/Hermitian.lean"}
    rows = []
    for expected in prior + [extra]:
        query = {key: expected[key] for key in ("repo", "path")}
        try:
            raw = get("decls", query)
            doc = json.loads(raw)
            declarations = [
                {"kind": d["kind"], "name": d["name"], "signature_sha256": sha(d["signature"].encode())}
                for d in doc["declarations"]
            ]
            digest = sha(json.dumps(declarations, sort_keys=True, separators=(",", ":"),
                                    ensure_ascii=False).encode())
            match = re.fullmatch("https://github.com/" + re.escape(query["repo"])
                                 + "/blob/([0-9a-f]{40})/" + re.escape(query["path"]), doc["url"])
            if not match or any(type(doc[k]) is not int or doc[k] for k in ("sorry_count", "axiom_count")):
                raise ValueError("Pin identity or hygiene")
            observed = {"commit_sha": match[1], "declarations_sha256": digest,
                        "declaration_count": len(declarations)}
            is_target = expected is not extra
            exact = bool(declarations) and (not is_target or all(expected[k] == v for k, v in observed.items()))
            rows.append({**query, **observed, "response_sha256": sha(raw),
                         "target": is_target, "verified": exact})
        except (subprocess.SubprocessError, ValueError, KeyError) as e:
            rows.append({**query, "target": expected is not extra, "verified": False,
                         "failure": type(e).__name__})
    write(RESULTS / "pins.json", {"method": "HTTPS GET", "vbm_writes": 0, "records": rows})
    return rows


def apply_edit(doc, path, value):
    obj = doc
    for key in path[:-1]:
        obj = obj[key]
    if value is DELETE:
        del obj[path[-1]]
    else:
        obj[path[-1]] = value


DELETE = object()
L1 = "l1_kernel_and_klt"
L2 = "l2_dispersion_lensing_causality"
L3 = "l3_boundary_ledger"


def hostile(repo, scratch):
    lane = repo / TARGET_LANE
    # Imports resolve to a disposable process and target lane only.
    sys.path.insert(0, str(lane))
    import verdict as t
    import pillar_l1 as l1
    import pillar_l2 as l2
    import lean_and_pins as lp

    partial = "EINSTEIN_1LOOP_PARTIALLY_CLOSED"
    source = read(lane / "results/evidence.json")
    assert t.classify(json.dumps(source), repo_root=repo)["verdict"] == partial
    cases = [
        ("missing_l1", (L1,), DELETE), ("list_l1", (L1,), []),
        ("unexpected_nested_key", (L2, "extra"), 1), ("unexpected_top_key", ("extra",), 1),
        ("bool_schema", ("schema_version",), True),
        ("bool_count", (L3, "lean_axioms"), False),
        ("float_count", (L2, "ews_blocks_evaluated"), 93.0),
        ("negative_ward", (L1, "klt_gauge_ward_max_rel_err"), -1e-30),
        ("negative_norm", (L2, "ews_elastic_norm_max"), -1.0),
        ("negative_ir_uv", (L2, "uv_suppression_solar_ratio"), -1.0),
        ("nan_ward", (L1, "klt_gauge_ward_max_rel_err"), float("nan")),
        ("inf_delay", (L2, "ews_projected_elastic_min_delay"), float("inf")),
        ("string_ward", (L1, "klt_gauge_ward_max_rel_err"), "0"),
        ("null_wards", (L1, "klt_gauge_ward_max_rel_err"), None),
        ("ward_flag_conflict", (L1, "klt_gauge_ward_max_rel_err"), 1e-4),
        ("strip_flag_conflict", (L2, "heavy_regge_max_slope_on_strip"), 2.0),
        ("ews_flag_conflict", (L2, "ews_two_sided_artifact_min_eig"), 0.0),
        ("wrong_regulator", (L3, "slope_R4"), 1),
        ("bad_budget", (L3, "paid_usd"), 1),
        ("zero_2pm_angle", (L2, "theta_2pm_solar_limb_uas"), 0.0),
        ("inflated_2pm_angle", (L2, "theta_2pm_solar_limb_uas"), 1e6),
        ("zero_c2_sensitivity", (L2, "heavy_uv_c2_sensitivity_max_rel"), 0),
        ("inflated_ews_count", (L2, "ews_blocks_evaluated"), 1000),
        ("less_than_93_ews", (L2, "ews_blocks_evaluated"), 44),
        ("inflated_lean_counts", (L3, "lean_theorems"), 100),
        ("vacuous_pin_decl_count", (L3, "gigalean_declarations"), 1),
    ]
    rows = []
    def record(name, accepted, stage, outcome):
        rows.append({"case": name, "accepted": accepted, "stage": stage, "outcome": outcome})

    def classify(name, raw):
        verdict = t.classify(raw, repo_root=repo)["verdict"]
        record(name, verdict != t.INVALID, "target verdict", verdict)

    for name, path, value in cases:
        mutated = deepcopy(source)
        apply_edit(mutated, path, value)
        classify(name, json.dumps(mutated))
    raw = json.dumps(source)
    classify("duplicate_json_key", raw.replace('"schema_version": 1', '"schema_version": 1, "schema_version": 1'))
    classify("underflow_ward", raw.replace(str(source[L1]["klt_gauge_ward_max_rel_err"]), "1e-5000"))
    inputs = list(source["source_digests"])
    for name in ("missing_source_digest", "swapped_source_digest", "asserted_open_items_closed"):
        mutated = deepcopy(source)
        if name == "missing_source_digest":
            del mutated["source_digests"][inputs[0]]
        elif name == "swapped_source_digest":
            mutated["source_digests"][inputs[0]] = source["source_digests"][inputs[1]]
        else:
            for flag in ("c2_uniquely_fixed", "massless_2grav_nonfactorized_closed"):
                mutated[L2][flag] = True
        classify(name, json.dumps(mutated))

    # Keep production checks intact. Only the designated receipt path is replaced.
    lp.LEAN_FILE = lane / "lean/Wave58EinsteinLightBending.lean"
    live = lp.run_lean_audit()
    assert live["public_theorems"] == live["mutations_killed"] == 26
    lp.run_lean_audit = lambda: live
    lp.OUT_PINS = scratch / "pins.json"
    baseline_pins = read(lane / "results/gigalean_pins.json")
    pin_cases = [
        ("empty_pin_array", ("records",), []),
        ("dropped_pin_record", ("records", 0), DELETE),
        ("missing_pin_digest", ("records", 0, "declarations_sha256"), DELETE),
        ("bad_pin_digest_type", ("records", 0, "declarations_sha256"), 7),
        ("swapped_pin_digest", ("records", 0, "declarations_sha256"),
         baseline_pins["records"][1]["declarations_sha256"]),
        ("wrong_pin_commit", ("records", 0, "commit_sha"), "0" * 40),
        ("wrong_pin_repo", ("records", 0, "repo"), "different/repo"),
        ("missing_response_digest", ("records", 0, "response_sha256"), DELETE),
        ("bool_sorry_count", ("records", 0, "sorry_count"), False),
        ("false_verified_pin", ("records", 0, "verified"), False),
        ("nonzero_pin_writes", ("vbm_writes",), 1),
        ("pin_count_mismatch", ("pins_checked",), 4),
        ("pin_row_extra_field", ("records", 0, "unexpected"), 123),
        ("wrong_pin_row_count", ("records", 0, "declaration_count"), -5),
    ]
    write(lp.OUT_PINS, baseline_pins)
    assert captured(lp.check_offline)[0]
    for name, path, value in pin_cases:
        altered = deepcopy(baseline_pins)
        apply_edit(altered, path, value)
        write(lp.OUT_PINS, altered)
        ok, value = captured(lp.check_offline)
        record(name, ok, "target offline pin validation", "pass" if ok else value)

    # One actual physics run per pillar is shared across intermediate-only cases.
    lv1 = l1.run_l1()
    l1.kernel_l1.run_kernel_fix_verification = lambda: lv1["kernel_fix"]
    l1.klt_mixed_l1.run_klt_verification = lambda: lv1["klt_mixed"]
    lv2 = l2.run_l2()
    l2.run_l2 = lambda: lv2
    for module, name, path, value in [
        (l1, "altered_deficit_control", ("kernel_fix", "hh_pp_2j0_alpha1000_deficit"), 4),
        (l1, "altered_hg_deficit", ("kernel_fix", "hg_pp_2j2_alpha1000_deficit"), 4),
        (l1, "empty_forward_rows", ("kernel_fix", "forward_rows"), []),
        (l1, "removed_klt_covariant_residual", ("klt_mixed", "klt_feynman_vs_sh_max_rel_err"), 1.),
        (l2, "empty_ews_grid", ("uv_dispersion_and_ews", "heavy_uv_grid"), []),
        (l2, "empty_regge_scan", ("uv_dispersion_and_ews", "heavy_regge_slope_scan"), []),
        (l2, "negative_shapiro_intermediate", ("ir_lensing", "shapiro_cassini_delay_us"), -262.),
        (l2, "ews_summary_control", ("summary", "ews_one_sided_ws_min_delay"), -1.),
    ]:
        altered = read(module.OUT_PATH)
        original = module.OUT_PATH
        module.OUT_PATH = scratch / original.name
        apply_edit(altered, path, value)
        write(module.OUT_PATH, altered)
        ok, observed = captured(module.check_l1 if module is l1 else module.check_l2)
        record(name, ok, "target pillar replay", "pass" if ok else observed)
        module.OUT_PATH = original

    # The theorem still has its mutation anchor and the corresponding mutation
    # fails, but it now assumes its own conclusion via an identity predicate.
    lean_source = lp.LEAN_FILE.read_text()
    pattern = r"(theorem sinpi_eg_min_symmetry\s*\(y z : Nat\))\s*:\s*natMin y z = natMin z y\s*:= by[\s\S]*?(?=\n(?:theorem|/-))"
    weakened = re.sub(pattern, r"\1 (h : (fun a b : Nat => a = b) (natMin y z) (natMin z y)) :\n    natMin y z = natMin z y := by\n  exact h\n", lean_source)
    assert weakened != lean_source
    p = scratch / lp.LEAN_FILE.name
    lp.LEAN_FILE = p
    # Restore independently executed Lean checker after pin isolation.
    from importlib import reload
    lp = reload(lp)
    lp.LEAN_FILE = p
    for name, candidate in (("lean_axiom_placeholder", weakened.replace("= natMin z y := by\n  exact h", "= natMin z y := by\n  sorry")),
                            ("lean_conclusion_assumed", weakened)):
        p.write_text(candidate)
        ok, info = captured(lp.run_lean_audit)
        record(name, ok, "target Lean semantic mutation checker",
               str(info["mutations_killed"]) + " kills" if ok else info)

    # Break the lane mirror and exercise the actual top-level custody guard.
    old = lane / "results/evidence.json"
    original = old.read_bytes()
    try:
        old.write_bytes(original + b" ")
        p = command("reproduce.py", "--check", cwd=lane)
        record("uncommitted_mirror_drift", p.returncode == 0, "full target replay",
               "pass" if p.returncode == 0 else "blocked at custody")
    finally:
        old.write_bytes(original)
    # Coherent receipt mutation with the target assembler's own refreshed hashes.
    # The pinned PR tree remains intact in the real checkout.
    pins_path = lane / "results/gigalean_pins.json"
    pins = read(pins_path)
    pins["records"] = []
    write(pins_path, pins)
    l2_path = lane / "results/pillar_l2.json"
    pillar = read(l2_path)
    pillar["uv_dispersion_and_ews"]["heavy_uv_grid"] = []
    write(l2_path, pillar)
    lean_path = lane / "lean/Wave58EinsteinLightBending.lean"
    lean_path.write_text(weakened)
    lean_receipt_path = lane / "results/lean_audit.json"
    lean_receipt = read(lean_receipt_path)
    lean_receipt["source_sha256"] = sha(lean_path.read_bytes())
    write(lean_receipt_path, lean_receipt)
    p = command("assemble.py", "--write", "--repo", str(repo), cwd=lane)
    if p.returncode:
        raise RuntimeError(p.stdout + p.stderr)
    shutil.copytree(lane, repo / TARGET_MIRROR, dirs_exist_ok=True)
    git(repo, "add", TARGET_LANE, TARGET_MIRROR)
    git(repo, "commit", "-qm", "Disposable scientific receipt integrity fixture")
    p = command("reproduce.py", "--check", cwd=lane)
    detail = "pass with refreshed hashes" if p.returncode == 0 else next(
        (line for line in reversed(p.stderr.splitlines()) if "INVALID_FAIL_CLOSED" in line),
        "blocked")
    record("self_consistent_archive_drift", p.returncode == 0, "full target replay", detail)
    return {"tamper": rows, "target_lean": {"theorems": live["public_theorems"],
                                           "mutations": live["mutations_killed"],
                                           "axioms": live["axioms"]}}


def probe_scope():
    sys.path.insert(0, str(TARGET))
    import kernel_l1 as target_kernel
    import pillar_l2 as target_l2

    def forbidden(*args, **kwargs):
        raise AssertionError("factorized massless box fed the dispersive phase")

    target_kernel.stieltjes_box = forbidden
    # Heavy-only evaluation still runs when the factorized massless input is
    # unavailable. Positive nu here already lies on the massless s cut.
    q2 = .25
    entry = target_l2._build_heavy_spectral_table([q2], uv_cut=128.)[0]
    heavy_gap = target_l2._eval_heavy_disp_at_nu(entry, .5)
    heavy_cut = target_l2._eval_heavy_disp_at_nu(entry, 2.)
    # A unit scalar massless two-body cut in four dimensions has phase
    # space 1/(8*pi) on s>0. This is a support control, with no gravitational
    # helicity or polarization contraction implied.
    scope = {
        "massless_phase_space_control_at_s_gt_0": 1/(8 * target_kernel.PI),
        "nu": .5,
        "q2": q2,
        "heavy_im_in_massless_cut_region": heavy_gap.imag,
        "heavy_im_above_heavy_threshold": heavy_cut.imag,
        "heavy_evaluator_ran_with_factorized_box_disabled": True,
        "target_wedge_absorptive": target_l2._im_heavy_regge(1.4 - .9, 1.8),
    }
    assert heavy_gap.imag == 0 and heavy_cut.imag > 0
    write(RESULTS / "cut_scope.json", scope)


def independent_target_lean():
    import formal

    parsed = ast.parse((TARGET / "lean_and_pins.py").read_text())
    declaration = next(node for node in parsed.body
                       if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and
                              t.id == "LEAN_MUTATIONS" for t in node.targets))
    mutations = ast.literal_eval(declaration.value)
    results = formal.verify_file(TARGET / "lean/Wave58EinsteinLightBending.lean",
                                 "Wave58EinsteinLightBending", mutations)
    write(RESULTS / "target_formal.json", results)


def cloned():
    with tempfile.TemporaryDirectory() as td:
        scratch = Path(td)
        repo = scratch / "repo"
        branch = git(REPO, "branch", "--show-current", capture=True).strip()
        git(REPO, "clone", "--quiet", "--no-local", "--single-branch", "--branch", branch, ".", str(repo))
        git(repo, "switch", "--quiet", "--detach", BASE + "^")
        git(repo, "commit", "--allow-empty", "-qm", "Unrelated precursor")
        git(repo, "cherry-pick", BASE)
        git(repo, "commit", "--allow-empty", "-qm", "Unrelated successor")
        lane, mirror = repo / TARGET_LANE, repo / TARGET_MIRROR
        parity = subprocess.run(["diff", "-rq", str(lane), str(mirror)], check=False).returncode == 0
        assert parity
        p = command("reproduce.py", "--check", cwd=lane)
        if p.returncode:
            raise RuntimeError(p.stdout + p.stderr)
        match = re.search(r"(\d+) passed", p.stdout)
        assert match is not None
        files = sum(f.is_file() for f in lane.rglob("*"))
        custody = {"clone_replays": 1, "pytest": int(match[1]), "files_per_copy": files,
                   "mirror": parity, "squash_freeze_reachable": "task0_reachable=True" in p.stdout}
        results = hostile(repo, scratch)
        assert not list(lane.rglob("*.pyc")) and not list(mirror.rglob("*.pyc"))
        assert not git(repo, "status", "--short", capture=True).strip()
    payload = {**custody, **results, "cleaned": not scratch.exists()}
    write(RESULTS / "target.json", payload)
    return payload


if __name__ == "__main__":
    os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
    if sys.argv[1:] == ["--pins"]:
        print(live_pins())
    elif sys.argv[1:] == ["--formal"]:
        independent_target_lean()
    elif sys.argv[1:] == ["--scope"]:
        probe_scope()
    else:
        evidence = cloned()
        print([(r["case"], r["accepted"]) for r in evidence["tamper"]])
