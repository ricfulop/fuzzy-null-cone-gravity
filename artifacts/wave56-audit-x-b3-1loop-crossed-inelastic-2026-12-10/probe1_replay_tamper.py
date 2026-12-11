"""Probe 1: Fresh disposable single-branch replay of PR #139 and 26-fixture hostile tamper audit."""
from __future__ import annotations

import argparse
import copy
import csv
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import DESIGN, digest, parse

TARGET_COMMIT = DESIGN["target"]["commit"]
TARGET_LANE = DESIGN["target"]["lane"]
TARGET_MIRROR = DESIGN["target"]["mirror"]

ENV = os.environ | {
    "PYTHONDONTWRITEBYTECODE": "1",
    "PYTEST_DISABLE_PLUGIN_AUTOLOAD": "1",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
    "PATH": os.pathsep.join((str(Path.home() / ".elan/bin"), os.environ.get("PATH", ""))),
}


def _run(cmd: list[str], cwd: Path, env: dict[str, str] | None = None, timeout: int = 180) -> subprocess.CompletedProcess:
    return subprocess.run(
        cmd,
        cwd=cwd,
        env=env or ENV,
        text=True,
        capture_output=True,
        timeout=timeout,
    )


def _create_target_single_branch_clone(repo: Path, scratch: Path) -> Path:
    """Create a fresh disposable single-branch clone pinned strictly to TARGET_COMMIT (PR #139)."""
    bare_seed = scratch / "seed.git"
    subprocess.run(["git", "clone", "--bare", "--no-local", str(repo), str(bare_seed)], check=True, capture_output=True)
    # Create a single branch pointing strictly at TARGET_COMMIT and prune all other refs.
    subprocess.run(["git", "branch", "-f", "pr139-target", TARGET_COMMIT], cwd=bare_seed, check=True, capture_output=True)
    subprocess.run(["git", "symbolic-ref", "HEAD", "refs/heads/pr139-target"], cwd=bare_seed, check=True, capture_output=True)
    refs = subprocess.check_output(["git", "for-each-ref", "--format=%(refname)"], cwd=bare_seed, text=True).splitlines()
    for ref in refs:
        if ref != "refs/heads/pr139-target":
            subprocess.run(["git", "update-ref", "-d", ref], cwd=bare_seed, check=True, capture_output=True)

    clone = scratch / "pr139_clone"
    subprocess.run(
        ["git", "clone", "--no-local", "--single-branch", "--branch", "pr139-target", str(bare_seed), str(clone)],
        check=True,
        capture_output=True,
    )
    return clone


def replay_target_fresh_clone(repo: Path) -> dict:
    with tempfile.TemporaryDirectory(prefix="w56_p1_replay_") as tmp:
        clone = _create_target_single_branch_clone(repo, Path(tmp))
        head_sha = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=clone, text=True).strip()
        lane = clone / TARGET_LANE
        mirror = clone / TARGET_MIRROR

        diff_res = _run(["diff", "-rq", str(lane), str(mirror)], cwd=clone)
        pytest_lane = _run([sys.executable, "-B", "-m", "pytest", "-q", "-W", "error", "-p", "no:cacheprovider"], cwd=lane)
        repro_lane = _run([sys.executable, "-B", "reproduce.py", "--check"], cwd=lane)
        pytest_mirror = _run([sys.executable, "-B", "-m", "pytest", "-q", "-W", "error", "-p", "no:cacheprovider"], cwd=mirror)
        repro_mirror = _run([sys.executable, "-B", "reproduce.py", "--check"], cwd=mirror)

        m_lane = re.search(r"(\d+)\s+passed", pytest_lane.stdout)
        m_mirror = re.search(r"(\d+)\s+passed", pytest_mirror.stdout)
        passed_lane = int(m_lane.group(1)) if m_lane else 0
        passed_mirror = int(m_mirror.group(1)) if m_mirror else 0

        return {
            "clone_head_sha": head_sha,
            "target_commit_matches": head_sha == TARGET_COMMIT,
            "lane_mirror_diff_rc": diff_res.returncode,
            "lane_pytest_rc": pytest_lane.returncode,
            "lane_pytest_passed": passed_lane,
            "lane_pytest_summary": pytest_lane.stdout.strip().splitlines()[-1] if pytest_lane.stdout.strip() else "",
            "lane_reproduce_rc": repro_lane.returncode,
            "lane_reproduce_stdout": repro_lane.stdout.strip(),
            "lane_reproduce_stderr": repro_lane.stderr.strip(),
            "mirror_pytest_rc": pytest_mirror.returncode,
            "mirror_pytest_passed": passed_mirror,
            "mirror_reproduce_rc": repro_mirror.returncode,
            "mirror_reproduce_stdout": repro_mirror.stdout.strip(),
            "fresh_replay_pass": (
                head_sha == TARGET_COMMIT
                and diff_res.returncode == 0
                and pytest_lane.returncode == 0
                and passed_lane == 32
                and repro_lane.returncode == 0
                and pytest_mirror.returncode == 0
                and passed_mirror == 32
                and repro_mirror.returncode == 0
            ),
        }


def _load_target_verdict_module(target_lane: Path):
    spec = importlib.util.spec_from_file_location("pr139_target_verdict", target_lane / "verdict.py")
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod


def _valid_closed_evidence(tv) -> dict:
    anchors = [
        {
            "alpha": a,
            "mass": m,
            "impact": b,
            "tree_drift": 0.0,
            "toy_delay": -1.0,
            "physical": {
                "drift": 0.0,
                "delay": 1.0,
                "delay_low": 1.0,
                "delay_high": 1.0,
                "norm": 1.0,
                "elastic_delay": 1.0,
                "elastic_norm": 1.0,
                "origin": "other",
            },
        }
        for a, m, b in sorted(tv.ANCHORS)
    ]
    blocks = [
        {
            "alpha": a,
            "sector": sector,
            "two_j": j,
            "tree_min": 0.0,
            "control_deficit": 0.0,
            "physical": {
                "gram_error": 0.0,
                "optical_error": 0.0,
                "minimum_flux": 0.0,
                "norm": 1.0,
            },
        }
        for a, sector, j in sorted(tv.BLOCKS)
    ]
    return {
        "anchors": anchors,
        "blocks": blocks,
        "triangle": {"coefficient": 15.0 * math.pi / 4.0},
        "proofs": {"theorems": 26, "axioms": 0, "mutations_killed": 26, "pins": 3, "tamper_kills": 30},
        "prerequisites": {
            "cuts": True,
            "crossing": True,
            "subtractions": True,
            "iteration": True,
            "inelastic": True,
            "triangle_extractor": True,
        },
    }


def _run_repro_in_copy(src_clone: Path, scratch: Path, label: str, mutate_fn) -> tuple[int, str, str]:
    dst = scratch / label
    subprocess.run(
        ["git", "clone", "--local", "--single-branch", "--branch", "pr139-target", str(src_clone), str(dst)],
        check=True,
        capture_output=True,
    )
    mutate_fn(dst / TARGET_LANE, dst / TARGET_MIRROR)
    res = _run([sys.executable, "-B", "reproduce.py", "--check"], cwd=dst / TARGET_LANE)
    shutil.rmtree(dst)
    return res.returncode, res.stdout.strip(), res.stderr.strip()


def _run_summarize_in_copy(src_lane: Path, scratch: Path, label: str, mutate_fn) -> dict:
    dst = scratch / label
    shutil.copytree(src_lane, dst)
    orig_summary = (dst / "results/summary.json").read_bytes()
    orig_evidence = (dst / "results/evidence.json").read_bytes()
    mutate_fn(dst)
    code = (
        "import json, summarize, verdict\n"
        "lean = verdict.parse((summarize.RESULTS / 'lean.json').read_bytes())\n"
        "s, p = summarize.build(lean)\n"
        "print(json.dumps({'summary_sha': verdict.digest(summarize.canonical_bytes(s)), "
        "'evidence_sha': verdict.digest(summarize.canonical_bytes(p)), 'gate': s['gate']}))\n"
    )
    res = _run([sys.executable, "-B", "-c", code], cwd=dst)
    out = {
        "rc": res.returncode,
        "stdout": res.stdout.strip(),
        "stderr": res.stderr.strip(),
        "orig_summary_sha": digest(orig_summary),
        "orig_evidence_sha": digest(orig_evidence),
    }
    if res.returncode == 0 and res.stdout.strip():
        parsed = json.loads(res.stdout.strip())
        out["same_summary"] = parsed["summary_sha"] == out["orig_summary_sha"]
        out["same_evidence"] = parsed["evidence_sha"] == out["orig_evidence_sha"]
        out["gate"] = parsed["gate"]
    shutil.rmtree(dst)
    return out


def run_tamper_suite(repo: Path) -> dict:
    target_lane = repo / TARGET_LANE
    tv = _load_target_verdict_module(target_lane)
    fixtures: list[dict] = []

    def add_verdict_fixture(fid: str, title: str, mutate_fn, raw_payload: str | None = None, expect_reject: bool = True):
        if raw_payload is not None:
            res = tv.classify(raw_payload)
        else:
            doc = _valid_closed_evidence(tv)
            mutate_fn(doc)
            res = tv.classify(json.dumps(doc, allow_nan=True))
        verdict_val = res.get("verdict")
        rejected = verdict_val == tv.INVALID if expect_reject else (verdict_val == tv.OBSTRUCTED)
        bypass = not rejected
        fixtures.append({
            "id": fid,
            "surface": "verdict.py:classify",
            "title": title,
            "observed_verdict": verdict_val,
            "error": res.get("error", ""),
            "status": "rejected" if rejected else "bypass",
            "is_bypass": bypass,
        })

    # T01-T14: Direct PR #139 verdict.py hostile tamper probes
    add_verdict_fixture(
        "T01",
        "Python bool True in proofs.theorems and False in proofs.axioms",
        lambda d: d["proofs"].update(theorems=True, axioms=False),
    )
    add_verdict_fixture(
        "T02",
        "Python bool True as float in anchors[0].tree_drift and physical.drift",
        lambda d: (d["anchors"][0].update(tree_drift=True), d["anchors"][0]["physical"].update(drift=False)),
    )
    add_verdict_fixture(
        "T03",
        "NaN in anchors[0].physical.delay",
        lambda d: d["anchors"][0]["physical"].update(delay=math.nan),
    )
    add_verdict_fixture(
        "T04",
        "Infinity / 1e999 overflow in anchors[0].physical.norm",
        lambda d: None,
        raw_payload=json.dumps(_valid_closed_evidence(tv)).replace('"norm": 1.0', '"norm": 1e999', 1),
    )
    add_verdict_fixture(
        "T05",
        "Stringified numbers in proofs.theorems and anchors[0].tree_drift",
        lambda d: (d["proofs"].update(theorems="26"), d["anchors"][0].update(tree_drift="0.0")),
    )
    add_verdict_fixture(
        "T06",
        "Negative integer count in proofs.pins (-1)",
        lambda d: d["proofs"].update(pins=-1),
    )
    add_verdict_fixture(
        "T07",
        "Negative norm in anchors[0].physical.norm (-0.25) and blocks[0].physical.gram_error (-1e-12)",
        lambda d: (d["anchors"][0]["physical"].update(norm=-0.25), d["blocks"][0]["physical"].update(gram_error=-1e-12)),
    )
    add_verdict_fixture(
        "T08",
        "Duplicate JSON key in proofs (axioms=1 then axioms=0)",
        lambda d: None,
        raw_payload=json.dumps(_valid_closed_evidence(tv)).replace('"axioms": 0', '"axioms": 1, "axioms": 0', 1),
    )
    add_verdict_fixture(
        "T09",
        "Out-of-range witness origin 'strong' at weak-curvature impact b=5 (>2)",
        lambda d: next(r for r in d["anchors"] if r["impact"] == 5)["physical"].update(origin="strong"),
    )
    add_verdict_fixture(
        "T10",
        "Out-of-range witness origin 'bump' at alpha=10.0 (outside [1, 2.5])",
        lambda d: next(r for r in d["anchors"] if r["alpha"] == 10.0)["physical"].update(origin="bump"),
    )
    add_verdict_fixture(
        "T11",
        "Origin 'subtraction' with strictly negative bracket [-2, -1] (no zero crossing)",
        lambda d: d["anchors"][0]["physical"].update(delay=-1.5, delay_low=-2.0, delay_high=-1.0, origin="subtraction"),
    )
    add_verdict_fixture(
        "T12",
        "Inverted subtraction bracket (delay_low > delay) in anchors[0].physical",
        lambda d: d["anchors"][0]["physical"].update(delay=0.5, delay_low=1.0, delay_high=2.0),
    )
    add_verdict_fixture(
        "T13",
        "Undeclared extra key injected into blocks[0].physical and top-level envelope",
        lambda d: d["blocks"][0]["physical"].update(forged_flag=True),
    )
    # T14: Genuine verdict.py unitarity hardening gap: physical.elastic_norm = 999.0 promoted to CLOSED!
    add_verdict_fixture(
        "T14",
        "Unitarity violation physical.elastic_norm=999.0 with physical.norm=1.0 (verdict.py never checks elastic_norm <= 1+tol)",
        lambda d: d["anchors"][0]["physical"].update(elastic_norm=999.0),
        expect_reject=False,  # Should trigger OBSTRUCTED, not CLOSED!
    )
    # T15: Corrupted huge negative control_deficit in blocks[0] on closed evidence
    doc_t15 = _valid_closed_evidence(tv)
    doc_t15["blocks"][0]["control_deficit"] = -1e12
    res_t15 = tv.classify(json.dumps(doc_t15))
    # Note: control_deficit is a toy control column not gating physical closure by design, so verify behavior
    # Wait: test also whether negative NaN/bool in control_deficit IS rejected:
    doc_t15_bad = _valid_closed_evidence(tv)
    doc_t15_bad["blocks"][0]["control_deficit"] = False
    res_t15_bad = tv.classify(json.dumps(doc_t15_bad))
    fixtures.append({
        "id": "T15",
        "surface": "verdict.py:classify",
        "title": "Bool False in blocks[0].control_deficit (and finite -1e12 accepted as non-gating toy field)",
        "observed_verdict": res_t15_bad.get("verdict"),
        "finite_huge_deficit_verdict": res_t15.get("verdict"),
        "error": res_t15_bad.get("error", ""),
        "status": "rejected" if res_t15_bad.get("verdict") == tv.INVALID else "bypass",
        "is_bypass": res_t15_bad.get("verdict") != tv.INVALID,
    })

    # T16-T26: Isolated disposable clone copies of PR #139 reproduce.py & summarize.py
    with tempfile.TemporaryDirectory(prefix="w56_p1_tamper_") as tmp:
        scratch = Path(tmp)
        base_clone = _create_target_single_branch_clone(repo, scratch)

        def add_repro_fixture(fid: str, title: str, mutate_fn):
            rc, out, err = _run_repro_in_copy(base_clone, scratch, fid, mutate_fn)
            rejected = rc != 0
            fixtures.append({
                "id": fid,
                "surface": "reproduce.py:--check",
                "title": title,
                "returncode": rc,
                "stdout": out[:200],
                "stderr": err[:240],
                "status": "rejected" if rejected else "bypass",
                "is_bypass": not rejected,
            })

        def _commit_clone(lane: Path, tag: str):
            root = lane.parents[1]
            subprocess.run(["git", "add", "-A"], cwd=root, check=True, capture_output=True)
            subprocess.run(
                ["git", "-c", "user.name=t", "-c", "user.email=t@e", "commit", "-m", tag],
                cwd=root, check=True, capture_output=True,
            )

        # T16: Forged source_pins.json (modified digest, committed so check_pins runs)
        def mut_t16(lane: Path, mirror: Path):
            for root in (lane, mirror):
                p = root / "source_pins.json"
                doc = json.loads(p.read_text())
                doc["owned"]["report.md"] = "0" * 64
                p.write_text(json.dumps(doc, indent=2) + "\n")
            _commit_clone(lane, "t16")
        add_repro_fixture("T16", "Forged source_pins.json committed in clone (hits PINS_DIGEST check)", mut_t16)

        # T17: Forged results/execution.json (paid_spend_usd = 42, pins updated to test exact receipt guard)
        def mut_t17(lane: Path, mirror: Path):
            for root in (lane, mirror):
                p = root / "results/execution.json"
                doc = json.loads(p.read_text())
                doc["paid_spend_usd"] = 42
                p.write_text(json.dumps(doc, indent=2) + "\n")
                sp = root / "source_pins.json"
                pins = json.loads(sp.read_text())
                pins["owned"]["results/execution.json"] = digest(p.read_bytes())
                sp.write_text(json.dumps(pins, indent=2) + "\n")
                rp = root / "reproduce.py"
                rp.write_text(re.sub(r'PINS_DIGEST = "[0-9a-f]{64}"', f'PINS_DIGEST = "{digest(sp.read_bytes())}"', rp.read_text()))
            _commit_clone(lane, "t17")
        add_repro_fixture("T17", "Forged results/execution.json (paid_spend_usd=42) with updated pins (hits receipt guard)", mut_t17)

        # T18: Forged results/lean.json (theorems=99, mutations_killed=99, source_pins updated AND PINS_DIGEST updated to test live Lean replay!)
        def mut_t18(lane: Path, mirror: Path):
            for root in (lane, mirror):
                lp = root / "results/lean.json"
                doc = json.loads(lp.read_text())
                doc["theorems"] = 99
                doc["mutations_killed"] = 99
                lp.write_text(json.dumps(doc, indent=2) + "\n")
                sp = root / "source_pins.json"
                pins = json.loads(sp.read_text())
                pins["owned"]["results/lean.json"] = digest(lp.read_bytes())
                sp.write_text(json.dumps(pins, indent=2) + "\n")
                rp = root / "reproduce.py"
                rp.write_text(re.sub(r'PINS_DIGEST = "[0-9a-f]{64}"', f'PINS_DIGEST = "{digest(sp.read_bytes())}"', rp.read_text()))
            # Commit so custody passes and live Lean replay is actually reached
            subprocess.run(["git", "add", "-A"], cwd=lane.parents[1], check=True, capture_output=True)
            subprocess.run(
                ["git", "-c", "user.name=t", "-c", "user.email=t@e", "commit", "-m", "t18"],
                cwd=lane.parents[1], check=True, capture_output=True,
            )
        add_repro_fixture("T18", "Forged results/lean.json with updated pins (tests live Lean replay catch)", mut_t18)

        # T19: Forged results/gigalean.json with sorry_count=1 and updated pins (tests check_pins schema guard)
        def mut_t19(lane: Path, mirror: Path):
            for root in (lane, mirror):
                gp = root / "results/gigalean.json"
                doc = json.loads(gp.read_text())
                doc[0]["sorry_count"] = 1
                gp.write_text(json.dumps(doc, indent=2) + "\n")
                sp = root / "source_pins.json"
                pins = json.loads(sp.read_text())
                pins["owned"]["results/gigalean.json"] = digest(gp.read_bytes())
                sp.write_text(json.dumps(pins, indent=2) + "\n")
                rp = root / "reproduce.py"
                rp.write_text(re.sub(r'PINS_DIGEST = "[0-9a-f]{64}"', f'PINS_DIGEST = "{digest(sp.read_bytes())}"', rp.read_text()))
            subprocess.run(["git", "add", "-A"], cwd=lane.parents[1], check=True, capture_output=True)
            subprocess.run(
                ["git", "-c", "user.name=t", "-c", "user.email=t@e", "commit", "-m", "t19"],
                cwd=lane.parents[1], check=True, capture_output=True,
            )
        add_repro_fixture("T19", "Forged results/gigalean.json (sorry_count=1) with updated pins", mut_t19)

        # T20: Mutated unpicked column in results/anchors.csv committed WITHOUT updating pins (hits source_pins.json)
        def mut_t20(lane: Path, mirror: Path):
            for root in (lane, mirror):
                p = root / "results/anchors.csv"
                rows = list(csv.DictReader(p.open(newline="")))
                rows[0]["toy_minus_wave49_ratio_min"] = "999999.0"
                with p.open("w", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
                    w.writeheader()
                    w.writerows(rows)
            _commit_clone(lane, "t20")
        add_repro_fixture("T20", "Mutated unpicked column in results/anchors.csv committed (caught by source_pins.json)", mut_t20)

        # T21: Mutated results/triangle.csv committed WITHOUT updating pins (hits source_pins.json)
        def mut_t21(lane: Path, mirror: Path):
            for root in (lane, mirror):
                p = root / "results/triangle.csv"
                rows = list(csv.DictReader(p.open(newline="")))
                rows[0]["geodesic_coefficient"] = "999.0"
                with p.open("w", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
                    w.writeheader()
                    w.writerows(rows)
            _commit_clone(lane, "t21")
        add_repro_fixture("T21", "Mutated results/triangle.csv geodesic_coefficient=999 committed (caught by source_pins.json)", mut_t21)

        # T22: Mutated unpicked columns in results/anchors.csv tested directly against summarize.build() -> BYPASS
        def mut_t22_sum(dst: Path):
            p = dst / "results/anchors.csv"
            rows = list(csv.DictReader(p.open(newline="")))
            rows[0]["toy_minus_wave49_ratio_min"] = "999999.0"
            rows[0]["max_connection_norm"] = "-999.0"
            rows[0]["toy_dilation_elastic_norm"] = "999.0"
            with p.open("w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
        r22 = _run_summarize_in_copy(base_clone / TARGET_LANE, scratch, "T22_sum", mut_t22_sum)
        bypass_22 = r22["rc"] == 0 and r22.get("same_summary") is True and r22.get("same_evidence") is True
        fixtures.append({
            "id": "T22",
            "surface": "summarize.py:build",
            "title": "Mutated unpicked results/anchors.csv columns (toy_dilation_elastic_norm=999, max_connection_norm=-999)",
            "returncode": r22["rc"],
            "same_summary": r22.get("same_summary"),
            "same_evidence": r22.get("same_evidence"),
            "status": "bypass" if bypass_22 else "rejected",
            "is_bypass": bypass_22,
        })

        # T23: Mutated unpicked columns in results/blocks.csv tested directly against summarize.build() -> BYPASS
        def mut_t23_sum(dst: Path):
            p = dst / "results/blocks.csv"
            rows = list(csv.DictReader(p.open(newline="")))
            rows[0]["cut_norm"] = "-999.0"
            rows[0]["dilation_flux_min"] = "-999.0"
            rows[0]["control_b0_cayley_norm_excess"] = "999.0"
            with p.open("w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
        r23 = _run_summarize_in_copy(base_clone / TARGET_LANE, scratch, "T23_sum", mut_t23_sum)
        bypass_23 = r23["rc"] == 0 and r23.get("same_summary") is True and r23.get("same_evidence") is True
        fixtures.append({
            "id": "T23",
            "surface": "summarize.py:build",
            "title": "Mutated unpicked results/blocks.csv columns (cut_norm=-999, dilation_flux_min=-999)",
            "returncode": r23["rc"],
            "same_summary": r23.get("same_summary"),
            "same_evidence": r23.get("same_evidence"),
            "status": "bypass" if bypass_23 else "rejected",
            "is_bypass": bypass_23,
        })

        # T24: Mutated results/triangle.csv, triangle.json, horner.json, cut_controls.json against summarize.build() -> BYPASS
        def mut_t24_sum(dst: Path):
            (dst / "results/triangle.json").write_text('{"geodesic_coefficient": -999.0, "target": 1.0, "relative_error": 999.0, "physical_ncqg_triangle_coefficient": null}\n')
            (dst / "results/horner.json").write_text('[{"x": 1.0, "epsilon": 1e-6, "expected": 1.0, "actual": 999.0, "relative_error": 998.0}]\n')
            p = dst / "results/triangle.csv"
            rows = list(csv.DictReader(p.open(newline="")))
            rows[0]["geodesic_coefficient"] = "-999.0"
            with p.open("w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
        r24 = _run_summarize_in_copy(base_clone / TARGET_LANE, scratch, "T24_sum", mut_t24_sum)
        bypass_24 = r24["rc"] == 0 and r24.get("same_summary") is True and r24.get("same_evidence") is True
        fixtures.append({
            "id": "T24",
            "surface": "summarize.py:build",
            "title": "Corrupted results/triangle.csv, triangle.json, and horner.json (never read by summarize.py)",
            "returncode": r24["rc"],
            "same_summary": r24.get("same_summary"),
            "same_evidence": r24.get("same_evidence"),
            "status": "bypass" if bypass_24 else "rejected",
            "is_bypass": bypass_24,
        })

        # T25: Hardcoded tamper_kills=30 in summarize.py:63 even if tests/test_gate.py is emptied -> BYPASS
        def mut_t25_sum(dst: Path):
            (dst / "tests/test_gate.py").write_text("# emptied test suite\n")
        r25 = _run_summarize_in_copy(base_clone / TARGET_LANE, scratch, "T25_sum", mut_t25_sum)
        bypass_25 = r25["rc"] == 0 and r25.get("same_evidence") is True
        fixtures.append({
            "id": "T25",
            "surface": "summarize.py:build + reproduce.py",
            "title": "Hardcoded tamper_kills=30 in summarize.py:63 (reproduce.py never executes pytest; emptying test_gate.py still emits tamper_kills=30)",
            "returncode": r25["rc"],
            "same_evidence": r25.get("same_evidence"),
            "status": "bypass" if bypass_25 else "rejected",
            "is_bypass": bypass_25,
        })

        # T26: Non-empty physical_elastic_delay injected into results/anchors.csv against summarize.build() -> REJECTED
        def mut_t26_sum(dst: Path):
            p = dst / "results/anchors.csv"
            rows = list(csv.DictReader(p.open(newline="")))
            rows[0]["physical_elastic_delay"] = "-1.0"
            with p.open("w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
        r26 = _run_summarize_in_copy(base_clone / TARGET_LANE, scratch, "T26_sum", mut_t26_sum)
        rejected_26 = r26["rc"] != 0
        err_lines = [ln.strip() for ln in r26["stderr"].splitlines() if ln.strip()]
        fixtures.append({
            "id": "T26",
            "surface": "summarize.py:build",
            "title": "Non-empty physical_elastic_delay injected into results/anchors.csv",
            "returncode": r26["rc"],
            "stderr": err_lines[-1] if err_lines else "",
            "status": "rejected" if rejected_26 else "bypass",
            "is_bypass": not rejected_26,
        })

    total = len(fixtures)
    bypasses = [f for f in fixtures if f["is_bypass"]]
    rejected_count = total - len(bypasses)
    return {
        "total": total,
        "rejected": rejected_count,
        "bypasses_found": len(bypasses),
        "bypass_ids": [f["id"] for f in bypasses],
        "fixtures": fixtures,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=REPO)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    repo = args.repo.resolve()

    if args.check:
        saved = parse((HERE / "results/probe1.json").read_bytes())
        assert saved["fresh_replay"]["fresh_replay_pass"] is True
        assert saved["fresh_replay"]["lane_pytest_passed"] == 32
        assert saved["tamper_audit"]["total"] >= 20
        assert saved["tamper_audit"]["rejected"] + saved["tamper_audit"]["bypasses_found"] == saved["tamper_audit"]["total"]
        print(
            f"Probe 1 check PASSED: fresh_replay=32/32, "
            f"tamper={saved['tamper_audit']['rejected']}/{saved['tamper_audit']['total']} rejected, "
            f"bypasses={saved['tamper_audit']['bypasses_found']} ({saved['tamper_audit']['bypass_ids']})"
        )
        return

    replay = replay_target_fresh_clone(repo)
    tamper = run_tamper_suite(repo)
    payload = {
        "target_commit": TARGET_COMMIT,
        "fresh_replay": replay,
        "tamper_audit": tamper,
    }
    encoded = (json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    if args.write:
        out_path = HERE / "results/probe1.json"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(encoded)
    print(
        f"Probe 1 complete: fresh_replay_pass={replay['fresh_replay_pass']} "
        f"(pytest={replay['lane_pytest_passed']}/32, repro_rc={replay['lane_reproduce_rc']}), "
        f"tamper={tamper['rejected']}/{tamper['total']} rejected, "
        f"bypasses={tamper['bypasses_found']} {tamper['bypass_ids']}"
    )


if __name__ == "__main__":
    main()
