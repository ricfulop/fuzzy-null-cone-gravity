"""Sibling-merge-safe verification of Wave 55 Track 1A custody, probes, Lean, and figures."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess

from assemble_evidence import build_evidence
from harvest import verify_archived
from independent_sl2cq import evaluate_cell
from make_figures import audit_figures
from probe1_replay_tampers import run_tamper_suite
from probe2_compare_and_n32 import analyze_probe2
from probe3_jacobi_and_pins import compute_jacobi_audit
from probe4_inv1_deformation import run_probe4
from probe5_counterfactuals import run_counterfactuals
from probe5_lean_audit import run_probe5_lean
from verdict import classify

ROOT = Path(__file__).resolve().parent
LANE = "exploratory/wave55_audit_x_b2_sl2cq_decoupling"
MIRROR = "artifacts/wave55-audit-x-b2-sl2cq-decoupling-2026-12-10"
BASE = "f14e01ee8650f42d2f0251fecfeee6c11cba86bc"
FREEZE = "d5021bf38479b618fe52c53e959b66edff81fc4d"
FORBIDDEN = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a2850eb7ae417347029945",
    "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
)
FROZEN_HASHES = {
    "design_gate.json": "2b6d71efd27faa9721572c78d22edb02631ad8f7b1937ae781e0cfc1720ec77a",
    "verdict.py": "ce52847630d550614438cfaeddcf39d6e6dd5ad3dea0331a5f12db4a12f7aafc",
    "tests/test_gate.py": "c799145e559e7cd624e47c4476ea6d27f5fea0631ea1107e6ec77766f20bedd2",
}
MANIFEST = "SHA256SUMS"


def sha256_bytes(raw):
    return hashlib.sha256(raw).hexdigest()


def scan_folder(folder):
    banned = bytes((111, 114, 120))
    private = tuple(b"/" + seg + b"/" for seg in (b"Users", b"home", b"private/tmp", b"Volumes", b"mnt"))
    digests = {}
    for p in sorted(Path(folder).rglob("*")):
        rel = p.relative_to(folder).as_posix()
        if p.is_symlink() or p.name in ("__pycache__", ".pytest_cache") or p.suffix == ".pyc":
            raise ValueError(f"forbidden path or cache artifact: {rel}")
        if not p.is_file():
            continue
        raw = p.read_bytes()
        if banned in raw.lower():
            raise ValueError(f"banned 3-letter token in {rel}")
        if any(tok in raw for tok in private):
            raise ValueError(f"private host path in {rel}")
        digests[rel] = sha256_bytes(raw)
    return digests


def git_custody():
    top = subprocess.run(
        ["git", "-C", str(ROOT), "rev-parse", "--show-toplevel"],
        text=True,
        capture_output=True,
    )
    if top.returncode != 0:
        return "standalone file custody"
    repo = Path(top.stdout.strip())
    if ROOT.resolve() not in ((repo / LANE).resolve(), (repo / MIRROR).resolve()):
        return "standalone file custody"

    def git(*args):
        return subprocess.run(["git", "-C", str(repo), *args], text=True, capture_output=True)

    if git("merge-base", "--is-ancestor", BASE, "HEAD").returncode != 0:
        raise ValueError(f"pinned base {BASE} is not an ancestor of HEAD")

    ancestors = set(git("rev-list", "HEAD").stdout.splitlines())
    for forbidden in FORBIDDEN:
        has_obj = git("cat-file", "-e", forbidden + "^{commit}").returncode == 0
        if forbidden in ancestors or (
            has_obj and git("merge-base", "--is-ancestor", forbidden, "HEAD").returncode == 0
        ):
            raise ValueError(f"forbidden ancestor detected in HEAD: {forbidden}")

    # Sibling-merge-safe scope check: only inspect commits touching our lane or mirror!
    # Unrelated sibling PR commits before or after our squash commit on main are ignored.
    our_commits = git("rev-list", f"{BASE}..HEAD", "--", LANE, MIRROR).stdout.splitlines()
    if not our_commits:
        raise ValueError("no commits introducing lane or mirror found after BASE")
    for commit in our_commits:
        touched = git("diff-tree", "--no-commit-id", "--name-only", "-r", commit).stdout.splitlines()
        bad = [p for p in touched if not p.startswith((LANE + "/", MIRROR + "/"))]
        if bad:
            raise ValueError(f"commit {commit[:10]} touched out-of-scope files: {bad[:5]}")

    if FREEZE in ancestors:
        parent = git("rev-parse", f"{FREEZE}^").stdout.strip()
        if parent != BASE:
            raise ValueError(f"Task-0 freeze parent {parent} != BASE {BASE}")
        freeze_files = set(git("diff-tree", "--no-commit-id", "--name-only", "-r", FREEZE).stdout.splitlines())
        expected_freeze = {f"{prefix}/{name}" for prefix in (LANE, MIRROR) for name in FROZEN_HASHES}
        if freeze_files != expected_freeze:
            raise ValueError("Task-0 freeze commit file set mismatch")
        for prefix in (LANE, MIRROR):
            for name, expected_hex in FROZEN_HASHES.items():
                blob = subprocess.check_output(["git", "-C", str(repo), "show", f"{FREEZE}:{prefix}/{name}"])
                if sha256_bytes(blob) != expected_hex:
                    raise ValueError(f"Task-0 freeze digest mismatch at {FREEZE}:{prefix}/{name}")

    lane_digests = scan_folder(repo / LANE)
    mirror_digests = scan_folder(repo / MIRROR)
    if lane_digests != mirror_digests:
        raise ValueError("lane and mirror are not byte-identical")

    for prefix in (LANE, MIRROR):
        tracked = set(
            git("ls-tree", "-r", "--name-only", "HEAD", "--", prefix).stdout.splitlines()
        )
        expected_tracked = {f"{prefix}/{rel}" for rel in lane_digests}
        if tracked != expected_tracked:
            raise ValueError(f"untracked or missing committed files under {prefix}")
        for rel, disk_hex in lane_digests.items():
            blob = subprocess.check_output(["git", "-C", str(repo), "show", f"HEAD:{prefix}/{rel}"])
            if sha256_bytes(blob) != disk_hex:
                raise ValueError(f"working tree differs from HEAD at {prefix}/{rel}")

    mode = "research branch (Task-0 freeze in ancestry)" if FREEZE in ancestors else "squash-merged branch (sibling-merge-safe)"
    return f"Git custody and {len(lane_digests)}-file mirror verified [{mode}]"


def assert_close(actual, expected, path="", *, abs_tol=1e-10, rel_tol=1e-6):
    if isinstance(expected, dict) and isinstance(actual, dict):
        if actual.keys() != expected.keys():
            raise ValueError(f"key mismatch at {path}: {set(actual) ^ set(expected)}")
        for k in expected:
            assert_close(actual[k], expected[k], f"{path}/{k}", abs_tol=abs_tol, rel_tol=rel_tol)
        return
    if isinstance(expected, list) and isinstance(actual, list):
        if len(actual) != len(expected):
            raise ValueError(f"list length mismatch at {path}: {len(actual)} vs {len(expected)}")
        for i, (a, b) in enumerate(zip(actual, expected)):
            assert_close(a, b, f"{path}/{i}", abs_tol=abs_tol, rel_tol=rel_tol)
        return
    if isinstance(expected, float) and isinstance(actual, (int, float)):
        if math.isclose(actual, expected, abs_tol=abs_tol, rel_tol=rel_tol):
            return
        raise ValueError(f"float mismatch at {path}: {actual!r} vs {expected!r}")
    if actual != expected:
        raise ValueError(f"value mismatch at {path}: {actual!r} vs {expected!r}")


def load_json(rel_name):
    return json.loads((ROOT / "results" / rel_name).read_text())


def run_check(*, full_tampers=False):
    actual_digests = scan_folder(ROOT)
    manifest_lines = (ROOT / MANIFEST).read_text().splitlines()
    manifest = dict(line.split("  ", 1)[::-1] for line in manifest_lines)
    actual_digests.pop(MANIFEST)
    if actual_digests != manifest:
        raise ValueError("SHA256SUMS manifest mismatch")
    for name, expected_hex in FROZEN_HASHES.items():
        if actual_digests.get(name) != expected_hex:
            raise ValueError(f"Task-0 frozen file hash mismatch: {name}")

    custody_msg = git_custody()

    # 1. Verify Spark gzip + raw payload and receipt cryptographically
    spark_data, _ = verify_archived(
        ROOT / "results/probe2_spark_sweep.json",
        ROOT / "results/probe2_spark_sweep.receipt.json",
        ROOT / "results/probe2_spark_sweep.json.gz",
    )
    spark_by_key = {(r["area"], r["depth"], r["profile"]): r for r in spark_data["rows"]}

    # 2. Live independent replay of 5 representative cells including N=32!
    live_picks = [
        (1024, 4, "sharp"),
        (16384, 8, "tukey"),
        (262144, 16, "fejer"),
        (8388608, 24, "sharp"),
        (8388608, 32, "sharp"),
    ]
    for pick in live_picks:
        replayed = evaluate_cell(*pick, include_full_n8=True)
        assert_close(replayed, spark_by_key[pick], f"probe2_live/{pick}", abs_tol=5e-10, rel_tol=1e-6)

    # 3. Replay Probe 2 100-cell comparison & N=32 analysis (checking BLAS-invariant conditioning metrics)
    p2_live = analyze_probe2()
    p2_arch = load_json("probe2_analysis.json")
    for section in ("spark_custody", "base_grid_100_cell_comparison", "independent_f1_metrics"):
        assert_close(p2_live[section], p2_arch[section], f"probe2/{section}", abs_tol=1e-10, rel_tol=1e-7)
    for sub in ("profiles", "depth_scaling_sharp", "n24_vs_n32_fixed_seed_A1024_sharp"):
        assert_close(p2_live["stress_test_n32"][sub], p2_arch["stress_test_n32"][sub], f"probe2/n32/{sub}", abs_tol=1e-10, rel_tol=1e-7)
    for ck, cv in p2_live["stress_test_n32"]["coarse_area_conditioning_diagnostic"].items():
        av = p2_arch["stress_test_n32"]["coarse_area_conditioning_diagnostic"][ck]
        assert_close(cv["peak_series_term_norm"], av["peak_series_term_norm"], f"cond/{ck}/peak", abs_tol=1e-9, rel_tol=1e-7)
        if ck.startswith("N24_"):
            assert cv["noise_amplification_factor"] > 1e6, f"expected >1e6 amplification on {ck}"
        elif ck.startswith("N32_"):
            assert cv["noise_amplification_factor"] > 1e16, f"expected >1e16 amplification on {ck}"

    # 4. Replay Probe 3 continuous Hahn Jacobi measure (offline) and verify archived GigaLean pin record
    p3_arch = load_json("probe3_jacobi_and_pins.json")
    assert_close(compute_jacobi_audit(), p3_arch["jacobi_seed_measure"], "probe3/jacobi", abs_tol=1e-11, rel_tol=1e-9)
    pins = p3_arch["gigalean_pins"]
    assert pins["service"] == "https://api.gigalean.org"
    assert pins["vbm_writes_performed"] == 0 and pins["pins_checked"] == 3 and pins["all_verified"] is True
    for prow in pins["rows"]:
        assert prow["verified"] and prow["sha_match"] and prow["sorry_count"] == 0 and prow["axiom_count"] == 0

    # 5. Replay Probe 4 480-dim INV-1 slab, SM48 matrix traces, and coordinated deformation obstruction
    p4_live = run_probe4()
    p4_arch = load_json("probe4_inv1_deformation.json")
    assert_close(p4_live, p4_arch, "probe4", abs_tol=1e-9, rel_tol=1e-6)

    # 6. Verify Probe 1 tamper archive (and optionally full live 20-tamper replay)
    p1_arch = load_json("probe1_replay_tampers.json")
    assert p1_arch["fresh_clone_replay"]["passed"] is True
    assert p1_arch["fresh_clone_replay"]["pytest_passed"] == 23
    assert p1_arch["tamper_suite"]["total"] == 20
    assert (p1_arch["tamper_suite"]["rejected"], p1_arch["tamper_suite"]["accepted"]) == (13, 7)
    if full_tampers:
        ts_live = run_tamper_suite()
        assert (ts_live["total"], ts_live["rejected"], ts_live["accepted"]) == (20, 13, 7)

    # 7. Replay Probe 5 Lean 4.36.0 (27/27 target + 24/24 audit, zero axioms, 100% mutations killed)
    p5_lean_live = run_probe5_lean()
    p5_lean_arch = load_json("probe5_lean.json")
    assert_close(p5_lean_live, p5_lean_arch, "probe5/lean")

    # 8. Replay Probe 5 counterfactuals (F0, F1, F2, F3, F123 on PR #112 unchanged verdict.py)
    p5_cf_live = run_counterfactuals()
    p5_cf_arch = load_json("probe5_counterfactuals.json")
    assert_close(p5_cf_live, p5_cf_arch, "probe5/counterfactuals", abs_tol=1e-10, rel_tol=1e-7)
    assert p5_cf_live["all_match_target_verdict"] is True

    # 9. Replay Figure audit (3 Arial vector PDFs + 300-dpi PNGs)
    figs_live = audit_figures(ROOT / "figures")
    assert_close(figs_live, load_json("figure_audit.json"), "figures")

    # 10. Re-assemble evidence and classify with frozen Task-0 verdict.py
    ev_live, verdict = build_evidence()
    assert_close(ev_live, load_json("evidence.json"), "evidence")
    assert classify(ev_live) == verdict == "AMENDED"

    print(
        f"Wave 55 Track 1A check PASS | verdict={verdict} | {custody_msg} | "
        f"5 live SL(2,C)_q cells (incl. N=32) | 480-dim INV-1 & cohomological obstruction | "
        f"Lean 27/27 target + 24/24 audit (axioms=[]) | F0..F123=BOUNDARY2_PARTIALLY_SCOPED | "
        f"3 Arial vector figures"
    )


def write_manifest():
    digests = scan_folder(ROOT)
    digests.pop(MANIFEST, None)
    (ROOT / MANIFEST).write_text("".join(f"{h}  {rel}\n" for rel, h in sorted(digests.items())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--manifest", action="store_true")
    parser.add_argument("--full-tampers", action="store_true")
    args = parser.parse_args()
    if args.manifest:
        write_manifest()
    elif args.check:
        run_check(full_tampers=args.full_tampers)
    else:
        parser.error("specify --check or --manifest")
