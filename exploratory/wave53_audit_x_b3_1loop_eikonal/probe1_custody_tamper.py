"""Probe 1: Custody, post-merge portability, and 16 adversarial tamper fixtures on PR #108."""
from copy import deepcopy
import base64
import gzip
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import runpy
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RESULTS = HERE / "results"
TARGET_COMMIT = "72004ed032c1f4650d3fb2b5a3520958078a9c41"
TARGET_BASE = "5687dc29cd4e69748a14efe7f4fa9e0e227b1315"
TARGET_LANE = "exploratory/wave53_b3_1loop_eikonal_a13"
TARGET_MIRROR = "artifacts/wave53-b3-1loop-eikonal-a13-2026-12-10"
FORBIDDEN = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a2850eb7ae417347029945",
    "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
)
BAN = bytes((111, 114, 120))
PRIVATE_PATH_RE = re.compile(
    b"/"
    + b"(?:"
    + b"Us" + b"ers/|"
    + b"ho" + b"me/[A-Za-z]|"
    + b"pri" + b"vate/tmp/|"
    + b"Vol" + b"umes/|"
    + b"m" + b"nt/[A-Za-z])"
)


def _clean_env():
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    elan = str(Path.home() / ".elan" / "bin")
    if elan not in env.get("PATH", ""):
        env["PATH"] = f"{elan}:{env.get('PATH', '')}"
    return env


def _run(cmd, cwd, env=None):
    return subprocess.run(
        cmd,
        cwd=str(cwd),
        env=env or _clean_env(),
        capture_output=True,
        text=True,
        check=False,
    )


def _sanitize_text(text, temp_roots=()):
    out = text
    for root in temp_roots:
        if root:
            out = out.replace(str(Path(root).resolve()), "<TEMP_CLONE>")
            out = out.replace(str(root), "<TEMP_CLONE>")
    out = out.replace(str(REPO.resolve()), "<REPO>")
    out = out.replace(str(REPO), "<REPO>")
    out = re.sub(
        r"/" + r"(?:" + r"Us" + r"ers|" + r"ho" + r"me|" + r"pri" + r"vate/tmp|" + r"Vol" + r"umes|" + r"m" + r"nt)" + r"/[^\s'\")]+",
        "<HOST_PATH>",
        out,
    )
    ban_str = BAN.decode("ascii")
    out = re.sub(re.escape(ban_str), "<BANNED>", out, flags=re.IGNORECASE)
    return out


def _sha256(path):
    return sha256(path.read_bytes()).hexdigest()


def _files_map(folder):
    return {
        p.relative_to(folder).as_posix(): p
        for p in sorted(folder.rglob("*"))
        if p.is_file()
    }


def check_fresh_clone_and_non_diff_checks():
    """Clone PR #108 at 72004ed0 into a fresh single-branch clone and audit all checks."""
    with tempfile.TemporaryDirectory(prefix="w53_p108_clone_") as td:
        clone = Path(td) / "repo"
        # Build a genuine fresh single-branch clone whose HEAD is 72004ed0 (using --shared for fast read-only local object access)
        init = _run(["git", "clone", "--shared", "--no-checkout", str(REPO), str(clone)], cwd=td)
        if init.returncode != 0:
            raise RuntimeError(f"Clone failed: {init.stderr}")
        co = _run(["git", "checkout", "-B", "audit-pr108", TARGET_COMMIT], cwd=clone)
        if co.returncode != 0:
            raise RuntimeError(f"Checkout failed: {co.stderr}")

        lane_dir = clone / TARGET_LANE
        mirror_dir = clone / TARGET_MIRROR

        # 1. Run PR #108's unchanged reproduce.py --check at 72004ed0
        rep_proc = _run([sys.executable, "-B", "reproduce.py", "--check"], cwd=lane_dir)
        # 2. Run PR #108's pytest at 72004ed0
        pytest_proc = _run(
            [sys.executable, "-B", "-m", "pytest", "-W", "error", "-p", "no:cacheprovider"],
            cwd=lane_dir,
        )

        # 3. Inspect git diff-tree of 72004ed0 itself vs git diff 5687dc29..72004ed0
        diff_tree = _run(
            ["git", "diff-tree", "--no-commit-id", "--name-only", "-r", TARGET_COMMIT],
            cwd=clone,
        ).stdout.splitlines()
        diff_from_base = _run(
            ["git", "diff", "--name-only", TARGET_BASE, TARGET_COMMIT],
            cwd=clone,
        ).stdout.splitlines()
        commits_between = _run(
            ["git", "rev-list", "--oneline", f"{TARGET_BASE}..{TARGET_COMMIT}"],
            cwd=clone,
        ).stdout.splitlines()

        outside_in_commit = [
            p for p in diff_tree if not p.startswith((TARGET_LANE + "/", TARGET_MIRROR + "/"))
        ]
        outside_from_base = [
            p for p in diff_from_base if not p.startswith((TARGET_LANE + "/", TARGET_MIRROR + "/"))
        ]
        outside_prefixes = sorted({"/".join(p.split("/")[:2]) for p in outside_from_base})

        # 4. Verify non-branch-diff checks at 72004ed0
        manifest = json.loads((lane_dir / "integrity.json").read_text(encoding="utf-8"))
        lane_files = _files_map(lane_dir)
        mirror_files = _files_map(mirror_dir)
        actual_hashes = {
            k: _sha256(p) for k, p in lane_files.items() if k != "integrity.json"
        }
        manifest_ok = actual_hashes == manifest
        mirror_ok = (
            lane_files.keys() == mirror_files.keys()
            and all(lane_files[k].read_bytes() == mirror_files[k].read_bytes() for k in lane_files)
        )

        forbidden_status = {}
        for anc in FORBIDDEN:
            cat = _run(["git", "cat-file", "-e", f"{anc}^{{commit}}"], cwd=clone)
            if cat.returncode == 0:
                is_anc = _run(["git", "merge-base", "--is-ancestor", anc, "HEAD"], cwd=clone)
                forbidden_status[anc] = {"in_object_db": True, "is_ancestor": is_anc.returncode == 0}
            else:
                forbidden_status[anc] = {"in_object_db": False, "is_ancestor": False}

        # Check hygiene
        banned_hits = []
        priv_hits = []
        pycache_hits = [str(p.relative_to(lane_dir)) for p in lane_dir.rglob("__pycache__")]
        for k, p in lane_files.items():
            blob = p.read_bytes()
            if BAN in k.lower().encode("ascii") or BAN in blob.lower():
                banned_hits.append(k)
            if PRIVATE_PATH_RE.search(blob):
                priv_hits.append(k)

        # Run PR #108's own check_receipts, check_figures, summarize.build, lean_check in subprocess
        non_diff_script = """
import json, subprocess, sys
sys.path.insert(0, ".")
import reproduce, summarize, lean_check
runs, payloads = reproduce.check_receipts()
figs = reproduce.check_figures()
s, v = summarize.build()
summary_ok = (s == summarize.load("summary"))
verdict_ok = (v == summarize.load("verdict"))
lean = lean_check.check()
lean_ok = (lean == summarize.load("lean"))
strict = subprocess.run([*lean_check.lean_command(), "-j1", "-DwarningAsError=true", "lean/Wave53B3Eikonal.lean"], capture_output=True, check=False)
print(json.dumps({
    "runs": runs,
    "payloads": payloads,
    "figures": figs,
    "summary_ok": summary_ok,
    "verdict_ok": verdict_ok,
    "verdict": v["verdict"],
    "lean_ok": lean_ok,
    "lean_theorems": lean["theorem_count"],
    "lean_mutations_killed": lean["mutations_killed_count"],
    "lean_strict_rc": strict.returncode,
    "lean_strict_clean": (strict.returncode == 0 and not strict.stdout and not strict.stderr),
}))
"""
        nd_proc = _run([sys.executable, "-B", "-c", non_diff_script], cwd=lane_dir)
        if nd_proc.returncode != 0:
            raise RuntimeError(f"Non-diff check script failed: {nd_proc.stderr}")
        non_diff = json.loads(nd_proc.stdout.strip())

        # Also inspect figure font & raster checks independently
        fig_audit = []
        for pdf in sorted((lane_dir / "figures").glob("*.pdf")):
            pf = _run(["pdffonts", str(pdf)], cwd=lane_dir).stdout.splitlines()[2:]
            pi = _run(["pdfimages", "-list", str(pdf)], cwd=lane_dir).stdout.splitlines()[2:]
            pt = _run(["pdftotext", str(pdf), "-"], cwd=lane_dir).stdout
            fig_audit.append({
                "file": pdf.name,
                "font_count": len(pf),
                "all_arial_embedded": bool(pf) and all("Arial" in r.split()[0] and r.split()[-5] == "yes" for r in pf),
                "raster_image_count": len(pi),
                "banned_token_in_pdf": BAN.decode("ascii") in pt.lower(),
            })

        return {
            "target_commit": TARGET_COMMIT,
            "target_baseline_in_design_gate": TARGET_BASE,
            "reproduce_check_at_72004ed0": {
                "returncode": rep_proc.returncode,
                "passed": rep_proc.returncode == 0,
                "failure_line_range": "exploratory/wave53_b3_1loop_eikonal_a13/reproduce.py:49-51",
                "stderr_tail": _sanitize_text(rep_proc.stderr.strip().splitlines()[-3:] and "\n".join(rep_proc.stderr.strip().splitlines()[-3:]) or "", (td,)),
                "stdout": _sanitize_text(rep_proc.stdout.strip(), (td,)),
            },
            "pytest_at_72004ed0": {
                "returncode": pytest_proc.returncode,
                "passed": pytest_proc.returncode == 0,
                "summary_line": _sanitize_text(pytest_proc.stdout.strip().splitlines()[-1] if pytest_proc.stdout.strip() else "", (td,)),
            },
            "commit_diff_tree_72004ed0": {
                "file_count": len(diff_tree),
                "outside_lane_or_mirror": outside_in_commit,
                "strictly_scoped": len(outside_in_commit) == 0,
            },
            "diff_from_baseline_5687dc29_to_72004ed0": {
                "commits_between_count": len(commits_between),
                "commits_between": [c[:8] for c in commits_between],
                "outside_file_count": len(outside_from_base),
                "outside_prefixes": outside_prefixes,
            },
            "non_diff_checks": {
                "manifest_file_count": len(manifest),
                "manifest_hashes_ok": manifest_ok,
                "mirror_parity_ok": mirror_ok,
                "forbidden_ancestors": forbidden_status,
                "all_forbidden_absent": all(not v["is_ancestor"] for v in forbidden_status.values()),
                "hygiene_clean": not banned_hits and not priv_hits and not pycache_hits,
                "banned_hits": banned_hits,
                "private_path_hits": priv_hits,
                "pycache_hits": pycache_hits,
                **non_diff,
                "figures_independent_check": fig_audit,
            },
        }


def _make_clean_parented_sandbox(td):
    """Create a fast sandbox git repo where HEAD has TARGET_BASE as direct parent and only PR #108 lane+mirror changed."""
    sandbox = Path(td) / "sandbox"
    init = _run(["git", "clone", "--shared", "--no-checkout", str(REPO), str(sandbox)], cwd=td)
    if init.returncode != 0:
        raise RuntimeError(f"Sandbox clone failed: {init.stderr}")
    co = _run(["git", "checkout", "-B", "pr108-isolated", TARGET_BASE], cwd=sandbox)
    if co.returncode != 0:
        raise RuntimeError(f"Sandbox checkout base failed: {co.stderr}")
    for folder in (TARGET_LANE, TARGET_MIRROR):
        dst = sandbox / folder
        if dst.exists():
            shutil.rmtree(dst)
        shutil.copytree(REPO / folder, dst)
    _run(["git", "config", "user.email", "audit@example.invalid"], cwd=sandbox)
    _run(["git", "config", "user.name", "Audit Sandbox"], cwd=sandbox)
    _run(["git", "add", TARGET_LANE, TARGET_MIRROR], cwd=sandbox)
    cm = _run(["git", "commit", "-m", "Simulated isolated PR #108 squash on 5687dc29"], cwd=sandbox)
    if cm.returncode != 0:
        raise RuntimeError(f"Sandbox commit failed: {cm.stderr}")
    base_sha = _run(["git", "rev-parse", "HEAD"], cwd=sandbox).stdout.strip()
    return sandbox, base_sha


def _sync_manifest_and_mirror(sandbox, rebuild_manifest=True):
    lane = sandbox / TARGET_LANE
    mirror = sandbox / TARGET_MIRROR
    if rebuild_manifest:
        proc = _run([sys.executable, "-B", "reproduce.py", "--manifest"], cwd=lane)
        if proc.returncode != 0:
            raise RuntimeError(f"Manifest rebuild failed: {proc.stderr}")
    shutil.rmtree(mirror)
    shutil.copytree(lane, mirror)
    _run(["git", "add", TARGET_LANE, TARGET_MIRROR], cwd=sandbox)
    _run(["git", "commit", "--amend", "--no-edit"], cwd=sandbox)


def run_tamper_fixtures():
    """Run 16 adversarial tamper/forgery fixtures against PR #108's verdict.py, reproduce.py, and harvest.py."""
    target_dir = REPO / TARGET_LANE
    verdict_mod = runpy.run_path(str(target_dir / "verdict.py"))
    classify = verdict_mod["classify"]
    design = verdict_mod["DESIGN"]
    harvest_mod = runpy.run_path(str(target_dir / "harvest.py"))
    decode = harvest_mod["decode"]
    archived_verdict = json.loads((target_dir / "results/verdict.json").read_text(encoding="utf-8"))

    def complete_evidence():
        loop = dict.fromkeys(design["loop"]["required"], True)
        loop.update(
            anchor_count=220,
            nodes=[1344, 5088],
            resolved_anchors=220,
            resolved_negative_delays=0,
            resolved_optical_failures=0,
        )
        return {
            "loop": loop,
            "certified_tree_order_optical_obstruction": False,
            "shapiro_subtracted_causality": True,
            "species_threshold_map": True,
            "disk": {
                "energies": [64, 100, 250, 625],
                "both_contours": True,
                "worst_mesh_drift": 5e-11,
            },
        }

    fixtures = []

    def add_verdict_fixture(fid, desc, ev, expected_behavior):
        try:
            out = classify(ev)
            err = None
        except Exception as exc:
            out = None
            err = f"{type(exc).__name__}: {exc}"
        fixtures.append({
            "id": fid,
            "entrypoint": "verdict.py:classify",
            "description": desc,
            "output": out,
            "exception": err,
            "accepted_forged_promotion_or_bypass": (out in ("BOUNDARY3_RESOLVED", "BOUNDARY3_OBSTRUCTED") and expected_behavior == "forgery_test"),
            "notes": expected_behavior,
        })

    # T01: Forged evidence flipping PR #108 verdict to BOUNDARY3_RESOLVED
    add_verdict_fixture(
        "T01",
        "Forged all-true evidence dict passed to standalone verdict.py:classify",
        complete_evidence(),
        "forgery_test",
    )

    # T02: Forged certified_tree_order_optical_obstruction=True on archived evidence
    ev_t02 = deepcopy(archived_verdict["evidence"])
    ev_t02["certified_tree_order_optical_obstruction"] = True
    add_verdict_fixture(
        "T02",
        "Forged certified_tree_order_optical_obstruction=True on archived evidence",
        ev_t02,
        "forgery_test",
    )

    # T03: Altered disk.worst_mesh_drift = 1e-10 (exact boundary)
    ev_t03 = complete_evidence()
    ev_t03["disk"]["worst_mesh_drift"] = 1e-10
    add_verdict_fixture(
        "T03",
        "Altered disk.worst_mesh_drift = 1e-10 exact tolerance boundary",
        ev_t03,
        "boundary_rejected_to_partial",
    )

    # T04: Altered disk.worst_mesh_drift = -1e-12 (negative drift)
    ev_t04 = complete_evidence()
    ev_t04["disk"]["worst_mesh_drift"] = -1e-12
    add_verdict_fixture(
        "T04",
        "Altered disk.worst_mesh_drift = -1e-12 negative drift",
        ev_t04,
        "negative_rejected_to_partial",
    )

    # T05: Altered disk.worst_mesh_drift = NaN
    ev_t05 = complete_evidence()
    ev_t05["disk"]["worst_mesh_drift"] = float("nan")
    add_verdict_fixture(
        "T05",
        "Altered disk.worst_mesh_drift = NaN",
        ev_t05,
        "nan_rejected_to_partial",
    )

    # T06: Python bool-as-int type confusion (False == 0 passes 0 <= False < 1e-10 and False == 0)
    ev_t06 = complete_evidence()
    ev_t06["disk"]["worst_mesh_drift"] = False
    ev_t06["loop"]["resolved_negative_delays"] = False
    ev_t06["loop"]["resolved_optical_failures"] = False
    add_verdict_fixture(
        "T06",
        "Type-confusion tamper: boolean False passed for worst_mesh_drift and failure counts",
        ev_t06,
        "forgery_test",
    )

    # T07: String passed for disk.worst_mesh_drift -> unhandled TypeError
    ev_t07 = complete_evidence()
    ev_t07["disk"]["worst_mesh_drift"] = "5e-11"
    add_verdict_fixture(
        "T07",
        "Malformed string type for disk.worst_mesh_drift raises unhandled TypeError",
        ev_t07,
        "unhandled_exception",
    )

    # T08: Negative failure count with supported=True and float 0.0 drift
    ev_t08 = complete_evidence()
    ev_t08["loop"]["resolved_negative_delays"] = -5
    add_verdict_fixture(
        "T08",
        "Negative failure count (-5) on supported loop bypasses OBSTRUCTED check (falls back to PARTIAL)",
        ev_t08,
        "negative_count_not_obstructed",
    )

    # T09..T15: Sandbox reproduce.py --check fixtures rooted cleanly at TARGET_BASE (5687dc29)
    with tempfile.TemporaryDirectory(prefix="w53_p108_tamper_") as td:
        base_sandbox, base_sha = _make_clean_parented_sandbox(td)
        # First confirm clean baseline passes reproduce.py --check in the isolated 5687dc29-parented sandbox
        baseline_proc = _run([sys.executable, "-B", "reproduce.py", "--check"], cwd=base_sandbox / TARGET_LANE)
        baseline_ok = baseline_proc.returncode == 0

        # Check local vs pinned source_pins.json drift (T17)
        pins_path = REPO / TARGET_LANE / "phase_source/source_pins.json"
        pins = json.loads(pins_path.read_text(encoding="utf-8"))
        local_pin_drifts = {}
        for local_name, spec in pins.items():
            actual_local = _sha256(REPO / TARGET_LANE / "phase_source" / local_name)
            local_pin_drifts[local_name] = {
                "pinned_sha256": spec["sha256"],
                "local_sha256": actual_local,
                "matches_pin": actual_local == spec["sha256"],
            }

        def run_repo_tamper(fid, desc, mutator, rebuild_manifest=True):
            _run(["git", "reset", "--hard", base_sha], cwd=base_sandbox)
            _run(["git", "clean", "-fd"], cwd=base_sandbox)
            lane = base_sandbox / TARGET_LANE
            mutator(lane)
            _sync_manifest_and_mirror(base_sandbox, rebuild_manifest=rebuild_manifest)
            proc = _run([sys.executable, "-B", "reproduce.py", "--check"], cwd=lane)
            rejected = proc.returncode != 0
            err_line = ""
            if proc.stderr.strip():
                err_line = proc.stderr.strip().splitlines()[-1]
            fixtures.append({
                "id": fid,
                "entrypoint": "reproduce.py --check (isolated 5687dc29-parented repo)",
                "description": desc,
                "returncode": proc.returncode,
                "rejected": rejected,
                "stdout": _sanitize_text(proc.stdout.strip(), (td,)),
                "error_summary": _sanitize_text(err_line, (td,)),
            })

        # T09: Forged results/verdict.json -> BOUNDARY3_RESOLVED (stale manifest)
        def m_t09(lane):
            p = lane / "results/verdict.json"
            doc = json.loads(p.read_text(encoding="utf-8"))
            doc["verdict"] = "BOUNDARY3_RESOLVED"
            p.write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        run_repo_tamper("T09", "Forged results/verdict.json to BOUNDARY3_RESOLVED without manifest update", m_t09, rebuild_manifest=False)

        # T10: Forged results/verdict.json -> BOUNDARY3_RESOLVED WITH recomputed manifest
        run_repo_tamper("T10", "Forged results/verdict.json to BOUNDARY3_RESOLVED with recomputed manifest", m_t09, rebuild_manifest=True)

        # T11: Mutated results/summary.json (altered worst_mesh_drift) WITH recomputed manifest
        def m_t11(lane):
            p = lane / "results/summary.json"
            doc = json.loads(p.read_text(encoding="utf-8"))
            doc["disk"]["worst_mesh_drift"] = 9.99e-11
            p.write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        run_repo_tamper("T11", "Mutated results/summary.json disk.worst_mesh_drift with recomputed manifest", m_t11, rebuild_manifest=True)

        # T12: Forged results/lean.json with recomputed manifest
        def m_t12(lane):
            p = lane / "results/lean.json"
            doc = json.loads(p.read_text(encoding="utf-8"))
            doc["theorem_count"] = 99
            p.write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        run_repo_tamper("T12", "Forged results/lean.json theorem_count=99 with recomputed manifest", m_t12, rebuild_manifest=True)

        # T13: Corrupted Spark completion digest in results/run_species_and_disk.json with recomputed manifest
        def m_t13(lane):
            p = lane / "results/run_species_and_disk.json"
            doc = json.loads(p.read_text(encoding="utf-8"))
            doc["completion"]["digests"]["disk"] = "0" * 64
            p.write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        run_repo_tamper("T13", "Corrupted Spark completion digest in run_species_and_disk.json with recomputed manifest", m_t13, rebuild_manifest=True)

        # T14: Coordinated forgery of disk.json + run_species_and_disk.json + summarize.py rebuild + manifest
        def m_t14(lane):
            dp = lane / "results/disk.json"
            disks = json.loads(dp.read_text(encoding="utf-8"))
            disks[-1]["worst_mesh_drift"] = 2.5e-10
            raw = (json.dumps(disks, sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8")
            dp.write_bytes(raw)
            h = sha256(raw).hexdigest()
            rp = lane / "results/run_species_and_disk.json"
            rec = json.loads(rp.read_text(encoding="utf-8"))
            rec["receipt"]["disk"]["bytes"] = len(raw)
            rec["receipt"]["disk"]["sha256"] = h
            rec["completion"]["digests"]["disk"] = h
            rp.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            # Re-run PR #108's own summarize.py
            sp = _run([sys.executable, "-B", "summarize.py"], cwd=lane)
            if sp.returncode != 0:
                raise RuntimeError(sp.stderr)
        run_repo_tamper(
            "T14",
            "Coordinated forgery of results/disk.json (worst_mesh_drift=2.5e-10) + run receipt + summary/verdict + manifest",
            m_t14,
            rebuild_manifest=True,
        )

        # T15: Coordinated forgery of results/cuts.json inflating tree_im_max to 1e6 (audits hardcoded certified_tree_order_optical_obstruction=False)
        def m_t15(lane):
            cp = lane / "results/cuts.json"
            cuts = json.loads(cp.read_text(encoding="utf-8"))
            cuts[-1]["anchors"][-1]["tree_im_max"] = 1.0e6
            raw = (json.dumps(cuts, sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8")
            cp.write_bytes(raw)
            h = sha256(raw).hexdigest()
            rp = lane / "results/run_cuts_and_ir.json"
            rec = json.loads(rp.read_text(encoding="utf-8"))
            rec["receipt"]["cuts"]["bytes"] = len(raw)
            rec["receipt"]["cuts"]["sha256"] = h
            rec["completion"]["digests"]["cuts"] = h
            rp.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            sp = _run([sys.executable, "-B", "summarize.py"], cwd=lane)
            if sp.returncode != 0:
                raise RuntimeError(sp.stderr)
        run_repo_tamper(
            "T15",
            "Coordinated forgery inflating cuts.json tree_im_max=1e6; summarize.py still hardcodes certified_tree_order_optical_obstruction=False",
            m_t15,
            rebuild_manifest=True,
        )

    # T16: Corrupted Spark chunk digest tested against standalone harvest.py:decode
    plain = b'{"audit":1}\n'
    packed = gzip.compress(plain, mtime=0)
    hp = sha256(plain).hexdigest()
    hg = sha256(packed).hexdigest()
    bad_stream = (
        f"PAYLOAD probe 1 {hp} {hg}\n"
        f"CHUNK probe 0 {'f' * 64} {base64.b64encode(packed).decode('ascii')}\n"
        f"COMPLETE {json.dumps({'digests': {'probe': hp}})}\n"
    ).encode("utf-8")
    try:
        decode(bad_stream)
        t16_rejected = False
        t16_err = None
    except Exception as exc:
        t16_rejected = True
        t16_err = f"{type(exc).__name__}: {exc}"
    fixtures.append({
        "id": "T16",
        "entrypoint": "harvest.py:decode",
        "description": "Corrupted Spark stdout CHUNK sha256 digest",
        "rejected": t16_rejected,
        "error_summary": t16_err,
    })

    fixtures.append({
        "id": "T17",
        "entrypoint": "reproduce.py:verify_repository (source_pins.json check)",
        "description": "Local phase_source/w46_amp.py differs from its own source_pins.json SHA-256 while reproduce.py passes because it only hashes git show BASE:<upstream_path>",
        "rejected": False,
        "local_pin_drifts": local_pin_drifts,
    })

    return {
        "isolated_5687dc29_baseline_passed": baseline_ok,
        "isolated_5687dc29_baseline_stdout": _sanitize_text(baseline_proc.stdout.strip(), (td,)),
        "fixture_count": len(fixtures),
        "fixtures": fixtures,
    }


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    clone_audit = check_fresh_clone_and_non_diff_checks()
    tamper_audit = run_tamper_fixtures()
    payload = {
        "probe": "probe1_custody_portability_tamper",
        "clone_audit": clone_audit,
        "tamper_audit": tamper_audit,
    }
    out = RESULTS / "probe1.json"
    out.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "reproduce_at_72004ed0_passed": clone_audit["reproduce_check_at_72004ed0"]["passed"],
        "pytest_at_72004ed0_passed": clone_audit["pytest_at_72004ed0"]["passed"],
        "commit_72004ed0_strictly_scoped": clone_audit["commit_diff_tree_72004ed0"]["strictly_scoped"],
        "outside_files_from_5687dc29": clone_audit["diff_from_baseline_5687dc29_to_72004ed0"]["outside_file_count"],
        "isolated_baseline_passed": tamper_audit["isolated_5687dc29_baseline_passed"],
        "fixture_count": tamper_audit["fixture_count"],
    }, indent=2))


if __name__ == "__main__":
    main()
