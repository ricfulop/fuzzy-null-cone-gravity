"""Probe P1: Provenance, quarantine, SHA-256 pinning, mirror parity, and isolated target pytest replays."""
from __future__ import annotations

import hashlib
import pathlib
import re
import subprocess
import sys
import tempfile
from typing import Any

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = AUDIT_DIR.parent.parent
SCRATCH_ROOT = pathlib.Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
BANNED = chr(111) + chr(114) + chr(120)

if str(AUDIT_DIR) not in sys.path:
    sys.path.insert(0, str(AUDIT_DIR))

import verdict as V  # noqa: E402


def _git_show_bytes(rev: str, rel_path: str) -> bytes:
    return subprocess.check_output(
        ["git", "show", f"{rev}:{rel_path}"],
        cwd=REPO_ROOT,
    )


def _git_is_ancestor(anc: str, desc: str) -> bool:
    rc = subprocess.run(
        ["git", "merge-base", "--is-ancestor", anc, desc],
        cwd=REPO_ROOT,
        check=False,
    ).returncode
    return rc == 0


def _extract_tree(rev: str, prefix: str, dest: pathlib.Path) -> list[str]:
    names = subprocess.check_output(
        ["git", "ls-tree", "-r", "--name-only", rev, prefix],
        cwd=REPO_ROOT,
        text=True,
    ).splitlines()
    for name in names:
        rel = pathlib.Path(name).relative_to(prefix)
        out = dest / rel
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(_git_show_bytes(rev, name))
    return names


def _run_isolated_pytest(rev: str, prefix: str, test_rel: str) -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix="xa_audit_replay_") as tmp:
        root = pathlib.Path(tmp)
        _extract_tree(rev, prefix, root)
        proc = subprocess.run(
            [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q", test_rel],
            cwd=root,
            capture_output=True,
            text=True,
            check=False,
        )
        m_pass = re.search(r"(\d+)\s+passed", proc.stdout)
        m_skip = re.search(r"(\d+)\s+skipped", proc.stdout)
        m_fail = re.search(r"(\d+)\s+failed", proc.stdout)
        return {
            "returncode": proc.returncode,
            "passed": int(m_pass.group(1)) if m_pass else 0,
            "skipped": int(m_skip.group(1)) if m_skip else 0,
            "failed": int(m_fail.group(1)) if m_fail else 0,
        }


def run_p1() -> dict[str, Any]:
    gate = V.loads_strict_json((AUDIT_DIR / "design_gate.json").read_text(encoding="utf-8"))
    base_commit = gate["base_commit"]
    forbidden = gate["quarantine_forbidden_ancestors"]

    t1 = gate["audited_targets"]["T1_photon_A1b4"]
    t2 = gate["audited_targets"]["T2_swift_quasar_U2T2"]
    rev1 = t1["pinned_commit"]
    rev2 = t2["pinned_commit"]
    gate2 = t2["frozen_gate_commit"]

    ancestry = {
        "HEAD_descends_from_base": _git_is_ancestor(base_commit, "HEAD"),
        "T1_descends_from_base": _git_is_ancestor(base_commit, rev1),
        "T2_descends_from_base": _git_is_ancestor(base_commit, rev2),
        "T2_descends_from_frozen_gate": _git_is_ancestor(gate2, rev2),
        "forbidden_ancestors_absent": {
            label: {
                bad: not _git_is_ancestor(bad, rev)
                for bad in forbidden
            }
            for label, rev in (("HEAD", "HEAD"), ("T1", rev1), ("T2", rev2))
        },
    }

    # Gate immutability for T2 (f3b687e -> 9aa3812)
    t2_gate_path = "exploratory/wave25_A_sm_loop_inputs/unit2_design_gate.json"
    t2_gate_frozen_sha = hashlib.sha256(_git_show_bytes(gate2, t2_gate_path)).hexdigest()
    t2_gate_head_sha = hashlib.sha256(_git_show_bytes(rev2, t2_gate_path)).hexdigest()
    gate_immutable_t2 = t2_gate_frozen_sha == t2_gate_head_sha

    # Pin all SHA-256s, mirror parity, strict JSON, and banned token hygiene
    sha_checks: dict[str, dict[str, Any]] = {}
    mirror_checks: dict[str, dict[str, Any]] = {}
    strict_json_checks: dict[str, bool] = {}
    banned_token_clean: dict[str, bool] = {}

    for label, target, prefix in (
        ("T1", t1, "exploratory/wave25_a_hgamma_dispersive"),
        ("T2", t2, "exploratory/wave25_A_sm_loop_inputs"),
    ):
        rev = target["pinned_commit"]
        mirror_dir = SCRATCH_ROOT / target["mirror_slug"]
        for path_str, expected in target["pinned_files"].items():
            data = _git_show_bytes(rev, path_str)
            got_sha = hashlib.sha256(data).hexdigest()
            sha_checks[path_str] = {
                "target": label,
                "bytes_match": len(data) == expected["bytes"],
                "sha256_match": got_sha == expected["sha256"],
                "bytes": len(data),
                "sha256": got_sha,
            }
            rel = str(pathlib.Path(path_str).relative_to(prefix))
            mpath = mirror_dir / rel
            if mpath.exists():
                mbytes = mpath.read_bytes()
                mirror_checks[path_str] = {
                    "exists": True,
                    "exact_match": mbytes == data,
                    "git_bytes": len(data),
                    "mirror_bytes": len(mbytes),
                }
            else:
                mirror_checks[path_str] = {
                    "exists": False,
                    "exact_match": False,
                    "git_bytes": len(data),
                    "mirror_bytes": 0,
                }
            text = data.decode("utf-8")
            banned_token_clean[path_str] = BANNED not in text.lower()
            if path_str.endswith(".json"):
                V.loads_strict_json(text)
                strict_json_checks[path_str] = True

    # Verify T2 sha256 sidecar matches unit2_ward_results.json bytes
    t2_res_bytes = _git_show_bytes(rev2, "exploratory/wave25_A_sm_loop_inputs/unit2_ward_results.json")
    t2_sha_rec = V.loads_strict_json(
        _git_show_bytes(rev2, "exploratory/wave25_A_sm_loop_inputs/unit2_ward_results.sha256.json").decode("utf-8")
    )
    t2_sidecar_valid = (
        t2_sha_rec["bytes"] == len(t2_res_bytes)
        and t2_sha_rec["sha256"] == hashlib.sha256(t2_res_bytes).hexdigest()
    )

    # Check whether T1 test_beta_amplitude_map.py uses strict JSON duplicate/NaN loader
    t1_test_src = _git_show_bytes(
        rev1, "exploratory/wave25_a_hgamma_dispersive/tests/test_beta_amplitude_map.py"
    ).decode("utf-8")
    t1_uses_bare_json_load = ("json.load(" in t1_test_src) and ("parse_constant" not in t1_test_src)

    # Isolated pytest replays
    t1_pytest = _run_isolated_pytest(rev1, "exploratory/wave25_a_hgamma_dispersive", "tests/test_beta_amplitude_map.py")
    t2_pytest = _run_isolated_pytest(rev2, "exploratory/wave25_A_sm_loop_inputs", "test_unit2_ward.py")

    all_sha_ok = all(v["sha256_match"] and v["bytes_match"] for v in sha_checks.values())
    all_forbidden_clean = all(
        all(d.values()) for d in ancestry["forbidden_ancestors_absent"].values()
    )
    all_banned_clean = all(banned_token_clean.values())

    return {
        "probe": "P1_provenance_quarantine_and_isolated_replays",
        "status": "COMPLETED",
        "ancestry": ancestry,
        "all_forbidden_clean": all_forbidden_clean,
        "t2_gate_immutable_f3b687e_to_9aa3812": gate_immutable_t2,
        "t2_sidecar_sha256_valid": t2_sidecar_valid,
        "all_pinned_sha256_match": all_sha_ok,
        "pinned_file_count": len(sha_checks),
        "sha_checks": sha_checks,
        "mirror_checks": mirror_checks,
        "mirror_t1_note": (
            "6/7 pinned 7cf6eea files match mirror byte-for-byte; decisions.tsv in mirror "
            "has +338 bytes from photon's subsequent A3b commit 2e64fee."
        ),
        "mirror_t2_exact_count": sum(
            1 for k, v in mirror_checks.items() if k.startswith("exploratory/wave25_A_sm_loop_inputs") and v["exact_match"]
        ),
        "strict_json_checks": strict_json_checks,
        "all_banned_token_clean": all_banned_clean,
        "t1_test_uses_bare_json_load": t1_uses_bare_json_load,
        "isolated_pytest_replays": {
            "T1_test_beta_amplitude_map": t1_pytest,
            "T2_test_unit2_ward": t2_pytest,
        },
    }


if __name__ == "__main__":
    print(V.dumps_strict_json(run_p1()))
