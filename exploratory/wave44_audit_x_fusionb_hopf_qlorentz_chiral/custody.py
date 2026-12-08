"""Git provenance and content-addressed byte comparisons."""
from hashlib import sha256
from pathlib import Path
import json
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
LANE = "exploratory/wave44_audit_x_fusionb_hopf_qlorentz_chiral"
MIRROR = "artifacts/wave44-audit-x-fusionb-hopf-qlorentz-chiral-2026-12-08"
TARGET = "exploratory/wave43_fusion_b_multiparticle_qlorentz_chiral_matter"
TARGET_MIRROR = "artifacts/wave43-fusion-b-multiparticle-qlorentz-chiral-matter-2026-12-07"
FREEZE = "7e73c59fe9e6e1ab79514e9f1b9cd7f115972f38"
GATE = json.loads((HERE / "design_gate.json").read_bytes())


def git(*args, check=True):
    return subprocess.run(["git", "-C", str(ROOT), *args], capture_output=True, check=check)


def files(root):
    return {str(file.relative_to(root)): sha256(file.read_bytes()).hexdigest()
            for file in sorted(root.rglob("*")) if file.is_file()}


def git_blob(rev, path):
    return git("show", f"{rev}:{path}").stdout


def custody():
    baseline, target, frozen = (GATE[k] for k in ("baseline", "target_final", "target_freeze"))
    target, frozen = (git("rev-parse", v).stdout.decode().strip() for v in (target, frozen))
    root_quarantine = {sha: git("merge-base", "--is-ancestor", sha, baseline, check=False).returncode
                       for sha in GATE["quarantine"]}
    head_quarantine = {sha: git("merge-base", "--is-ancestor", sha, "HEAD", check=False).returncode
                       for sha in GATE["quarantine"]}
    left, right = files(ROOT / TARGET), files(ROOT / TARGET_MIRROR)
    chain = {name: {
        "same_bytes": git_blob(frozen, f"{TARGET}/{name}") == git_blob(target, f"{TARGET}/{name}"),
        "sha256": left[name],
    } for name in GATE["target_frozen_files"]}
    frozen_audit = {name: git_blob(FREEZE, f"{LANE}/{name}") == (HERE / name).read_bytes()
                    for name in ("design_gate.json", "verdict.py")}
    unchanged = not git("diff", "--name-only", target, baseline, "--", TARGET, TARGET_MIRROR).stdout
    pinned = all(git("diff", "--quiet", baseline, "--", path, check=False).returncode == 0
                 for path in (TARGET, TARGET_MIRROR))
    info = {
        "baseline": baseline, "target_commit": target, "target_freeze": frozen, "audit_freeze": FREEZE,
        "target_parent_is_freeze": git("rev-parse", target + "^").stdout.decode().strip() == frozen,
        "target_is_in_baseline": git("merge-base", "--is-ancestor", target, baseline, check=False).returncode == 0,
        "audit_freeze_parent_is_baseline": git("rev-parse", FREEZE + "^").stdout.decode().strip() == baseline,
        "target_frozen_files": chain, "audit_frozen_files": frozen_audit,
        "target_mirrors_equal": left == right, "target_file_count": len(left),
        "target_blobs_unchanged_on_merge": unchanged, "target_blobs_unchanged_in_worktree": pinned,
        "quarantine_base_exit": root_quarantine, "quarantine_head_exit": head_quarantine,
    }
    info["pass"] = (all(info[key] for key in ("target_parent_is_freeze", "target_is_in_baseline",
                    "audit_freeze_parent_is_baseline", "target_mirrors_equal",
                    "target_blobs_unchanged_on_merge", "target_blobs_unchanged_in_worktree"))
                    and all(row["same_bytes"] for row in chain.values()) and all(frozen_audit.values())
                    and set(root_quarantine.values()) == set(head_quarantine.values()) == {1}
                    and len(left) == GATE["target_mirror_files"])
    return info
