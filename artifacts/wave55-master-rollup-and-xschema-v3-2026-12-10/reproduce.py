"""Verify owned files, pinned result claims, and live local Lean and Level-7 witnesses."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from rollup import BASE, EXCLUDED, HERE, REPO, build_card, git, git_has_commit
from lean_cert import compile_certificate

LANE = "exploratory/wave55_master_rollup_and_xschema_v3"
MIRROR = "artifacts/wave55-master-rollup-and-xschema-v3-2026-12-10"
FREEZE = "65682fe75f067d14f55894ad70a23ab90eab4d6e"
FROZEN = {
    "design_gate.json": "9b585ca494b2d18bd2e6253edf9ea842e38682d0fb6fb6f9643822091d840267",
    "verdict.py": "5c1639b247570564d0d0e1c4100e9c6c33d1ba3b439ffeed5e9b1462865f52b9",
    "tests/test_gate.py": "e86d9382d6b16feaaacc8f5b959f8768dfdf75365ce4ba1c3cb3033cad260794",
}
BANNED = (
    bytes((111, 114, 120)), bytes((111, 112, 101, 110, 114, 101, 115, 101, 97, 114, 99, 104)),
    bytes((47, 117, 115, 101, 114, 115, 47)), bytes((47, 104, 111, 109, 101, 47)),
    bytes((47, 112, 114, 105, 118, 97, 116, 101, 47, 116, 109, 112, 47)),
    bytes((47, 118, 111, 108, 117, 109, 101, 115, 47)), bytes((47, 109, 110, 116, 47)),
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def owned_tree(revision, folder):
    # Verify both the file type and blob ID. Tree metadata disallows symlinks and executable-mode drift.
    rows = git("ls-tree", "-rz", revision, "--", folder).decode().split("\0")
    values = {}
    for row in filter(None, rows):
        metadata, path = row.split("\t", 1)
        mode, kind, blob = metadata.split()
        require(kind == "blob" and mode == "100644", f"{revision}: non-regular owned path {path}")
        values[path.removeprefix(folder + "/")] = blob
    return values


def verify_frozen(revision, folder):
    for rel, expected in FROZEN.items():
        blob = git("show", f"{revision}:{folder}/{rel}")
        require(sha256(blob).hexdigest() == expected, f"{revision}: frozen bytes differ at {folder}/{rel}")


def verify_custody():
    require(git("rev-parse", "--is-shallow-repository").strip() == b"false",
            "full history is required to verify custody")
    all_ancestors = set(git("rev-list", "HEAD").decode().splitlines())
    require(BASE in all_ancestors and git_has_commit(BASE), "pinned base is absent")
    for sha in EXCLUDED:
        present = git_has_commit(sha)
        require(sha not in all_ancestors, f"excluded ancestor found: {sha}, object probe={present}")
    if git_has_commit(FREEZE) and FREEZE in all_ancestors:
        parents = git("rev-list", "--parents", "-n", "1", FREEZE).decode().split()
        require(parents == [FREEZE, BASE], "Task-0 freeze was not directly on the pinned base")
        frozen_paths = {f"{folder}/{rel}" for folder in (LANE, MIRROR) for rel in FROZEN}
        actual = git("diff-tree", "--no-commit-id", "--name-only", "-r", FREEZE).decode().splitlines()
        require(set(actual) == frozen_paths, "Task-0 freeze must introduce exactly six files")
    # Path limiting ignores sibling commits. Validate the two owned trees at each
    # selected commit, even if the original freeze commit ID was lost to squash.
    commits = git("rev-list", "--full-history", f"{BASE}..HEAD", "--", LANE, MIRROR).decode().splitlines()
    require(bool(commits), "owned history missing")
    for commit in commits:
        lane, mirror = (owned_tree(commit, folder) for folder in (LANE, MIRROR))
        require(bool(lane) and lane == mirror, f"{commit}: owned trees disagree")
        for folder in (LANE, MIRROR):
            verify_frozen(commit, folder)
    head = owned_tree("HEAD", LANE)
    require(head == owned_tree("HEAD", MIRROR), "committed mirror mismatch")
    for folder in (LANE, MIRROR):
        root = REPO / folder
        found = set()
        require(root.is_dir() and not root.is_symlink(), f"invalid owned root: {folder}")
        for path in root.rglob("*"):
            require(not path.is_symlink(), f"symlink in owned tree: {path.name}")
            require(path.name != "__pycache__" and path.suffix.lower() != ".pyc",
                    f"bytecode in owned tree: {path.name}")
            if not path.is_file():
                continue
            rel = path.relative_to(root).as_posix()
            found.add(rel)
            raw = path.read_bytes()
            require(not any(token in raw.lower() for token in BANNED), f"forbidden content: {rel}")
            require(rel in head and raw == git("cat-file", "blob", head[rel]), f"owned file drift: {rel}")
        require(found == set(head), f"owned paths missing in {folder}")
    return len(head)


def verify_fixtures():
    archived = json.loads((HERE / "results/schema_l7.json").read_bytes())
    with TemporaryDirectory(prefix="w55-check-") as tmp:
        path = Path(tmp) / "fixtures.json"
        subprocess.run([sys.executable, "-B", "audit_schema.py", "--fixtures-only", "--output", str(path)],
                       cwd=HERE, check=True)
        fresh = json.loads(path.read_bytes())
    for key, value in fresh.items():
        require(value == archived[key], f"Level-7 replay drift: {key}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", required=True)
    parser.parse_args()
    owned = verify_custody()
    lean = compile_certificate()
    require(lean == json.loads((HERE / "results/lean_audit.json").read_bytes()), "Lean evidence drift")
    card = build_card()
    require(card == json.loads((HERE / "results/toe_master_card_waves1_55.json").read_bytes()),
            "pinned rollup card drift")
    verify_fixtures()
    subprocess.run([sys.executable, "-B", "make_figures.py", "--check"], cwd=HERE, check=True)
    print(f"PASS  {owned}+{owned} owned files | Level-7 {card['schema_verdict']} | "
          f"{card['rollup_verdict']} | {lean['theorems']} Lean theorems and semantic kills")


if __name__ == "__main__":
    main()
