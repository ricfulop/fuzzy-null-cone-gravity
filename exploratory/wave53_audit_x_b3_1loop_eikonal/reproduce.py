"""Sibling-merge-safe verifier for Wave 53 Track 2A (W53-XB3-1LOOP-EIKONAL)."""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import build_evidence  # noqa: E402
import counterfactuals  # noqa: E402
import probe5_lean_gigalean as p5  # noqa: E402
from verdict import DESIGN, classify  # noqa: E402

LANE = "exploratory/wave53_audit_x_b3_1loop_eikonal"
MIRROR = "artifacts/wave53-audit-x-b3-1loop-eikonal-2026-12-10"
FROZEN_COMMIT = "0b6d93fd17dbdb0fd7a11415432460143e048f06"
BAN = bytes((111, 114, 120))
MANIFEST = "integrity.json"

FROZEN_HASHES = {
    "design_gate.json": "87efcb243817956e6d348052129196223c2a2db325dd79bad009526780e3cd81",
    "verdict.py": "268507fe95bb65a10ee194a12dd17ed2ccfa378ec9470aa787f3d87e5a1e0edc",
    "tests/test_gate.py": "761c14bc03b448b84acd1fe19e58f8655adc6f544109ccbb76000096271b3bc7",
}

SUPERSEDED_RECEIPT_PAYLOADS = {
    ("run_probes2_3.json", "probe3_a13"): "run_probe3_a13_only.json",
}

REQUIRED_PAYLOADS = {
    "probe2_cuts",
    "probe2_unresolved",
    "probe2_angular",
    "probe3_shapiro",
    "probe3_bump_roots",
    "probe3_a13",
    "probe4_disk",
    "probe4_disk_64",
    "probe4_disk_100",
    "probe4_disk_250",
    "probe4_disk_625",
    "probe4_disk_1600",
}


def digest(content: bytes) -> str:
    return sha256(content).hexdigest()


def git(*args: str, check: bool = True, cwd: Path | None = None) -> subprocess.CompletedProcess:
    return subprocess.run(("git", "-C", str(cwd or ROOT), *args), capture_output=True, check=check)


def files(folder: Path) -> dict[str, Path]:
    return {
        p.relative_to(folder).as_posix(): p
        for p in folder.rglob("*")
        if p.is_file()
    }


def safe_relative(path: Path) -> bool:
    return not path.is_absolute() and ".." not in path.parts


def verify_repository() -> dict[str, object]:
    repo = Path(git("rev-parse", "--show-toplevel").stdout.decode().strip())
    base = DESIGN["baseline"]

    for excluded in DESIGN["forbidden_ancestors"]:
        present = git("cat-file", "-e", f"{excluded}^{{commit}}", check=False)
        if present.returncode == 0:
            is_anc = git("merge-base", "--is-ancestor", excluded, "HEAD", check=False).returncode == 0
            rev_check = not git("rev-list", "--max-count=1", excluded, "--not", "HEAD").stdout.strip()
            if is_anc or rev_check:
                raise ValueError(f"Excluded ancestor present in HEAD: {excluded}")
        elif present.returncode not in (1, 128):
            raise ValueError(f"Cannot inspect excluded ancestor: {excluded}")

    if git("merge-base", "--is-ancestor", base, "HEAD", check=False).returncode != 0:
        raise ValueError(f"Anchor baseline {base} is not an ancestor of HEAD")

    all_commits = git("rev-list", f"{base}..HEAD", cwd=repo).stdout.decode().splitlines()
    lane_commits = git("rev-list", f"{base}..HEAD", "--", LANE, MIRROR, cwd=repo).stdout.decode().splitlines()
    if not lane_commits:
        raise ValueError("No commits touching lane or mirror found above anchor baseline")

    allowed_prefixes = (LANE + "/", MIRROR + "/")
    for commit in lane_commits:
        touched = git("diff-tree", "--no-commit-id", "--name-only", "-r", commit, cwd=repo).stdout.decode().splitlines()
        outside = [p for p in touched if not p.startswith(allowed_prefixes)]
        if outside:
            raise ValueError(f"Lane commit {commit[:8]} modified files outside lane/mirror: {outside[:5]}")

    on_unmerged_branch = set(all_commits) == set(lane_commits)
    if on_unmerged_branch:
        changed = git("diff", "--name-only", base, "HEAD", cwd=repo).stdout.decode().splitlines()
        outside_branch = [p for p in changed if not p.startswith(allowed_prefixes)]
        if outside_branch:
            raise ValueError(f"Branch diff outside allowed lane/mirror: {outside_branch[:5]}")

    inventory = files(repo / LANE)
    mirror = files(repo / MIRROR)
    if inventory.keys() != mirror.keys() or any(
        inventory[k].read_bytes() != mirror[k].read_bytes() for k in inventory
    ):
        raise ValueError("Lane and tracked artifact mirror differ")

    if git("cat-file", "-e", f"{FROZEN_COMMIT}^{{commit}}", check=False).returncode == 0:
        if git("merge-base", "--is-ancestor", FROZEN_COMMIT, "HEAD", check=False).returncode == 0:
            if git("rev-parse", f"{FROZEN_COMMIT}^").stdout.decode().strip() != base:
                raise ValueError("Task-0 freeze commit does not directly follow the required anchor base")
            expected = {f"{prefix}/{name}" for prefix in (LANE, MIRROR) for name in FROZEN_HASHES}
            names = set(
                git("diff-tree", "--no-commit-id", "--name-only", "-r", FROZEN_COMMIT)
                .stdout.decode()
                .splitlines()
            )
            if names != expected:
                raise ValueError("Task-0 freeze commit modified files outside the frozen set")

    for name, wanted in FROZEN_HASHES.items():
        actual = digest((ROOT / name).read_bytes())
        if actual != wanted:
            raise ValueError(f"Frozen Task-0 file changed: {name} ({actual} != {wanted})")

    return {
        "repo": repo,
        "lane_commits": len(lane_commits),
        "all_commits_since_base": len(all_commits),
        "on_unmerged_branch": on_unmerged_branch,
    }


def read_manifest() -> dict[str, str]:
    return json.loads((ROOT / MANIFEST).read_text())


def check_hygiene(inventory: dict[str, Path]) -> None:
    if any("__pycache__" in path.parts or path.suffix == ".pyc" for path in ROOT.rglob("*")):
        raise ValueError("Unexpected Python bytecode cache")
    private_pat = re.compile(
        b"/" + b"(?:" + b"|".join(
            [
                b"Users/",
                b"home/[A-Za-z]",
                b"private/" + b"tmp/",
                b"Volumes/",
                b"mnt/[A-Za-z]",
            ]
        ) + b")"
    )
    for name, path in inventory.items():
        blob = path.read_bytes()
        if BAN in name.lower().encode() or BAN in blob.lower():
            raise ValueError(f"Banned token in {name}")
        if private_pat.search(blob):
            raise ValueError(f"Absolute private host path in {name}")


def check_receipts() -> tuple[int, int]:
    results = ROOT / "results"
    runs = sorted(results.glob("run_*.json"))
    if len(runs) < 3:
        raise ValueError("Expected at least 3 verified Spark run receipts")
    slim = DESIGN["forbidden_ancestors"][-1]
    verified_payloads: set[str] = set()

    for path in runs:
        record = json.loads(path.read_text())
        finished = record["completion"]
        if (
            record["archive_gzip_bytes"] >= 2_500_000
            or finished["host"] != "spark-0808"
            or not (1 <= finished["max_workers"] <= 3)
            or finished["mem_available_bytes"] < 4_000_000_000
            or not (0 < finished["rss_peak_bytes"] <= 2_500_000_000)
            or finished["spend_usd"] != 0
            or finished["threads"] != {"OMP_NUM_THREADS": 2, "OPENBLAS_NUM_THREADS": 2}
            or set(finished["digests"]) != set(record["receipt"])
        ):
            raise ValueError(f"Run receipt violates resource or spend limits: {path.name}")

        snapshot = record["snapshot"]
        if git("cat-file", "-e", f"{snapshot}^{{commit}}", check=False).returncode == 0:
            parents = git("rev-list", "--parents", "-1", snapshot).stdout.decode().split()
            if parents != [snapshot, slim]:
                raise ValueError(f"Compute snapshot {snapshot[:8]} not cut directly off slim base")
            delta = git("diff", "--name-only", slim, snapshot).stdout.decode().splitlines()
            if any(not item.startswith(LANE + "/") for item in delta):
                raise ValueError(f"Compute snapshot {snapshot[:8]} contains files outside lane")

        for name, expected in record["receipt"].items():
            if not safe_relative(Path(name)):
                raise ValueError(f"Invalid payload label: {name}")
            if expected["sha256"] != finished["digests"][name]:
                raise ValueError(f"Internal receipt/completion digest mismatch: {path.name}:{name}")

            superseded_by = SUPERSEDED_RECEIPT_PAYLOADS.get((path.name, name))
            if superseded_by is not None:
                if not (results / superseded_by).exists():
                    raise ValueError(f"Missing superseding receipt {superseded_by} for {name}")
                continue

            blob = (results / f"{name}.json").read_bytes()
            if len(blob) != expected["bytes"] or digest(blob) != expected["sha256"]:
                raise ValueError(f"Payload drift on disk: {name}")
            verified_payloads.add(name)

    missing = REQUIRED_PAYLOADS - verified_payloads
    if missing:
        raise ValueError(f"Incomplete verified Spark payload set; missing: {sorted(missing)}")
    return len(runs), len(verified_payloads)


def check_figures() -> int:
    from PIL import Image

    figures = tuple(sorted((ROOT / "figures").glob("*.pdf")))
    if len(figures) < 3:
        raise ValueError("At least three vector figures are required")
    private_pat = re.compile(
        b"/" + b"(?:" + b"|".join([b"Users/", b"home/[A-Za-z]", b"private/" + b"tmp/", b"Volumes/", b"mnt/[A-Za-z]"]) + b")"
    )
    for figure in figures:
        fonts = subprocess.check_output(["pdffonts", str(figure)], text=True).splitlines()[2:]
        if not fonts or any(("Arial" not in row.split()[0] and "Helvetica" not in row.split()[0]) for row in fonts):
            raise ValueError(f"Non-Arial/Helvetica font in {figure.name}")
        if any(row.split()[-5] != "yes" or "TrueType" not in row for row in fonts):
            raise ValueError(f"Unembedded or non-TrueType font in {figure.name}")
        image_rows = subprocess.check_output(["pdfimages", "-list", str(figure)], text=True).splitlines()[2:]
        if image_rows:
            raise ValueError(f"Raster image embedded in vector figure {figure.name}")
        text = subprocess.check_output(["pdftotext", str(figure), "-"])
        if not text.strip() or BAN in text.lower() or private_pat.search(text):
            raise ValueError(f"Failed extractable figure text check: {figure.name}")
        png = figure.with_suffix(".png")
        if not png.exists():
            raise ValueError(f"Missing 300-dpi PNG companion: {png.name}")
        with Image.open(png) as image:
            image.load()
            dpi = image.info.get("dpi", (0, 0))
            if any(abs(value - 300.0) > 0.2 for value in dpi):
                raise ValueError(f"Preview is not 300 dpi: {png.name} ({dpi})")
    return len(figures)


def check_replays(repo: Path) -> str:
    cf_live = counterfactuals.run()
    cf_saved = json.loads((ROOT / "results/counterfactuals.json").read_text())
    if cf_live != cf_saved:
        raise ValueError("Frozen counterfactuals.json differs from live replay")
    for key in ("F0", "F1", "F2", "F3", "F123"):
        if cf_live["verdict_map"][key] != "BOUNDARY3_PARTIALLY_SCOPED":
            raise ValueError(f"Unexpected counterfactual verdict for {key}")

    summary_live, evidence_live, cls_live = build_evidence.build()
    if summary_live != json.loads((ROOT / "results/summary.json").read_text()):
        raise ValueError("Frozen results/summary.json differs from live build_evidence replay")
    if evidence_live != json.loads((ROOT / "results/evidence.json").read_text()):
        raise ValueError("Frozen results/evidence.json differs from live build_evidence replay")
    if cls_live != json.loads((ROOT / "results/classification.json").read_text()):
        raise ValueError("Frozen results/classification.json differs from live build_evidence replay")

    live_verdict = classify(evidence_live)
    if live_verdict != cls_live["verdict"] or live_verdict != "AMENDED":
        raise ValueError(f"Verdict mismatch: {live_verdict} vs {cls_live['verdict']}")
    return live_verdict


def check_lean(repo: Path) -> tuple[int, int]:
    lean_bin = p5.lean_command()
    audit_src = ROOT / "lean/Wave53XB3Audit.lean"
    strict = subprocess.run(
        [*lean_bin, "-j1", "-DwarningAsError=true", str(audit_src)],
        capture_output=True,
        check=True,
    )
    if strict.stdout or strict.stderr:
        raise ValueError("Unexpected output from strict Lean compile of Wave53XB3Audit.lean")

    live_cert = p5.verify_audit_lean(lean_bin)
    saved_probe5 = json.loads((ROOT / "results/probe5.json").read_text())
    if live_cert != saved_probe5["audit_lean_certificate"]:
        raise ValueError("Live Lean audit certificate differs from results/probe5.json")
    if (
        live_cert["theorem_count"] < 20
        or live_cert["mutations_killed_count"] != live_cert["theorem_count"]
        or live_cert["axioms"] != 0
        or live_cert["imports"] != 0
        or live_cert["sorry"] != 0
        or live_cert["warnings"] != 0
    ):
        raise ValueError("Audit Lean certificate failed gate thresholds")

    target_src = repo / DESIGN["target_lane"] / "lean/Wave53B3Eikonal.lean"
    if target_src.exists():
        strict_t = subprocess.run(
            [*lean_bin, "-j1", "-DwarningAsError=true", str(target_src)],
            capture_output=True,
            check=True,
        )
        if strict_t.stdout or strict_t.stderr:
            raise ValueError("Unexpected output from strict Lean compile of PR #108 Wave53B3Eikonal.lean")

    return live_cert["theorem_count"], live_cert["mutations_killed_count"]


def inventory_hashes() -> dict[str, str]:
    inventory = files(ROOT)
    return {
        name: digest(path.read_bytes())
        for name, path in sorted(inventory.items())
        if name != MANIFEST
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--manifest", action="store_true")
    parsed = parser.parse_args()

    if parsed.manifest:
        (ROOT / MANIFEST).write_text(json.dumps(inventory_hashes(), indent=2, sort_keys=True) + "\n")
        return

    expected = read_manifest()
    if inventory_hashes() != expected:
        raise ValueError("File inventory or SHA-256 mismatch against integrity.json")

    repo_info = verify_repository()
    check_hygiene(files(ROOT))
    runs, payloads = check_receipts()
    verdict_str = check_replays(repo_info["repo"])
    theorems, killed = check_lean(repo_info["repo"])
    fig_count = check_figures()

    mode_lbl = "branch" if repo_info["on_unmerged_branch"] else "post-merge"
    print(
        f"PASS ({mode_lbl}) — {len(expected)} hashes, custody, mirror, "
        f"{runs} Spark receipts, {payloads} verified payloads, "
        f"{theorems}/{killed} zero-axiom Lean theorems/mutations, {fig_count} Arial vector figures"
    )
    print(verdict_str)


if __name__ == "__main__":
    main()
