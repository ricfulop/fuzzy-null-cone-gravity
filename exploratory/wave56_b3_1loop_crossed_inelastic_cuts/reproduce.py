"""Verify Wave 56 custody and evidence from either local copy, entirely offline."""
import argparse
import re
import subprocess
import sys

from PIL import Image

from lean_check import check_lean
from live_pins import PINS
from summarize import build, canonical_bytes
from verdict import DESIGN, HERE, digest, parse, require

BASE = DESIGN["baseline"]
LANE = DESIGN["lane"]
MIRROR = DESIGN["mirror"]
FREEZE = "a36b17d8e3fc978e416f29b7320d4a78bb4c208c"
FROZEN = {
    "design_gate.json": "7340af8fae9391c966f33a5819be13cbd4baf90d0befdec12ac1f60fa1c7781a",
    "verdict.py": "7ae52ac0df82415646676f755d21c432750ec73833ae83686364086f850d51f2",
    "tests/test_gate.py": "4e5cc51f1cf45526ac3875ce61993229f5a87543b5b4422223aa72cb45ececa5",
}
ROOT = HERE.parents[1]
PINS_DIGEST = "07feb2b5eabf640504e4bea26b9c8eb1a868ce0d7a837b75e39cae54f3364148"


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def reachable(commit, head, history):
    exists = subprocess.run(["git", "cat-file", "-e", f"{commit}^{{commit}}"], cwd=ROOT,
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if exists.returncode:
        require(commit not in history, f"reachable commit object unavailable: {commit}")
        return False
    return commit in history or commit == head


def git_paths(commit):
    paths = git("diff-tree", "--no-commit-id", "--no-renames", "--name-only", "-r", "-z", commit)
    return {p.decode() for p in paths.split(b"\0") if p}


def tree(commit, folder):
    files = {}
    for row in git("ls-tree", "-rz", commit, "--", folder).split(b"\0"):
        if row:
            entry, name = row.decode().split("\t", 1)
            mode, kind, blob = entry.split()
            require((mode, kind) == ("100644", "blob"), f"invalid owned Git mode for {name}")
            files[name.removeprefix(folder + "/")] = blob
    return files


def own_files(folder):
    base = ROOT / folder
    out = {}
    for path in base.rglob("*"):
        name = path.relative_to(base).as_posix()
        require(not path.is_symlink(), f"unexpected link: {name}")
        require("__pycache__" not in name and not name.endswith(".pyc"), f"bytecode: {name}")
        if path.is_file():
            out[name] = path.read_bytes()
    return out


def check_custody():
    require(git("rev-parse", "--is-shallow-repository").strip() == b"false", "full ancestry required")
    head = git("rev-parse", "HEAD").decode().strip()
    history = set(git("rev-list", head).decode().splitlines())
    require(reachable(BASE, head, history), "baseline unreachable")
    for forbidden in DESIGN["forbidden_ancestors"]:
        require(not reachable(forbidden, head, history), f"forbidden ancestor {forbidden}")
    if reachable(FREEZE, head, history):
        require(git("rev-list", "--parents", "-n", "1", FREEZE).decode().split() == [FREEZE, BASE],
                "freeze is not directly based on the pinned baseline")
        require(git_paths(FREEZE) == {f"{folder}/{rel}" for folder in (LANE, MIRROR) for rel in FROZEN},
                "freeze must touch exactly the six declared files")

    lane_history = git("rev-list", "--full-history", f"{BASE}..{head}", "--", LANE, MIRROR).decode().splitlines()
    require(bool(lane_history), "no scoped commits")
    for commit in lane_history:
        parents = git("rev-list", "--parents", "-n", "1", commit).decode().split()
        if len(parents) == 2:
            require(all(p.startswith((LANE + "/", MIRROR + "/")) for p in git_paths(commit)),
                    f"out-of-scope path in lane commit {commit}")
        a, b = tree(commit, LANE), tree(commit, MIRROR)
        require(bool(a) and a == b, f"mirror mismatch at {commit}")
        for name, sha in FROZEN.items():
            require(name in a and digest(git("cat-file", "blob", a[name])) == sha,
                    f"freeze drift at {commit}/{name}")

    files = own_files(LANE)
    require(files == own_files(MIRROR), "local mirrors differ")
    require(set(files) == set(tree(head, LANE)), "missing or untracked local lane files")
    require(not git("status", "--porcelain", "--", LANE, MIRROR), "lane or mirror dirty")
    forbidden_token = bytes((111, 114, 120))
    private_prefixes = (bytes((47, 85, 115, 101, 114, 115, 47)), bytes((47, 104, 111, 109, 101, 47)))
    for name, data in files.items():
        if name.endswith((".png", ".pdf")):
            continue
        require(forbidden_token not in data.lower() and forbidden_token not in name.lower().encode(),
                f"reserved token: {name}")
        require(not any(p in data for p in private_prefixes), f"private host path: {name}")
    return len(files)


def check_pins():
    path = HERE / "source_pins.json"
    require(digest(path.read_bytes()) == PINS_DIGEST, "source manifest digest mismatch")
    pinning = parse(path.read_bytes())
    require(set(pinning) == {"owned", "baseline_inputs"}, "invalid source manifest")
    for root, values in ((HERE, pinning["owned"]), (ROOT, pinning["baseline_inputs"])):
        for name, expected in values.items():
            local = root / name
            require(root in local.resolve().parents and local.is_file(), f"invalid local source path: {name}")
            require(digest(local.read_bytes()) == expected, f"source drift on disk: {name}")

    receipts = parse((HERE / "results/execution.json").read_bytes())
    require(receipts == {"backend": "local_cpu", "workers": 1, "blas_threads": 2,
                         "omp_threads": 2, "spark_runs": [], "paid_spend_usd": 0},
            "unexpected execution receipt")
    declarations = parse((HERE / "results/gigalean.json").read_bytes())
    require(len(declarations) == len(PINS), "declaration count mismatch")
    reported = 0
    for row, (repo, name, scope) in zip(declarations, PINS, strict=True):
        require(row["repo"] == repo and row["path"] == name and row["scope"] == scope,
                "declaration input mismatch")
        require(re.fullmatch(r"[0-9a-f]{40}", row["sha"]) and row["url"].endswith(
            f"/{repo}/blob/{row['sha']}/{name}"), "invalid declaration SHA pin")
        require(type(row["sorry_count"]) is int and row["sorry_count"] == 0 and
                type(row["axiom_count"]) is int and row["axiom_count"] == 0 and row["names"],
                "declaration evidence incomplete")
        reported += len(row["names"])
    return len(declarations), reported


def check_figures():
    figures = sorted((HERE / "figures").glob("*.pdf"))
    require(len(figures) == 2, "expected two figures")
    for pdf in figures:
        fonts = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        require(fonts and all("Arial" in line.split()[0] and line.split()[-5] == "yes" for line in fonts),
                f"unexpected or unembedded fonts in {pdf.name}")
        images = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:]
        require(not images, f"PDF has image XObjects: {pdf.name}")
        svg = pdf.with_suffix(".svg").read_text()
        require("<image" not in svg and "Arial" in svg, f"SVG vector/font check failed: {pdf.name}")
        with Image.open(pdf.with_suffix(".png")) as png:
            require(png.size == (2070, 990) and all(abs(x - 300) < 0.1 for x in png.info["dpi"]),
                    f"PNG resolution check failed: {pdf.name}")
    return len(figures)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", required=True)
    parser.parse_args()
    n = check_custody()
    pins, declarations = check_pins()
    plots = check_figures()
    lean = check_lean()
    require(canonical_bytes(lean) == (HERE / "results/lean.json").read_bytes(), "Lean replay drift")
    summary, packet = build(lean)
    for name, doc in (("summary", summary), ("evidence", packet)):
        require(canonical_bytes(doc) == (HERE / f"results/{name}.json").read_bytes(), f"{name} replay drift")
    print(f"PASS Wave 56 custody and evidence | {n} files per copy | "
          f"{lean['theorems']}/{lean['mutations_killed']} Lean theorems/mutations, {lean['axioms']} axioms | "
          f"{pins} declaration pins ({declarations} declarations) | {plots} verified figures | "
          f"{summary['gate']['verdict']}")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError, KeyError) as exc:
        print(f"INVALID_FAIL_CLOSED: {exc}", file=sys.stderr)
        raise SystemExit(1) from exc
