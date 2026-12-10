"""Replay the frozen verdict, source custody and low-cost independent checks of the R3 evidence."""
import argparse
import gzip
import json
import math
from pathlib import Path
import re
import subprocess
import sys

if __name__ == "__main__":
    sys.dont_write_bytecode = True

from lean_check import check as check_lean
from verdict import DESIGN, INVALID, digest, evaluate, parse, require

HERE = Path(__file__).resolve().parent
LANE = "exploratory/wave51_horizon_page_5pt_r3"
MIRROR = "artifacts/wave51-horizon-page-5pt-r3-2026-12-09"
FREEZE = "bd8b3bed395f734383b437c2d9bbfa3f395e2783"
COMPUTE_BASE = "1f63a926e7cb3d70c21635b74ee96f8847aefbf9"
FORBIDDEN = ("c3c4dca468a3024c2850e16d0cb2809dc2bc34e9", "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
             "417c8bef2b3726c30a28f50eb7ae417347029945", COMPUTE_BASE)
INPUTS = {
    "toe_parameter_card.json":
        "artifacts/wave50-unified-desert-cosmo-z2fix-2026-12-09/results/toe_parameter_card.json",
    "prior_scale.json": "exploratory/wave51_audit_x_horizon_page_5pt/results/scale.json",
    "species.json": "exploratory/wave50_audit_x_cinf_eikonal_3pm/results/spark/species.json",
}
# Read-only files outside the lane that the H3 stage loads (live gate, AMD-01 acceptance, Wave 49 phases).
DEPENDENCIES = (
    "exploratory/wave43_w26_1r2_uv_gate_patch/results/gate_bounds.json",
    "exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py",
    "exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/kernels.py",
    "exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/model.py",
    "exploratory/wave48_unified_eikonal_horizon_bridge/inputs/amd01_acceptance.json",
    "exploratory/wave48_unified_eikonal_horizon_bridge/inputs/w46_amp.py",
    "exploratory/wave49_cinf_eikonal_3pm_bridge/cinf_kernel.py",
    "exploratory/wave49_cinf_eikonal_3pm_bridge/compat.py",
    "exploratory/wave49_cinf_eikonal_3pm_bridge/design_gate.json",
    "exploratory/wave49_cinf_eikonal_3pm_bridge/e2_eikonal_3pm.py",
    "exploratory/wave49_cinf_eikonal_3pm_bridge/verdict.py",
)
FROZEN = ("design_gate.json", "verdict.py", "tests/test_gate.py")
FIGURES = ("h1_convergence", "page_ablation", "klt_residues", "regge_klt", "a13_scales")
BANNED = (bytes((111, 114, 120)), bytes((119, 50, 54, 45, 49)), bytes((97, 98, 48, 97, 101, 50, 53, 50)))
LOCAL = tuple(x + b"/" for x in (b"/" + "Users".encode(), b"/" + "home".encode(), b"/var/" + "folders".encode(),
                                 b"/private/" + "tmp".encode()))


def manifest(root):
    return {p.relative_to(root).as_posix(): digest(p.read_bytes()) for p in sorted(root.rglob("*"))
            if p.is_file() and p.name != "integrity.json"}


def hygiene(root):
    for p in sorted(root.rglob("*")):
        rel = p.relative_to(root).as_posix()
        require(not any(t in rel.lower().encode() for t in BANNED), f"banned token in name: {rel}")
        require(p.name not in {"__pycache__", ".pytest_cache", ".lake"} and p.suffix not in {".pyc", ".olean"},
                f"cache: {rel}")
        if not p.is_file():
            continue
        data = p.read_bytes()
        require(not any(t in data.lower() for t in BANNED), f"banned token: {rel}")
        require(not any(t in data for t in LOCAL), f"local path: {rel}")
        if p.suffix == ".json":
            parse(data)


def git_checks(repo, ledger):
    def git(*cmd):
        return subprocess.check_output(["git", "-C", str(repo), *cmd])

    git("merge-base", "--is-ancestor", FREEZE, "HEAD")
    require(git("rev-parse", FREEZE + "^").decode().strip() == DESIGN["baseline"], "freeze parent drift")
    for sha in FORBIDDEN:
        command = ["git", "-C", str(repo), "merge-base", "--is-ancestor", sha, "HEAD"]
        require(subprocess.run(command, check=False, capture_output=True).returncode == 1, "forbidden ancestry")
    for name in FROZEN:
        original = git("show", FREEZE + ":" + LANE + "/" + name)
        require((HERE / name).read_bytes() == original == git("show", "HEAD:" + LANE + "/" + name), "freeze drift")
    for name, source in INPUTS.items():
        require((HERE / "inputs" / name).read_bytes() == git("show", DESIGN["baseline"] + ":" + source),
                "pinned source drift: " + name)
    for name in DEPENDENCIES:
        require((repo / name).read_bytes() == git("show", DESIGN["baseline"] + ":" + name), "dependency drift: " + name)
    sha = ledger["commit"]
    require(git("rev-parse", sha + "^").decode().strip() == COMPUTE_BASE, "wrong Spark parent")
    require(len(git("archive", "--format=tar.gz", sha)) == ledger["archive_gzip_bytes"], "archive bytes changed")
    changed = git("diff-tree", "--no-commit-id", "--name-only", "-r", sha).decode().splitlines()
    require(changed and all(p.startswith(LANE + "/") or p in DEPENDENCIES for p in changed), "Spark snapshot scope")
    for name in changed:
        require(git("show", sha + ":" + name) == (repo / name).read_bytes(), "Spark source drift: " + name)
    # Files written by the freeze and by its descendants up to HEAD; a merge with a later main is not counted.
    own = git("show", "--format=", "--name-only", FREEZE).decode().split()
    own += git("log", "--ancestry-path", "--no-merges", "--format=", "--name-only", FREEZE + "..HEAD").decode().split()
    require(all(name.startswith((LANE + "/", MIRROR + "/")) for name in own), "research branch scope")
    require(manifest(repo / LANE) == manifest(repo / MIRROR), "mirror mismatch")
    require((repo / LANE / "integrity.json").read_bytes() == (repo / MIRROR / "integrity.json").read_bytes(),
            "mirror manifest mismatch")


def close(x, y, rel=1e-12):
    return math.isclose(x, y, rel_tol=rel, abs_tol=0.0)


def numerical_checks(data):
    import eft_r3
    import h1_cavity
    from scale import scale

    require(scale() == data["scale"], "scale replay")
    rows = {r["A"]: r for r in data["h1"]["rotation"]}
    for exponent in (10, 17, 24):
        fresh = h1_cavity.row(2 ** exponent)
        archived = rows[2 ** exponent]
        for key, value in fresh.items():
            if isinstance(value, float):
                require(close(value, archived[key], 1e-10), f"H1 replay {key} at 2^{exponent}")
            else:
                require(value == archived[key], f"H1 replay {key} at 2^{exponent}")
    h3 = data["h3"]
    values, klt, _ = eft_r3.wilson_coefficients()
    require({"values": {k: str(v) for k, v in values.items()}, "klt": {k: str(v) for k, v in klt.items()}}
            == h3["wilson"], "Wilson replay")
    uv, bounds, gate = eft_r3.load_live_gate(DESIGN["h3"])
    mp = int(DESIGN["scale"]["MP_GeV"])
    for archived in h3["gate"]["rungs"]:
        fresh = eft_r3.score_rung(uv, bounds, archived["label"], archived["mass_gev"], mp, values, DESIGN["h3"]["units"])
        require(json.loads(json.dumps(fresh, allow_nan=False)) == archived, "gate replay: " + archived["label"])
    replay_h2(data["h2"])


def replay_h2(h2):
    """The exact fixed-level residue blocks are recomputed; the five-point and Regge rows are covered by tests."""
    import klt_four

    def same(x, y):
        return len(x) == len(y) and all(close(a, b) or abs(a - b) <= 1e-300 for a, b in zip(x, y))

    require([row["n"] for row in h2["four"]["fixed"]] == list(klt_four.LEVELS), "fixed residue levels replay")
    for archived in h2["four"]["fixed"]:
        blocks, _ = klt_four.fixed_level(archived["n"])
        require(len(blocks) == len(archived["blocks"]), "block count replay")
        for b, a in zip(blocks, archived["blocks"]):
            require(b["J"] == a["J"] and b["states"] == a["states"] and b["exact"] == a["exact"], "exact block replay")
            require(same(b["scale"], a["scale"]), "scale replay")
            require(len(b["matrix"]) == len(a["matrix"]) and all(map(same, b["matrix"], a["matrix"])),
                    "block matrix replay")


def figure_checks():
    from PIL import Image

    figures = HERE / "figures"
    expected = {name + suffix for name in FIGURES for suffix in (".png", ".pdf")}
    require({p.name for p in figures.iterdir()} == expected, "figure inventory")
    for p in sorted(figures.glob("*.png")):
        with Image.open(p) as img:
            img.verify()
        with Image.open(p) as img:
            require(all(abs(x - 300) < .1 for x in img.info["dpi"]), f"wrong DPI: {p.name}")
        table = subprocess.check_output(["pdffonts", str(p.with_suffix(".pdf"))], text=True).splitlines()[2:]
        require(table and all(re.match(r"^(?:[A-Z]{6}\+)?Arial", line) and " yes " in line for line in table),
                f"non-Arial or unembedded font: {p.name}")


def replay(folder):
    card = (HERE / "inputs/toe_parameter_card.json").read_bytes()
    species = (HERE / "inputs/species.json").read_bytes()
    payload = (folder / "spark_payload.json").read_bytes()
    ledger = parse((folder / "spark_ledger.json").read_bytes())
    transport = gzip.decompress((folder / "spark_transport.txt.gz").read_bytes())
    outcome = evaluate(payload, ledger, transport, card, species)
    require(outcome == parse((folder / "verdict.json").read_bytes()), "verdict replay: " + folder.name)
    return outcome, ledger, payload


def check(portable=False):
    hygiene(HERE)
    require(parse((HERE / "integrity.json").read_bytes()) == manifest(HERE), "integrity manifest")
    results = HERE / "results"
    outcome, ledger, payload = replay(results)
    require(outcome["verdict"] != INVALID, "final evidence fails closed")
    for earlier in sorted(p for p in results.iterdir() if p.is_dir() and p.name.startswith("attempt_")):
        replay(earlier)
    if not portable:
        repo = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE, text=True).strip())
        git_checks(repo, ledger)
    numerical_checks(parse(payload))
    require(check_lean(write=False) == parse((results / "lean.json").read_bytes()), "Lean cycle mismatch")
    figure_checks()
    return outcome


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    op = parser.add_mutually_exclusive_group(required=True)
    op.add_argument("--check", action="store_true")
    op.add_argument("--write-manifest", action="store_true")
    parser.add_argument("--portable", action="store_true")
    args = parser.parse_args()
    if args.write_manifest:
        (HERE / "integrity.json").write_text(json.dumps(manifest(HERE), indent=2, sort_keys=True) + "\n")
    else:
        print(json.dumps(check(args.portable), sort_keys=True))
