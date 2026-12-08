"""Build or compare the deterministic artifact bundle."""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

TRACK = Path(__file__).resolve().parent
ROOT = TRACK.parents[1]
SLUG = "wave36-B-ikkt-matrix-model-emergent-gravity-chiral-sm-2026-12-07"
ARTIFACT = ROOT / "artifacts" / SLUG
TASK0 = "9f1d374f4fcda6c7b552dcc8a85fe871dc119fe3"
FROZEN = ("design_gate.json", "verdict.py", "test_gate.py", "conftest.py")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def strict_json(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")


def check_git(gate):
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=ROOT)

    assert git("rev-parse", f"{TASK0}^").decode().strip() == gate["baseline"]
    prefix = TRACK.relative_to(ROOT)
    allowed = set(str(prefix / name) for name in FROZEN)
    assert set(git("diff-tree", "--no-commit-id", "-r", "--name-only", TASK0).decode().splitlines()) == allowed
    assert not git("diff", TASK0, "HEAD", "--", *sorted(allowed))
    for path in git("diff", "--name-only", gate["baseline"], "HEAD").decode().splitlines():
        assert path.startswith(f"{prefix}/") or path.startswith(f"artifacts/{SLUG}/")
    fingerprints = {}
    for filename in FROZEN:
        original = git("show", f"{TASK0}:{prefix / filename}")
        assert digest(original) == digest((TRACK / filename).read_bytes())
        fingerprints[filename] = digest(original)
    exclusion = {}
    for ref in (TASK0, "HEAD"):
        exclusion[ref] = {}
        for sha in gate["quarantine"]:
            code = subprocess.run(["git", "merge-base", "--is-ancestor", sha, ref], cwd=ROOT).returncode
            assert code == 1, (sha, ref, code)
            exclusion[ref][sha] = code
    for message in git("log", "--format=%B", f'{gate["baseline"]}..HEAD').splitlines():
        scan(message)
    return {"task0": TASK0, "task0_sha256": fingerprints,
            "task0_diff_bytes": 0, "quarantine_exit_codes": exclusion}


def scan(data):
    banned = bytes((111, 114, 120))
    assert bytes((47, 85, 115, 101, 114, 115, 47)) not in data
    assert banned not in data.lower()


def contents(directory):
    return {path.relative_to(directory).as_posix(): path.read_bytes()
            for path in directory.rglob("*") if path.is_file()}


def build(out, temp):
    os.environ["MPLCONFIGDIR"] = str(temp / "mpl")
    from certificate import verify as verify_lean
    from chirality import calculate as chirality, gauge_control
    from covariant import calculate as covariance
    from figures import render
    from floor import verify as verify_floor
    from loop import calculate as one_loop
    from observables import calculate as observables
    from verdict import classify

    gate = json.loads((TRACK / "design_gate.json").read_bytes())
    custody = check_git(gate)
    lean = verify_lean(temp)
    floor = verify_floor()
    cov = covariance()
    chiral = chirality()
    evidence = {
        "pins_verified": len(floor["pins"]) == 5,
        "finite_covariance_obstruction": "finiteTraceObstruction" in lean["theorems"]
        and all(row["defect_rank"] for row in cov["compressed_doubleton"]),
        "balanced_chirality_obstruction": "nullitiesFromCommonRank" in lean["theorems"]
        and all(row["nullity_plus"] == row["nullity_minus"] for row in chiral),
        "physical_covariant_exchange": False,
        "physical_one_loop_matching": False,
        "physical_chiral_sm": False,
    }
    data = {"covariance": cov, "one_loop": one_loop(), "observables": observables(),
            "chirality": chiral, "gauge_control": gauge_control(), "link1": floor,
            "fixed": gate["fixed"], "evidence": evidence, "verdict": classify(evidence)}
    results = out / "results.json"
    strict_json(results, data)
    checker = subprocess.check_output([sys.executable, str(TRACK / "crosscheck_independent.py"), str(results)])
    (out / "crosscheck.json").write_bytes(checker)
    strict_json(out / "lean_verification.json", lean)
    strict_json(out / "custody.json", custody)
    strict_json(out / "figure_audit.json", render(data, out))
    for name in ("report.md", "literature.json"):
        shutil.copyfile(TRACK / name, out / name)
    manifest(out)


def manifest(out):
    entries = contents(out)
    lines = [f"{digest(content)}  {name}" for name, content in sorted(entries.items())]
    (out / "SHA256SUMS").write_text("\n".join(lines) + "\n")
    for content in entries.values():
        scan(content)
    for path in TRACK.iterdir():
        if path.is_file():
            scan(path.read_bytes())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--mirror", type=Path)
    args = parser.parse_args()
    if not args.check and args.mirror is not None:
        parser.error("Use --mirror with --check")
    with tempfile.TemporaryDirectory(dir=TRACK) as directory:
        temp = Path(directory)
        out = temp / "bundle"
        out.mkdir()
        build(out, temp)
        generated = contents(out)
        if args.check:
            for target in (ARTIFACT, args.mirror):
                if target is None:
                    continue
                actual = contents(target)
                diff = sorted(k for k in generated.keys() | actual.keys() if generated.get(k) != actual.get(k))
                assert not diff, diff
            print(f"Deterministic verification passed for {len(generated)} artifact files.")
        else:
            ARTIFACT.mkdir(parents=True, exist_ok=True)
            for name, data in generated.items():
                (ARTIFACT / name).write_bytes(data)
            print(f"Wrote {len(generated)} artifact files.")


if __name__ == "__main__":
    main()
