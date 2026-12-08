"""Regenerate numerical results, verify the certificate, and check deliverables."""

import argparse
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import re
import struct
import subprocess
import tempfile

import crosscheck_independent
import lean_verify
import regimes
import spectral
from verdict import GATE, evaluate
import wave25

TRACK = Path(__file__).resolve().parent
ROOT = TRACK.parents[1]
ARTIFACTS = ROOT/"artifacts"/"wave39-B-gravitational-smatrix-bootstrap-string-uniqueness-2026-12-07"
PLOT_NAMES = ("d10_impact_scales", "finite_product_regge")
TASK0 = "a253a9c4075f14edf6c9a164a7388382ed03db3b"
FROZEN = ("design_gate.json", "verdict.py", "test_gate.py", "conftest.py")


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def frozen():
    assert git("rev-parse", f"{TASK0}^").decode().strip() == GATE["baseline"]
    paths = [(TRACK/filename).relative_to(ROOT).as_posix() for filename in FROZEN]
    assert git("diff", TASK0, "HEAD", "--", *paths) == b""
    assert sorted(git("diff-tree", "--no-commit-id", "--name-only", "-r", TASK0).decode().splitlines()) == sorted(paths)
    hashes = {}
    for path in paths:
        pinned = hashlib.sha256(git("show", f"{TASK0}:{path}")).hexdigest()
        assert sha(ROOT/path) == pinned
        hashes[Path(path).name] = pinned
    for commit in (TASK0, "HEAD"):
        for quarantine in GATE["quarantined_commits"]:
            status = subprocess.run(["git", "merge-base", "--is-ancestor", quarantine, commit],
                                    cwd=ROOT).returncode
            assert status == 1, (commit, quarantine, status)
    return hashes


def data():
    floor = wave25.replay()
    waves = spectral.results()
    independent = crosscheck_independent.check(waves)
    tuned = waves["regge_cancellation_roots"]
    finite = waves["finite_product_regge_t_minus_half"]
    evidence = dict(
        exact_exclusion_witness=(tuned["2"][0] != tuned["2"][1]
                                 and tuned["1/3"] == ["0", "0"]
                                 and all(Fraction(v) > 0 for v in finite.values())),
        precise_excluded_family=("1" in tuned and "1" in finite),
        independent_witness_replay=independent["status"] == "PASS",
    )
    return dict(scope=GATE["scope"], verdict=evaluate(evidence, GATE["scope"]), evidence=evidence,
                spectral=waves, regimes=regimes.results(floor), wave25=floor, crosscheck=independent,
                lean=lean_verify.verify(), task0_sha=TASK0, frozen_sha256=frozen())


def manifest(directory):
    return "".join(f"{sha(path)}  {path.relative_to(directory).as_posix()}\n"
                   for path in sorted(directory.rglob("*"))
                   if path.is_file() and path.name != "SHA256SUMS")


def audit_figures(directory):
    results = {}
    for plot in PLOT_NAMES:
        rows = subprocess.check_output(["pdffonts", str(directory/f"{plot}.pdf")],
                                       text=True).splitlines()[2:]
        assert rows and all(re.search(r"Arial", row.split()[0]) and
                            row.split()[-5:-2] == ["yes", "yes", "yes"] for row in rows)
        png = (directory/f"{plot}.png").read_bytes()
        density = png.index(b"pHYs")
        assert struct.unpack(">IIB", png[density+4:density+13]) == (11811, 11811, 1)
        results[plot] = [row.split()[0].split("+", 1)[-1] for row in rows]
    return results


def audit_hygiene(directory):
    forbidden = ("o" + "r" + "x").encode()
    for p in [*TRACK.rglob("*"), *directory.rglob("*")]:
        if p.is_file():
            raw = p.read_bytes()
            assert b"/" + b"Users/" not in raw, p.name
            assert forbidden not in raw.lower(), p.name
            if p.suffix == ".pdf":
                words = subprocess.check_output(["pdftotext", str(p), "-"]).lower()
                assert forbidden not in words
            if p.suffix == ".json":
                json.loads(raw, parse_constant=lambda token: (_ for _ in ()).throw(ValueError(token)))
    assert forbidden not in git("log", "--format=%B", f'{GATE["baseline"]}..HEAD').lower()


def write_json(path, result):
    path.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")


def regenerate(directory, result):
    # Matplotlib caches stay inside the track and disappear before the Git audit.
    with tempfile.TemporaryDirectory(dir=TRACK, prefix="figure-cache-") as cache:
        os.environ["MPLCONFIGDIR"] = cache
        os.environ["MPLBACKEND"] = "Agg"
        from figures import draw
        draw(result, directory)
    write_json(directory/"results.json", result)
    fonts = audit_figures(directory)
    write_json(directory/"fonts.json", fonts)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--mirror", type=Path)
    options = parser.parse_args()
    ARTIFACTS.mkdir(parents=True, exist_ok=True)
    result = data()
    if options.check:
        with tempfile.TemporaryDirectory(dir=TRACK, prefix="reproduce-") as temp:
            scratch = Path(temp)
            regenerate(scratch, result)
            for file in scratch.iterdir():
                assert sha(file) == sha(ARTIFACTS/file.name), file.name
        assert (ARTIFACTS/"SHA256SUMS").read_text() == manifest(ARTIFACTS)
    else:
        regenerate(ARTIFACTS, result)
        (ARTIFACTS/"SHA256SUMS").write_text(manifest(ARTIFACTS))
    audit_hygiene(ARTIFACTS)
    if options.mirror:
        assert manifest(ARTIFACTS) == manifest(options.mirror)
        assert sha(ARTIFACTS/"SHA256SUMS") == sha(options.mirror/"SHA256SUMS")
    print(result["verdict"], len(result["wave25"]["hashes"]), "pinned inputs,",
          result["crosscheck"]["exact_equalities"], "independent exact equalities")


if __name__ == "__main__":
    main()
