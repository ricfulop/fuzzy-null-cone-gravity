"""Independent assertions on the handoff, archive, and evidence hygiene."""
from copy import deepcopy
import csv
from pathlib import Path
import re
import subprocess
from zipfile import ZipFile

import numpy as np
import pytest

from analysis import analyze, diagnose, scaling
from blocked import CONF, OBS, block_rule, estimate, summary
from handoff import construct
from kernel.check import FIELDS, grade
from kernel.model import generators, weyl
from kernel.reference import gamma_matrices
from reproduce import compare, strict_json, validate_ledger
from storage import DESIGN, ROOT, OUT, TOKEN, checkpoint, read_checkpoint
from verdict import verdict


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, check=True, capture_output=True, text=True).stdout


def paths(value, previous=()):
    if isinstance(value, dict) and value:
        for key, child in value.items():
            yield from paths(child, (*previous, key))
    elif isinstance(value, list) and value:
        for key, child in enumerate(value):
            yield from paths(child, (*previous, key))
    else:
        yield previous


@pytest.fixture(scope="session")
def evidence():
    computed = analyze()
    expected = construct(computed)
    recorded = strict_json((ROOT/"wave24_handoff.json").read_text())
    compare(recorded, expected)
    return recorded, expected, computed


def test_every_serialized_leaf_mutation_is_rejected(evidence):
    recorded, expected, _ = evidence
    visited = 0
    for leaf in paths(recorded):
        changed = deepcopy(recorded)
        target = changed
        for key in leaf[:-1]:
            target = target[key]
        target[leaf[-1]] = {"changed_by_test": True}
        with pytest.raises(AssertionError):
            compare(changed, expected)
        visited += 1
    assert visited > 60


def test_results_recompute_and_measured_reducer_flip(evidence):
    _, _, computed = evidence
    compare(strict_json((OUT/"analysis.json").read_text()), computed)
    assert computed["verdict"] == verdict(computed["grades"])
    assert verdict(dict.fromkeys(computed["grades"], "PASS")) == "SU5-READY"
    assert computed["radial_ward_scope"].startswith("radial-sector check only")
    for start in computed["starts"].values():
        if start["n_post"]:
            assert start["B"] == max(50, int(np.ceil(20*max(start["tau_int"].values()))))
            assert start["K_blocks"] == start["n_post"]//start["B"]
            assert {"phase_real", "phase_imag", *OBS} <= set(start["tau_int"])


@pytest.mark.parametrize("field", FIELDS)
def test_fixed_kernel_grade_mutation(field):
    result = strict_json((OUT/"kernel.json").read_text())
    assert result["dimension"] == 384 and len(result["cases"]) == 5
    assert grade(result) == "PASS"
    mutated = deepcopy(result)
    mutated["cases"][0][field] = 2*DESIGN["kernel"][FIELDS[field]]
    assert grade(mutated) == "FAIL"


def test_common_basis_normalization_and_weyl_conventions():
    basis = generators(5)
    assert basis.shape == (24,5,5)
    gram = np.einsum("aij,bji->ab", basis, basis)
    assert np.max(np.abs(gram-np.eye(24))) <= 1e-12
    assert np.max(np.abs(np.trace(basis, axis1=1, axis2=2))) <= 1e-12
    assert np.array_equal(weyl(), gamma_matrices())


def test_complex_determinant_and_distinct_fermion_check():
    result = strict_json((OUT/"kernel.json").read_text())
    assert max(abs(c["determinant_unit_phase"][1]) for c in result["cases"]) > 0.01
    assert result["missing_gamma_phase_residual"] > 0.01
    assert DESIGN["model"]["ward_target_4SB"] == 18 * DESIGN["model"]["d"] == 432


def test_paired_block_and_planning_controls():
    rng = np.random.default_rng(11)
    n = 2000
    phase = np.exp(.9j*rng.standard_normal(n))
    values = np.abs(rng.normal(2, .1, (n, len(OBS))))
    values[:,0] += 106
    trace = np.zeros((n,9))
    trace[:,0], trace[:,2], trace[:,-1] = 11, 1, 0.1
    _, _, block = block_rule(phase, values)
    estimate0 = estimate(phase, values, block)
    out = summary(estimate0, .5)
    assert np.isclose(out["sigma_max"]**2 + abs(complex(*out["phase"]))**2, 1.)
    assert out["SNR_meas"] >= CONF["measured_snr_pass"]
    placeholder = dict(meta=dict(status="complete", elapsed_before_archive_cpu_s=100.),
                       sha256="unused", archive="unused")
    result = diagnose([placeholder]*3, (phase,values,trace), np.quantile(values[:,1],[.95,.99]))
    assert result["blocks_grade"] == "PASS"
    assert result["phase_grade"] == "PASS"
    assert result["doubled_block"]["same_prefix"]
    fit = scaling({"spread":result,"near-commuting":result}, {"phase_modulus":0.})
    assert set(fit["models"]) == {"F1","F2","F3"}
    assert all(set(model["costs"]) == {"5","6","8"} for model in fit["models"].values())
    assert fit["empirical_crossover_N"] is None


def test_lossless_archive_hygiene_codec():
    path = ROOT / "archive_test.npz"
    data = np.frombuffer(bytes(range(255)) + TOKEN + bytes(range(255)), dtype=np.uint8)
    try:
        checkpoint(path, data=data)
        assert TOKEN not in path.read_bytes().lower()
        with ZipFile(path) as z:
            assert all(TOKEN not in z.read(name).lower() for name in z.namelist())
        assert np.array_equal(data, read_checkpoint(path)["data"])
    finally:
        path.unlink(missing_ok=True)


def test_ledger_caps():
    assert set(validate_ledger()) == {"task0", "analysis", *DESIGN["starts"]}


def test_frozen_blobs_and_commit_scope():
    branch = git("branch", "--show-current").strip()
    # Artifact replay remains portable outside its originating checkout.
    root = Path(git("rev-parse", "--show-toplevel").strip())
    in_track = ROOT.is_relative_to(root) and root != ROOT
    assert branch == "research/wave24-track24o-ikkt-su5-readiness-pilot-2026-12-05"
    assert in_track
    design_sha = git("rev-parse", "b88b4df").strip()
    for file in ("design_gate.json", "verdict.py"):
        relative = str((ROOT/file).relative_to(root))
        assert git("show", f"{design_sha}:{relative}").encode() == (ROOT/file).read_bytes()
    messages = git("log","--format=%B","35f67a9beda43ede9f3e26620517ffbb4a975e1b..HEAD")
    assert TOKEN not in messages.encode().lower()


def test_decision_and_finding_tables(evidence):
    handoff, _, _ = evidence
    for stem in ("decisions","findings"):
        with (ROOT/(stem+".tsv")).open() as stream:
            rows = list(csv.DictReader(stream,delimiter="\t"))
        assert len({r["id"] for r in rows}) == len(rows) > 0
        assert len({tuple(r.values()) for r in rows}) == len(rows)
    assert {r["id"]:r["severity"] for r in rows} == handoff["severity_by_finding"]


def test_hygiene_all_paths_content_and_archive_streams():
    text_suffixes = {".py",".json",".jsonl",".xml",".lean",".log",".md",".tsv"}
    for path in ROOT.rglob("*"):
        assert TOKEN not in str(path.relative_to(ROOT)).encode().lower()
        if not path.is_file() or path.suffix == ".pyc":
            continue
        raw = path.read_bytes()
        assert TOKEN not in raw.lower(), path
        if path.suffix in text_suffixes:
            raw.decode("utf-8")
            assert not re.search(rb"[\x00-\x08\x0b-\x1f\x7f]", raw), path
        if path.suffix == ".json":
            strict_json(raw)
        if path.suffix == ".jsonl":
            for line in raw.splitlines():
                strict_json(line)
        if path.suffix == ".npz":
            with ZipFile(path) as archive:
                for member in archive.namelist():
                    assert TOKEN not in member.encode().lower(), member
                    assert TOKEN not in archive.read(member).lower(), member


def test_arials_and_dpi():
    from PIL import Image
    pngs = sorted((ROOT/"figures").glob("*.png"))
    assert len(pngs) == 2
    for path in pngs:
        with Image.open(path) as image:
            assert all(abs(value-300) < .01 for value in image.info["dpi"])
        res = subprocess.check_output(["/opt/homebrew/bin/pdffonts", path.with_suffix(".pdf")], text=True)
        fonts = [line.split()[0].split("+")[-1] for line in res.splitlines()[2:]]
        assert fonts and set(fonts) <= {"ArialMT","Arial-BoldMT"}, (path,fonts)


def test_verified_arxiv_sources():
    rows = list(csv.DictReader((ROOT/"sources.tsv").read_text().splitlines(), delimiter="\t"))
    assert len(rows) == len({r["id"] for r in rows}) == 5
    for row in rows:
        assert row["alphaXiv"] == f"https://www.alphaxiv.org/abs/{row['id']}"
        assert row["verified_use"].startswith("Full text")
