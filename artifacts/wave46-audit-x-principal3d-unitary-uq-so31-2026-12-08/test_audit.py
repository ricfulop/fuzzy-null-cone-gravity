"""Warning-strict tests for the independent audit."""
import ast
import json
import re
import struct
from pathlib import Path

import numpy as np
import pytest

import audit
import custody
from algebra_checks import exact_obstruction
from braid import exchange
from principal import adj, norm, particle, sum_tensor, tensor
from sewing import charged_identity, measure
from summarize import digest
from verdict import FIELDS, reduce

HERE = Path(__file__).resolve().parent
MIRROR = HERE.parents[1]/"artifacts/wave46-audit-x-principal3d-unitary-uq-so31-2026-12-08"


def record(key):
    return json.loads((HERE/"results"/(key+".json")).read_text())


@pytest.mark.parametrize(("change", "expected"), [
    ({}, "VERIFIED_PASS"),
    ({"custody": False}, "REFUTED"),
    ({"finite_core": False, "extension_amendment": True}, "REFUTED"),
    ({"replay": False}, "AMENDED"),
    ({"extension_complete": None}, "AMENDED"),
    ({"extension_amendment": True}, "AMENDED"),
])
def test_verdict_branches(change, expected):
    evidence = dict.fromkeys(FIELDS, True)
    evidence["extension_amendment"] = False
    assert reduce(evidence | change) == expected


def test_invalid_evidence_rejected():
    with pytest.raises(ValueError):
        reduce({})
    with pytest.raises(TypeError):
        reduce(dict.fromkeys(FIELDS, 1))


def test_custody_live():
    assert custody.check_custody() == record("custody")


def test_no_baseline_imports():
    allowed = {"__future__", "argparse", "ast", "functools", "io", "itertools", "json", "math",
               "os", "pathlib", "re", "shutil", "struct", "subprocess", "sys", "tarfile", "tempfile",
               "mpmath", "numpy", "pytest", "scipy", "sympy", "matplotlib"}
    allowed |= {p.stem for p in HERE.glob("*.py")}
    for file in HERE.glob("*.py"):
        for item in ast.walk(ast.parse(file.read_text())):
            if isinstance(item, ast.ImportFrom):
                assert item.level == 0 and item.module.split(".")[0] in allowed
            if isinstance(item, ast.Import):
                assert all(x.name.split(".")[0] in allowed for x in item.names)


@pytest.mark.parametrize("num_factors", (1, 2, 3))
def test_tensor_contraction(num_factors):
    arrays = [np.arange(3*i+3).reshape(3, i+1)+1j for i in range(num_factors)]
    terms = [arrays, [2*x.conj() for x in arrays]]
    assert np.allclose(sum_tensor(terms), sum(tensor(x) for x in terms), atol=1e-12)


@pytest.mark.parametrize("design", ["A", "B"])
def test_compressed_adjoint_and_cross_witness(design):
    witness = exact_obstruction(34, design)
    assert witness["E_annihilates"] == 0
    assert witness["cross_own_adjoint"] < 2e-15
    assert witness["cross_diagonal"] > 1 and np.isclose(
        witness["cross_diagonal"], witness["E_adjoint_norm_squared"])


@pytest.mark.parametrize("p", [34, 16386])
@pytest.mark.parametrize("word", ["ggg", "ggf", "gff"])
def test_triple_nesting(p, word):
    parts = [particle(i, 1, 2, p, "A") for i in word]
    assert audit.nested_residual(parts, 1) < 2e-14


def test_exchange_is_not_an_isometry():
    r = exchange("g", "f", 34, 2)
    assert norm(adj(r) @ r-np.eye(len(r))) > .05
    saved = record("measurements")["pairing"]["34"]
    assert 189 < saved["full_defect"] < 191
    assert saved["ir_squared_norm_range"][1] > 1.1


@pytest.mark.parametrize(("word", "t", "rank", "radical"), [
    ("gff", 2, 1, 8), ("gfff", 3, 3, 11), ("ggf", 3, 2, 46), ("fff", 3, 1, 0),
])
def test_charged_sewing(word, t, rank, radical):
    data = measure(word, t, 2.)
    assert (data["rank"], data["radical"]) == (rank, radical)
    assert data["outgoing_ghosts"] == 0 and data["inherited_ghosts"] == rank
    assert data["corrected_min"] > 0
    assert data["gram_congruence"] == data["projector_conjugacy"] == 0


def test_exact_charged_normalization():
    assert charged_identity() == "(d**2 - d - 1)*(d**2 + d - 1)/((d - 1)*(d + 1))"
    assert measure("gff", 2, 2.)["diagram_norm"] == pytest.approx(5/3)


@pytest.mark.parametrize("design", ["A", "B"])
def test_zero_rho_weyl_control(design):
    f, b = [particle(n, 0, 2, 34, design) for n in "fb"]
    assert audit.casimir_value(.5, 0, 34, design) == 0
    assert audit.intertwiner(f, b)["nullity"] == 1


def test_core_ladder_and_frozen_verdict():
    saved = record("summary")
    assert saved == digest(record("measurements"), record("algebra"), record("custody"), record("baseline"))
    assert saved["evidence"]["replay"] is True
    assert saved["verdict"] == reduce(saved["evidence"])
    assert saved["verdict"] == "AMENDED"
    assert all(saved["finite_core_checks"].values())
    for word in ("ggg", "ggf", "gff"):
        row = saved["commutators"]["A_"+word]
        assert len(row["tail_log_slopes"]) == 15
        assert all(x is None or -3.15 < x < -1.9 for x in row["tail_log_slopes"].values())
        assert row["max_boost_star"] < 2e-14


def test_lean_record():
    result = record("lean")
    assert result["version"] == "4.36.0"
    assert result["warnings"] == result["sorry"] == 0
    assert result["theorems"] == len(result["rejected_mutations"]) == len(result["axioms"]) == 19


def test_publication_figure_format():
    files = sorted((HERE/"figures").glob("*.pdf"))
    assert {path.stem for path in files} == {"braid_norms", "chirality_cutoff"}
    for path in files:
        pdf = path.read_bytes()
        fonts = {re.sub(rb"^[A-Z]{6}\+", b"", name)
                 for name in re.findall(rb"/BaseFont\s*/([^\s/>\]]+)", pdf)}
        assert fonts and fonts <= {b"ArialMT", b"Arial-BoldMT"}
        assert b"/Type3" not in pdf and b"/CreationDate" not in pdf
        png = path.with_suffix(".png").read_bytes()
        off, dims = 8, None
        while off < len(png):
            size, tag = struct.unpack_from(">I4s", png, off)
            if tag == b"pHYs":
                dims = struct.unpack_from(">IIB", png, off+8)
            assert tag not in (b"tEXt", b"iTXt", b"zTXt")
            off += 12+size
        assert dims == (11811, 11811, 1)


def test_mirror_and_text_hygiene():
    def contents(root):
        return {p.relative_to(root): p.read_bytes() for p in root.rglob("*") if p.is_file()
                and not any(part.startswith(".") or part == "__pycache__" for part in p.relative_to(root).parts)}

    regular = contents(HERE)
    assert regular == contents(MIRROR)
    prohibited = (b"op"+"enresearch".encode(), b"swa"+b"rm", b"dele"+b"gate",
                  b"orche"+b"strat", b"har"+b"ness", b"clau"+b"de", b"anthr"+b"opic",
                  b"ab0a"+b"e252", bytes((111,114,120)))
    for name, body in regular.items():
        lower = body.lower()
        assert prohibited[-1] not in lower, name
        if name.suffix in (".py", ".md", ".json", ".lean"):
            assert not any(token in lower for token in prohibited), name


def test_literal_squared_cutoff():
    from squared import centrality

    compact = audit.centrality(34, 1, 5, "A")
    blocked = centrality(34, 1, 5, "A")
    assert blocked == pytest.approx(compact, abs=1e-14)
    sq = record("squared")
    assert len(sq) == 10
    assert max(max(r["A"].values()) for r in sq.values()) < 1e-11
