"""Verify the published evidence and key independent constructions."""
import ast
import json
import re
from struct import unpack
import zlib

import pytest

from custody import GATE, HERE, LANE, MIRROR, ROOT, custody, files, git
from hopf import local_action, tensor_stress
from reproduce import evaluate
from sewing import block_reversals, charged_symbolic
from spectral import arb_contours
from verdict import CHECKS, reduce


def result(name):
    return json.loads((HERE / "evidence" / f"{name}.json").read_bytes())


def test_custody_and_scope():
    assert custody() == result("custody")
    names = git("diff", "--name-only", GATE["baseline"], "HEAD").stdout.decode().splitlines()
    assert all(name.startswith((LANE + "/", MIRROR + "/")) for name in names)
    assert files(ROOT / LANE) == files(ROOT / MIRROR)


@pytest.mark.parametrize("word", ["ggg", "ggf", "gff", "fgfgf", "gfgfg"])
def test_sparse_associativity_and_fixed_weight_scaling(word):
    row = tensor_stress(word, 8)
    assert max(row["closure"], row["associator"], row.get("yang_baxter", 0)) < 1e-10
    lo, _ = local_action(word, 8194, (0,) * len(word))
    hi, analytical = local_action(word, 16386, (0,) * len(word))
    assert hi == pytest.approx(analytical, rel=1e-14, abs=0)
    assert hi / lo == pytest.approx(1/4, rel=1e-3)


@pytest.mark.parametrize("word, sign", [("ggg", 1), ("ggf", 1), ("gff", -1), ("fgfgf", -1), ("gfgfg", -1)])
def test_koszul_parenthesizations(word, sign):
    assert set(block_reversals(word)) == {sign}


def test_outgoing_boundary_counterexample():
    assert charged_symbolic()["norm_inherited_reversal"] == "-[5]_q/[3]_q"
    for row in result("sewing")["charged_through_line_stress"]:
        assert row["rank"] == row["inherited_ghosts"] == 1
        assert row["outgoing_sign_ghosts"] == 0


@pytest.mark.parametrize("area", GATE["areas"])
def test_arb_certificates(area):
    boxes, above, below = arb_contours(area)
    assert all(r["winding"] == 0 and r["minimum_halfplane_margin"] > 0 for r in boxes.values())
    assert above != below
    assert above == (area >= 256)


def test_lean_certificate_record():
    lean = result("lean")
    assert len(lean["theorems"]) == 12 and len(lean["mutations_rejected"]) == 10
    assert lean["imports"] == lean["warnings"] == lean["sorry"] == 0


def test_reducer_precedence():
    all_true = dict.fromkeys(CHECKS, True)
    flags = dict(central_counterexample=False, integrity_failure=False, material_amendment=False)
    assert reduce(all_true, **flags) == "VERIFIED_PASS"
    assert reduce(all_true, **(flags | {"material_amendment": True})) == "AMENDED"
    assert reduce(all_true, **(flags | {"central_counterexample": True})) == "REFUTED"
    assert reduce(all_true, **(flags | {"integrity_failure": True})) == "REFUTED"
    assert reduce({}, **flags) == "AMENDED"


def test_evidence_maps_to_frozen_label():
    names = ("custody", "hopf", "sewing", "area", "thermal", "spectral", "lean", "target_replay")
    final = evaluate({name: result(name) for name in names})
    assert final == result("verdict")
    assert final["label"] == "AMENDED"
    assert {k for k, value in final["checks"].items() if not value} == {"upstream_replay"}


def test_figure_formats():
    png = (HERE / "figures" / "scaling.png").read_bytes()
    assert png[:8] == b"\x89PNG\r\n\x1a\n"
    p = png.index(b"pHYs") + 4
    assert unpack(">IIB", png[p:p+9]) == (11811, 11811, 1)
    pdf = (HERE / "figures" / "scaling.pdf").read_bytes()
    fonts = {font.split(b"+")[-1] for font in re.findall(rb"/BaseFont\s*/([^\s/>]+)", pdf)}
    assert fonts == {b"ArialMT", b"Arial-BoldMT"}
    assert b"/Type3" not in pdf


def test_no_prior_lane_imports_or_deliverable_tokens():
    blocked = bytes((111, 114, 120))
    text_tokens = tuple(x.encode() for x in ("open" + "research", "swa" + "rm", "dele" + "gate",
                                            "orches" + "trat", "har" + "ness", "clau" + "de", "anthro" + "pic"))
    prior = ("wave42_", "wave43_", "common", "s1_b1_hopf", "s2_b1_sewing_area")
    for relative in files(HERE):
        path = HERE / relative
        assert path.suffix not in {".pyc", ".olean", ".ilean", ".log"}
        blob = path.read_bytes().lower()
        assert blocked not in blob, relative
        if path.suffix in {".md", ".py", ".lean", ".json", ".txt"}:
            assert not any(token in blob for token in text_tokens), relative
        if path.suffix == ".py":
            for node in ast.walk(ast.parse(path.read_text())):
                if isinstance(node, ast.ImportFrom):
                    assert not (node.module or "").startswith(prior)
                if isinstance(node, ast.Import):
                    assert all(not name.name.startswith(prior) for name in node.names)
        if path.suffix == ".pdf":
            for stream in re.findall(rb"\nstream\r?\n(.*?)\r?\nendstream", path.read_bytes(), re.S):
                try:
                    content = zlib.decompress(stream)
                except zlib.error:
                    continue
                assert blocked not in content.lower(), relative
