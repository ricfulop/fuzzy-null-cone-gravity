"""Test frozen judgment, exact controls and stored reproduction evidence."""
import json
from pathlib import Path

import pytest

from reproduce import HERE, RECORDS, COMPUTED
from verdict import ESSENTIAL, GATE, decide

import custody
import evaluate
import mirror
import slab


@pytest.fixture(scope="module")
def records():
    return {r:json.loads((HERE/"results"/f"{r}.json").read_text()) for r in RECORDS}


@pytest.mark.parametrize("criterion",GATE["rules"])
def test_frozen_false_inputs(criterion):
    inputs = dict.fromkeys(GATE["rules"],True)
    assert decide(inputs)=="VERIFIED_PASS"
    inputs[criterion] = False
    assert decide(inputs)==("REFUTED" if criterion in ESSENTIAL else "AMENDED")


@pytest.mark.parametrize("bad_value",[None,1,0,"true"])
def test_non_boolean_input_fails_closed(bad_value):
    inputs = dict.fromkeys(GATE["rules"],True)
    inputs["first_sweep_gate"] = bad_value
    with pytest.raises(ValueError):
        decide(inputs)


def test_missing_keys_fail_closed():
    with pytest.raises(ValueError):
        decide({})


def test_extra_keys_fail_closed():
    inputs = dict.fromkeys(GATE["rules"],True)
    inputs["invented"] = True
    with pytest.raises(ValueError):
        decide(inputs)


def test_exact_wedge_and_degree():
    v,t,sextic = mirror.vertices()
    assert v[0,1] == v[1,0]
    assert len(t)==576
    assert evaluate.invariant(mirror.invariance(t))
    assert evaluate.invariant(mirror.invariance(sextic))
    assert mirror.degree_bounds()==(6,12)
    assert mirror.bilinear_count()=={"checked":2256,"sector_preserving":0}


def test_exact_local_norms():
    data = mirror.norm_squares(mirror.vertices()[0])
    assert [x["bound"] for x in data.values()]==[48,24,24,48]
    assert all(x["negative_index"]==0 and x["constant_vector_witness"] for x in data.values())


@pytest.mark.parametrize("width",range(2,6))
def test_slab_gauss_reduction(width):
    matrix,rounded,matter,labels,scale,checks = slab.construct(width)
    assert len(matter)==(8*width)*(8*width-1)//2
    assert len({k for group in labels.values() for k in group})==matrix.shape[0]
    assert matrix.shape[0]==len(matter)*(1<<width)
    assert (matrix-matrix.T).nnz==0 and (rounded-rounded.T).nnz==0
    assert scale>0 and checks>0


def test_live_and_frozen_custody(records):
    static = custody.static()
    live = custody.check_live(Path(HERE)/"results/target")
    assert static["pass"] and static["target_files"]==25
    assert live == records["custody"]["target_live"]


def test_recompute_frozen_flags(records):
    flags = evaluate.score(records["custody"],records["custody"]["target_live"],
                           records["mechanism_1a"],records["mechanism_1b"])
    assert flags==records["verdict"]["evidence"]
    assert decide(flags)==records["verdict"]["frozen_verdict"]


def test_live_independent_lean():
    import lean_verify
    checked = lean_verify.audit()
    assert checked==json.loads((HERE/"results/lean.json").read_text())
    assert checked["warnings"]==checked["sorry"]==0
    assert checked["theorems"]==checked["mutations_killed"]


@pytest.mark.parametrize("name",COMPUTED)
def test_artifacts_exist(name):
    assert (HERE/name).stat().st_size>0


def test_live_ulp_reconstruction():
    import rounding
    record = json.loads((HERE/"results/input_rounding.json").read_text())
    assert rounding.audit()==record
    assert [r["differing_entries"] for r in record]==[0,99840]
    assert record[1]["difference_in_ulp"]==1
    assert all(r["single_rounding_differing_entries"]==0 for r in record)


@pytest.mark.parametrize("stem",["mirror-gap-and-ward","slab-gap-and-solvers"])
def test_publication_exports(stem):
    import subprocess
    from PIL import Image

    with Image.open(HERE/"figures"/f"{stem}.png") as image:
        assert all(abs(dpi-300)<0.01 for dpi in image.info["dpi"])
    table = subprocess.check_output(["pdffonts",str(HERE/"figures"/f"{stem}.pdf")],text=True)
    rows = [line.split() for line in table.splitlines()[2:] if line.strip()]
    assert {row[0].split("+")[-1] for row in rows}=={"ArialMT"}
    assert all(row[-5]=="yes" for row in rows)


def test_width5_identical_input_replication():
    tested = json.loads((HERE/"results/width5_single_rounding.json").read_text())
    archived_b = custody.archived("mechanism_1b")
    expected = {"scipy_default":archived_b["mrrr_solver_diagnostic"][-1],
                "numpy":archived_b["designs"]["stabilized"][-1]}
    assert tested["width"]==5
    for solver,row in expected.items():
        diagnostics = tested["full_block_maxima"][solver]
        assert diagnostics["unitarity_entry"]==pytest.approx(row["unitarity_entry_max"],abs=5e-16)
        assert diagnostics["orthogonality_entry"]==pytest.approx(row["eigenvector_orthogonality_max"],abs=5e-16)
