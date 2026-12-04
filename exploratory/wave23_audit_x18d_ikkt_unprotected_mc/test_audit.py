import copy
import csv
import json
import re
import subprocess

import numpy as np
import pytest

from lean_verify import check
from reanalysis import HERE, independent_results, ips, localization, stable_intervals, su2_target
from sampler import Model, phase_skew, spin_matrices, verlet, weyl, zgetrf
from verdict import REQUIRED, findings_by_id, handoff, route


def strict_json(path):
    def reject(value):
        raise ValueError(value)
    return json.loads(path.read_text(),parse_constant=reject)


def fields(value, prefix=()):
    if isinstance(value, dict) and value:
        for key, child in value.items():
            yield from fields(child, (*prefix,key))
    elif isinstance(value, list) and value:
        for index, child in enumerate(value):
            yield from fields(child, (*prefix,index))
    else:
        yield prefix


def mutated(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, (int, float)):
        return value+1
    if isinstance(value, str):
        return value+" changed"
    if isinstance(value, list):
        return [1]
    if isinstance(value, dict):
        return {"changed":1}
    return 0


def validate(value):
    assert value == handoff()


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for path in sorted(HERE.rglob("__pycache__"), key=lambda p:len(p.parts), reverse=True):
        if not list(path.iterdir()):
            path.rmdir()


HANDOFF = strict_json(HERE/"wave24_handoff.json")


@pytest.mark.parametrize("path", list(fields(HANDOFF)), ids=lambda p:".".join(map(str,p)))
def test_every_handoff_leaf(path):
    modified = copy.deepcopy(HANDOFF)
    node = modified
    for key in path[:-1]:
        node = node[key]
    key = path[-1]
    node[key] = mutated(node[key])
    with pytest.raises(AssertionError):
        validate(modified)


def test_live_handoff_and_grade_mutation():
    validate(HANDOFF)
    grades = findings_by_id()
    ready = {**grades, **dict.fromkeys(REQUIRED, "VERIFIED_PASS")}
    assert route(ready) == "PASS"
    assert route({**ready, "A01":"OPEN"}) == "HOLD"
    assert route({**ready, **dict.fromkeys(("V1","V2","V3"), "CRITICAL")}) == "KILL"
    assert route(grades) == "HOLD"
    assert route({**grades, "A01":"VERIFIED_PASS"}) == "PASS"


def test_determinant_phase_clifford_and_reflection():
    g = weyl()
    ident = np.eye(16)
    for i, a in enumerate(g):
        for j, b in enumerate(g):
            np.testing.assert_allclose(a@b.conj()+b@a.conj(), 2*ident*(i==j), atol=1e-15)
    model = Model(3,4.2)
    x = model.initial(3,np.random.default_rng(23))
    state = model.evaluate(x)
    kernel = state[2]
    assert np.max(np.abs(kernel+kernel.T)) < 2e-15
    lu, piv, status = zgetrf(kernel)
    assert status == 0
    ld = lu.diagonal()
    det_phase = np.prod(ld/np.abs(ld))*(-1)**np.count_nonzero(piv!=np.arange(len(piv)))
    assert phase_skew(kernel)**2 == pytest.approx(det_phase,abs=1e-12)
    x[-1] *= -1
    reflected = model.evaluate(x)
    assert state[0] == pytest.approx(reflected[0])
    assert phase_skew(reflected[2]) == pytest.approx(phase_skew(kernel).conjugate())


def test_force_and_integrator_and_classical_saddle():
    model = Model(3,8)
    rng = np.random.default_rng(12)
    x = model.initial(2,rng)
    direction = rng.normal(size=x.shape)
    p = rng.normal(size=x.shape)
    a = model.evaluate(x)
    h = 1e-5
    fd = (model.evaluate(x+h*direction)[0]-model.evaluate(x-h*direction)[0])/(2*h)
    assert np.sum(a[1]*direction) == pytest.approx(fd,abs=1e-6)
    y, q, b = verlet(model,x,p,a,.06,12)
    reverse_x, reverse_p, _ = verlet(model,y,-q,b,.06,12)
    np.testing.assert_allclose(reverse_x, x, atol=1e-11)
    np.testing.assert_allclose(reverse_p, -p, atol=1e-11)
    ls = spin_matrices(3)
    coords = np.einsum("aij,mji->ma",model.basis,3*ls).real
    xx = np.concatenate([coords,np.zeros((7,model.d))])
    adjoint = (xx@model.flat).reshape(10,model.d,model.d)
    action, grad = model.boson(xx,adjoint)
    assert np.linalg.norm(grad) < 1e-12
    assert (coords**2).sum()/3 == pytest.approx(18)
    assert action.sum() == pytest.approx(-27)
    laplacian = -np.sum((adjoint[:3]/3)@(adjoint[:3]/3), axis=0)
    np.testing.assert_allclose(np.linalg.eigvalsh(laplacian), [2]*3+[6]*5, atol=1e-12)
    assert np.trace(np.linalg.inv((3/8)**2*laplacian + np.eye(8)/32)) == pytest.approx(536/35)


def test_reanalysis_and_protected_targets():
    loc = localization()
    reference = (("3:2",-8.46128485904),("3:4.2",2.36040006537),
                 ("3:8",17.9999999852),("4:4.2",10.7867059753),("4:8",45))
    for key, val in reference:
        assert loc[key]["mean"] == pytest.approx(val, abs=1e-9)
    assert su2_target(2) == pytest.approx(-4.48356198110)
    assert su2_target(4.2) == pytest.approx(-.00514835481)
    archive = strict_json(HERE/"archive_results.json")
    assert archive["n_runs"] == 50
    assert len(archive["d32"]) == 2
    assert all(archive["runs"][key]["role"]=="sector_start" for key in archive["d32"])
    assert archive["sector_starts"]["d2_a_N3_om8_triv_s1029"]["runs_over_X3_10"] == [[7297,20000]]
    macros = (("2",-8.22544, .13312),("4.2",2.350915,.082818),("8",17.977038,.029937))
    for omega, mean, se in macros:
        item = archive["results"][omega]["combined"]["gate"]
        assert item["mean"] == pytest.approx(mean, abs=2e-5)
        assert item["se"] == pytest.approx(se, abs=2e-5)
        assert abs(item["z_target"]) <= 2
    assert max(abs(result["gate"]["z_target"]) for result in archive["validation"].values()) < 1.6


def test_raw_chain_replay():
    committed = strict_json(HERE/"independent_results.json")
    actual = independent_results(HERE/"chains")
    assert actual == committed
    assert len(actual["chains"]) == 7
    assert len(actual["pool_4p2"]) > 5
    assert sum(result["cpu_seconds"] for result in actual["chains"].values()) < 16*3600
    assert all(len(result["rows_sha256"]) == 64 for result in actual["chains"].values())
    a = strict_json(HERE/"archive_results.json")["results"]
    for omega, independent in (("4.2",actual["pool_4p2"]), ("8",actual["chains"]["o81.npz"]["estimates"])):
        for name in ("X3","X10","gate"):
            reference = a[omega]["combined"][name]
            estimate = independent[name]
            assert abs(estimate["mean"]-reference["mean"]) < 2*np.hypot(estimate["se"],reference["se"])
    for trace in ("X3","X10"):
        value = actual["pool_4p2"][trace]
        assert value["se"]/abs(value["mean"]) <= .04
    assert not actual["chains"]["o82.npz"]["irrep_proxy_ranges"] or (
        actual["chains"]["o82.npz"]["irrep_proxy_ranges"][0][0] > 3000)
    near_zero = actual["chains"]["o83.npz"]
    assert near_zero["irrep_proxy_ranges"][0][0] == 12047
    settled = near_zero["marker_after"]["gate"]
    assert abs(settled["mean"]-18) < 2*settled["se"]
    fs21 = actual["chains"]["o82.npz"]
    assert fs21["irrep_proxy_ranges"][0][0] == 18412
    assert all(chain["n"]==24000 for chain in (near_zero,fs21))
    assert strict_json(HERE/"replay_verification.json")["numeric_rows_match"]


def test_acf_detects_slow_process_and_mutation():
    rng = np.random.default_rng(198)
    white = rng.normal(size=8000)
    correlated = white.copy()
    for t in range(1,len(correlated)):
        correlated[t] += .8*correlated[t-1]
    assert ips(white)[1] < 1
    assert 3 < ips(correlated)[1] < 7


def test_short_casimir_recrossings_are_not_sustained():
    marker = np.repeat([False,True,False,True,False], [22,40,3,31,20])
    assert stable_intervals(marker) == [[23,96]]


def test_literature_sensitivity():
    fig = strict_json(HERE/"figure8.json")
    assert fig["points"]["2"][1]["trace"] == pytest.approx(13.359,abs=.002)
    spread = fig["interpolation_4p2"]["X10"]
    assert spread["log_x_log_y"] < spread["linear_x_log_y"] < spread["linear_x_linear_y"]
    assert spread["linear_x_linear_y"]/spread["log_x_log_y"] > 1.09


def test_live_lean_and_producer_replay():
    assert check(HERE/"Audit.lean") == strict_json(HERE/"lean_results.json")
    producer = strict_json(HERE/"producer_checks.json")
    assert producer["pytest_exit"] == 0 and "39 passed" in producer["pytest_summary"]
    assert producer["lean_theorems"] == 8 and producer["lean_axioms_allowed"]
    assert len(producer["lean_mutations"]) == 5 and all(producer["lean_mutations"].values())
    assert producer["handoff_serialized_leaves"] == 156
    assert producer["recommendation_function_unchanged_from_811583e"]


def test_hygiene_and_decisions():
    report = (HERE/"report.md").read_text()
    assert report.rfind("## Honest Open Limits") == report.rfind("## ")
    assert "Core Link 2" in report and "certified" in report.lower()
    marker = bytes((111,114,120))
    tracked = subprocess.check_output(["git","ls-files","-z","--","."],cwd=HERE)
    messages = subprocess.check_output(["git","log","--format=%B","35f67a9..HEAD"],cwd=HERE)
    assert marker not in messages.lower()
    for rel in tracked.decode().split("\0"):
        if not rel:
            continue
        p = HERE/rel
        assert marker not in rel.lower().encode()
        assert marker not in p.read_bytes().lower(), p
        if p.suffix in {".json",".py",".md",".tsv",".lean",".sh",".txt"}:
            body = p.read_bytes()
            assert marker not in body.lower(), p
            assert re.search(rb"[\x00-\x08\x0b-\x1f\x7f]",body) is None, p
        if p.suffix == ".json":
            strict_json(p)
        assert p.suffix not in {".pdf",".png",".pyc"}
    with (HERE/"decisions.tsv").open() as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    assert len(rows)==len({r["id"] for r in rows})==len({r["method"] for r in rows})
    assert findings_by_id()
