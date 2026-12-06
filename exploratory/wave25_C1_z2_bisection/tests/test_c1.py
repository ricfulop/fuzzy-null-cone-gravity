"""Lane C1 tests: run with  python3 -B -m pytest -p no:cacheprovider -W error tests/"""
import copy
import glob
import json
import os
import shutil
import subprocess
import sys
from fractions import Fraction as Fr

import pytest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

import handoff_check  # noqa: E402
import p4_global  # noqa: E402
import p4b_yukawa  # noqa: E402
import p5_c1_flux  # noqa: E402
import p5_local_charts  # noqa: E402

LEAN = os.path.expanduser("~/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
LEAN_FILE = os.path.join(HERE, "lean", "C1Certificate.lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


@pytest.fixture(autouse=True)
def no_bytecode():
    yield
    for d in glob.glob(os.path.join(HERE, "**", "__pycache__"), recursive=True):
        shutil.rmtree(d, ignore_errors=True)
    for f in glob.glob(os.path.join(HERE, "**", "*.pyc"), recursive=True):
        os.remove(f)


def load(name):
    def bad(x):
        raise ValueError(x)
    with open(os.path.join(HERE, name)) as fh:
        return json.loads(fh.read(), parse_constant=bad)


def test_all_json_strict():
    names = [os.path.basename(p) for p in glob.glob(os.path.join(HERE, "*.json"))]
    assert len(names) >= 10
    for n in names:
        load(n)


def test_p4_p4b_recompute():
    assert p4_global.run() == load("p4_results.json")
    assert p4b_yukawa.run() == load("p4b_results.json")


def test_local_numbers_and_anomaly():
    b = p5_c1_flux.bil
    assert (b(p5_c1_flux.E_HA, p5_c1_flux.E_10B), b(p5_c1_flux.E_HA, p5_c1_flux.E_MA)) == (Fr(3, 5), Fr(1, 5))
    assert -2 + b(p5_c1_flux.E_HA, p5_c1_flux.E_HA) == Fr(-6, 5)
    assert 1 * b(p5_c1_flux.E_HA, p5_c1_flux.E_10B) == 3 * b(p5_c1_flux.E_HA, p5_c1_flux.E_MA)


def test_local_charts_recompute():
    r = p5_local_charts.run()
    assert r == load("p5_local_charts_results.json")
    assert r["node_n_f"] == "-6/5" and r["E2C1_dot_HaC2"] == p5_c1_flux.E_HA[1]


def test_mutation_wrong_10_weight_breaks_anomaly_identity():
    b = p5_c1_flux.bil
    wrong = (0, 1, 0, 0)  # the 10a weight read with the wrong orientation
    assert 1 * b(p5_c1_flux.E_HA, wrong) != 3 * b(p5_c1_flux.E_HA, p5_c1_flux.E_MA)


def solve_from_committed(node=Fr(-6, 5)):
    ch = load("p5_chirality_results.json")
    tab = [{k: Fr(v) for k, v in r.items() if k in ("10", "5barM", "5barH_C1", "5barH_C2")}
           for r in ch["chirality_basis"]]
    G2 = [[Fr(x) for x in r] for r in ch["gram_basis"]]
    Y12 = 6 * node
    Y11 = -Y12  # chi_{C1}(A(C_H)) = 0 (engine-verified, p5_c1_flux_results.json)
    chiA = {"10": Fr(3, 5), "5barH_C1": -Y11, "5barH_C2": -Y12, "5barM": Fr(3, 5)}
    keys = ("10", "5barH_C1", "5barH_C2")
    x, y, al = p5_c1_flux.solve3([[tab[0][k], tab[1][k], chiA[k]] for k in keys], [Fr(3), Fr(0), Fr(0)])
    VA = [-r["5barH_C1"] for r in tab]
    GG = (x * x * G2[0][0] + 2 * x * y * G2[0][1] + y * y * G2[1][1]
          + 2 * al * (x * VA[0] + y * VA[1]) + al * al * Y11)
    chiM = x * tab[0]["5barM"] + y * tab[1]["5barM"] + al * chiA["5barM"]
    return x, y, al, GG, chiM


def test_solution_matches_committed():
    c1 = load("p5_c1_flux_results.json")
    assert load("p5_chirality_results.json")["vertical_no_go"] is True
    x, y, al, GG, chiM = solve_from_committed()
    s = c1["solution"]
    assert (str(x), str(y), str(al), str(GG), chiM) == (s["x"], s["y"], s["alpha"], s["G4_squared_algebraic"], 3)
    nd3 = Fr(549, 4) - GG / 2
    assert nd3.denominator == 4492
    for k in range(0, 25):
        assert (nd3 - Fr(6, 5) * k * k).denominator != 1
        assert (nd3 - 30 * k * k).denominator != 1


def test_mutation_node_number_changes_solution():
    _, _, al, GG, _ = solve_from_committed(node=Fr(-1, 5))
    assert (al, GG) != (Fr(-65, 1123), Fr(2340, 1123))


def test_vertical_no_go_det():
    ch = load("p5_chirality_results.json")
    r = [{k: Fr(v) for k, v in row.items() if k.startswith("5barH_C")} for row in ch["chirality_basis"]]
    det = r[0]["5barH_C1"] * r[1]["5barH_C2"] - r[1]["5barH_C1"] * r[0]["5barH_C2"]
    assert det == Fr(-78, 25) and str(det) == ch["det_higgs_component_map"]
    for row in ch["chirality_basis"]:
        assert row["anomaly"] == "0"


def test_handoff_valid_and_every_leaf_tamper_caught():
    h = load("handoff.json")
    assert handoff_check.validate(h)
    leaves = []

    def walk(o, path):
        if isinstance(o, dict):
            for k, v in o.items():
                walk(v, path + [k])
        elif isinstance(o, list):
            for i, v in enumerate(o):
                walk(v, path + [i])
            if not o:
                leaves.append(path)
        else:
            leaves.append(path)
    walk(h, [])
    assert len(leaves) >= 40
    for path in leaves:
        t = copy.deepcopy(h)
        ref = t
        for p in path[:-1]:
            ref = ref[p]
        key = path[-1] if path else None
        v = ref[key]
        if isinstance(v, bool):
            ref[key] = not v
        elif isinstance(v, (int, float)):
            ref[key] = v + 1
        elif isinstance(v, str):
            ref[key] = v + "x"
        elif isinstance(v, list):
            ref[key] = ["tampered"]
        else:
            ref[key] = "tampered"
        assert not handoff_check.validate(t), path


def lean_output(path):
    names = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("theorem "):
                names.append(line.split()[1])
    probe = path + ".probe.lean"
    with open(path) as fh, open(probe, "w") as out:
        out.write(fh.read())
        for n in names:
            out.write(f"\n#print axioms {n}\n")
    try:
        r = subprocess.run([LEAN, probe], capture_output=True, text=True)
    finally:
        os.remove(probe)
    return r, names


def test_lean_certificate_clean():
    with open(LEAN_FILE) as fh:
        src = fh.read()
    assert "import" not in src.split("-/", 1)[1] and "sorry" not in src and "native_decide" not in src
    r, names = lean_output(LEAN_FILE)
    assert r.returncode == 0, r.stdout + r.stderr
    assert len(names) >= 15
    assert "warning" not in (r.stdout + r.stderr).lower()
    for line in r.stdout.splitlines():
        if "depends on axioms" in line:
            ax = set(line.split("[", 1)[1].rstrip("]").replace(" ", "").split(","))
            assert ax <= ALLOWED_AXIOMS, line


MUTATIONS = [
    ("(330 * 330 * 52", "(331 * 330 * 52"),
    ("= 20214 := by", "= 20215 := by"),
    ("-10 + bil5 eHa eHa = -6", "-10 + bil5 eHa eHa = -5"),
    ("¬ ((4492 : Int) ∣ 611847)", "¬ ((4492 : Int) ∣ 611847 * 4492)"),
    ("dot2 C1 C2 = 6", "dot2 C1 C2 = 7"),
]


@pytest.mark.parametrize("old,new", MUTATIONS)
def test_lean_mutations_fail(old, new, tmp_path):
    with open(LEAN_FILE) as fh:
        src = fh.read()
    assert src.count(old) == 1
    mpath = str(tmp_path / "Mut.lean")
    with open(mpath, "w") as fh:
        fh.write(src.replace(old, new))
    r = subprocess.run([LEAN, mpath], capture_output=True, text=True)
    assert r.returncode != 0
