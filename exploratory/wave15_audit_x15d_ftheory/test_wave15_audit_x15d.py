from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
import json
import os
from pathlib import Path
import re
import subprocess

import numpy as np
import pytest

import chern_audit
import cone_audit
import geometry_audit
import low_energy_audit
import route_audit

HERE = Path(__file__).resolve().parent
LEAN = Path(os.getenv("AUDIT_LEAN",str(Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")))


@pytest.fixture(scope="session",autouse=True)
def clean_bytecode():
    yield
    for item in HERE.rglob("*.pyc"):
        item.unlink()
    for item in sorted(HERE.rglob("__pycache__"),reverse=True):
        if not any(item.iterdir()):
            item.rmdir()


@pytest.fixture(scope="session")
def results():
    def reject(value):
        raise ValueError(value)
    return json.loads((HERE/"audit_results.json").read_text(),parse_constant=reject)


def test_chern_and_anomaly(results):
    assert chern_audit.run()==results["chern"]
    assert results["chern"]["P2_anomaly"]["H_minus_V"]==273


def test_kmw_and_prime_five(results):
    kmw = geometry_audit.kmw()
    assert json.loads(json.dumps(kmw))==results["kmw"]
    assert kmw["N_D3"]==15
    assert kmw["pairing_half_det_mod5"]==3
    assert kmw["counts"][1]["D3_integral"]==kmw["counts"][2]["shifted_square_integral"]==0
    assert [["3/2","3/2","5","-5"],"-25/2","5",["10","-15","0","-55/2","25"]] in kmw["m5_interior_sign_witnesses"]


def test_exact_lattice_scan(results):
    scan = geometry_audit.scan()
    assert scan==results["scan"]
    assert (scan["row_count"],scan["unique_geometries"],scan["exact_lattice_consistent"])==(127,98,34)
    assert scan["unresolved"]==scan["tadpole_pass"]==0
    certified = [r for r in scan["rows"] if "exact_minimum" in r]
    assert len(certified)>=3
    assert max(Q(r["deficit"]) for r in certified)==-86
    assert {1200,3675}.issubset({Q(r["exact_minimum"]) for r in certified})
    missed, = [r for r in scan["rows"] if r["lattice"] and not r["in_track_lattice_box"]]
    assert missed["track_fixed_pivot_determinant"]==0
    assert Q(missed["continuous_lower_bound"])>Q(missed["chi_over_24"])


def test_triplet_and_route(results):
    assert geometry_audit.triplet_nef()==results["triplet_nef"]
    assert results["triplet_nef"]["orthogonal_pairs"]==60
    assert route_audit.run()==results["routes"]
    assert results["routes"]["P39_D3_available"]==22


def test_running():
    r = low_energy_audit.running()
    assert low_energy_audit.kinetic_split()["Delta_inverse_couplings"]=="2*m**2/(5*g_s)"
    assert r["M_GUT"]==pytest.approx(1.46825394e16,rel=1e-7)
    assert r["required_split"]==pytest.approx(-.1443239,abs=1e-6)
    assert r["alpha_s_required"]==pytest.approx(.1207671,abs=1e-6)
    assert r["dimension6_years"]==pytest.approx(8.40328e35,rel=1e-5)


def test_lvs():
    r = low_energy_audit.lvs()
    large = r["two_saxion_example"]
    assert large["volume"]==pytest.approx(4.05410e9,rel=1e-5)
    assert min(large["relative_hessian"])>0 and large["potential"]<0
    assert r["GUT_on_big_cycle"]["xi_hat_over_V"]==pytest.approx(.4057,abs=1e-5)
    assert r["unlifted_big_axion_in_potential"]
    assert large["estimated_M_KK"]/large["M_s"]<.03
    assert large["KK_gap_rescaling_of_flat_string_g0"]==pytest.approx(1/large["volume"])


@pytest.fixture(scope="module")
def kernel():
    spec = spec_from_file_location("audit_pinned_kernel",cone_audit.KERNEL)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("R",[6,8])
def test_replay_tree_and_exclusions(results,kernel,R):
    r, = [e for e in results["cone"]["finite_cones"] if e["R"]==R]
    ctx = kernel.build_context(mode=kernel.MODE_COUPLED,R=R,p_max_f=r["p_max"],p_ir_f=r["p_ir"],
                               n_m2=r["n_m2"],n_b=r["n_b"],j_max_discrete=r["j_max"])
    eq = kernel.equilibrate_system(ctx)
    rows = np.concatenate([eq[k] for k in ("M_sc_s","M_0p_s","M_4p_s")])
    w = np.zeros(len(rows))
    for i,weight in r["phase_tree"]["nonzero_diagonal_weights"]:
        w[i] = weight
    assert min(w)>=0
    assert np.max(np.abs(w@rows-eq["v_pole_s"]-results["cone"]["wilson"]["g0"]*eq["v_g0_s"]))<1e-6
    for label in ("-3","3","g0"):
        c = r["certificates"][label]
        replay = cone_audit.verify_integer_dual(ctx,c["integer_dual"],tuple(map(Q,c["g0_interval"])),c["a3"])
        assert replay==c
    assert Q(r["certificates"]["g0"]["g0_slope"])<0
    c = r["certificates"]["3"]
    with pytest.raises(AssertionError):
        cone_audit.verify_integer_dual(ctx,[-v for v in c["integer_dual"]],tuple(map(Q,c["g0_interval"])),3)


def invoke_lean(source):
    return subprocess.run([str(LEAN),"-DwarningAsError=true",str(source)],capture_output=True,text=True,check=False)


def test_lean_clean_and_axioms():
    v = subprocess.run([str(LEAN),"--version"],capture_output=True,text=True,check=True)
    assert "version 4.36.0" in v.stdout
    source = HERE/"lean"/"Audit.lean"
    assert source.read_text().splitlines()[0]=="import Init"
    assert not re.search(r"\b(sorry|native_decide)\b",source.read_text())
    result = invoke_lean(source)
    assert result.returncode==0, result.stdout+result.stderr
    assert "warning:" not in result.stdout+result.stderr
    seen = set()
    for deps in re.findall(r"depends on axioms: \[([^\]]+)\]",result.stdout):
        seen.update(deps.split(", "))
    assert seen.issubset({"propext","Classical.choice","Quot.sound"})


@pytest.mark.parametrize(("old","new"),[
    ("5 ∣ 12 * m * m","5 ∣ 10 * m * m"),
    ("225 - 5 * twiceUX - 12 * m * m","225 - 5 * twiceUX - 10 * m * m"),
    ("= -150 := by decide","= -149 := by decide"),
])
def test_live_lean_mutations(tmp_path,old,new):
    source = (HERE/"lean"/"Audit.lean").read_text()
    assert old in source
    mutant = tmp_path/"Mutated.lean"
    mutant.write_text(source.replace(old,new,1))
    result = invoke_lean(mutant)
    assert result.returncode!=0
    assert "error:" in result.stdout+result.stderr
