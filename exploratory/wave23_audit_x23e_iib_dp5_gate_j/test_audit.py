"""Tests for the X23E audit: live recomputation, headline numbers, handoff mutations, Lean, hygiene."""
import copy
import json
import re
import subprocess
import tempfile
from pathlib import Path

import pytest

import control_audit
import e3_audit
import pfv_budget
import reproduce
import solver_audit
from audit_common import BASE_COMMIT, HERE, OUT, load

LEAN = reproduce.LEAN
LEAN_ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
LEAN_MUTATIONS = [
    ("theorem rootCount : roots.length = 24", "theorem rootCount : roots.length = 23", "rootCount"),
    ("classSize [0, 0, 0, 0] = 0", "classSize [0, 0, 0, 0] = 1", "rootClasses"),
    ("chiTwice (lift y) == 0 &&", "chiTwice (lift y) == 2 &&", "rootsOnS"),
    ("theorem stretchBelow : 1100 *", "theorem stretchBelow : 1101 *", "stretchBelow"),
    ("(0,0,2,16)", "(0,0,2,17)", "controlMain"),          # kappa_111 is dead here (M^1 = 0); kappa_113 is live
    ("-(dotL mAlt kAlt) = 85", "-(dotL mAlt kAlt) = 83", "controlAlt"),
]
BANNED = chr(111) + chr(114) + chr(120)


def canonical(data):
    return json.dumps(data, allow_nan=False, sort_keys=True)


def strict_load(path):
    def reject(token):
        raise ValueError(f"non-RFC-8259 constant {token}")
    with open(path, encoding="utf-8") as handle:
        return json.load(handle, parse_constant=reject)


@pytest.fixture(scope="module")
def live():
    e3, control, solver, budget, replay = reproduce.build()
    return {"e3": e3, "control": control, "solver": solver, "budget": budget, "replay": replay}


@pytest.fixture(scope="module")
def live_handoff(live):
    return json.loads(canonical(reproduce.handoff(live["e3"], live["control"], live["solver"],
                                                  live["budget"], live["replay"])))


def check_handoff(data, expected):
    assert canonical(data) == canonical(expected)


# ---------------------------------------------------------------- recomputation and headline numbers
def test_outputs_match_live(live):
    for name in ("e3", "control", "pfv_budget"):
        key = "budget" if name == "pfv_budget" else name
        assert canonical(reproduce.sig(strict_load(OUT / f"{name}.json"))) == canonical(reproduce.sig(live[key]))
    stored = strict_load(OUT / "solver.json")
    assert canonical(stored["vacua"]) == canonical(live["solver"]["vacua"])
    assert canonical(stored["monodromy"]) == canonical(live["solver"]["monodromy"])


def test_e3_headlines(live):
    e3 = live["e3"]
    assert e3["odd_lattice"]["root_count"] == 24 and e3["odd_lattice"]["discriminant"] == 4
    assert e3["ext_unfluxed"] == [0, 8, 8, 0] and e3["ext_fluxed_each_root"] == [[0, 0, 0, 0]]
    assert e3["ext_fluxed_map_independent"] and e3["line_cohomology"]["all_roots_f_plus_K_acyclic"]
    assert e3["freed_witten_F_plus_K_over_2_integral"] and e3["freed_witten_requires_half_H_shift"]
    assert e3["root_classes"]["class_sizes"] == [8, 8, 8] == e3["root_classes"]["class_sizes_mod_2_dual_pairing"]
    assert e3["root_classes"]["kernel_index_in_lambda_minus"] == 4 and e3["root_classes"]["roots_in_kernel"] == 0
    assert max(e3["root_sum_risk"]["theta_rule_residuals"].values()) < 1e-30
    assert e3["root_sum_risk"]["no_sl2z_covariant_combination"]


def test_control_headlines(live):
    c = live["control"]
    assert abs(c["junghans"]["chi_hat_56"]["corrected_convention"] - 0.0085962415) < 1e-9
    assert abs(c["junghans"]["chi_hat_56"]["source_convention_times_N3"] - 4.4012757) < 1e-6
    assert abs(c["F_up"]["ratio"] - 2 ** 0.5) < 1e-12
    rows = [r for v in c["table4_replay"]["rows"].values() for r in v]
    devs = sorted(r["max_rel_dev_vs_table4"] for r in rows)
    assert len(rows) == 10 and devs[-1] < 0.01 and devs[-2] < 0.002
    assert c["table4_replay"]["control_eq548_symbolic_gs0p1_chi96"]["V_E"] > 2 * 188.6
    a56, a96 = c["ads"]["chi_hat_56"], c["ads"]["chi_96"]
    assert abs(a56["gs_0p1"]["tau3_E"] - 2.80154) < 1e-5 and abs(a96["gs_0p1"]["tau3_E"] - 3.98829) < 1e-5
    assert abs(a56["gs_0p1"]["schur_lnV"] - 0.8147) < 1e-4 and abs(a96["gs_0p1"]["schur_lnV"] - 0.9840) < 1e-4
    for a in (a56, a96):
        assert min(a["gs_0p1"]["scaled_hessian_eigenvalues"]) > 0
        assert a["max_tau_string_over_scans"] < 0.6 < 2            # unit stretch fails everywhere scanned
        assert all(s["tau_string"] < 0.35 if a is a56 else s["tau_string"] < 0.45 for s in a["gs_scan"])
        for pt in a["gs_0p1_full_potential_by_target_V_E"].values():
            assert abs(pt["tau3_string"] - a["gs_0p1"]["tau3_string"]) < 1e-3
    assert abs(c["unit_stretch"]["chi_hat_abs_needed_symmetric"] - 1100.559) < 1e-3
    assert abs(c["unit_stretch"]["bare_action_sign_flip_xi"] - 0.181444) < 1e-6
    assert abs(a56["inherited_V_string"] - 0.22416) < 1e-4 and abs(a96["inherited_V_string"] - 0.37953) < 1e-4


def test_solver_exact(live):
    v = live["solver"]["vacua"]
    assert v["main"]["p_matches_print"] and v["main"]["K_dot_p"] == "0" and v["main"]["minus_M_dot_K_covering"] == "112"
    assert v["main"]["eK0_matches_print"] and v["main"]["flux_shift_integral"]
    assert v["main"]["leading_actions"] == ["7/29", "1/4"] and v["main"]["mobile_D3_quotient"] == "4"
    assert v["alternative"]["minus_M_dot_K_covering"] == "85" and not v["alternative"]["printed_charge_matches"]
    assert v["alternative"]["leading_actions"] == ["17/140", "1/8"] and v["alternative"]["eK0_matches_print"]
    assert all(m["integral"] and m["symplectic"] for m in live["solver"]["monodromy"])


def test_numeric_control_record():
    rec = strict_load(OUT / "solver.json")
    assert rec["source"]["sha256"] == solver_audit.TAR_SHA256
    num = rec["numeric_main"]
    assert num["gv_rows"] == 1009 and num["glsm_relations_hold"] and num["det_v6_to_v9"] in (1, -1)
    assert num["p_positive_on_all_listed_curves"] and num["two_smallest_active_actions"] == ["7/29", "1/4"]
    assert abs(num["all_rows_dW"]["rel_dev_W0_file"]) < 1e-6
    assert abs(num["all_rows_dW"]["gs"] - num["gs_file_KKLT"]) < 1e-7
    assert abs(num["all_rows_DtauW"]["abs_W0"] / 6.45897716e-62 - 1) < 1e-6
    assert abs(num["all_rows_DtauW"]["rel_dev_W0_file"] + 1.03e-4) < 1e-6


def test_budget(live):
    b = live["budget"]
    assert b["scaling"]["K_scaling_invariant"] and b["scaling"]["M_scaling_quarter"] and b["scaling"]["pfv_preserved"]
    assert b["comparators"]["2107.09064_main"]["rho"] == b["rho_max"]
    assert abs(b["cap40"]["r1_max"] - 40 * 7 / 29 / 112) < 1e-12
    assert b["required"]["min_r1_gs_le_0p3"] > 5 * b["cap40"]["r1_max"]
    assert b["required"]["decades_short_at_gs_0p1"][0] > 20


def test_replay_record():
    r = strict_load(OUT / "replay_23e.json")
    assert r["clone_head"] == reproduce.AUDITED_COMMIT and not r["design_gate_changed"]
    assert r["pytest"] == {"passed": 78, "failed": 0, "skipped": 0, "warnings": 0}
    assert r["handoff_mutation_tests_passed"] == 70 and r["lean_returncode"] == 0
    assert all("does not depend on any axioms" in line for line in r["lean_axiom_lines"])
    assert r["files_outside_folder"] == [] and r["committed_files"] == 15 and r["largest_file_bytes"] < 30000
    assert r["full_control_replay_outputs_byte_identical"] is True


# ---------------------------------------------------------------- key-input mutations
def test_key_input_mutations_are_detected():
    # A chi-hat above the unit-stretch threshold flips the decisive diagnostic.
    assert control_audit.ads_point(0.1, 1200)["tau3_string"] > 2 > control_audit.ads_point(0.1, 56)["tau3_string"]
    # Moving the invariant pencil changes the odd lattice and the root count.
    original = e3_audit.B_INV
    try:
        e3_audit.B_INV = (1, -1, -1, 0, 0, 0)
        assert len(e3_audit.roots_in_box(2)) != 24
    finally:
        e3_audit.B_INV = original
    # The printed (5.48) uplift coefficient misses Table 4.
    assert abs(control_audit.minkowski_point(0.1, 96, f_up=control_audit.F_UP_548_SYMBOLIC)["V_E"] / 188.6 - 1) > 0.5
    # A different K breaks the perturbatively flat condition.
    assert pfv_budget._pfv_generic((0, 2, 4, 11, -8), (8, -15, 11, -2, 14), (0, -2, 1, 0, 1))[2] != 0


# ---------------------------------------------------------------- handoff consistency and mutations
def test_handoff_file_matches_live(live_handoff):
    check_handoff(strict_load(HERE / "wave24_handoff.json"), live_handoff)


def leaf_paths(value, base=()):
    if isinstance(value, dict):
        for key, child in value.items():
            yield from leaf_paths(child, (*base, key))
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield from leaf_paths(child, (*base, index))
    else:
        yield base


HANDOFF_LEAVES = tuple(leaf_paths(strict_load(HERE / "wave24_handoff.json")))


def perturb(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, int):
        return value + 1
    if isinstance(value, float):
        return value * (1 + 1e-6) + 1e-12
    if isinstance(value, str):
        return value + "x"
    return 0


@pytest.mark.parametrize("path", HANDOFF_LEAVES, ids=[".".join(map(str, p)) for p in HANDOFF_LEAVES])
def test_handoff_leaf_mutation(path, live_handoff):
    changed = copy.deepcopy(strict_load(HERE / "wave24_handoff.json"))
    parent = changed
    for part in path[:-1]:
        parent = parent[part]
    parent[path[-1]] = perturb(parent[path[-1]])
    with pytest.raises(AssertionError):
        check_handoff(changed, live_handoff)


def test_handoff_extra_field(live_handoff):
    changed = strict_load(HERE / "wave24_handoff.json")
    changed["extra"] = 1
    with pytest.raises(AssertionError):
        check_handoff(changed, live_handoff)


def test_handoff_verdict_logic(live_handoff):
    v = live_handoff["verdicts"]
    gate = strict_load(HERE / "outputs" / "control.json")
    # Frozen stop rule of 23E's design gate: both targets FAIL -> STOP.
    assert v["ds_endpoint"].startswith("SCOPED_KILL") and v["ads_target"] == "FAIL" and v["pilot"] == "NO-GO"
    assert max(s["tau_string"] for k in ("chi_hat_56", "chi_96") for s in gate["ads"][k]["gs_scan"]) < 2
    assert live_handoff["severity_tally"] == reproduce.tally()
    assert sum(live_handoff["severity_tally"].values()) == len(reproduce.FINDINGS)


# ---------------------------------------------------------------- records
def test_findings_tsv_and_report():
    with open(HERE / "findings.tsv", encoding="utf-8") as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle]
    assert rows[1:] == [list(f) for f in reproduce.FINDINGS]
    with open(HERE / "report.md", encoding="utf-8") as handle:
        report = handle.read()
    for fid, _, _, label, _, _ in reproduce.FINDINGS:
        assert re.search(rf"\*\*{fid} · {label}", report), fid
    headings = re.findall(r"^## (.+)$", report, re.M)
    assert headings[-1] == "Honest Open Limits"
    assert "Certified" in report and "Numerical" in report


def test_decisions_and_sources():
    with open(HERE / "decisions.tsv", encoding="utf-8") as handle:
        rows = [line.rstrip("\n") for line in handle if line.strip()]
    assert len(rows) == len(set(rows)) and len(rows) > 8
    with open(HERE / "sources.tsv", encoding="utf-8") as handle:
        text = handle.read()
    assert solver_audit.TAR_SHA256 in text and "2609.35985" in text and "2106.11964" in text


# ---------------------------------------------------------------- Lean
def compile_lean(path):
    return subprocess.run([LEAN, str(path)], capture_output=True, text=True, timeout=600,
                          env={"ELAN_OFFLINE": "1", "PATH": "/usr/bin:/bin"})


def test_lean_live_and_mutations():
    source = HERE / "GateJAudit.lean"
    version = subprocess.run([LEAN, "--version"], capture_output=True, text=True, check=True).stdout
    assert "version 4.36.0" in version
    with open(source, encoding="utf-8") as handle:
        original = handle.read()
    code = re.sub(r"/-.*?-/", "", original, flags=re.S)
    code = re.sub(r"--[^\n]*", "", code)
    assert not re.search(r"\b(sorry|native_decide|admit)\b", code)
    assert not re.search(r"^import ", code, re.M)                  # pure Init (prelude only)
    result = compile_lean(source)
    out = result.stdout + result.stderr
    assert result.returncode == 0 and "warning" not in out and "error" not in out
    lines = result.stdout.strip().splitlines()
    assert len(lines) == 8
    for line in lines:
        bracket = re.search(r"\[(.*?)\]", line)
        assert (set(bracket.group(1).split(", ")) <= LEAN_ALLOWED) if bracket else "does not depend on any axioms" in line
    with tempfile.TemporaryDirectory() as folder:
        for before, after, theorem in LEAN_MUTATIONS:
            assert original.count(before) == 1, before
            mutant = Path(folder) / "Mutant.lean"
            mutant.write_text(original.replace(before, after, 1), encoding="utf-8")
            failed = compile_lean(mutant)
            assert failed.returncode != 0
            assert "is false" in failed.stdout
            assert f"'{theorem}' depends on axioms: [" in failed.stdout and "sorryAx" in failed.stdout


# ---------------------------------------------------------------- hygiene
def committed_candidates():
    return [p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc"]


def test_hygiene():
    files = committed_candidates()
    assert files
    for path in files:
        rel = str(path.relative_to(HERE.parent.parent))
        assert BANNED not in rel.lower(), rel
        data = path.read_bytes()
        assert BANNED.encode() not in data.lower(), rel
        bad = [b for b in data if (b < 32 and b not in (9, 10)) or b == 127]
        assert not bad, rel
        assert path.suffix in {".py", ".md", ".tsv", ".json", ".lean", ".ini"}, rel
        if path.suffix == ".json":
            strict_load(path)
    status = subprocess.run(["git", "status", "--porcelain", "--untracked-files=all"], cwd=HERE,
                            capture_output=True, text=True, check=True).stdout.split("\n")
    changed = subprocess.run(["git", "diff", "--name-only", BASE_COMMIT, "HEAD"], cwd=HERE,
                             capture_output=True, text=True, check=True).stdout.split()
    prefix = "exploratory/wave23_audit_x23e_iib_dp5_gate_j/"
    for line in status:
        if line.strip():
            assert line[3:].startswith(prefix) or line[3:].startswith('"' + prefix), line
    assert all(p.startswith(prefix) for p in changed)
    for name in ("paper1", "paper2", "paper3_su3_kms", "paper4_4d_graviton_bootstrap"):
        assert not any(p.startswith(name + "/") for p in changed)
