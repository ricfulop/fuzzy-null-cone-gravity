"""Audit X21A tests: recomputation, headline values, mutations, Lean, upstream and hygiene.

Run from this folder:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 \
    PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v test_audit.py
"""

import sys

sys.dont_write_bytecode = True

import csv  # noqa: E402
import json  # noqa: E402
import re  # noqa: E402
import subprocess  # noqa: E402
from copy import deepcopy  # noqa: E402
from fractions import Fraction  # noqa: E402
from itertools import product  # noqa: E402
from pathlib import Path  # noqa: E402

import pytest  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import probe5_m  # noqa: E402
import reproduce  # noqa: E402
from x21a_core import FY, bundle_classes, character, cover_data, dot  # noqa: E402
from x21a_members import ordered, witness_21a  # noqa: E402

BANNED = bytes((111, 114, 120))
MAIN = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
QUARANTINE = ("c3c4dca", "a0a5f68", "417c8be")


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for pyc in sorted(HERE.rglob("*.pyc")):
        pyc.unlink()
    for cache in sorted(HERE.rglob("__pycache__"), reverse=True):
        if cache.is_dir():
            for leftover in cache.iterdir():
                leftover.unlink()
            cache.rmdir()


@pytest.fixture(scope="session")
def computed():
    return reproduce.build()


def reject_constant(token):
    raise ValueError(f"non-RFC-8259 constant {token}")


def reject_duplicates(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate key {key}")
        out[key] = value
    return out


def strict_load(path):
    with open(path) as stream:
        return json.loads(stream.read(), parse_constant=reject_constant, object_pairs_hook=reject_duplicates)


def stored():
    return strict_load(HERE / "audit_handoff.json")


def read_text(path):
    with open(path) as stream:
        return stream.read()


def leaves(value, path=()):
    if isinstance(value, dict):
        for key, child in value.items():
            yield from leaves(child, (*path, key))
    elif isinstance(value, list):
        for idx, child in enumerate(value):
            yield from leaves(child, (*path, idx))
    else:
        yield path


# ---------------------------------------------------------------- recomputation
def test_handoff_recomputes_exactly(computed):
    assert reproduce.dump(computed[0]) == read_text(HERE / "audit_handoff.json")


def test_detail_files_recompute_exactly(computed):
    for name, obj in computed[1].items():
        assert reproduce.dump(obj) == read_text(HERE / "results" / f"{name}.json"), name


def test_every_handoff_leaf_mutation_is_caught(computed):
    reference = reproduce.dump(computed[0])
    original = stored()
    count = 0
    for *parents, key in leaves(original):
        mutated = deepcopy(original)
        node = mutated
        for parent in parents:
            node = node[parent]
        node[key] = "MUTATED" if node[key] != "MUTATED" else "X"
        assert reproduce.dump(mutated) != reference
        count += 1
    assert count > 300


# ---------------------------------------------------------------- headline values
def test_verdicts_and_tally():
    h = stored()
    v = h["verdicts"]
    assert v["a_design_gate"] == "CLEAN"
    assert v["b_CR1"] == "CONFIRMED"
    assert v["c_V1_V4"] == "CONFIRMED"
    assert v["d_CR2"] == "CONFIRMED (scope widened)"
    assert v["e_Klein_route"].startswith("STOP")
    assert v["f_recommendation_Klein"].startswith("KILL")
    assert h["audit_tally"] == {"CRITICAL": 1, "MAJOR": 2, "MINOR": 6, "VERIFIED_PASS": 6, "OPEN": 5}
    recount = {lab: 0 for lab in h["audit_tally"]}
    for row in h["severity_21A_claims"]:
        recount[row["audit_severity"]] += 1
    for row in h["audit_new_findings"]:
        recount[row["label"]] += 1
    assert recount == h["audit_tally"]


def test_design_gate_values():
    g = stored()["design_gate"]
    assert g["decisions_gate_rows_unchanged_in_results"] is True
    assert g["decisions_appended_ids"] == ["D12", "D13", "D14", "D15"]
    assert (g["decisions_gate_rows"], g["decisions_results_rows"]) == (12, 16)


def test_cr1_values():
    c = stored()["CR1"]
    assert c["paper_5_17_gives_minus_ijk"] and c["printed_fails_all_8"] and c["forced_passes_all_8"]
    assert c["table10_odd_singlets_printed"] == [7]
    assert c["table10_odd_singlets_repaired"] == [3, 6, 7]
    assert c["table7_rows_changed_by_repair"] == ["theta3_c", "theta6"]
    assert c["curves_not_eigen_with_printed_sign"] == ["5_13", "5_15"]
    assert (c["appendixA_forbidden_after_repair_count"], c["appendixA_terms"]) == (24, 51)
    assert c["any_relabeling_rescues_printed"] is False
    assert c["phi_zero_reading"]["table10_higgs_and_5_3_separable"] is False
    assert c["P0_equals_5_24"] is True
    assert c["table10_curve_labels_repaired"] == {"10_1": -1, "10_3": 1, "10_5": -1, "5_1": -1, "5_13": 1,
                                                  "5_15": -1, "5_35": 1, "5_3": -1}


def test_v1_v4_values():
    h = stored()
    assert h["V1"]["smith"] == [1, 0] and h["V1"]["kernel_generator"] == [1, -1]
    assert (h["V1"]["FY_square"], h["V1"]["FY_dot_c1"], h["V1"]["FY_dot_eta"], h["V1"]["FY_dot_H"]) == (-2, 0, 0, 0)
    assert h["V1"]["bulk_cohomology_O(FY)"] == [0, 0, 0] == h["V1"]["bulk_cohomology_O(-FY)"]
    assert h["V2"]["rows_N1_1_N2_0"] == [[[8, 7], [4, 4]]]
    assert h["V2"]["rows_flipped_orientation"] == [[[7, 8], [4, 4]]]
    assert h["V2"]["all_effective_rows_count"] == 9
    assert h["V2"]["eigen_dims_typeA"] == {"a1": 12, "a2": 18, "a3": 40, "a4": 1, "a5": 3, "a6": 15, "a7": 2,
                                           "a8": 4, "c": 1}
    assert len(h["V3"]) == 6
    for m in h["V3"].values():
        assert m["klein_V4"] and m["equivariant"] and m["split_I5"]
        assert m["tate_degrees"] == [4, 8, 12, 16, 24] and m["minimal_orders_all_b_zero"] == [4, 6, 12]
    t = h["V4"]["totals"]
    assert [t[k] for k in ("Q", "u^c", "e^c", "d^c", "L")] == [3] * 5
    assert (t["H_u_doublets"], t["H_d_doublets"], t["Higgs_triplet_indices"], t["sum_M_all_curves"]) == (2, 2, [0, 0], 0)
    assert h["V4"]["FY_matches_table6"] is True


def test_cr2_values():
    c = stored()["CR2"]
    assert c["lift_summary"]["admissible_types"] == ["A", "C", "D"]
    assert c["lift_summary"]["non_R_with_s_to_minus_s"] == ["flip_first"]
    assert c["lift_summary"]["c_character_equals_p_w_in_every_row"] is True
    assert c["max_total_bound_by_type"] == {"A": 4, "C": 2, "D": 2}
    assert c["required_trace_sum"] == 6
    assert c["p1_index_2_splits"] == [[1, 1]] and c["p1_max_abs_trace"] == 1 and c["p1_lefschetz_holds"]
    for name, m in c["members"].items():
        assert m["total_bound"] == sum(m["per_curve_bound"].values()) < 6, name
        assert m["three_families_reachable"] is False and m["euler_check"] is True and m["10_1_smooth"] is True
        assert m["orbits"]["V(a1,a7) = 10_1 meet 10_5"]["free_pairs"] >= 1
    a = c["members"]["A_21A_witness"]
    assert a["fixed_points_per_curve"] == {"10_1": 6, "10_5": 2}
    assert a["fixed_point_types"] == ["all b_k vanish: (4,6,12)"]
    assert a["orbits"]["V(a1,a7) = 10_1 meet 10_5"]["fixed"] == 0
    assert c["members"]["C_seed404"]["fixed_point_types"] == ["b5 = b3 = 0: SO(12) or worse"]
    nonminimal = {n: m["every_ten_curve_fixed_point_nonminimal"] for n, m in c["members"].items()}
    assert nonminimal == {"A_21A_witness": True, "A_seed101": True, "C_mu3_minus_seed606": False,
                          "C_seed404": False, "D_mu3_minus_seed606": True, "D_seed505": True}
    io = c["inner_outer"]
    assert io["elliptic_inversion"]["node_branches_swapped"] is True
    assert io["diagonal_lambda_-1"]["node_branches_preserved"] is True
    s = c["selection_rules"]
    assert s["UDD_theta2_neutral"] and s["UDD_theta2_parity_with_even_uc"] == 1
    assert s["even_singlets_with_charge_t1_minus_t5"] == ["theta2 (a8)"]
    outcomes = {e["outcome"] for e in c["escapes"]}
    assert "genuinely open" in outcomes and "excluded by certificate" in outcomes


def test_m1_m2_m3_values():
    h = stored()
    m1 = h["M1"]
    assert m1["nonminimal_point_count"] == 8 and m1["eight_points_distinct"] and m1["no_other_all_b_zero_points"]
    assert m1["six_ordinary_nodes"] and m1["5_13_is_the_quadratic_form"]
    assert h["M1_ruling_polynomials"] == ["5*y**3 + 3*y**2 + 2*y + 1", "2*y**3 + y + 4"]
    assert h["M2"]["restrictions_sorted"] == [-1, -1, 1, 1] and h["M2"]["a5_divisible_by_u0u1_in_whole_family"]
    assert h["M3"]["mixed_anomaly_matrix"] == [[-18, -12], [-12, -8]]
    assert h["M3"]["null_vector"] == [2, -3] and h["M3"]["anomaly_rank"] == 1


# ---------------------------------------------------------------- input mutations
def test_input_mutation_printed_6_1_breaks_spectrum(monkeypatch):
    assert probe5_m.v4_and_m3()["three_families"] is True
    mutated = dict(probe5_m.M_REPAIRED, **{"5_13": -2, "5_15": 0})
    monkeypatch.setattr(probe5_m, "M_REPAIRED", mutated)
    assert probe5_m.v4_and_m3()["three_families"] is False


def effective_with_N(chi1, chi2):
    B = bundle_classes(chi1, chi2)
    return all(x >= 0 for cls in B.values() for x in cls), (dot(FY, chi1), dot(FY, chi2))


def test_input_mutation_flux_row():
    assert effective_with_N((8, 7), (4, 4)) == (True, (1, 0))
    assert effective_with_N((8, 8), (4, 4)) == (True, (0, 0))
    assert effective_with_N((9, 8), (4, 4))[0] is False
    assert effective_with_N((8, 7), (4, 5)) == (True, (1, -1))


def test_input_mutation_witness_loses_equivariance():
    sec = witness_21a()
    assert character(sec["c"], -1, 1) == -1
    u0, u1 = sorted(sec["c"].free_symbols, key=str)[:2]
    sec["c"] = sec["c"] + u0**2
    assert character(sec["c"], -1, 1) == 0


def lefschetz_reachable(chis):
    for eps in product((1, -1), repeat=len(chis)):
        trq = sum(Fraction(e, 2) for e in eps)
        tru = sum(Fraction(e * c, 2) for e, c in zip(eps, chis))
        if abs(trq) == 3 and abs(tru) == 3:
            return True
    return False


def test_input_mutation_uniform_hypercharge_character_would_open_the_bound():
    assert lefschetz_reachable([1, 1, 1, -1, -1, -1, 1, -1]) is False
    assert lefschetz_reachable([1] * 8) is True


def test_b5_is_product_of_ten_curves_on_witness():
    a1, a4, a5, a6, a7, a8, c = ordered(witness_21a())
    b, _, _, _ = cover_data(a1, a4, a5, a6, a7, a8, c)
    assert (b[5] - a1 * a4 * a7).expand() == 0


# ---------------------------------------------------------------- Lean
def test_lean_status(computed):
    lean = computed[0]["lean"]
    assert lean["returncode"] == 0 and lean["errors"] == 0 and lean["warnings"] == 0
    assert lean["sorry"] == 0 and lean["native_decide"] == 0 and lean["imports"] == []
    assert lean["axioms_allowed"] and set(lean["axioms_union"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert lean["theorems"] >= 30 and lean["live_mutations"] >= 3
    assert all(m["compile_fails"] for m in lean["mutations"].values())


def test_lean_source_is_pure_init():
    src = reproduce.strip_lean_comments(read_text(HERE / "lean" / "X21A.lean"))
    assert "import" not in src and "sorry" not in src and "native_decide" not in src and "admit" not in src


# ---------------------------------------------------------------- upstream (21A) and git
def test_upstream_integrity_record():
    u = strict_load(HERE / "upstream_integrity.json")
    assert u["clean_pytest"]["passed"] == 8 and u["clean_pytest"]["failed"] == 0
    assert u["clean_pytest"]["skipped"] == 0 and u["clean_pytest"]["warnings"] == 0
    assert u["post_restore_pytest"]["passed"] == 8
    assert u["reproduce_byte_identical"] is True and u["handoff_restored"] is True
    assert set(u["mutations"]) >= {"q_in_chi1", "r_in_chi2", "u_c_even_odd_multiplicity", "FY_square"}
    assert all(m["caught"] for m in u["mutations"].values())
    assert all(u["mirror_identical"].values()) and u["mirror_extra_files"] == []
    assert all(n == 0 for n in u["control_bytes"].values())
    anc = u["ancestry"]
    assert anc["main_is_ancestor_of_results"] and anc["gate_is_ancestor_of_results"] and anc["results_parent_is_gate"]
    assert all(anc["quarantine_not_ancestor_of_results"].values())


def git(*args):
    return subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True)


def test_audit_branch_ancestry():
    assert git("merge-base", "--is-ancestor", MAIN, "HEAD").returncode == 0
    for q in QUARANTINE:
        assert git("merge-base", "--is-ancestor", q, "HEAD").returncode == 1


def test_commit_messages_lack_banned_token():
    log = git("log", "--format=%B", f"{MAIN}..HEAD").stdout.encode()
    assert BANNED not in log.lower()


# ---------------------------------------------------------------- hygiene
def deliverables():
    return sorted(p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc")


def test_banned_token_and_control_bytes():
    for path in deliverables():
        rel = str(path.relative_to(HERE)).encode()
        assert BANNED not in rel.lower(), path
        data = path.read_bytes()
        assert BANNED not in data.lower(), path
        bad = [b for b in data if (b < 32 and b not in (9, 10)) or b == 127]
        assert not bad, path


def test_all_json_is_strict():
    files = [p for p in deliverables() if p.suffix == ".json"]
    assert len(files) >= 6
    for path in files:
        strict_load(path)


def test_decisions_tsv():
    with open(HERE / "decisions.tsv", newline="") as stream:
        rows = list(csv.reader(stream, delimiter="\t"))
    assert rows[0] == ["id", "decision", "reason", "evidence"]
    body = rows[1:]
    assert len(body) >= 10
    assert all(len(r) == 4 and all(cell.strip() for cell in r) for r in body)
    assert len({tuple(r) for r in body}) == len(body) == len({r[0] for r in body})


def test_report_structure():
    text = read_text(HERE / "report.md")
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN", "Certified", "Numerical"):
        assert label in text, label
    headings = re.findall(r"^## (.+)$", text, re.M)
    assert headings[-1] == "Honest Open Limits"
    for tag in ("(a)", "(b)", "(c)", "(d)", "(e)", "(f)"):
        assert tag in text, tag
    for verdict in ("CLEAN", "CONFIRMED", "STOP", "KILL", "HOLD"):
        assert verdict in text, verdict
