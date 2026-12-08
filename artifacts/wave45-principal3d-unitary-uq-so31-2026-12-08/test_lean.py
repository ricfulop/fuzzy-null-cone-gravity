"""Lean tests: the stored verification record, a live compile of the pure-Init core, a static scan and four live
mutation kills."""
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import common as C  # noqa: E402
import lean_verify  # noqa: E402

LEAN_FILE = HERE / "lean" / "Wave45Principal3D.lean"
THEOREM_COUNT = 124
MUTATION_COUNT = 73
FIFTEEN = ("LxLy", "LyLz", "LzLx", "LxKx", "LyKy", "LzKz", "LxKy", "LyKx", "LxKz", "LzKx", "LyKz", "LzKy",
           "KxKy", "KyKz", "KzKx")
NOGO = ("nogo_weight_shift", "nogo_finite_module_floor", "nogo_unit_circle_star", "nogo_trace_finite",
        "nogo_trace_positivity")
KEY_THEOREMS = (("su2_module_relation", "hopf_weight_closure", "qn_first_order", "cubic_law_sum", "cubic_law_diff",
                 "boost_z_undeformed", "qn_classical", "lin_closed", "spin_half_undeformed", "qn_monotone", "qn_pos",
                 "br_LL", "br_LK", "br_KK", "QLorentz.classical_limit", "QLorentz.LxLy_defect_ne",
                 "compression_hermitian", "compression_commutator", "edge_confinement", "cz_star", "edge_law_z",
                 "edge_law_plus", "c2_nonneg", "edge_rung_values", "edge_rungs_increasing", "coproduct_star_real",
                 "coproduct_star_unit_circle", "cartan_support", "posdef_forces_equal_weights",
                 "root_vector_isotropic", "lb_f", "lb_g", "lb_gf", "lb_gg", "trace_identity", "theorem_A",
                 "theorem_A_zx", "theorem_A_zy", "theorem_A_xy", "theorem_A_xz", "theorem_A_yx", "theorem_A_yz",
                 "transverse_floor", "transverse_floor_k0", "tri_add", "koszul_eq_fermi_loop",
                 "outgoing_sign_identity", "inherited_negative_iff", "fSectors_count", "inherited_sectors",
                 "inherited_ghost_states", "outgoing_no_ghost_sector", "doubled_counts", "doubled_inherited_ghosts",
                 "charged_gff_signs", "charged_norm_even", "charged_y_shift", "charged_norm_pos", "charged_norm_q1",
                 "no_mirror", "casimir_separates", "casimir_gap", "gn_equivalence", "components_48",
                 "anomaly_grav_Y", "anomaly_Y3", "anomaly_grav_BL", "anomaly_BL3", "anomaly_Y2BL", "anomaly_YBL2",
                 "anomaly_su3_su3_Y", "anomaly_su3_su3_BL", "anomaly_su3_cubed", "anomaly_su2_su2_Y",
                 "anomaly_su2_su2_BL", "doublets_per_family", "ballot_gluing", "catalan_values", "dimG_closed",
                 "dimG_top") + NOGO + tuple("QLorentz." + n for n in FIFTEEN))


def read_source() -> str:
    with open(LEAN_FILE, "r", encoding="utf-8") as handle:
        return handle.read()


def test_lean_status_record():
    st = C.read_json(HERE / "results" / "lean_status.json")
    assert st["pass"] is True and st["lean_version"] == "4.36.0"
    assert st["exit_code"] == 0 and st["errors"] == 0 and st["warnings"] == 0
    assert st["sorry_count"] == 0 and st["axiom_declarations"] == 0 and st["native_decide_count"] == 0
    assert st["imports"] == 0 and st["axioms_clean"] is True and st["axioms_driver_exit"] == 0
    assert st["theorem_count"] == THEOREM_COUNT == len(st["theorems"]) and set(KEY_THEOREMS) <= set(st["theorems"])
    assert sorted(st["nogo_theorems"]) == sorted(NOGO)
    assert st["mutations_total"] == MUTATION_COUNT == st["mutations_killed"] and st["all_mutations_killed"] is True
    assert len(st["mutations"]) == MUTATION_COUNT
    assert all(m["applied"] and m["killed"] for m in st["mutations"])
    assert len({m["mutation"] for m in st["mutations"]}) == MUTATION_COUNT
    assert set(st["axioms"]) == set(st["theorems"])
    for axioms in st["axioms"].values():
        assert set(axioms) <= {"propext", "Classical.choice", "Quot.sound"}
    assert st["axiom_free_theorems"] == sum(1 for v in st["axioms"].values() if not v)


def test_lean_live_compile():
    proc = subprocess.run([str(lean_verify.LEAN_BIN), "-j1", str(LEAN_FILE)], capture_output=True, text=True,
                          env=lean_verify.lean_env())
    out = proc.stdout + proc.stderr
    assert proc.returncode == 0, out
    assert "warning" not in out and "error" not in out
    assert out.strip() == ""


def test_lean_static_no_sorry_no_import():
    body = lean_verify.strip_comments(read_source())
    assert not re.search(r"\bsorry\b", body)
    assert not re.search(r"\badmit\b", body)
    assert not re.search(r"^\s*import\s", body, flags=re.M)
    assert not re.search(r"^\s*axiom\s", body, flags=re.M)
    assert "native_decide" not in body and "implemented_by" not in body and "extern" not in body
    names = lean_verify.qualified_theorems(body)
    assert len(names) == len(set(names)) == THEOREM_COUNT
    assert all(n.startswith("W45Principal3D.") for n in names)


def test_mutation_table_is_well_formed():
    source = read_source()
    names = [m[0] for m in lean_verify.MUTATIONS]
    assert len(names) == len(set(names)) == MUTATION_COUNT
    for name, old, new in lean_verify.MUTATIONS:
        assert old != new, name
        assert source.count(old) == 1, name


def test_lean_mutations_are_live():
    source = read_source()
    table = {m[0]: m for m in lean_verify.MUTATIONS}
    for key in ("LxLy_defect_sign", "root_vector_fixes_b", "theorem_A_needs_commuting_state", "inherited_sector_list"):
        name, old, new = table[key]
        assert source.count(old) == 1, name
        code, out = lean_verify.run_lean(source.replace(old, new))
        assert code != 0 and "error" in out, name
