"""Lean tests: stored verification record plus a live compile of the pure-Init core."""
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

LEAN_FILE = HERE / "lean" / "Wave44Lorentz3D.lean"
FIFTEEN = ("LxLy", "LyLz", "LzLx", "LxKx", "LyKy", "LzKz", "LxKy", "LyKx", "LxKz", "LzKx", "LyKz", "LzKy",
           "KxKy", "KyKz", "KzKx")
KEY_THEOREMS = (("su2_module_relation", "hopf_weight_closure", "qn_classical", "spin_half_undeformed", "br_LL",
                 "br_LK", "br_KK", "QLorentz.classical_limit", "QLorentz.LxLy_defect_ne", "cartan_support",
                 "posdef_forces_equal_weights", "weight_shift_nogo", "psd_isotropic_row", "herm_defect_lower_bound",
                 "lb_f", "lb_g", "lb_gf", "lb_gg", "trace_identity", "theorem_A", "theorem_A_zx", "theorem_A_zy",
                 "theorem_A_xy", "theorem_A_xz", "theorem_A_yx", "theorem_A_yz", "trace_nogo",
                 "trace_nogo_positivity", "transverse_floor", "transverse_floor_k0", "tri_add",
                 "koszul_eq_fermi_loop", "graded_sign_cancels", "fullword_cross_sign", "cross_odd_iff",
                 "linkDim_values", "naive_ghosts_per_area", "fullword_ghosts_per_area", "graded_ghosts_per_area",
                 "mixed_graviton_parity", "no_mirror", "weyl_no_intertwiner", "components_48", "anomaly_Y",
                 "anomaly_Y3", "anomaly_BL", "anomaly_BL3", "anomaly_Y2BL", "anomaly_YBL2")
                + tuple("QLorentz." + n for n in FIFTEEN))


def test_lean_status_record():
    st = C.read_json(HERE / "results" / "lean_status.json")
    assert st["pass"] is True
    assert st["exit_code"] == 0 and st["errors"] == 0 and st["warnings"] == 0
    assert st["sorry_count"] == 0 and st["axiom_declarations"] == 0 and st["native_decide_count"] == 0
    assert st["imports"] == 0 and st["axioms_clean"] is True and st["axioms_driver_exit"] == 0
    assert st["theorem_count"] == 81 and set(KEY_THEOREMS) <= set(st["theorems"])
    assert st["mutations_total"] == 39 == st["mutations_killed"]
    assert all(m["applied"] and m["killed"] for m in st["mutations"])
    for axioms in st["axioms"].values():
        assert set(axioms) <= {"propext", "Classical.choice", "Quot.sound"}
        assert "UNPARSED" not in axioms


def test_lean_live_compile():
    proc = subprocess.run([str(lean_verify.LEAN_BIN), "-j1", str(LEAN_FILE)], capture_output=True, text=True,
                          env=lean_verify.lean_env())
    out = proc.stdout + proc.stderr
    assert proc.returncode == 0, out
    assert "warning" not in out and "error" not in out


def test_lean_static_no_sorry_no_import():
    with open(LEAN_FILE, "r", encoding="utf-8") as handle:
        body = lean_verify.strip_comments(handle.read())
    assert not re.search(r"\bsorry\b", body)
    assert not re.search(r"^\s*import\s", body, flags=re.M)
    assert not re.search(r"^\s*axiom\s", body, flags=re.M)
    assert "native_decide" not in body
    names = lean_verify.qualified_theorems(body)
    assert len(names) == len(set(names)) == 81
    assert all(n.startswith("W44Lorentz3D.") for n in names)


def test_lean_mutations_are_live():
    with open(LEAN_FILE, "r", encoding="utf-8") as handle:
        source = handle.read()
    names = {m[0]: m for m in lean_verify.MUTATIONS}
    for key in ("LxLy_defect_sign", "root_vector_fixes_b", "theorem_A_needs_commuting_state", "graded_ghost_total"):
        name, old, new = names[key]
        assert source.count(old) == 1, name
        code, out = lean_verify.run_lean(source.replace(old, new))
        assert code != 0 and "error" in out, name
