"""Compile the W45-PRINCIPAL3D Lean core, audit axioms and sorry, and run mutation kill tests.

Writes results/lean_status.json. Mutated sources are piped to `lean --stdin`; no temporary files.
"""
from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))

import common as C  # noqa: E402

LEAN_BIN = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
LEAN_FILE = C.HERE / "lean" / "Wave45Principal3D.lean"
NAMESPACE = "W45Principal3D"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

# (name, exact source fragment, replacement). Every fragment must occur exactly once; every mutant must fail.
MUTATIONS = [
    # 1. q-numbers
    ("su2_module_index",
     "qn x (u + d) * qn x (u + 1) - qn x u * qn x (u + d + 1) = qn x d\n",
     "qn x (u + d) * qn x (u + 1) - qn x u * qn x (u + d + 1) = qn x (d + 1)\n"),
    ("hopf_closure_sign",
     "(a - ia) * b + ia * (b - ib) = a * b - ia * ib",
     "(a - ia) * b + ia * (b - ib) = a * b + ia * ib"),
    ("qn_three_value", "qn x 3 = x * x - 1 := by", "qn x 3 = x * x - 2 := by"),
    ("qn_five_coefficient",
     "qn x 5 = x * x * x * x - 3 * (x * x) + 1 := by",
     "qn x 5 = x * x * x * x - 4 * (x * x) + 1 := by"),
    ("first_order_recursion",
     "| n + 2 => 2 * lin (n + 1) - lin n + qn 2 (n + 1)",
     "| n + 2 => 2 * lin (n + 1) - lin n + qn 2 n"),
    ("first_order_cubic",
     "6 * (lin n : Int) = (n : Int) * n * n - n",
     "6 * (lin n : Int) = (n : Int) * n * n + n"),
    ("cubic_law_sum_coefficient",
     "= 2 * (l * l * l - 3 * (k * k * l) - l) := by",
     "= 2 * (l * l * l - 2 * (k * k * l) - l) := by"),
    ("cubic_law_diff_linear_term",
     "= 2 * I * (3 * (l * l * k) - k * k * k - k) := by",
     "= 2 * I * (3 * (l * l * k) - k * k * k + k) := by"),
    ("boost_z_undeformed_sign",
     "I * ((l - I * k) - (l + I * k)) = 2 * k := by",
     "I * ((l - I * k) - (l + I * k)) = -2 * k := by"),
    ("classical_limit_qn", "qn (2 : Int) n = n\n", "qn (2 : Int) n = n + 1\n"),
    ("monotone_needs_x_ge_2",
     "theorem qn_monotone (x : Rat) (hx : 2 ≤ x)",
     "theorem qn_monotone (x : Rat) (hx : 1 ≤ x)"),
    # 2. Lorentz relations
    ("lorentz_split_sign", "def K1 : R := Q.I * (Q.b1 - Q.a1)", "def K1 : R := Q.I * (Q.a1 - Q.b1)"),
    ("LxLy_defect_sign",
     "br Q.L1 Q.L2 = Q.I * Q.L3 - Q.I * (Q.dA + Q.dB) := by",
     "br Q.L1 Q.L2 = Q.I * Q.L3 + Q.I * (Q.dA + Q.dB) := by"),
    ("LxKy_defect_combination",
     "br Q.L1 Q.K2 = Q.I * Q.K3 - (Q.dA - Q.dB) := by",
     "br Q.L1 Q.K2 = Q.I * Q.K3 - (Q.dA + Q.dB) := by"),
    ("LyKx_defect_sign",
     "br Q.L2 Q.K1 = -(Q.I * Q.K3) + (Q.dA - Q.dB) := by",
     "br Q.L2 Q.K1 = -(Q.I * Q.K3) - (Q.dA - Q.dB) := by"),
    ("KxKy_defect_sign",
     "br Q.K1 Q.K2 = -(Q.I * Q.L3) + Q.I * (Q.dA + Q.dB) := by",
     "br Q.K1 Q.K2 = -(Q.I * Q.L3) - Q.I * (Q.dA + Q.dB) := by"),
    ("LyLz_exact",
     "theorem LyLz : br Q.L2 Q.L3 = Q.I * Q.L1 := by",
     "theorem LyLz : br Q.L2 Q.L3 = Q.I * Q.L1 - Q.dA := by"),
    ("LxKx_exact", "theorem LxKx : br Q.L1 Q.K1 = 0 := by", "theorem LxKx : br Q.L1 Q.K1 = Q.dA := by"),
    ("LzKx_sign",
     "theorem LzKx : br Q.L3 Q.K1 = Q.I * Q.K2 := by",
     "theorem LzKx : br Q.L3 Q.K1 = -(Q.I * Q.K2) := by"),
    ("KyKz_sign",
     "theorem KyKz : br Q.K2 Q.K3 = -(Q.I * Q.L1) := by",
     "theorem KyKz : br Q.K2 Q.K3 = Q.I * Q.L1 := by"),
    ("classical_limit_needs_dB",
     "(h0A : Q.dA = 0) (h0B : Q.dB = 0) :",
     "(h0A : Q.dA = 0) (h0B : Q.dB = Q.dB) :"),
    # 3. truncation algebra and UV edge
    ("compression_needs_hermitian_X",
     "(hP : S.st P = P) (hX : S.st X = X) :",
     "(hP : S.st P = P) (hX : S.st X = -X) :"),
    ("compression_leak_sign",
     "= P * (X * Y - Y * X) * P - (P * X * (1 - P) * Y * P - P * Y * (1 - P) * X * P) := by",
     "= P * (X * Y - Y * X) * P + (P * X * (1 - P) * Y * P - P * Y * (1 - P) * X * P) := by"),
    ("edge_confinement_side",
     "(hA : A = T * A) (hB : B = B * T) : A * B = T * (A * B) * T",
     "(hA : A = A * T) (hB : B = B * T) : A * B = T * (A * B) * T"),
    ("cz_star_order", "S.st (Ecl * phiA) = phiB * Fcl := by", "S.st (Ecl * phiA) = Fcl * phiB := by"),
    ("edge_law_z_coefficient", "= 2 * m * (2 * J + 3) := by", "= 2 * m * (2 * J + 2) := by"),
    ("edge_law_plus_constant",
     "(J + m + 2) + (J + 1 - m) = 2 * J + 3 := by",
     "(J + m + 2) + (J + 1 - m) = 2 * J + 2 := by"),
    ("edge_factor_plus",
     "= (J + m + 2) * (J + m + 2) * ((J - m) * (J + m + 1)) := by",
     "= (J + m + 1) * (J + m + 2) * ((J - m) * (J + m + 1)) := by"),
    ("c2_needs_shell",
     "(hj : 1 ≤ j) (hk : k0 * k0 ≤ j * j)",
     "(hj : 1 ≤ j) (hk : k0 * k0 ≤ j * j + 1)"),
    ("edge_formula_shift",
     "def eNum (J : Int) : Int := J * (2 * J + 3) *",
     "def eNum (J : Int) : Int := J * (2 * J + 1) *"),
    ("edge_rung_value", "(8, 50512, 1377)", "(8, 50513, 1377)"),
    ("edge_rung_order",
     "eNum (i + 7) * eDen (i + 8) < eNum (i + 8) * eDen (i + 7)",
     "eNum (i + 7) * eDen (i + 8) > eNum (i + 8) * eDen (i + 7)"),
    # 4. Hopf star compatibility
    ("coproduct_shape",
     "def cop (S : TensorStar R T) (Y k ki : R) : T := S.i1 Y * S.i2 k + S.i1 ki * S.i2 Y",
     "def cop (S : TensorStar R T) (Y k ki : R) : T := S.i1 Y * S.i2 k + S.i1 k * S.i2 Y"),
    ("real_q_star_target",
     "(hE : S.stR E = F) (hq : S.stR qA = qB) (hqi : S.stR qAi = qBi) :\n"
     "    S.stT (cop S E qA qAi) = cop S F qB qBi",
     "(hE : S.stR E = F) (hq : S.stR qA = qB) (hqi : S.stR qAi = qBi) :\n"
     "    S.stT (cop S E qA qAi) = cop S F qBi qB"),
    ("unit_circle_star_target",
     "S.stT (cop S E qA qAi) = cop S F qBi qB := by",
     "S.stT (cop S E qA qAi) = cop S F qB qBi := by"),
    # 5. obstructions
    ("cartan_support_star",
     "(h : a * g = g * b) (hne : a ≠ b) : g = 0",
     "(h : a * g = g * a) (hne : a ≠ b) : g = 0"),
    ("root_vector_fixes_b",
     "(ha : a w = a u + 1) (hb : b w = b u) :",
     "(ha : a w = a u + 1) (hb : b w = b u + 1) :"),
    ("finite_floor_constant",
     "(hcs : zr * zr + zi * zi ≤ d2) : 4 * ((a - b) * (a - b)) ≤ d2",
     "(hcs : zr * zr + zi * zi ≤ d2) : 5 * ((a - b) * (a - b)) ≤ d2"),
    ("lb_graviton", "lb wG = 4 := by", "lb wG = 3 := by"),
    ("lb_two_gravitons", "lb (sumset wG wG) = 8", "lb (sumset wG wG) = 7"),
    ("unit_circle_nogo_value", "(hcompat : ki = k) :\n    k * k = 1", "(hcompat : ki = k) :\n    k * k = -1"),
    ("trace_identity_sign",
     "phi (L * (X * Y - Y * X + I * L)) = I * (phi (Y * Y) + phi (L * L))",
     "phi (L * (X * Y - Y * X + I * L)) = I * (phi (Y * Y) - phi (L * L))"),
    ("theorem_A_needs_commuting_state",
     "(hcomm : rho * X = X * rho)\n    (hY",
     "(hcomm : rho * X = rho * X)\n    (hY"),
    ("trace_nogo_sign", "tr (Y * Y) = -tr (L * L) := by", "tr (Y * Y) = tr (L * L) := by"),
    ("trace_positivity_strict",
     "(hrel : tK = -tL) (hK : 0 ≤ tK) (hL : 0 < tL) : False",
     "(hrel : tK = -tL) (hK : 0 ≤ tK) (hL : 0 ≤ tL) : False"),
    # 6. Theorem A
    ("yop_sign", "def yop (I L X : R) : R := -(I * (L * X - X * L))", "def yop (I L X : R) : R := I * (L * X - X * L)"),
    ("theorem_A_instance_boost",
     "ThmA V T rho V.Lx V.Kz := theorem_A_def T rho V.Lx V.Kz V.hIc V.hI2 h",
     "ThmA V T rho V.Lx V.Kz := theorem_A_def T rho V.Lx V.Kx V.hIc V.hI2 h"),
    ("transverse_floor_tight",
     "(hM : M * M ≤ J * J) : 2 * J ≤ J * (J + 2) - M * M := by",
     "(hM : M * M ≤ J * J) : 2 * J + 1 ≤ J * (J + 2) - M * M := by"),
    # 7. Koszul signs and sewing
    ("tri_add_cross_term", "tri (m + n) = tri m + tri n + m * n\n", "tri (m + n) = tri m + tri n + m * n + 1\n"),
    ("koszul_parity", "tri n % 2 = n / 2 % 2\n", "tri n % 2 = (n + 1) / 2 % 2\n"),
    ("outgoing_identity_parity",
     "(tri (t + 2 * k) + tri t) % 2 = k % 2 := by",
     "(tri (t + 2 * k) + tri t) % 2 = (k + 1) % 2 := by"),
    ("inherited_mod4", "(t % 4 = 2 ∨ t % 4 = 3)", "(t % 4 = 1 ∨ t % 4 = 2)"),
    ("outgoing_sign_definition",
     "def outgoing (n t : Nat) : Bool := (tri n + tri t + (n - t) / 2) % 2 == 1",
     "def outgoing (n t : Nat) : Bool := (tri n + (n - t) / 2) % 2 == 1"),
    ("inherited_sector_list", "(12, 2), (12, 6), (12, 10)] := by", "(12, 2), (12, 6), (12, 11)] := by"),
    ("inherited_ghost_states", "dimSum (ghostSectors inherited) = 923", "dimSum (ghostSectors inherited) = 924"),
    ("sector_total_dimension", "dimSum fSectors = 1911", "dimSum fSectors = 1912"),
    ("doubled_ghost_states",
     "(doubled.filter negD).foldl (fun a x => a + dimD x) 0 = 912",
     "(doubled.filter negD).foldl (fun a x => a + dimD x) 0 = 913"),
    ("charged_gff_signs", "tri 2 % 2 = 1 ∧ (tri 2 + tri 2) % 2 = 0 := by", "tri 2 % 2 = 0 ∧ (tri 2 + tri 2) % 2 = 0 := by"),
    ("charged_norm_even",
     "qn (-x) 5 = qn x 5 ∧ qn (-x) 3 = qn x 3 := by",
     "qn (-x) 5 = qn x 5 ∧ qn (-x) 3 = -qn x 3 := by"),
    ("charged_y_shift_constant",
     "qn x 5 = y * y + 5 * y + 5 ∧ qn x 3 = y + 3 := by",
     "qn x 5 = y * y + 5 * y + 4 ∧ qn x 3 = y + 3 := by"),
    ("charged_positivity_threshold",
     "theorem charged_norm_pos (x n : Rat) (hx : 2 ≤ x)",
     "theorem charged_norm_pos (x n : Rat) (hx : 1 ≤ x)"),
    ("charged_norm_q1_value",
     "qn (2 : Rat) 5 = 5 ∧ qn (2 : Rat) 3 = 3 := by",
     "qn (2 : Rat) 5 = 5 ∧ qn (2 : Rat) 3 = 5 := by"),
    # 8. chirality and matter
    ("graviton_b_weights_even",
     "def bG : List Int := [0, 0, 0, 0, 0, 4, 2, 0, -2, -4]",
     "def bG : List Int := [0, 0, 0, 0, 0, 3, 2, 0, -2, -4]"),
    ("casimir_needs_rho", "(hr : rho ≠ 0) : t = 0 := by", "(hr : rho = rho) : t = 0 := by"),
    ("casimir_gap_value",
     "(1 / 2) * rho - (-(1 / 2)) * rho = rho := by",
     "(1 / 2) * rho - (-(1 / 2)) * rho = 2 * rho := by"),
    ("gn_equivalence_pair", "(-k0) * (-rho) = k0 * rho ∧", "(-k0) * rho = k0 * rho ∧"),
    ("anomaly_charge", "(-1, 1, -4, -1)", "(-1, 1, -4, 1)"),
    ("quark_doublet", "[(1, 2, 1, 1),", "[(1, 1, 1, 1),"),
    ("doublet_count", "family = 4 := by decide", "family = 3 := by decide"),
    # 9. area
    ("ballot_gluing_target", "glue a (2 * m - a) == catalan m)", "glue a (2 * m - a) == catalan (m + 1))"),
    ("catalan_values", "[1, 1, 2, 5, 14, 42, 132, 429]", "[1, 1, 2, 5, 14, 42, 132, 430]"),
    ("graviton_dimension_closed",
     "dimG N + 4 = (N + 3) * (N + 3)\n",
     "dimG N + 3 = (N + 3) * (N + 3)\n"),
    ("graviton_dimension_top", "dimG 14 = 285 ∧", "dimG 14 = 284 ∧"),
]


def lean_env() -> dict:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return env


def run_lean(source: str) -> tuple:
    proc = subprocess.run([str(LEAN_BIN), "-j1", "--stdin"], input=source, capture_output=True, text=True,
                          env=lean_env(), cwd=str(C.HERE))
    return proc.returncode, proc.stdout + proc.stderr


def strip_comments(text: str) -> str:
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    return re.sub(r"--[^\n]*", "", text)


def qualified_theorems(body: str) -> list:
    """Fully qualified theorem names, tracking `namespace X` / `end X` (sections do not change names)."""
    stack, names = [], []
    for line in body.splitlines():
        m = re.match(r"^namespace\s+(\S+)", line)
        if m:
            stack.append(m.group(1))
            continue
        m = re.match(r"^end\s+(\S+)", line)
        if m and stack and stack[-1] == m.group(1):
            stack.pop()
            continue
        m = re.match(r"^theorem\s+(\S+)", line)
        if m:
            names.append(".".join(stack + [m.group(1)]))
    return names


def axiom_driver(source: str, qualified: list) -> str:
    """Append `#print axioms` lines before the closing `end W45Principal3D` (inside the namespace)."""
    body = source.rstrip("\n")
    closing = f"end {NAMESPACE}"
    if not body.endswith(closing):
        raise ValueError("the Lean file must end with the namespace closing line")
    body = body[: -len(closing)].rstrip("\n")
    prints = "\n".join(f"#print axioms {q}" for q in qualified)
    return body + "\n\n" + prints + "\n\n" + closing + "\n"


def main() -> dict:
    with open(LEAN_FILE, "r", encoding="utf-8") as handle:
        source = handle.read()
    code, output = run_lean(source)
    body = strip_comments(source)
    qualified = qualified_theorems(body)
    short = [q[len(NAMESPACE) + 1:] for q in qualified]
    status = {
        "lean_version": "4.36.0",
        "file": "lean/Wave45Principal3D.lean",
        "exit_code": code,
        "errors": output.count("error"),
        "warnings": output.count("warning"),
        "theorem_count": len(short),
        "theorems": short,
        "nogo_theorems": sorted(t for t in short if t.split(".")[-1].startswith("nogo_")),
        "sorry_count": len(re.findall(r"\bsorry\b", body)),
        "axiom_declarations": len(re.findall(r"^\s*axiom\s", body, flags=re.M)),
        "native_decide_count": len(re.findall(r"native_decide", body)),
        "imports": len(re.findall(r"^\s*import\s", body, flags=re.M)),
    }
    dcode, dout = run_lean(axiom_driver(source, qualified))
    axioms = {}
    for q, t in zip(qualified, short):
        m = re.search(rf"'{re.escape(q)}' depends on axioms: \[([^\]]*)\]", dout)
        if m:
            axioms[t] = sorted(a.strip() for a in m.group(1).split(",") if a.strip())
        elif re.search(rf"'{re.escape(q)}' does not depend on any axioms", dout):
            axioms[t] = []
        else:
            axioms[t] = ["UNPARSED"]
    status["axioms_driver_exit"] = dcode
    status["axioms"] = axioms
    status["axioms_used"] = sorted({a for v in axioms.values() for a in v})
    status["axiom_free_theorems"] = sum(1 for v in axioms.values() if not v)
    status["axioms_clean"] = dcode == 0 and all(set(v) <= ALLOWED_AXIOMS for v in axioms.values())
    kills = []
    for name, old, new in MUTATIONS:
        if source.count(old) != 1:
            kills.append({"mutation": name, "applied": False, "killed": False})
            continue
        mcode, mout = run_lean(source.replace(old, new))
        kills.append({"mutation": name, "applied": True, "killed": mcode != 0 and "error" in mout})
        print(f"  mutation {name}: {'killed' if kills[-1]['killed'] else 'SURVIVED'}", flush=True)
    status["mutations"] = kills
    status["mutations_total"] = len(kills)
    status["mutations_killed"] = sum(1 for k in kills if k["applied"] and k["killed"])
    status["all_mutations_killed"] = all(k["applied"] and k["killed"] for k in kills)
    status["pass"] = (code == 0 and status["errors"] == 0 and status["warnings"] == 0 and status["sorry_count"] == 0
                      and status["axiom_declarations"] == 0 and status["native_decide_count"] == 0
                      and status["imports"] == 0 and status["axioms_clean"] and status["all_mutations_killed"])
    C.write_json(C.RESULTS / "lean_status.json", status)
    C.record_decision("L", "Lean core proves the exact algebra behind the verdict in pure Init",
                      "q-number laws with the first-order (pi/p)^2 coefficient, the 15 Lorentz relations from the A/B "
                      "split, exact Hermiticity of compressions with the UV-edge confinement and edge-law identities, "
                      "star compatibility of the Drinfeld-Jimbo coproduct at real q, four exact obstructions (W44 "
                      "weight-shift no-go, |q| = 1 star, trace no-go and its positivity form), Theorem A in all six "
                      "directions, the outgoing Koszul sign identity with sector and ghost counts, the charged gff "
                      "norm, chirality, anomalies and ballot gluing; pi and Hilbert-space facts enter as hypotheses",
                      f"theorems={status['theorem_count']}; nogo={len(status['nogo_theorems'])}; mutations killed="
                      f"{status['mutations_killed']}/{status['mutations_total']}; axioms="
                      f"{','.join(status['axioms_used'])}; pass={status['pass']}")
    return status


if __name__ == "__main__":
    res = main()
    print({k: v for k, v in res.items() if k not in ("axioms", "theorems", "mutations")})
    print([(m["mutation"], m["applied"], m["killed"]) for m in res["mutations"] if not m["killed"]])
