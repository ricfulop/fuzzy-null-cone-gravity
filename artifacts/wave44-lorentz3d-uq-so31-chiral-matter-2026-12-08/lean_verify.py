"""Compile the W44-LORENTZ3D Lean core, audit axioms and sorry, and run mutation kill tests.

Writes results/lean_status.json. Mutated sources are piped to `lean --stdin`; no temporary files.
"""
from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path

import common as C  # noqa: E402

LEAN_BIN = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
LEAN_FILE = C.HERE / "lean" / "Wave44Lorentz3D.lean"
NAMESPACE = "W44Lorentz3D"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

# (name, exact source fragment, replacement). Every fragment must occur exactly once; every mutant must fail.
MUTATIONS = [
    ("su2_module_index",
     "qn x (u + d) * qn x (u + 1) - qn x u * qn x (u + d + 1) = qn x d\n",
     "qn x (u + d) * qn x (u + 1) - qn x u * qn x (u + d + 1) = qn x (d + 1)\n"),
    ("hopf_closure_sign",
     "(a - ia) * b + ia * (b - ib) = a * b - ia * ib",
     "(a - ia) * b + ia * (b - ib) = a * b + ia * ib"),
    ("classical_limit_qn",
     "qn (2 : Int) n = n\n",
     "qn (2 : Int) n = n + 1\n"),
    ("spin_half_undeformed",
     "qn x 1 - 1 = 0 := by",
     "qn x 1 - 2 = 0 := by"),
    ("lorentz_split_sign",
     "def K1 : R := Q.I * (Q.b1 - Q.a1)",
     "def K1 : R := Q.I * (Q.a1 - Q.b1)"),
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
    ("LxKx_exact",
     "theorem LxKx : br Q.L1 Q.K1 = 0 := by",
     "theorem LxKx : br Q.L1 Q.K1 = Q.dA := by"),
    ("LzKx_sign",
     "theorem LzKx : br Q.L3 Q.K1 = Q.I * Q.K2 := by",
     "theorem LzKx : br Q.L3 Q.K1 = -(Q.I * Q.K2) := by"),
    ("KyKz_sign",
     "theorem KyKz : br Q.K2 Q.K3 = -(Q.I * Q.L1) := by",
     "theorem KyKz : br Q.K2 Q.K3 = Q.I * Q.L1 := by"),
    ("classical_limit_needs_dB",
     "(h0A : Q.dA = 0) (h0B : Q.dB = 0) :",
     "(h0A : Q.dA = 0) (h0B : Q.dB = Q.dB) :"),
    ("defect_visibility",
     "(hne : Q.dA + Q.dB ≠ 0) : br Q.L1 Q.L2 ≠ Q.I * Q.L3",
     "(hne : Q.dA - Q.dB ≠ 0) : br Q.L1 Q.L2 ≠ Q.I * Q.L3"),
    ("cartan_support_star",
     "(h : a * g = g * b) (hne : a ≠ b) : g = 0",
     "(h : a * g = g * a) (hne : a ≠ b) : g = 0"),
    ("root_vector_fixes_b",
     "(ha : a w = a u + 1) (hb : b w = b u) :",
     "(ha : a w = a u + 1) (hb : b w = b u + 1) :"),
    ("psd_isotropic_diagonal",
     "(h0 : guu = 0) : guv = 0 := by",
     "(h0 : guu = 1) : guv = 0 := by"),
    ("herm_bound_constant",
     "(hcs : zr * zr + zi * zi ≤ d2) : 4 * ((a - b) * (a - b)) ≤ d2",
     "(hcs : zr * zr + zi * zi ≤ d2) : 5 * ((a - b) * (a - b)) ≤ d2"),
    ("lb_graviton",
     "lb wG = 4 := by",
     "lb wG = 3 := by"),
    ("lb_graviton_fermion",
     "lb (sumset wG wF) = 5",
     "lb (sumset wG wF) = 4"),
    ("lb_two_gravitons",
     "lb (sumset wG wG) = 8",
     "lb (sumset wG wG) = 7"),
    ("trace_identity_sign",
     "phi (L * (X * Y - Y * X + I * L)) = I * (phi (Y * Y) + phi (L * L))",
     "phi (L * (X * Y - Y * X + I * L)) = I * (phi (Y * Y) - phi (L * L))"),
    ("theorem_A_needs_commuting_state",
     "(hcomm : rho * X = X * rho)\n    (hY",
     "(hcomm : rho * X = rho * X)\n    (hY"),
    ("vector_relation_zx_sign",
     "zx : Lx * Kz - Kz * Lx = I * (-Ky)",
     "zx : Lx * Kz - Kz * Lx = I * Ky"),
    ("trace_nogo_sign",
     "tr (Y * Y) = -tr (L * L) := by",
     "tr (Y * Y) = tr (L * L) := by"),
    ("transverse_floor_tight",
     "(hM : M * M ≤ J * J) : 2 * J ≤ J * (J + 2) - M * M := by",
     "(hM : M * M ≤ J * J) : 2 * J + 1 ≤ J * (J + 2) - M * M := by"),
    ("tri_add_cross_term",
     "tri (m + n) = tri m + tri n + m * n\n",
     "tri (m + n) = tri m + tri n + m * n + 1\n"),
    ("koszul_parity",
     "tri n % 2 = n / 2 % 2\n",
     "tri n % 2 = (n + 1) / 2 % 2\n"),
    ("graded_cancellation",
     "(tri nL + tri nR + nL / 2 + nR / 2) % 2 = 0 := by",
     "(tri nL + tri nR + nL / 2 + nR / 2) % 2 = 1 := by"),
    ("cross_sign_both_odd",
     "nL * nR % 2 = 1 ↔ (nL % 2 = 1 ∧ nR % 2 = 1)",
     "nL * nR % 2 = 1 ↔ (nL % 2 = 1 ∨ nR % 2 = 1)"),
    ("catalan_dimensions",
     "[1, 1, 1, 2, 2, 5, 5, 14, 14]",
     "[1, 1, 1, 2, 2, 5, 5, 14, 15]"),
    ("naive_ghost_total",
     "= 1012 := by",
     "= 1013 := by"),
    ("fullword_ghost_total",
     "= 484 := by",
     "= 483 := by"),
    ("graded_ghost_total",
     "% 2 == 1) = 0 := by decide +kernel",
     "% 2 == 1) = 1 := by decide +kernel"),
    ("mixed_puncture_strands",
     "(nf + 4) / 2 % 2 = tri nf % 2",
     "(nf + 2) / 2 % 2 = tri nf % 2"),
    ("graviton_b_weights_even",
     "def bG : List Int := [0, 0, 0, 0, 0, 4, 2, 0, -2, -4]",
     "def bG : List Int := [0, 0, 0, 0, 0, 3, 2, 0, -2, -4]"),
    ("weyl_intertwiner_weight",
     "(h11 : t11 * (1 / 2) = 0)",
     "(h11 : t11 * 0 = 0)"),
    ("anomaly_charge",
     "(3, -4, -1)",
     "(3, -4, 1)"),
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


def main() -> dict:
    with open(LEAN_FILE, "r", encoding="utf-8") as handle:
        source = handle.read()
    code, output = run_lean(source)
    body = strip_comments(source)
    qualified = qualified_theorems(body)
    short = [q[len(NAMESPACE) + 1:] for q in qualified]
    status = {
        "lean_version": "4.36.0",
        "file": "lean/Wave44Lorentz3D.lean",
        "exit_code": code,
        "errors": output.count("error"),
        "warnings": output.count("warning"),
        "theorem_count": len(short),
        "theorems": short,
        "sorry_count": len(re.findall(r"\bsorry\b", body)),
        "axiom_declarations": len(re.findall(r"^\s*axiom\s", body, flags=re.M)),
        "native_decide_count": len(re.findall(r"native_decide", body)),
        "imports": len(re.findall(r"^\s*import\s", body, flags=re.M)),
    }
    driver = source.rstrip("\n") + "\n\n" + "\n".join(f"#print axioms {q}" for q in qualified) + "\n"
    dcode, dout = run_lean(driver)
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
    status["axioms_clean"] = dcode == 0 and all(set(v) <= ALLOWED_AXIOMS for v in axioms.values())
    kills = []
    for name, old, new in MUTATIONS:
        if source.count(old) != 1:
            kills.append({"mutation": name, "applied": False, "killed": False})
            continue
        mcode, mout = run_lean(source.replace(old, new))
        kills.append({"mutation": name, "applied": True, "killed": mcode != 0 and "error" in mout})
    status["mutations"] = kills
    status["mutations_total"] = len(kills)
    status["mutations_killed"] = sum(1 for k in kills if k["applied"] and k["killed"])
    status["all_mutations_killed"] = all(k["applied"] and k["killed"] for k in kills)
    status["pass"] = (code == 0 and status["errors"] == 0 and status["warnings"] == 0 and status["sorry_count"] == 0
                      and status["axiom_declarations"] == 0 and status["native_decide_count"] == 0
                      and status["imports"] == 0 and status["axioms_clean"] and status["all_mutations_killed"])
    C.write_json(C.RESULTS / "lean_status.json", status)
    C.record_decision("L", "Lean core proves the exact algebra behind the verdict in pure Init",
                      "the 15 Lorentz relations from the A/B split (11 exact, 4 deformed by dA +/- dB), the weight-shift "
                      "no-go for the Lorentz star, the p-independent IR Hermiticity bound, Theorem A in all six boost/"
                      "rotation instances with the trace no-go, the Koszul sewing signs and ghost totals, the no-mirror "
                      "parity and the anomaly sums; statements about pi or Hilbert-space operators enter as hypotheses",
                      f"theorems={status['theorem_count']}; mutations killed={status['mutations_killed']}/"
                      f"{status['mutations_total']}; axioms={','.join(status['axioms_used'])}; pass={status['pass']}")
    return status


if __name__ == "__main__":
    res = main()
    print({k: v for k, v in res.items() if k not in ("axioms", "theorems", "mutations")})
    print([(m["mutation"], m["applied"], m["killed"]) for m in res["mutations"] if not m["killed"]])
