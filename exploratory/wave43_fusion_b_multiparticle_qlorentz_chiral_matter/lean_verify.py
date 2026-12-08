"""Compile the W43-FUSION-B Lean core, audit axioms and sorry, and run mutation kill tests.

Writes results/lean_status.json. Mutated sources are piped to `lean --stdin`; no temporary files.
"""
from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path

import common as C  # noqa: E402

LEAN_BIN = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
LEAN_FILE = C.HERE / "lean" / "Wave43FusionB.lean"
NAMESPACE = "W43FusionB"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

# (name, exact source fragment, replacement). Every fragment must occur exactly once; every mutant must fail.
MUTATIONS = [
    ("chebyshev_index",
     "qn x (a + 1) * qn x (b + 1) - qn x a * qn x b = qn x (a + b + 1)",
     "qn x (a + 1) * qn x (b + 1) - qn x a * qn x b = qn x (a + b + 2)"),
    ("lattice_weight_index",
     "- qn x n * qn x n = qn x (2 * n + 1) := by",
     "- qn x n * qn x n = qn x (2 * n + 2) := by"),
    ("level_difference_index",
     "= qn x d * qn x (2 * n + d)\n",
     "= qn x d * qn x (2 * n + d + 1)\n"),
    ("su11_sign",
     "= -(qn x (c + 2 * n))",
     "= qn x (c + 2 * n)"),
    ("hopf_closure_sign",
     "(a - ia) * b + ia * (b - ib) = a * b - ia * ib",
     "(a - ia) * b + ia * (b - ib) = a * b + ia * ib"),
    ("classical_limit",
     "qn (2 : Int) n = n\n",
     "qn (2 : Int) n = n + 1\n"),
    ("primitive_witness",
     "≠ (2 : Rat) * 2 - (1 / 2) * (1 / 2)",
     "≠ (2 : Rat) * 2 - 1"),
    ("tri_closed_form",
     "2 * tri n + n = n * n\n",
     "2 * tri n + n = n * n + 1\n"),
    ("koszul_parity",
     "tri n % 2 = n / 2 % 2\n",
     "tri n % 2 = (n + 1) / 2 % 2\n"),
    ("graded_cancellation",
     "(tri n + n / 2) % 2 = 0",
     "(tri n + n / 2) % 2 = 1"),
    ("naive_flip_residues",
     "(n % 4 = 2 ∨ n % 4 = 3)",
     "(n % 4 = 1 ∨ n % 4 = 2)"),
    ("mixed_puncture_strands",
     "(nf + 4) / 2 % 2 = tri nf % 2",
     "(nf + 2) / 2 % 2 = tri nf % 2"),
    ("naive_ghost_total",
     "= 625 := by",
     "= 626 := by"),
    ("sign_window_floor",
     "∧ 5 ≤ p / 2 + 1",
     "∧ 6 ≤ p / 2 + 1"),
    ("multiplicity_jump",
     "= cnt (p - 3) (p / 2 - 4) (p - 3) + 1",
     "= cnt (p - 3) (p / 2 - 4) (p - 3) + 2"),
    ("count_closed_form",
     "cnt d s a = min a (s + 1)",
     "cnt d s a = min a s"),
    ("indefinite_bound",
     "    hu < 0 := by",
     "    hu < -1 := by"),
    ("physical_window",
     "(0 < m2 + s ∧ m2 + s < p)",
     "(0 < m2 + s ∧ m2 + s + 1 < p)"),
    ("telescoping_base",
     "sumDiff t n = t n - t 0",
     "sumDiff t n = t n"),
    ("residue_sign",
     "(hr : r * (z2 * fp) = -1) : r < 0",
     "(hr : r * (z2 * fp) = 1) : r < 0"),
    ("ghost_sum_sign",
     "(hs : S * (1 + w) = -w) : S < 0",
     "(hs : S * (1 + w) = w) : S < 0"),
    ("task_map_pi_bound",
     "(hpi : 9 < pisq)",
     "(hpi : 0 < pisq)"),
    ("inv3_box_window",
     "(hz1 : z ≤ 1 / 32)",
     "(hz1 : z ≤ 4)"),
    ("twist_parity",
     "(1 : Int) ≠ 2 * (p * (2 * m + 1))",
     "(2 : Int) ≠ 2 * (p * (2 * m + 1))"),
    ("trace_identity_sign",
     "phi (L * (X * Y - Y * X + I * L)) = I * (phi (Y * Y) + phi (L * L))",
     "phi (L * (X * Y - Y * X + I * L)) = I * (phi (Y * Y) - phi (L * L))"),
    ("theorem_A_needs_commuting_state",
     "(hcomm : rho * X = X * rho)\n    (hY",
     "(hcomm : rho * X = rho * X)\n    (hY"),
    ("helicity_floor_strict",
     "κ * κ * ws xs ≤ wl2 xs",
     "κ * κ * ws xs < wl2 xs"),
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


def main() -> dict:
    with open(LEAN_FILE, "r", encoding="utf-8") as handle:
        source = handle.read()
    code, output = run_lean(source)
    body = strip_comments(source)
    theorems = re.findall(r"^theorem\s+(\S+)", body, flags=re.M)
    status = {
        "lean_version": "4.36.0",
        "file": "lean/Wave43FusionB.lean",
        "exit_code": code,
        "errors": output.count("error"),
        "warnings": output.count("warning"),
        "theorem_count": len(theorems),
        "theorems": theorems,
        "sorry_count": len(re.findall(r"\bsorry\b", body)),
        "axiom_declarations": len(re.findall(r"^\s*axiom\s", body, flags=re.M)),
        "native_decide_count": len(re.findall(r"native_decide", body)),
        "imports": len(re.findall(r"^\s*import\s", body, flags=re.M)),
    }
    driver = source.rstrip("\n") + "\n\n" + "\n".join(f"#print axioms {NAMESPACE}.{t}" for t in theorems) + "\n"
    dcode, dout = run_lean(driver)
    axioms = {}
    for t in theorems:
        m = re.search(rf"'{NAMESPACE}\.{re.escape(t)}' depends on axioms: \[([^\]]*)\]", dout)
        if m:
            axioms[t] = sorted(a.strip() for a in m.group(1).split(",") if a.strip())
        elif re.search(rf"'{NAMESPACE}\.{re.escape(t)}' does not depend on any axioms", dout):
            axioms[t] = []
        else:
            axioms[t] = ["UNPARSED"]
    status["axioms_driver_exit"] = dcode
    status["axioms"] = axioms
    status["axioms_used"] = sorted({a for v in axioms.values() for a in v})
    status["axioms_clean"] = all(set(v) <= ALLOWED_AXIOMS for v in axioms.values())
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
                      "q-number identities over any commutative ring, the Koszul/Fermi-loop parity, the full-Hopf "
                      "sign window and multiplicity jump, the B2 residue signs and Theorem A; statements about pi enter "
                      "as rational hypotheses",
                      f"theorems={status['theorem_count']}; mutations killed={status['mutations_killed']}/"
                      f"{status['mutations_total']}; pass={status['pass']}")
    return status


if __name__ == "__main__":
    res = main()
    print({k: v for k, v in res.items() if k not in ("axioms", "theorems", "mutations")})
    print([(m["mutation"], m["killed"]) for m in res["mutations"] if not m["killed"]])
    print(res["axioms"])
