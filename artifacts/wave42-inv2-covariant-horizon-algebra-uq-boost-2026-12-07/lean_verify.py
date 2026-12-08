"""Compile the W42-INV2 Lean core, audit axioms and sorry, and run mutation kill tests.

Writes results/lean_status.json. Mutated sources are piped to `lean --stdin`; no temporary files.
"""
from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path

import common as C  # noqa: E402

LEAN_BIN = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
LEAN_FILE = C.HERE / "lean" / "Wave42Inv2.lean"
NAMESPACE = "W42Inv2"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

MUTATIONS = [
    ("trace_identity_sign",
     "phi (L * (X * Y - Y * X + I * L)) = I * (phi (Y * Y) + phi (L * L))",
     "phi (L * (X * Y - Y * X + I * L)) = I * (phi (Y * Y) - phi (L * L))"),
    ("theorem_A_needs_commuting_state",
     "(hcomm : rho * X = X * rho)\n    (hY",
     "(hcomm : rho * X = rho * X)\n    (hY"),
    ("cauchy_schwarz_strict",
     "dot u v * dot u v ≤ nsq u * nsq v",
     "dot u v * dot u v < nsq u * nsq v"),
    ("floor_strict",
     "nsq u ≤ nsq v := by",
     "nsq u < nsq v := by"),
    ("shell_gap_plus_one",
     "j ≤ j * (j + 1) - m * m := by\n  have h1",
     "j + 1 ≤ j * (j + 1) - m * m := by\n  have h1"),
    ("ir_floor_two",
     "(hsum : 2 ≤ y + z) : 1 ≤ z",
     "(hsum : 2 ≤ y + z) : 2 ≤ z"),
    ("mirror_floor_value",
     "(7457 / 1000) * (7457 / 1000) * Z\n",
     "(7458 / 1000) * (7458 / 1000) * Z\n"),
    ("mirror_ratio_value",
     "(7457 / 1000) * (7457 / 1000) < D",
     "(7458 / 1000) * (7458 / 1000) < D"),
    ("chebyshev_index",
     "qn x (a + 1) * qn x (b + 1) - qn x a * qn x b = qn x (a + b + 1)",
     "qn x (a + 1) * qn x (b + 1) - qn x a * qn x b = qn x (a + b + 2)"),
    ("qgn_structure_index",
     "= qn x (2 * n + 5) := by",
     "= qn x (2 * n + 4) := by"),
    ("su11_sign",
     "= -(qn x (c + 2 * n))",
     "= qn x (c + 2 * n)"),
    ("register_index",
     "qn x (c + d + 1) * qn x c = qn x d\n",
     "qn x (c + d + 1) * qn x c = qn x (d + 1)\n"),
    ("classical_limit",
     "qn (2 : Int) n = n\n",
     "qn (2 : Int) n = n + 1\n"),
    ("baseline_norm",
     "(15 / 7) * (15 / 7) = 2725 / 49",
     "(15 / 7) * (15 / 7) = 2726 / 49"),
    ("wall_above_floor",
     "(7457 / 1000 : Rat) * (7457 / 1000) < 2725 / 49",
     "(7458 / 1000 : Rat) * (7458 / 1000) < 2725 / 49"),
    ("slack_conservation",
     "(b + Δ) - (Q + Δ) = b - Q := by",
     "(b + Δ) - (Q + Δ) = b - Q + 1 := by"),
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
        "file": "lean/Wave42Inv2.lean",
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
    C.record_decision("L", "Lean core states facts about pi and exp through rational hypotheses",
                      "pure Init has no real analysis; exp(-2 pi) <= 1/535 enters the mirror floor as a hypothesis "
                      "and the trace identity is proved in any ring with a central unit I",
                      f"theorems={status['theorem_count']}; mutations killed={status['mutations_killed']}/"
                      f"{status['mutations_total']}; pass={status['pass']}")
    return status


if __name__ == "__main__":
    res = main()
    print({k: v for k, v in res.items() if k not in ("axioms", "theorems", "mutations")})
    print([(m["mutation"], m["killed"]) for m in res["mutations"]])
    print(res["axioms"])
