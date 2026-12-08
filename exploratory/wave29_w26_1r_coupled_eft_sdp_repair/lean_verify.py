"""Replay the Lean certificate: build, source scan, axiom audit and live mutations.

  * Lean 4.36.0 compiles lean/W26_1R_Certificate.lean with `-j1`: exit 0, no warning, no error;
  * the source (comments stripped) has no import, sorry, admit, native_decide, ofReduceBool,
    implemented_by, extern, unsafe or axiom declaration;
  * `#print axioms` for every theorem reports a subset of {propext, Quot.sound};
  * every mutant (a changed literal or relation) is rejected by Lean when piped through --stdin.

    python lean_verify.py         write results/lean_verify.json
"""
from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import verdict as V  # noqa: E402

LEAN_FILE = LANE / "lean" / "W26_1R_Certificate.lean"
RESULTS = LANE / "results"
ALLOWED_AXIOMS = {"propext", "Quot.sound"}
FORBIDDEN = ("sorry", "admit", "native_decide", "ofReduceBool", "implemented_by", "extern", "unsafe")


def lean_binary() -> str:
    env = os.environ.get("LEAN_BIN")
    if env:
        return env
    cand = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
    return str(cand) if cand.exists() else "lean"


def run_lean(args: list[str], stdin: str | None = None) -> tuple[int, str]:
    env = dict(os.environ, ELAN_OFFLINE="1", LEAN_NUM_THREADS="1")
    p = subprocess.run([lean_binary(), *args], input=stdin, capture_output=True, text=True, env=env, cwd=LEAN_FILE.parent,
                       timeout=1800)
    return p.returncode, p.stdout + p.stderr


def strip_comments(src: str) -> str:
    src = re.sub(r"/-.*?-/", "", src, flags=re.S)
    return re.sub(r"--[^\n]*", "", src)


def theorem_names(src: str) -> list[str]:
    return re.findall(r"^theorem\s+([A-Za-z0-9_']+)", src, flags=re.M)


def mutations(src: str) -> list[tuple[str, str, str]]:
    """(label, old, new): each old string occurs once; the mutated file must fail to compile."""
    eta0 = re.search(r"def eta100 : List Q := \[\(q (\d+)", src).group(0)
    eta0_new = eta0[:-1] + str((int(eta0[-1]) + 1) % 10)
    fourth = "cutFrom phiU 0 3 (q 1 100) < smearFrom eta100 0 3 (q 1 100)"
    return [
        # C1
        ("beta2_per_unit_weight", "(mom phiU 0 - mom phiU 2) ≈ (q 1759 660)", "(mom phiU 0 - mom phiU 2) ≈ (q 1759 661)"),
        ("phiU_mu2", "mom phiU 2 ≈ (q 221 1980)", "mom phiU 2 ≈ (q 221 1981)"),
        ("threshold_order", "d3J3x1_const < d3J3x1_ap", "d3J3x1_ap < d3J3x1_const"),
        ("pg_functional_coefficient", "def pg_cg : List Q := [(q 3054739 200000)", "def pg_cg : List Q := [(q 3054738 200000)"),
        ("rn_gamma", "- mom (omPoly 3 3 rn_cb) 2 ≈ (q 43597405141 64864800000)",
         "- mom (omPoly 3 3 rn_cb) 2 ≈ (q 43597405142 64864800000)"),
        ("pure_weight_rule", "net G_pure_g2 (q 2753 10000) ≤ 0", "net G_pure_g2 (q 2752 10000) ≤ 0"),
        ("rn_2x2_weight_minimal", "net G_rn_wgc_2x2 (q 1261 5000) ≤ 0", "net G_rn_wgc_2x2 (q 1260 5000) ≤ 0"),
        ("c1_tot_5x5", "theorem rn_wgc_5x5_c1_tot : (q 1263409 20000)", "theorem rn_wgc_5x5_c1_tot : (q 1263408 20000)"),
        ("psi5_mu4", "mom psi5 4 ≈ (q 9 130)", "mom psi5 4 ≈ (q 9 131)"),
        ("hgamma_c0", "(1 : Q) / (q 1759 660) ≈ (q 660 1759)", "(1 : Q) / (q 1759 660) ≈ (q 660 1758)"),
        # C2
        ("eta_value", eta0, eta0_new),
        ("fourth_moment_direction", fourth, "smearFrom eta100 0 3 (q 1 100) < cutFrom phiU 0 3 (q 1 100)"),
        ("eta_polynomial", "def etaPoly0 : List Q := [(0 : Q), ", "def etaPoly0 : List Q := [(q 1 1000000), "),
        # M2
        ("hpsi_native", "3 * (q 20 403) < 21", "3 * (q 20 403) < 20"),
        ("kappa20_bound", "kappa20Ub < (q 10005 10000)", "kappa20Ub < (q 10004 10000)"),
        ("kappa_order", "kappa20Ub < kappa0Ub", "kappa0Ub < kappa20Ub"),
        ("t2_cover", "bT2min * bT2min ≤ (403 * 403 : Q) / 10", "bT2min * bT2min ≤ (403 * 403 : Q) / 11"),
        # m1
        ("m1_upper_decimal", "wHi ≤ (q (-270129) ", "wHi ≤ (q (-270130) "),
        ("m1_lower_decimal", "(q (-27013) 10000000000000000000000000) < wLo", "(q (-27012) 10000000000000000000000000) < wLo"),
        ("jacobi_coefficient", "jacY 2 0 6 ≈ [(1 : Q), (-18 : Q), (45 : Q)]", "jacY 2 0 6 ≈ [(1 : Q), (-17 : Q), (45 : Q)]"),
        ("label_I3", "≈ (q (-43) 77)", "≈ (q (-43) 78)"),
        ("label_K3", "≈ (q (-61) 572)", "≈ (q (-61) 573)"),
        # the exact-rational kernel itself
        ("positive_denominator_guard", "¬ (q 1 0 ≈ q 1 0)", "(q 1 0 ≈ q 1 0)"),
        ("norm_definition", "⟨a.num / (g : Int), a.den / (g : Int)⟩", "⟨a.num / (g : Int), a.den / (g : Int) + 1⟩"),
        ("moment_definition", "c / qn (j + k + 1) + momFrom", "c / qn (j + k + 2) + momFrom"),
    ]


def main() -> int:
    src = LEAN_FILE.read_text(encoding="utf-8")
    rc_v, out_v = run_lean(["--version"])
    version_ok = rc_v == 0 and "4.36.0" in out_v
    rc, out = run_lean(["-j1", LEAN_FILE.name])
    build_ok = rc == 0 and "warning" not in out.lower() and "error" not in out.lower()
    body = strip_comments(src)
    scan = {w: bool(re.search(rf"\b{re.escape(w)}\b", body)) for w in FORBIDDEN}
    scan["import"] = bool(re.search(r"^\s*import\b", body, flags=re.M))
    scan["axiom_declaration"] = bool(re.search(r"^\s*axiom\b", body, flags=re.M))
    names = theorem_names(src)
    driver = src.rstrip("\n") + "\n" + "\n".join(f"#print axioms W261R.{n}" for n in names) + "\n"
    rc_a, out_a = run_lean(["-j1", "--stdin"], stdin=driver)
    axioms: dict[str, list[str]] = {}
    for n in names:
        m = re.search(rf"'W261R\.{re.escape(n)}' depends on axioms: \[([^\]]*)\]", out_a)
        if m:
            axioms[n] = sorted(a.strip() for a in m.group(1).split(",") if a.strip())
        elif re.search(rf"'W261R\.{re.escape(n)}' does not depend on any axioms", out_a):
            axioms[n] = []
    used = sorted({a for v in axioms.values() for a in v})
    axioms_ok = rc_a == 0 and len(axioms) == len(names) and set(used) <= ALLOWED_AXIOMS
    muts = []
    for label, old, new in mutations(src):
        count = src.count(old)
        if count != 1:
            muts.append({"mutation": label, "applied": False, "killed": False, "count": count})
            continue
        rc_m, out_m = run_lean(["-j1", "--stdin"], stdin=src.replace(old, new))
        killed = rc_m != 0 and "error" in out_m.lower()
        muts.append({"mutation": label, "applied": True, "killed": killed})
    checks = {
        "lean_version_4_36_0": version_ok,
        "build_exit_0_no_warnings": build_ok,
        "source_scan_clean": not any(scan.values()),
        "axioms_within_propext_quot_sound": axioms_ok,
        "every_mutant_killed": bool(muts) and all(m["applied"] and m["killed"] for m in muts),
    }
    doc = {"file": "lean/W26_1R_Certificate.lean", "theorems": len(names), "axioms_used": used,
           "axiom_free_theorems": sum(1 for v in axioms.values() if not v), "per_theorem_axioms": axioms,
           "source_scan": scan, "mutations": muts, "mutants_killed": sum(m["killed"] for m in muts),
           "checks": checks,
           "deliverables": {"D.lean_clean": all(checks[k] for k in ("lean_version_4_36_0", "build_exit_0_no_warnings",
                                                                        "source_scan_clean", "axioms_within_propext_quot_sound")),
                            "D.lean_mutations_killed": checks["every_mutant_killed"]}}
    (RESULTS / "lean_verify.json").write_text(V.dump_strict_json(doc), encoding="utf-8")
    print(f"theorems {len(names)}; axioms used {used}; axiom-free {doc['axiom_free_theorems']}; "
          f"mutants killed {doc['mutants_killed']}/{len(muts)}")
    for k, v in checks.items():
        print(f"{k}: {v}")
    return 0 if all(checks.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
