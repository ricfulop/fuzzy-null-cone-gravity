"""Compile lean/Pilot24J.lean (Lean 4.36.0, pure Init), check warnings, sorry, native_decide and axioms,
run the live mutations through `lean --stdin`, and write lean/status.json."""
import os
from pathlib import Path
import re
import resource
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common24j as c  # noqa: E402

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SRC = "lean/Pilot24J.lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
MUTATIONS = [
    ("coeff_R1_off_by_one", "= 313 / 2500 := by decide +kernel", "= 314 / 2500 := by decide +kernel"),
    ("residue_cf5_claims_q", "laurent q 3 (-1) = 0 := by", "laurent q 3 (-1) = q := by"),
    ("ray_sign_flip", "fun f => S f + dot4 (C f) g + c f * A", "fun f => S f + dot4 (C f) g - c f * A"),
    ("bosonic_bound_tightened", "44041138 / 10000000 ≤ (3 + 2 * z3) - 1", "44041139 / 10000000 ≤ (3 + 2 * z3) - 1"),
    ("measured_verdict_drops_G2", ".pilotFail [(.g2, .structural), (.g4, .structural)] := by decide",
     ".pilotFail [(.g4, .structural)] := by decide"),
    ("x02_containment_reversed", "(h1 : cvlo ≤ blo + slo)", "(h1 : blo + slo ≤ cvlo)"),
]


def strip_comments(text):
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    return re.sub(r"--[^\n]*", "", text)


def run_lean(args, stdin=None):
    env = dict(os.environ, ELAN_OFFLINE="1")
    return subprocess.run([LEAN, *args], input=stdin, capture_output=True, text=True, env=env,
                          cwd=c.ROOT, check=False)


def axioms(stdout):
    out = {}
    for m in re.finditer(r"'([\w.]+)' depends on axioms: \[([^\]]*)\]", stdout):
        out[m.group(1)] = sorted(a.strip() for a in m.group(2).split(",") if a.strip())
    for m in re.finditer(r"'([\w.]+)' does not depend on any axioms", stdout):
        out[m.group(1)] = []
    return out


def check():
    src = (c.ROOT / SRC).read_text()
    body = strip_comments(src)
    version = run_lean(["--version"]).stdout.strip()
    main = run_lean([SRC])
    ax = axioms(main.stdout)
    theorems = re.findall(r"^theorem (\w+)", src, flags=re.M)
    printed = re.findall(r"^#print axioms Pilot24J\.(\w+)", src, flags=re.M)
    muts = []
    for name, old, new in MUTATIONS:
        if src.count(old) != 1:
            raise ValueError(f"mutation anchor for {name} occurs {src.count(old)} times")
        res = run_lean(["--stdin"], stdin=src.replace(old, new))
        muts.append({"name": name, "exit_code": res.returncode,
                     "killed": res.returncode != 0 and "error" in res.stdout})
    return {
        "lean_version": version, "file": SRC, "file_sha256": c.sha256_file(SRC),
        "exit_code": main.returncode, "warnings": main.stdout.count("warning"),
        "errors": main.stdout.count("error"),
        "sorry_free": "sorry" not in body, "native_decide_free": "native_decide" not in body,
        "imports": re.findall(r"^import (\S+)", src, flags=re.M),
        "theorems": theorems, "axioms_printed_for_every_theorem": sorted(printed) == sorted(theorems),
        "axioms": ax, "axioms_allowed": sorted(ALLOWED),
        "axioms_ok": len(ax) == len(theorems) and all(set(v) <= ALLOWED for v in ax.values()),
        "mutations": muts, "mutations_killed": sum(m["killed"] for m in muts),
        "covers": [
            "Beta(3,3) mean (a+b)/2 and the exact a3^2 row coefficients 313/2500 (R1), 629/20000 (R2)",
            "Laurent bookkeeping: s^-1 coefficient of a3^2 t u / s / s^k is q (k = 1) and 0 (k = 3)",
            "rank lemma: targets unchanged along (g - A y, A) whenever C y = c; no finite bound on A",
            "bosonic (6.13) slack >= 44041138/10^7 given zeta(3) >= 12020569/10^7",
            "X02 conversion containment soundness; X03 edge separation and inseparability",
            "hand model of verdict.pilot_verdict: measured, sensitivity, stop rule, grade flips",
        ],
        "not_covered": ["G0 arb enclosures", "G3 Krawczyk tiling and regularity of [C]", "sympy BKZ transcription",
                        "zeta(3) enclosure", "C5 classifier code", "extraction from verdict.py (model is by hand)"],
    }


if __name__ == "__main__":
    c.wait_for_load()
    cpu0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    status = check()
    cpu1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = round((cpu1.ru_utime + cpu1.ru_stime) - (cpu0.ru_utime + cpu0.ru_stime), 2)
    status["cpu_s_children"] = cpu
    c.ledger_add({"part": "R", "job": "lean_check", "cpu_s": cpu, "wall_s": None,
                  "load_1min_first_check": None, "load_1min_at_start": round(os.getloadavg()[0], 2),
                  "waited_s": None, "threads_cap": 1})
    c.write_json("lean/status.json", status)
    print({k: status[k] for k in ("exit_code", "warnings", "errors", "sorry_free", "axioms_ok",
                                  "mutations_killed")}, file=sys.stderr)
    if not (status["exit_code"] == 0 and status["warnings"] == 0 and status["axioms_ok"]
            and status["mutations_killed"] == len(MUTATIONS)):
        print(run_lean([SRC]).stdout[:4000], file=sys.stderr)
        sys.exit(1)
