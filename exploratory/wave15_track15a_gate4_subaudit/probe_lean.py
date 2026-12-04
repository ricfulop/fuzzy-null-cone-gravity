"""Probe 3: compile Gate 4's Lean file, read its axioms, and run live mutations (own code).

Gate4.lean is read with `git show <commit>:<path>` into a scratch work directory; each
mutation is a single textual edit applied to a fresh copy and must make the file fail.
The audit's own Gate4AuditTwist.lean is compiled the same way.  Offline toolchain only.

Usage: python3 probe_lean.py --work DIR [--out lean_results.json]
"""
import argparse
import hashlib
import json
import os
import re
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
COMMIT = "4d63c022111e30aba61ed7f966c549e4509c4330"
PATH = "exploratory/wave14_gate4_heterotic_z12_ftheory/Gate4.lean"
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
CLEAN_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

# (id, target theorem, old text, new text, what the mutation tests)
MUTATIONS = [
    ("M1_kernel", "doublet_triplet_splitting", "shift (2*(n1+n2)) [10, 11]", "shift (2*(n1+n2)) [9, 11]",
     "imported paper kernel changed"),
    ("M2_minus_rule", "doublet_triplet_splitting", "shift (2*(n1+n2)) [10, 11]", "shift (10*(n1+n2)) [10, 11]",
     "dual-consistent -2 ntilde twist (= 10(n1+n2) mod 12) instead of +2"),
    ("M3_basis_inverse", "coinvariant_integral_basis", "[[2, 2, 2, 1, 2, 2, 2, 1]", "[[2, 2, 2, 2, 2, 2, 2, 1]",
     "one entry of the integral basis inverse"),
    ("M4_chern_roots", "chern_twist_factor", "pairSum [1, 1, 1, 4, 5]", "pairSum [1, 1, 1, 4, 6]",
     "Chern-root shifts of the split bundle"),
    ("M5_drop_hflat", "integral_chern_anomaly", "(hflat : 12*flatSquare = 0) ", "",
     "remove the 12-torsion hypothesis on the flat character square"),
    ("M6_twist", "determinant_character", "def twist : Nat := (7 * (n1+n2)) % 12", "def twist : Nat := (5 * (n1+n2)) % 12",
     "twist character"),
    ("M7_euler_chars", "no_vectorlike_tens", "[0, 2, 3, 4, 6, 8, 9, 10]", "[0, 2, 3, 4, 6, 8, 9, 11]",
     "one Euler character of the 10 sector"),
    ("M8_hypercharge", "charge_conservation", "[[1, -4, 3]", "[[1, -4, 4]", "one operator hypercharge"),
    ("M9_yukawa_rank", "eft_control_yukawas_rank_three", "det3 (diag3 1 (5^4) (5^8)) ≠ 0",
     "det3 (diag3 0 (5^4) (5^8)) ≠ 0", "rank of the up-type control texture"),
    ("M10_d8_count", "hidden_d8_counts", "(8 + 4 * (8 * 7 / 2) + 128 : Nat) = 992", "(8 + 4 * (8 * 7 / 2) + 120 : Nat) = 992",
     "128 projected E8' states"),
]

# appended to an unmutated copy: instantiation (non-vacuity) checks
INSTANTIATION = """
example : (0 + Wave14Gate4.chernDifferenceFactor*0) + 0 = (0:Int) :=
  Wave14Gate4.integral_chern_anomaly 0 0 0 (by decide) (by decide)
example (x : Int) (h : 12*x = 0) : x = 0 := by omega
"""


def env():
    e = dict(os.environ)
    e.update({"ELAN_OFFLINE": "1", "OMP_NUM_THREADS": "2"})
    return e


def compile_file(path):
    r = subprocess.run([str(LEAN), path.name], cwd=path.parent, capture_output=True, text=True, timeout=600, env=env())
    out = (r.stdout + r.stderr).strip()
    return r.returncode, out


def parse_axioms(text):
    res = {}
    for line in text.splitlines():
        m = re.match(r"'([^']+)' depends on axioms: \[(.*)\]", line)
        if m:
            res[m.group(1)] = [a.strip() for a in m.group(2).split(",") if a.strip()]
        m = re.match(r"'([^']+)' does not depend on any axioms", line)
        if m:
            res[m.group(1)] = []
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=HERE / "lean_results.json")
    a = ap.parse_args()
    a.work.mkdir(parents=True, exist_ok=True)
    src = subprocess.run(["git", "show", f"{COMMIT}:{PATH}"], cwd=HERE, capture_output=True, text=True, check=True).stdout
    out = {"lean": str(LEAN.name), "toolchain": "leanprover/lean4 v4.36.0 (offline)",
           "gate4_sha256": hashlib.sha256(src.encode()).hexdigest(), "gate4_lines": src.count("\n")}
    thms = re.findall(r"^theorem (\w+)", src, flags=re.M)
    out["gate4_theorems"] = thms
    out["gate4_imports"] = re.findall(r"^import (\S+)", src, flags=re.M)
    out["gate4_has_sorry"] = bool(re.search(r"\bsorry\b", src))
    out["gate4_has_native_decide"] = "native_decide" in src
    base = a.work / "orig" / "Gate4.lean"
    base.parent.mkdir(exist_ok=True)
    base.write_text(src)
    rc, txt = compile_file(base)
    ax = parse_axioms(txt)
    out["original"] = {"returncode": rc, "warnings": txt.count("warning"), "errors": txt.count("error"),
                       "axioms": ax, "all_axioms_clean": all(set(v) <= CLEAN_AXIOMS for v in ax.values()),
                       "axiom_reports": len(ax)}
    inst = a.work / "inst" / "Gate4.lean"
    inst.parent.mkdir(exist_ok=True)
    inst.write_text(src + INSTANTIATION)
    rc_i, txt_i = compile_file(inst)
    out["instantiation"] = {"returncode": rc_i, "note": "integral_chern_anomaly is satisfiable (x = 0) and its Int "
                            "hypotheses 12*x = 0 already force x = 0: the theorem is arithmetic around an assumed "
                            "H^4 = Z identification, which probe_cohomology.py supports (H_2 = Z, torsion-free)."}
    muts = []
    for mid, target, old, new, what in MUTATIONS:
        if src.count(old) != 1:
            muts.append({"id": mid, "error": "anchor not unique", "count": src.count(old)})
            continue
        p = a.work / mid / "Gate4.lean"
        p.parent.mkdir(exist_ok=True)
        p.write_text(src.replace(old, new))
        rc_m, txt_m = compile_file(p)
        err_lines = [ln for ln in txt_m.splitlines() if "error" in ln]
        line_no = None
        if err_lines:
            m = re.match(r"[^:]*:(\d+):", err_lines[0])
            line_no = int(m.group(1)) if m else None
        target_line = next((i + 1 for i, ln in enumerate(src.splitlines()) if ln.startswith(f"theorem {target}")), None)
        muts.append({"id": mid, "target": target, "tests": what, "returncode": rc_m, "killed": rc_m != 0,
                     "first_error_line": line_no, "target_theorem_line": target_line,
                     "first_error": err_lines[0][:200] if err_lines else ""})
    out["mutations"] = muts
    out["mutations_killed"] = sum(m.get("killed", False) for m in muts)
    out["mutations_total"] = len(MUTATIONS)
    own = a.work / "own" / "Gate4AuditTwist.lean"
    own.parent.mkdir(exist_ok=True)
    own.write_text((HERE / "Gate4AuditTwist.lean").read_text())
    rc_o, txt_o = compile_file(own)
    ax_o = parse_axioms(txt_o)
    out["own_file"] = {"returncode": rc_o, "warnings": txt_o.count("warning"), "axioms": ax_o,
                       "no_axioms": all(v == [] for v in ax_o.values()) and len(ax_o) == 6,
                       "sorry": "sorry" in (HERE / "Gate4AuditTwist.lean").read_text().replace("no sorry", "")}
    out["content_review"] = {
        "doublet_triplet_splitting": "decides arithmetic on a hard-coded kernel [10, 11] and a hard-coded +2(n1+n2) "
                                     "shift; mutation M2 (the dual-consistent -2 rule) makes it false, so the "
                                     "theorem certifies the input choice, not the Higgs count",
        "integral_chern_anomaly": "hypotheses 12*x = 0 over Int encode the conclusion x = 0; the geometric content "
                                  "(H^4 torsion-free, flat class 12-torsion) is assumed, not proved",
        "hidden_d8_counts": "pure arithmetic 4*(8+4*28)=480 and +128 -> 992; the E8' -> D8 projection itself is "
                            "checked in probe_cohomology.py, not in Lean",
        "eft_control_yukawas_rank_three": "rank of chosen control textures, not of vacuum-computed Yukawas",
        "coinvariant_integral_basis": "exact integer matrix identities for the stated basis; matches the Smith form "
                                      "recomputed in probe_cohomology.py",
    }
    a.out.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(json.dumps({k: out[k] for k in ("original", "mutations_killed", "mutations_total", "own_file")}, indent=1))
    print(json.dumps(out["mutations"], indent=0))


if __name__ == "__main__":
    main()
