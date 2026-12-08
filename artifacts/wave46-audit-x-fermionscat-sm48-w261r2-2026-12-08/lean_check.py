"""Lean 4.36.0 driver for the W46-XFERMIONSCAT certificate (lean/W46XFermionScat.lean).

Compiles the file from stdin with one thread, counts theorems, scans the comment-stripped source for sorry,
admit, native_decide, axiom declarations and imports, prints the axioms of every theorem, and replays each
mutation below through `lean --stdin`; a mutation is rejected when Lean exits non-zero. Every mutation target
must occur exactly once in the source. Writes results/lean_status.json (no timings).
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
SOURCE = LANE / "lean" / "W46XFermionScat.lean"
OUT = LANE / "results" / "lean_status.json"
NAMESPACE = "W46XFermionScat"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN = ("sorry", "admit", "native_decide", "axiom ", "import ")
EXPECTED_VERSION = "4.36.0"

# (name, exact target text, replacement): each must break the proof or the statement.
MUTATIONS: list[tuple[str, str, str]] = [
    ("slope_781", "((1 : Rat) / 25) / ((1 : Rat) / 19500) = 780", "((1 : Rat) / 25) / ((1 : Rat) / 19500) = 781"),
    ("wall_coefficient", "h = 19500 * base + 780 * c4 := by", "h = 19501 * base + 780 * c4 := by"),
    ("wall_unit_shift_779", "(19500 * base + 780 * c4) = 780 := by grind", "(19500 * base + 780 * c4) = 779 := by grind"),
    ("strict_iff_nonstrict", "m < withChh m c ↔ 0 < c", "m < withChh m c ↔ 0 ≤ c"),
    ("repaired_positive_chh", "¬ (m < withChh m 0)", "¬ (m < withChh m (1 / 1000))"),
    ("matched_equals_strict_shift", "withChh m 0 = m := by", "withChh m 0 = m + 1 / 1000 := by"),
    ("chh_coefficient", "def withChh (m c : Rat) : Rat := m + (3 / 25) * c", "def withChh (m c : Rat) : Rat := m + (3 / 25) * c + 0 * c - 1 / 10"),
    ("coeff_dimension_equal", "def coeffR4 : Int × Int := (-6, -2)", "def coeffR4 : Int × Int := (-2, -2)"),
    ("scaling_exponent_3", "slotChh.1 - coeffR4.1 = 4", "slotChh.1 - coeffR4.1 = 3"),
    ("w45_det_poly_47", "det3 (-1) (-3) (-12) r (-2 * r) (-6) = 48 * (r * r)",
     "det3 (-1) (-3) (-12) r (-2 * r) (-6) = 47 * (r * r)"),
    ("audit_det_w45_sign", "det3 (-1) (-3) (-12) r (-2 * r) 6 = 0", "det3 (-1) (-3) (-12) r (-2 * r) (-6) = 0"),
    ("audit_minor_sign", "∧ (-1) * 6 - r * (-2 * r) = -2 * (3 - r * r)", "∧ (-1) * (-6) - r * (-2 * r) = -2 * (3 - r * r)"),
    ("cycle_sign", "(-(x * y)) * (-(y * z)) * (-(z * x)) ≤ 0 := by", "(-(x * y)) * (-(y * z)) * (-(z * x)) ≥ 0 := by"),
    ("sq_pos_drop_hypothesis", "(x : Rat) (hx : x ≠ 0) : 0 < x * x", "(x : Rat) (hx : x = x) : 0 < x * x"),
    ("not_rank_one_drop_r_ne_0", "(r : Rat) (hr0 : r ≠ 0) :", "(r : Rat) (hr0 : r = r) :"),
    ("s3_square_2", "Q3.mul s3 s3 = Q3.ofRat 3", "Q3.mul s3 s3 = Q3.ofRat 2"),
    ("q3_w45_det_singular", "(Q3.ofRat (-6)) = Q3.ofRat 144", "(Q3.ofRat (-6)) = Q3.ofRat 0"),
    ("q3_audit_det_one", "(Q3.ofRat 6) = Q3.ofRat 0", "(Q3.ofRat 6) = Q3.ofRat 1"),
    ("rank_one_vector_sign", "def vV : Q3 := ⟨0, 2⟩", "def vV : Q3 := ⟨0, -2⟩"),
    ("cW_SM48_73_31", "12 * ((12 : Rat) / 120) = 73 / 30", "12 * ((12 : Rat) / 120) = 73 / 31"),
    ("cW_Nf48_5_4", "48 * ((3 : Rat) / 120) = 6 / 5", "48 * ((3 : Rat) / 120) = 5 / 4"),
    ("ceiling_ratio_37", "((73 : Rat) / 30) = 36 / 73", "((73 : Rat) / 30) = 37 / 73"),
    ("qqql_B_zero", "3 * ((1 : Rat) / 3) = 1", "3 * ((1 : Rat) / 3) = 0"),
    ("uude_L_plus", "(0 : Rat) + 0 + 0 + (-1) = -1", "(0 : Rat) + 0 + 0 + (-1) = 1"),
    ("annihilation_charge", "(qa + -qa) - (qb + -qb) = 0", "(qa + -qa) - (qb + -qb) = qa"),
    ("resV_n1_7", "resV 1 (1 / 7) = 6 / 49", "resV 1 (1 / 7) = 7 / 49"),
    ("resV_n2_301", "resV 2 (1 / 7) = 300 / 2401", "resV 2 (1 / 7) = 301 / 2401"),
    ("resVxyz_n4_digit", "resVxyz 4 (1 / 7) = 7225 / 1882384", "resVxyz 4 (1 / 7) = 7226 / 1882384"),
    ("resV_n4_digit", "resV 4 (1 / 7) = 173400 / 5764801", "resV 4 (1 / 7) = 173401 / 5764801"),
    ("resVxyz_n3_484", "resVxyz 3 (1 / 7) = 484 / 21609", "resVxyz 3 (1 / 7) = 485 / 21609"),
    ("res_ratio_n3_26", "resV 3 (1 / 7) = 27 * (1 / 7)", "resV 3 (1 / 7) = 26 * (1 / 7)"),
    ("dense_violation_sign", "(-7639408038202 : Rat) / 10000000000000000000000000", "(7639408038202 : Rat) / 10000000000000000000000000"),
    ("horizon_90_percent", "(1 : Rat) / 100 < ((40099 : Rat)", "(9 : Rat) / 10 < ((40099 : Rat)"),
    ("accuracy_reversed", "< (1864301989686 : Rat) / 1000000000000000000000000000 :=", "> (1864301989686 : Rat) / 1000000000000000000000000000 :="),
    ("ghost_sign_flipped", "0 < N * (2 / 3) * L * m4 := by", "N * (2 / 3) * L * m4 < 0 := by"),
]


def child_env() -> dict[str, str]:
    env = dict(os.environ)
    env.update({"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
                "VECLIB_MAXIMUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1", "ELAN_OFFLINE": "1"})
    env["PATH"] = str(Path.home() / ".elan" / "bin") + os.pathsep + env.get("PATH", "")
    return env


def run(src: str) -> subprocess.CompletedProcess[str]:
    # A compile takes a few seconds. A timeout is a hung process, not an outcome, so it is retried;
    # the check fails closed if three attempts in a row hang. Retries are not recorded.
    for _ in range(3):
        try:
            return subprocess.run(["lean", "-j1", "--stdin"], input=src, text=True, capture_output=True,
                                  env=child_env(), timeout=600, check=False)
        except subprocess.TimeoutExpired:
            continue
    raise RuntimeError("lean --stdin hung on three consecutive attempts")


def strip_comments(src: str) -> str:
    return re.sub(r"/-.*?-/", "", re.sub(r"--[^\n]*", "", src), flags=re.DOTALL)


def check(source: str | None = None) -> dict[str, Any]:
    src = SOURCE.read_text(encoding="utf-8") if source is None else source
    raw = subprocess.run(["lean", "--version"], text=True, capture_output=True, env=child_env(),
                         check=True).stdout.strip().splitlines()[0]
    # Keep the semantic version and the toolchain commit only, so the record does not depend on the platform.
    mv = re.search(r"version\s+([0-9.]+)", raw)
    mc = re.search(r"commit\s+([0-9a-f]{40})", raw)
    version = f"{mv.group(1) if mv else 'unknown'} (commit {mc.group(1) if mc else 'unknown'})"
    stripped = strip_comments(src)
    forbidden = [t for t in FORBIDDEN if t in stripped]
    theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_'.]+)", stripped, flags=re.MULTILINE)
    comp = run(src)
    text = comp.stdout + "\n" + comp.stderr
    warnings = [ln for ln in text.splitlines() if "warning" in ln.lower()]
    errors = [ln for ln in text.splitlines() if "error" in ln.lower()]
    ax = run(src + "\n" + "\n".join(f"#print axioms {NAMESPACE}.{t}" for t in theorems) + "\n")
    seen: set[str] = set()
    reported = 0
    axiom_free = 0
    for line in ax.stdout.splitlines():
        line = line.strip()
        if "does not depend on any axioms" in line:
            reported += 1
            axiom_free += 1
        m = re.search(r"depends on axioms: \[(.*)\]$", line)
        if m:
            reported += 1
            seen.update(a.strip() for a in m.group(1).split(",") if a.strip())
    rows = []
    for name, target, repl in MUTATIONS:
        unique = src.count(target) == 1
        res = run(src.replace(target, repl, 1)) if unique else None
        rows.append({"name": name, "target_unique": unique,
                     "rejected": bool(res is not None and res.returncode != 0)})
    return {
        "schema_version": "w46_xfermionscat_lean_status_v1",
        "lean_version": version,
        "lean_version_ok": EXPECTED_VERSION in version,
        "source": "lean/W46XFermionScat.lean",
        "compile_exit": comp.returncode,
        "warning_lines": len(warnings),
        "error_lines": len(errors),
        "forbidden_tokens": forbidden,
        "theorem_count": len(theorems),
        "theorems": theorems,
        "axiom_reports": reported,
        "axiom_free_theorems": axiom_free,
        "axioms_seen": sorted(seen),
        "axioms_within_allowed": bool(seen <= ALLOWED_AXIOMS and ax.returncode == 0 and reported == len(theorems)),
        "mutations_total": len(rows),
        "mutations_rejected": sum(r["rejected"] for r in rows),
        "mutations": rows,
        "lean_clean": bool(comp.returncode == 0 and not warnings and not errors and not forbidden
                           and seen <= ALLOWED_AXIOMS and reported == len(theorems)),
    }


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    st = check()
    out = Path(args[args.index("--out") + 1]) if "--out" in args else OUT
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(st, indent=1, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    ok = st["lean_clean"] and st["mutations_rejected"] == st["mutations_total"] and st["lean_version_ok"]
    print(f"lean_clean={st['lean_clean']} theorems={st['theorem_count']} axiom_free={st['axiom_free_theorems']} "
          f"axioms={st['axioms_seen']} mutations={st['mutations_rejected']}/{st['mutations_total']}")
    if "--check" in args and not ok:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
