"""W47-XEIKONAL Lean driver: compile the audit certificate, list its axioms and run the mutation suite.

The certificate `lean/W47XEikonalAudit.lean` is pure `Init` (no imports). The driver checks:
* a clean compile with `lean -j1` (exit 0, no warnings, no errors);
* no `sorry`, `admit`, `native_decide`, `import` or `axiom` declarations;
* `#print axioms` for every theorem, allowing only the three standard axioms;
* every mutation (one exact replacement that makes a stated fact false) is rejected: exit code != 0 and an
  error in the compiler output.

Writes results/l_lean.json (no timings, no paths outside the lane).
"""
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import audit_common as AC  # noqa: E402

LEAN_REL = "lean/W47XEikonalAudit.lean"
NAMESPACE = "W47XEikonalAudit"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

# (name, exact target text, replacement). Each target must occur exactly once in the source, and each
# replacement turns a true statement into a false one (or removes a hypothesis the proof needs).
MUTATIONS: list[tuple[str, str, str]] = [
    ("area_s64_level", "32 + 2 = 34", "32 + 2 = 35"),
    ("area_s100_k", "200 / 4 = 50", "200 / 4 = 51"),
    ("pm3_bJ_wrong_c", "((2 : Rat) / 3) - 1 / 6 = 1 - 1 / 2", "((7 : Rat) / 6) - 1 / 6 = 1 - 1 / 2"),
    ("pm3_bJ_coeff", "(2 : Rat) * (2 / 3) = 4 / 3", "(2 : Rat) * (2 / 3) = 7 / 3"),
    ("pm3_b_wrong_c", "((7 : Rat) / 6) - 1 / 6 = 1 :=", "((2 : Rat) / 3) - 1 / 6 = 1 :="),
    ("pm3_conventions_equal", "(4 : Rat) / 3 ≠ 7 / 3", "(4 : Rat) / 3 ≠ 8 / 6"),
    ("breakdown_b_ratio", "((7 : Rat) / 3) / 2 = 7 / 6", "((7 : Rat) / 3) / 2 = 2 / 3"),
    ("elastic_bad_norm", "(h : s * s + c * c = 1)", "(h : s * s + c * c = 2)"),
    ("shapiro_nonzero", "d - d = 0", "d - d = 1"),
    ("lam4_digit", "def lam4 : Rat := 1943270798886 /", "def lam4 : Rat := 1943270798887 /"),
    ("lam4_sq_digit", "944075349450758164710249 /", "944075349450758164710248 /"),
    ("cells24_floor_up", "252 * (8 * p) ≤ 2 ^ 24", "253 * (8 * p) ≤ 2 ^ 24"),
    ("cells24_ceiling_down", "2 ^ 24 * (lam4 * lam4) < 253 * (8 * p)", "2 ^ 24 * (lam4 * lam4) < 252 * (8 * p)"),
    ("cells24_drop_pi_upper", "(h2 : p ≤ 31416 / 10000) :\n    252 * (8 * p)", "(h2 : p ≤ 4) :\n    252 * (8 * p)"),
    ("cells23_floor_up", "126 * (8 * p) ≤ 2 ^ 23", "127 * (8 * p) ≤ 2 ^ 23"),
    ("ncell252_value", "2 * ((15 + 1) * (15 + 1) / 2) = 256", "2 * ((15 + 1) * (15 + 1) / 2) = 254"),
    ("ncell126_isqrt", "11 * 11 ≤ 126 ∧ 126 < 12 * 12", "12 * 12 ≤ 126 ∧ 126 < 13 * 13"),
    ("dim_g_value", "(24 - 2 + 3) * (24 - 2 + 3) - 4 = 621", "(24 - 2 + 3) * (24 - 2 + 3) - 4 = 620"),
    ("catalan_tighter", "/ 129 ≤ 2 ^ 256", "/ 129 ≤ 2 ^ 240"),
    ("dim_term_tighter", "621 * 621 < 2 ^ 19", "621 * 621 < 2 ^ 18"),
    ("entropy_sum", "entropy_bounds : 512 + (48 * 256 - 1) + 19 = 12818", "entropy_bounds : 512 + (48 * 256 - 1) + 19 = 12817"),
    ("alpha098_tighter", "12818 ^ 50 < 2 ^ 49 * 6911 ^ 50", "12818 ^ 50 < 2 ^ 44 * 6911 ^ 50"),
    ("alpha090_tighter", "12818 ^ 10 < 2 ^ 9 * 6911 ^ 10", "12818 ^ 10 < 2 ^ 8 * 6911 ^ 10"),
    ("headroom_481", "96000 * L * (lam4 * lam4) < 8 * p", "96200 * L * (lam4 * lam4) < 8 * p"),
    ("amin_above_2_20", "65536 * (lam4 * lam4) < 32 * P2", "1048576 * (lam4 * lam4) < 32 * P2"),
    ("f1_amin_upper", "32 * P2 < 16384 * (lam1 * lam1)", "32 * P2 < 8192 * (lam1 * lam1)"),
    ("jeff_big_rung", "((40100 : Rat) / 243536) * (40100 / 243536)", "((140100 : Rat) / 243536) * (140100 / 243536)"),
    ("jeff_drop_pi_bound", "(hp : 3 ≤ p)", "(hp : 0 ≤ p)"),
    ("p3d_asymptote", "4 * (48 + 2) = 200", "4 * (48 + 2) = 192"),
    ("rounding_rel_1e11", "ref < 1000000000000 * (w45 - ref)", "ref < 100000000000 * (w45 - ref)"),
    ("rounding_half_unit", "w45 - ref ≤ 5 / 100000000", "w45 - ref ≤ 2 / 100000000"),
    ("inplace_order", "(4732563972775 : Nat) < 10000000000000", "(4732563972775 : Nat) < 1000000000000"),
]


def strip_comments(src: str) -> str:
    out = re.sub(r"/-.*?-/", "", src, flags=re.S)
    return re.sub(r"--[^\n]*", "", out)


def lean_stdin(source: str, timeout: float = 300.0) -> subprocess.CompletedProcess[str]:
    last: Exception | None = None
    for _ in range(3):
        try:
            return AC.run([AC.lean_binary(), "-j1", "--stdin"], cwd=AC.LANE, input_text=source,
                          env=AC.lean_env(), timeout=timeout)
        except subprocess.TimeoutExpired as exc:  # retry a hung compile
            last = exc
    raise RuntimeError(f"lean timed out three times: {last}")


def _messages(res: subprocess.CompletedProcess[str]) -> list[str]:
    return [m for m in (res.stdout + "\n" + res.stderr).splitlines() if m.strip()]


def certificate() -> dict[str, Any]:
    src = (AC.LANE / LEAN_REL).read_text(encoding="utf-8")
    stripped = strip_comments(src)
    theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_'.]+)", stripped, re.M)
    defs = re.findall(r"^\s*def\s+([A-Za-z0-9_'.]+)", stripped, re.M)
    forbidden = {t: bool(re.search(rf"\b{t}\b", stripped)) for t in ("sorry", "admit", "native_decide")}
    imports = re.findall(r"^\s*import\s+\S+", stripped, re.M)
    axiom_decls = re.findall(r"^\s*axiom\s+\S+", stripped, re.M)

    comp = lean_stdin(src)
    msgs = _messages(comp)
    warnings = [m for m in msgs if "warning" in m.lower()]
    errors = [m for m in msgs if "error" in m.lower()]

    ax = lean_stdin(src + "\n\n" + "\n".join(f"#print axioms {NAMESPACE}.{t}" for t in theorems) + "\n")
    ax_map: dict[str, list[str]] = {}
    for line in ax.stdout.splitlines():
        line = line.strip()
        m0 = re.match(rf"^'{NAMESPACE}\.([^']+)' does not depend on any axioms$", line)
        m1 = re.match(rf"^'{NAMESPACE}\.([^']+)' depends on axioms: \[(.*)\]$", line)
        if m0:
            ax_map[m0.group(1)] = []
        elif m1:
            ax_map[m1.group(1)] = sorted(a.strip() for a in m1.group(2).split(",") if a.strip())
    used = sorted({a for v in ax_map.values() for a in v})

    rows: list[dict[str, Any]] = []
    for name, target, repl in MUTATIONS:
        count = src.count(target)
        row: dict[str, Any] = {"mutation": name, "target_occurrences": count}
        if count != 1:
            row.update({"applied": False, "rejected": False})
        else:
            res = lean_stdin(src.replace(target, repl, 1))
            out = _messages(res)
            has_error = any("error" in m.lower() for m in out)
            row.update({"applied": True, "returncode": res.returncode, "error_reported": has_error,
                        "rejected": res.returncode != 0 and has_error})
        rows.append(row)
    rejected = sum(1 for r in rows if r["rejected"])

    compile_clean = (comp.returncode == 0 and not warnings and not errors and not any(forbidden.values())
                     and not imports and not axiom_decls)
    axioms_ok = set(used) <= ALLOWED_AXIOMS and len(ax_map) == len(theorems)
    return {
        "schema_version": "w47_xeikonal_lean_certificate_v1",
        "lean_version": AC.lean_version(),
        "lean_file": f"{AC.LANE_REL}/{LEAN_REL}",
        "lean_file_sha256": AC.sha256_bytes(src.encode("utf-8")),
        "namespace": NAMESPACE,
        "theorem_count": len(theorems),
        "theorems": theorems,
        "def_count": len(defs),
        "imports": imports,
        "axiom_declarations": axiom_decls,
        "forbidden_tokens": forbidden,
        "compile_returncode": comp.returncode,
        "warnings": warnings,
        "errors": errors,
        "axioms_by_theorem": {k: ax_map[k] for k in sorted(ax_map)},
        "axioms_used": used,
        "theorems_without_axioms": sum(1 for v in ax_map.values() if not v),
        "axiom_report_complete": len(ax_map) == len(theorems),
        "mutations": rows,
        "mutations_total": len(rows),
        "mutations_rejected": rejected,
        "conditions": {
            "L1_compile_clean_no_sorry_pure_init": compile_clean,
            "L2_standard_axioms_only": axioms_ok,
            "L3_all_mutations_rejected": rejected == len(rows) and all(r["applied"] for r in rows),
        },
    }


def main(argv: list[str] | None = None) -> int:
    out = certificate()
    AC.write_json(AC.RESULTS / "l_lean.json", out)
    c = out["conditions"]
    print(f"theorems {out['theorem_count']} axioms {out['axioms_used']} "
          f"mutations {out['mutations_rejected']}/{out['mutations_total']} conditions {c}")
    return 0 if all(c.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
