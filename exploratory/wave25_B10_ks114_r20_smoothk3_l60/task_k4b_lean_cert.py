"""Task K4b: Pure-Init Lean 4.36.0 compiler check, #print axioms audit, and 12-mutant live kill harness."""

from __future__ import annotations

import hashlib
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

_LANE_DIR = Path(__file__).resolve().parent
if str(_LANE_DIR) not in sys.path:
    sys.path.insert(0, str(_LANE_DIR))

from b10_common import LANE_DIR, strict_dump_json

LEAN_BIN = "/Users/ricfulop/.elan/bin/lean"
LEAN_FILE = LANE_DIR / "lean/B10Cert.lean"

MUTATIONS: list[tuple[str, str, str]] = [
    ("M01_K1_l60_case1_budget", "2 * 60 - 7 = (113 : Nat)", "2 * 60 - 7 = (115 : Nat)"),
    ("M02_K1_champ1_Q_wrong", "-(dotInt champ1M champ1K) = 2 * (36 : Int)", "-(dotInt champ1M champ1K) = 2 * (35 : Int)"),
    ("M03_K1_champ1_Kp_nonzero", "dotInt champ1K p10 = 0", "dotInt champ1K p10 = 1"),
    ("M04_K1_champ2_margin", "113 - 2 * 44 = (25 : Nat)", "113 - 2 * 44 = (27 : Nat)"),
    ("M05_K1_mori_interior", "moriGens14.all (fun m => dotInt [4, 9, 6, 3] m >= 1)", "moriGens14.all (fun m => dotInt [4, 9, 6, 3] m >= 2)"),
    ("M06_K2_bulk_113_sum", "88 + 25 = (113 : Nat)", "88 + 25 = (112 : Nat)"),
    ("M07_K2_d152_sym_k", "[2, 3, 4, 5, 7, 9]", "[2, 3, 4, 5, 7, 10]"),
    ("M08_K2_det_15_squarefree", "15 % (k * k) != 0", "16 % (k * k) != 0"),
    ("M09_K2_Z15_isotropic", "z15NonzeroIsotropicCount = 0", "z15NonzeroIsotropicCount = 1"),
    ("M10_K3_r_star_181_28", "(181 : Nat) > 6 * 28", "(181 : Nat) > 7 * 28"),
    ("M11_K3_e134_farkas_sum", "e134BaseWeights.foldl (· + ·) 0 = 17", "e134BaseWeights.foldl (· + ·) 0 = 18"),
    ("M12_K3_e134_log10_wall_346", "18 * 628318 * 1000000 > (346 : Nat) * 230259 * 141772", "18 * 628318 * 1000000 > (350 : Nat) * 230259 * 141772"),
]


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run([LEAN_BIN, str(path)], capture_output=True, text=True, timeout=60, check=False)


def run_k4b() -> dict[str, Any]:
    ver_proc = subprocess.run([LEAN_BIN, "--version"], capture_output=True, text=True, timeout=15, check=True)
    lean_version = ver_proc.stdout.strip()
    src = LEAN_FILE.read_text(encoding="utf-8")
    src_sha = hashlib.sha256(src.encode("utf-8")).hexdigest()

    banned = {
        "import": re.compile(r"^\s*import\b", re.MULTILINE),
        "sorry": re.compile(r"\bsorry\b"),
        "admit": re.compile(r"\badmit\b"),
        "axiom": re.compile(r"^\s*axiom\b", re.MULTILINE),
        "native_decide": re.compile(r"\bnative_decide\b"),
        "implemented_by": re.compile(r"\bimplemented_by\b"),
        "extern": re.compile(r"@\[extern\b"),
    }
    violations = [n for n, pat in banned.items() if pat.search(src)]
    if violations:
        raise AssertionError(f"Lean hygiene violations: {violations}")

    ns_m = re.search(r"^\s*namespace\s+([A-Za-z0-9_.]+)", src, re.MULTILINE)
    ns_prefix = f"{ns_m.group(1)}." if ns_m else ""
    theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_]+)\b", src, re.MULTILINE)
    assert len(theorems) >= 24, f"Only {len(theorems)} theorems"

    comp = _run_lean(LEAN_FILE)
    if comp.returncode != 0 or comp.stdout.strip() or comp.stderr.strip():
        raise RuntimeError(f"Lean failed rc={comp.returncode}\nOUT:\n{comp.stdout}\nERR:\n{comp.stderr}")

    with tempfile.TemporaryDirectory() as td:
        ax_path = Path(td) / "B10CertAxioms.lean"
        ax_path.write_text(src + "\n\n" + "\n".join(f"#print axioms {ns_prefix}{t}" for t in theorems) + "\n", encoding="utf-8")
        ax_proc = _run_lean(ax_path)
        assert ax_proc.returncode == 0
        ax_out = ax_proc.stdout
        axiom_map: dict[str, list[str]] = {}
        forbidden_ax: list[str] = []
        for t in theorems:
            ft = f"{ns_prefix}{t}"
            if re.search(rf"'{re.escape(ft)}' does not depend on any axioms", ax_out):
                axs: list[str] = []
            else:
                m_dep = re.search(rf"'{re.escape(ft)}' depends on axioms: \[([^\]]*)\]", ax_out)
                assert m_dep, f"Missing axiom line for {ft}"
                axs = [a.strip() for a in m_dep.group(1).split(",") if a.strip()]
            axiom_map[t] = axs
            for a in axs:
                if a in ("Classical.choice", "sorryAx", "Lean.ofReduceBool", "Lean.trustCompiler"):
                    forbidden_ax.append(f"{t}:{a}")
        if forbidden_ax:
            raise AssertionError(f"Forbidden axioms: {forbidden_ax}")

        mutant_results = []
        killed = 0
        for mid, old, new in MUTATIONS:
            if old not in src:
                raise ValueError(f"Mutant {mid} snippet missing: {old!r}")
            mp_file = Path(td) / f"{mid}.lean"
            mp_file.write_text(src.replace(old, new, 1), encoding="utf-8")
            mp_proc = _run_lean(mp_file)
            is_k = mp_proc.returncode != 0
            if is_k:
                killed += 1
            mutant_results.append({"mutant_id": mid, "killed": is_k, "returncode": mp_proc.returncode})

    assert killed == len(MUTATIONS)
    uses_cc = any("Classical.choice" in v for v in axiom_map.values())
    all_zero = all(len(v) == 0 for v in axiom_map.values())
    res = {
        "schema_version": "wave25_b10_k4b_lean_status_v1",
        "lean_version": lean_version,
        "lean_file": "lean/B10Cert.lean",
        "lean_file_sha256": src_sha,
        "pure_init_zero_imports": True,
        "hygiene_violations": violations,
        "compile_returncode": comp.returncode,
        "compile_zero_warnings": True,
        "theorem_count": len(theorems),
        "theorems": theorems,
        "axiom_map": axiom_map,
        "all_theorems_zero_axioms": all_zero,
        "uses_classical_choice": uses_cc,
        "mutants_total": len(MUTATIONS),
        "mutants_killed": killed,
        "mutant_results": mutant_results,
        "k4b_lean_pure_init_pass": (comp.returncode == 0 and not violations and not uses_cc and len(theorems) >= 24 and killed == len(MUTATIONS)),
    }
    out_path = LANE_DIR / "results/k4b_lean_status.json"
    sha = strict_dump_json(out_path, res)
    print(f"[K4b] Wrote {out_path.name} sha256={sha[:16]}... thms={len(theorems)} classical={uses_cc} mutants={killed}/{len(MUTATIONS)}")
    return res


if __name__ == "__main__":
    run_k4b()
