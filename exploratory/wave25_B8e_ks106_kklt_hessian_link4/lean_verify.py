"""Task E5b: Portable Pure-Init Lean 4.36.0 Verifier & Live Mutation-Rejection Harness for Lane B8e.

Checks:
  1. Portable Lean binary resolution (LEAN_BIN env -> shutil.which("lean") -> Path.home()/.elan/bin/lean),
     raising RuntimeError if Lean is unavailable (zero hardcoded user-home paths!).
  2. Static purity audit of lean/B8eKS106Cert.lean: 0 imports (Pure Init), 0 sorry/admit/axiom/native_decide.
  3. Live Lean 4.36.0 compilation with 0 errors and 0 warnings.
  4. Dynamic `#print axioms` verification on EVERY theorem: 0 Classical.choice, 0 sorryAx, 0 Lean.ofReduceBool.
  5. 12 live negative mutations compiled under Lean 4.36.0: asserts 12/12 exit non-zero (exceeding >= 10 floor).
"""
from __future__ import annotations

import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

from verdict import dumps_strict_json

LEAN_CERT_PATH = LANE_DIR / "lean" / "B8eKS106Cert.lean"

BANNED_CONSTRUCTS: tuple[tuple[str, str], ...] = (
    ("import", r"(?m)^\s*import\s+"),
    ("sorry", r"\bsorry\b"),
    ("admit", r"\badmit\b"),
    ("axiom", r"(?m)^\s*axiom\s+"),
    ("native_decide", r"\bnative_decide\b"),
    ("unsafe", r"\bunsafe\b"),
)

BANNED_AXIOMS: frozenset[str] = frozenset(
    {"Classical.choice", "sorryAx", "Lean.ofReduceBool", "Lean.trustCompiler"}
)

LIVE_MUTATIONS: tuple[tuple[str, str, str], ...] = (
    ("M01_corrupt_chi_cy3", "2 * ((106 : Int) - 4) = 204", "2 * ((106 : Int) - 4) = 202"),
    ("M02_corrupt_bulk_partition", "63 + 19 + 23 = 105", "63 + 19 + 23 = 104"),
    ("M03_corrupt_real_dim_218", "2 * (105 + 4) = 218", "2 * (105 + 4) = 216"),
    ("M04_corrupt_farkas_dual_sum", "97 + 97 + 95 + 95 = 384", "97 + 97 + 95 + 95 = 385"),
    ("M05_corrupt_r19_can_bound", "3 * 22289 > 2 * 20000", "3 * 22289 < 2 * 20000"),
    ("M06_corrupt_susy_saxion_threshold", "(hgt : p > 2 * q) :", "(hgt : p > q) :"),
    ("M07_corrupt_bf_bound_to_neg2", "+ 9 * q * q ≥ 0", "+ 8 * q * q ≥ 0"),
    ("M08_corrupt_c0_sharp_b2_gt_9", "b * b > 8 * q * q :=", "b * b > 9 * q * q :="),
    ("M09_corrupt_9363_counterexample_sign", "+ 160000 < 0 :=", "+ 160000 > 0 :="),
    ("M10_corrupt_regime2_b_lt_2", "(150 : Int) < 200", "(150 : Int) > 200"),
    ("M11_corrupt_104_of_105_complete", "(104 : Nat) ≠ 105", "(104 : Nat) = 105"),
    ("M12_corrupt_fail_closed_credit", "(B8eVerdict.OBSTRUCTED_WORLDSHEET_OR_PFAFFIAN_CONTROL, Gate5Credit.OPEN)", "(B8eVerdict.FULL_C1_C2_LINK4_SURVIVES_DAY0, Gate5Credit.SURVIVES_DAY0)"),
)


REQUIRED_LEAN_VERSION = "4.36.0"


def _lean_env() -> dict[str, str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return env


def _probe_lean_version(bin_path: Path) -> str:
    """Probe [bin_path, '--version'] with ELAN_OFFLINE=1 and require exact whole-token version == 4.36.0."""
    if not (bin_path.is_file() and os.access(bin_path, os.X_OK)):
        raise RuntimeError(f"Lean binary is not executable: {bin_path}")
    proc = subprocess.run(
        [str(bin_path), "--version"],
        capture_output=True,
        text=True,
        env=_lean_env(),
    )
    if proc.returncode != 0:
        raise RuntimeError(f"Lean --version failed (rc={proc.returncode}) on {bin_path}: {proc.stderr.strip()}")
    out = proc.stdout.strip()
    m = re.search(r"\(version\s+([^,\s)]+)", out)
    if not m:
        raise RuntimeError(f"Unable to parse Lean version from {bin_path} output: {out!r}")
    ver = m.group(1)
    if ver != REQUIRED_LEAN_VERSION:
        raise RuntimeError(f"Lean version mismatch on {bin_path}: expected {REQUIRED_LEAN_VERSION!r}, got {ver!r}")
    return out.splitlines()[0]


def resolve_lean_bin() -> Path:
    """Resolve Lean 4.36.0 binary portably without hardcoded usernames; raises RuntimeError if absent or mismatched."""
    env_bin = os.environ.get("LEAN_BIN")
    if env_bin is not None and env_bin.strip() != "":
        p = Path(env_bin).expanduser()
        _probe_lean_version(p)
        return p

    candidates: list[Path] = [
        Path.home() / ".elan" / "toolchains" / f"leanprover--lean4---v{REQUIRED_LEAN_VERSION}" / "bin" / "lean",
    ]
    which_bin = shutil.which("lean")
    if which_bin:
        candidates.append(Path(which_bin))
    candidates.append(Path.home() / ".elan" / "bin" / "lean")

    errors: list[str] = []
    seen: set[str] = set()
    for cand in candidates:
        key = str(cand)
        if key in seen:
            continue
        seen.add(key)
        if not cand.exists():
            continue
        try:
            _probe_lean_version(cand)
            return cand
        except RuntimeError as exc:
            errors.append(str(exc))
    detail = "; ".join(errors) if errors else "no candidate found"
    raise RuntimeError(
        f"Lean {REQUIRED_LEAN_VERSION} binary not found via LEAN_BIN, ~/.elan/toolchains, PATH, or ~/.elan/bin/lean ({detail})"
    )


def _extract_theorems(src: str) -> list[str]:
    return re.findall(r"(?m)^\s*theorem\s+([A-Za-z0-9_']+)", src)


def run_lean_verification(write_output: bool = True) -> dict[str, Any]:
    lean_bin = resolve_lean_bin()
    lean_version = _probe_lean_version(lean_bin)
    env = _lean_env()

    src_bytes = LEAN_CERT_PATH.read_bytes()
    src = src_bytes.decode("utf-8")
    cert_sha = hashlib.sha256(src_bytes).hexdigest()

    # 1. Static purity audit
    for label, pat in BANNED_CONSTRUCTS:
        if re.search(pat, src):
            raise RuntimeError(f"Lean purity violation: found banned construct {label!r}")

    theorems = _extract_theorems(src)
    assert len(theorems) >= 24, f"Expected >= 24 theorems, got {len(theorems)}"

    # 2. Live compile main certificate (strict: 0 errors, 0 warnings)
    main_proc = subprocess.run([str(lean_bin), str(LEAN_CERT_PATH)], capture_output=True, text=True, env=env)
    if main_proc.returncode != 0 or main_proc.stdout.strip() or main_proc.stderr.strip():
        raise RuntimeError(
            f"Lean certification failed (rc={main_proc.returncode}):\n"
            f"STDOUT:\n{main_proc.stdout}\nSTDERR:\n{main_proc.stderr}"
        )

    # 3. Dynamic #print axioms check on EVERY theorem!
    with tempfile.TemporaryDirectory(prefix="b8e_lean_axioms_") as td:
        td_path = Path(td)
        axiom_file = td_path / "CheckAxioms.lean"
        axiom_lines = [src, ""]
        for thm in theorems:
            axiom_lines.append(f"#print axioms B8eKS106Cert.{thm}")
        axiom_file.write_text("\n".join(axiom_lines) + "\n", encoding="utf-8")
        ax_proc = subprocess.run([str(lean_bin), str(axiom_file)], capture_output=True, text=True, env=env)
        if ax_proc.returncode != 0:
            raise RuntimeError(f"Axiom check failed:\n{ax_proc.stdout}\n{ax_proc.stderr}")

        axiom_report: dict[str, list[str]] = {}
        classical_count = 0
        for line in ax_proc.stdout.splitlines():
            m_none = re.match(r"^'B8eKS106Cert\.([^']+)' does not depend on any axioms$", line.strip())
            if m_none:
                axiom_report[m_none.group(1)] = []
                continue
            m_dep = re.match(r"^'B8eKS106Cert\.([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip())
            if m_dep:
                axs = [a.strip() for a in m_dep.group(2).split(",") if a.strip()]
                axiom_report[m_dep.group(1)] = axs
                if "Classical.choice" in axs:
                    classical_count += 1
                bad = sorted(set(axs) & BANNED_AXIOMS)
                if bad:
                    raise RuntimeError(f"Theorem {m_dep.group(1)} uses banned axioms: {bad}")

        assert set(axiom_report.keys()) == set(theorems), (
            f"Missing axiom report entries: {sorted(set(theorems) - set(axiom_report.keys()))}"
        )

        # 4. Run 12 live negative mutations and verify 12/12 rejected!
        mutation_results: list[dict[str, Any]] = []
        for mid, target, replacement in LIVE_MUTATIONS:
            if target not in src:
                raise RuntimeError(f"Mutation {mid} target not found in B8eKS106Cert.lean: {target!r}")
            mut_src = src.replace(target, replacement, 1)
            mut_file = td_path / f"{mid}.lean"
            mut_file.write_text(mut_src, encoding="utf-8")
            m_proc = subprocess.run([str(lean_bin), str(mut_file)], capture_output=True, text=True, env=env)
            rejected = m_proc.returncode != 0
            if not rejected:
                raise RuntimeError(f"Mutation {mid} unexpectedly passed Lean!")
            mutation_results.append(
                {
                    "mutation_id": mid,
                    "exit_code": int(m_proc.returncode),
                    "rejected": True,
                }
            )

    payload: dict[str, Any] = {
        "schema": "wave25_B8e_task_e5b_lean_status_v1",
        "task_id": "E5b",
        "lean_version": lean_version,
        "certificate_relpath": "lean/B8eKS106Cert.lean",
        "certificate_sha256": cert_sha,
        "pure_init_zero_imports": True,
        "zero_sorry_admit_axiom_native_decide": True,
        "zero_warnings": True,
        "theorem_count": len(theorems),
        "theorems": theorems,
        "classical_choice_count": classical_count,
        "axioms_by_theorem": axiom_report,
        "live_mutations_tested": len(mutation_results),
        "live_mutations_rejected": sum(1 for r in mutation_results if r["rejected"]),
        "mutation_results": mutation_results,
        "e5b_summary": {
            "pure_init_lean_certified": True,
            "theorem_count_ge_24": len(theorems) >= 24,
            "live_mutations_rejected_ge_10": len(mutation_results) >= 10,
            "classical_choice_zero": classical_count == 0,
        },
    }

    if write_output:
        out_path = LANE_DIR / "results" / "e5_lean_status.json"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(dumps_strict_json(payload), encoding="utf-8")
    return payload


if __name__ == "__main__":
    out = run_lean_verification(write_output=True)
    print(
        "E5b PASS:",
        f"{out['lean_version']}",
        f"| {out['theorem_count']} Pure-Init theorems",
        f"| Classical.choice={out['classical_choice_count']}",
        f"| {out['live_mutations_rejected']}/{out['live_mutations_tested']} live mutations rejected!",
    )
