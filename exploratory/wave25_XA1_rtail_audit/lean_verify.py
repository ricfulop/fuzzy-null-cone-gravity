"""Verify AuditRtail.lean under Lean 4.36.0 pure Init and execute 6 live compilation-breaking mutations."""
from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "AuditRtail.lean"
RESULTS = HERE / "results"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def _lean_bin() -> str:
    cand = Path.home() / ".elan" / "bin" / "lean"
    return str(cand) if cand.exists() else "lean"


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    env = os.environ.copy()
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [_lean_bin(), str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def verify() -> dict:
    src = LEAN_FILE.read_text(encoding="utf-8")
    assert "sorry" not in src
    assert "native_decide" not in src
    assert "import Mathlib" not in src

    ver_out = subprocess.check_output([_lean_bin(), "--version"], text=True).strip()
    m_ver = re.search(r"version (\d+\.\d+\.\d+)", ver_out)
    lean_version = m_ver.group(1) if m_ver else ver_out

    res = _run_lean(LEAN_FILE)
    assert res.returncode == 0, f"Lean compilation failed:\n{res.stdout}\n{res.stderr}"
    assert "warning:" not in res.stdout.lower() and "warning:" not in res.stderr.lower(), (
        f"Lean warnings:\n{res.stdout}\n{res.stderr}"
    )

    theorems = re.findall(r"^theorem\s+([A-Za-z0-9_']+)", src, flags=re.MULTILINE)
    axioms_used: set[str] = set()
    axioms_checked: list[str] = []
    for line in res.stdout.splitlines():
        m_none = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
        if m_none:
            axioms_checked.append(m_none.group(1))
        m_dep = re.match(r"^'([^']+)' depends on axioms: \[([^\]]+)\]$", line.strip())
        if m_dep:
            axioms_checked.append(m_dep.group(1))
            for ax in m_dep.group(2).split(","):
                axioms_used.add(ax.strip())

    assert axioms_used <= ALLOWED_AXIOMS, f"Disallowed axioms: {axioms_used - ALLOWED_AXIOMS}"

    # 6 distinct live compilation-breaking mutations (targeting theorem code, never comments)
    mutations_spec = [
        ("M1_wrong_g0a_norm", "60 * phi8_6 c1 = 3360", "60 * phi8_6 c1 = 3361"),
        ("M2_wrong_mu4_sign_threshold", "2520 * phi8_6 c1\n      = 80 * (c1 - 126)", "2520 * phi8_6 c1\n      = 80 * (c1 - 125)"),
        ("M3_wrong_mellin_b3_threshold", "c8_const_m3 c1 = 75 * (c1 - 28)", "c8_const_m3 c1 = 75 * (c1 - 29)"),
        ("M4_wrong_ig2_pochhammer_sum", "3 * sumShiftedOddSq k = k * (4 * k * k + 24 * k + 47)", "3 * sumShiftedOddSq k = k * (4 * k * k + 24 * k + 46)"),
        ("M5_break_tail_dominance_bound", "+ 1 < 31875000", "+ 1 < 16000000"),
        ("M6_wrong_hmrv_threshold_ordering", "(280033000000 : Int) < 280033144647", "(280033500000 : Int) < 280033144647"),
    ]
    mut_records = []
    with tempfile.TemporaryDirectory() as td:
        for mid, old, new in mutations_spec:
            assert old in src, f"Mutation target missing: {mid}"
            mut_src = src.replace(old, new, 1)
            mut_path = Path(td) / f"{mid}.lean"
            mut_path.write_text(mut_src, encoding="utf-8")
            mres = _run_lean(mut_path)
            rejected = mres.returncode != 0
            assert rejected, f"Mutation {mid} unexpectedly compiled!"
            err_line = next(
                (ln for ln in (mres.stdout + "\n" + mres.stderr).splitlines() if "error" in ln.lower()),
                (mres.stdout + mres.stderr).strip()[:160],
            )
            mut_records.append({
                "id": mid,
                "rejected": rejected,
                "returncode": mres.returncode,
                "error_excerpt": err_line[:180],
            })

    out = {
        "lean_version": lean_version,
        "imports": ["Init"],
        "file": "AuditRtail.lean",
        "returncode": res.returncode,
        "warnings": 0,
        "sorry_count": 0,
        "native_decide_count": 0,
        "theorem_count": len(theorems),
        "theorems": theorems,
        "axioms_checked_count": len(axioms_checked),
        "used_axioms": sorted(axioms_used),
        "axioms_subset_allowed": axioms_used <= ALLOWED_AXIOMS,
        "mutations_total": len(mut_records),
        "mutations_rejected": sum(1 for r in mut_records if r["rejected"]),
        "mutations": mut_records,
    }
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / "lean_status.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return out


if __name__ == "__main__":
    info = verify()
    print(
        f"Lean {info['lean_version']} PASS: {info['theorem_count']} theorems, "
        f"0 warnings, 0 sorry, axioms={info['used_axioms']}, "
        f"mutations rejected={info['mutations_rejected']}/{info['mutations_total']}"
    )
