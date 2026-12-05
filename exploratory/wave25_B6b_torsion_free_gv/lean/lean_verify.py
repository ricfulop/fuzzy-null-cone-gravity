"""Compile and mutation-test B6bCert.lean under Lean 4.36.0 (pure Init)."""

from __future__ import annotations

import json
import os
import pathlib
import re
import shutil
import subprocess
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
SOURCE = HERE / "B6bCert.lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
EXPECTED_LEAN_VERSION = "4.36.0"


def _probe_lean_version(bin_path: str) -> str:
    env = dict(os.environ, ELAN_OFFLINE="1")
    res = subprocess.run([bin_path, "--version"], capture_output=True, text=True, env=env, check=False)
    out = (res.stdout + "\n" + res.stderr).strip()
    if res.returncode != 0:
        raise RuntimeError(f"Lean binary {bin_path!r} failed `--version` (rc={res.returncode}): {out}")
    m = re.search(r"\bversion\s+([0-9]+\.[0-9]+\.[0-9]+)\b", out)
    if not m:
        raise RuntimeError(f"Could not parse Lean version from {bin_path!r}: {out!r}")
    ver = m.group(1)
    if ver != EXPECTED_LEAN_VERSION:
        raise RuntimeError(f"Expected Lean {EXPECTED_LEAN_VERSION} at {bin_path!r}, found {ver!r}")
    return ver


def resolve_lean_with_version() -> tuple[str, str]:
    env_bin = os.environ.get("LEAN_BIN")
    if env_bin:
        resolved = env_bin if pathlib.Path(env_bin).is_file() else shutil.which(env_bin)
        if not resolved:
            raise RuntimeError(
                f"Lean {EXPECTED_LEAN_VERSION} binary unavailable at LEAN_BIN={env_bin!r}; "
                "set a valid LEAN_BIN or add `lean` to PATH"
            )
        return resolved, _probe_lean_version(resolved)

    home_bin = pathlib.Path.home() / ".elan" / "toolchains" / f"leanprover--lean4---v{EXPECTED_LEAN_VERSION}" / "bin" / "lean"
    if home_bin.is_file():
        return str(home_bin), _probe_lean_version(str(home_bin))

    which_bin = shutil.which("lean")
    if which_bin:
        return which_bin, _probe_lean_version(which_bin)

    raise RuntimeError(
        f"Lean {EXPECTED_LEAN_VERSION} binary unavailable (checked LEAN_BIN, "
        f"~/.elan/toolchains/leanprover--lean4---v{EXPECTED_LEAN_VERSION}/bin/lean, and PATH); "
        f"install Lean {EXPECTED_LEAN_VERSION} or set LEAN_BIN"
    )


def resolve_lean_bin() -> str:
    return resolve_lean_with_version()[0]

MUTANTS = [
    (
        "M1_sl4z_det_two",
        "det4 sl4zBridgeU.1 sl4zBridgeU.2.1 sl4zBridgeU.2.2.1 sl4zBridgeU.2.2.2 = 1 := by",
        "det4 sl4zBridgeU.1 sl4zBridgeU.2.1 sl4zBridgeU.2.2.1 sl4zBridgeU.2.2.2 = 2 := by",
    ),
    (
        "M2_ks74_28_unimodular_index2",
        "det4 (-2, -1, 0, 0) (-2, 0, -1, 0) (0, 0, 0, 1) (1, 0, 0, 0) = -1 := by",
        "det4 (-2, -1, 0, 0) (-2, 0, -1, 0) (0, 0, 0, 1) (1, 0, 0, 0) = -2 := by",
    ),
    (
        "M3_w10_eff_ratio_false",
        "(2 * 8 < 1 * 32) := by",
        "(2 * 8 > 1 * 32) := by",
    ),
    (
        "M4_fiber_k1_nonzero",
        "((-4 : Int) * (-8) + (-2) * 10 + (-2) * 6 = 0) ∧",
        "((-4 : Int) * (-8) + (-2) * 10 + (-2) * 6 = 2) ∧",
    ),
    (
        "M5_active_shell_s2_minus_188",
        "s2_w8 = -376 ∧",
        "s2_w8 = -188 ∧",
    ),
    (
        "M6_case_i_tadpole_148",
        "(157 - 11 = 146) ∧",
        "(157 - 11 = 148) ∧",
    ),
    (
        "M7_mobius_factor_4",
        "8 * n2 = 8 * a2 - n1 ∧",
        "4 * n2 = 4 * a2 - n1 ∧",
    ),
    (
        "M8_w2_tadpole_19_broken",
        "-(dot4 M K_w2) = 38 ∧",
        "-(dot4 M K_w2) = 36 ∧",
    ),
    (
        "M9_amd01_amended_sum_19",
        "(17 + 1 = (18 : Nat)) ∧",
        "(17 + 1 = (19 : Nat)) ∧",
    ),
    (
        "M10_case_i_2x2_false_bound",
        "(2 * 38 > 73) ∧",
        "(2 * 38 <= 73) ∧",
    ),
]


def _run_lean(path: pathlib.Path, lean_bin: str | None = None) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ, ELAN_OFFLINE="1")
    cmd = lean_bin or resolve_lean_bin()
    return subprocess.run([cmd, str(path)], capture_output=True, text=True, env=env, check=False)


def verify_lean(out_path: pathlib.Path | None = None) -> dict[str, object]:
    lean_bin, lean_version = resolve_lean_with_version()
    text = SOURCE.read_text(encoding="utf-8")
    res = _run_lean(SOURCE, lean_bin=lean_bin)
    out = res.stdout + res.stderr

    axioms: dict[str, list[str]] = {}
    for name, body in re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", out):
        axioms[name.split(".")[-1]] = sorted(a.strip() for a in body.split(",") if a.strip())
    for name in re.findall(r"'([^']+)' does not depend on any axioms", out):
        axioms[name.split(".")[-1]] = []

    theorems = re.findall(r"^theorem\s+(\w+)", text, flags=re.MULTILINE)
    checks = {
        "compiles": res.returncode == 0,
        "no_error_text": "error" not in out.lower(),
        "no_warning_text": "warning" not in out.lower(),
        "no_sorry": "sorry" not in text.lower(),
        "no_native_decide": "native_decide" not in text,
        "axioms_subset": all(set(v) <= ALLOWED_AXIOMS for v in axioms.values()),
        "axioms_cover_all_theorems": sorted(axioms) == sorted(theorems),
        "no_classical_choice": all("Classical.choice" not in v for v in axioms.values()),
        "theorem_count": len(theorems),
    }

    mutants_report = []
    with tempfile.TemporaryDirectory(prefix="b6b_lean_mut_") as scratch:
        for label, old, new in MUTANTS:
            if text.count(old) != 1:
                raise RuntimeError(f"Mutant anchor not unique: {label}")
            mpath = pathlib.Path(scratch) / f"{label}.lean"
            mpath.write_text(text.replace(old, new, 1), encoding="utf-8")
            mres = _run_lean(mpath, lean_bin=lean_bin)
            mutants_report.append({"mutant": label, "killed": mres.returncode != 0})

    killed = sum(1 for m in mutants_report if m["killed"])
    ok = (
        checks["compiles"]
        and checks["no_error_text"]
        and checks["no_warning_text"]
        and checks["no_sorry"]
        and checks["no_native_decide"]
        and checks["axioms_subset"]
        and checks["axioms_cover_all_theorems"]
        and checks["no_classical_choice"]
        and killed == len(MUTANTS)
    )
    payload = {
        "lean_version": lean_version,
        "pure_init": True,
        "theorem_count": len(theorems),
        "theorems": theorems,
        "axioms": axioms,
        "checks": checks,
        "mutants": mutants_report,
        "mutants_killed": killed,
        "mutants_total": len(MUTANTS),
        "pass": ok,
    }
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    p = verify_lean(ROOT / "results" / "lean_status.json")
    print(json.dumps({"pass": p["pass"], "theorems": p["theorem_count"], "mutants": f"{p['mutants_killed']}/{p['mutants_total']}", "no_choice": p["checks"]["no_classical_choice"]}))
    raise SystemExit(0 if p["pass"] else 1)
