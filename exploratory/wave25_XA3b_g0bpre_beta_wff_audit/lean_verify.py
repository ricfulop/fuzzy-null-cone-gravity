"""Pure-Init Lean 4.36.0 compiler and live-mutation verifier for X-A3b-G0bPre."""

from __future__ import annotations

import hashlib
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any

from verdict import dumps_json_strict

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "AuditA3bG0bPre.lean"
STATUS_JSON = HERE / "lean_status.json"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")

ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
FORBIDDEN_TOKENS = ("sorry", "admit", "native_decide", "axiom ", "implemented_by")

MUTATIONS: list[tuple[str, str, str, str]] = [
    (
        "M1_cemz_wrong_sign",
        "Flip +4 s t u to -4 s t u in CEMZ s^3 cancellation",
        "(-4) * s * s * u + (-4) * u * u * s = 4 * s * t * u",
        "(-4) * s * s * u + (-4) * u * u * s = (-4) * s * t * u",
    ),
    (
        "M2_elastic_m1_ratio_sign",
        "Flip elastic lambda=-1 A2/A0 sign from < 0 to > 0",
        "theorem elastic_m1_ratio_neg (t u : Int) (ht : t < 0) (hu : u < 0) :\n    (-4) * (t * u) < 0",
        "theorem elastic_m1_ratio_neg (t u : Int) (ht : t < 0) (hu : u < 0) :\n    (-4) * (t * u) > 0",
    ),
    (
        "M3_flip_m1p1_ratio_sign",
        "Flip gh->gh (-1<->+1) A2/A1 ratio sign from < 0 to > 0",
        "theorem flip_m1p1_ratio_neg (s t u : Int) (hs : s > 0) (ht : t < 0) :\n    2 * (s * s + u * u) * t < 0",
        "theorem flip_m1p1_ratio_neg (s t u : Int) (hs : s > 0) (ht : t < 0) :\n    2 * (s * s + u * u) * t > 0",
    ),
    (
        "M4_cubic_detector_coeff",
        "Corrupt 4-point cubic detector coefficient -12 * a3 to -6 * a3",
        "- 2 * (a0 + 2 * a1 + 4 * a2 + 8 * a3) = (-12) * a3",
        "- 2 * (a0 + 2 * a1 + 4 * a2 + 8 * a3) = (-6) * a3",
    ),
    (
        "M5_signature_parity_wrong_beta_sign",
        "Use +beta instead of -beta under g^- = -g^+ in amendment_02 B2",
        "((-beta) * (sigFactor * (sigFactor * sigFactor) * (sigFactor * sigFactor)) = beta)",
        "((beta) * (sigFactor * (sigFactor * sigFactor) * (sigFactor * sigFactor)) = beta)",
    ),
    (
        "M6_amendment01_false_full_coverage",
        "Claim amendment_01's 5-channel list covers all 16 entries instead of 12",
        "(allPairs.filter (fun p => inAmendment01 (classifyOrbit p.1 p.2))).length = 12",
        "(allPairs.filter (fun p => inAmendment01 (classifyOrbit p.1 p.2))).length = 16",
    ),
    (
        "M7_gghh_00_false_nondegenerate",
        "Claim only 2 gghh states map to lambda_in_out = (0, 0) instead of 4",
        "(gghhStates.filter (fun s => s.h1 - s.h2 == 0 && s.h3 - s.h4 == 0)).length = 4",
        "(gghhStates.filter (fun s => s.h1 - s.h2 == 0 && s.h3 - s.h4 == 0)).length = 2",
    ),
    (
        "M8_concrete_verdict_downgrade",
        "Claim concrete 0C/1M/4m/6P tally reduces to AUDIT_CONFIRMED instead of AUDIT_AMENDED_MAJOR",
        "reduceVerdict 0 0 0 1 4 6 = .AUDIT_AMENDED_MAJOR",
        "reduceVerdict 0 0 0 1 4 6 = .AUDIT_CONFIRMED",
    ),
]


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def _parse_axioms(stdout: str) -> dict[str, list[str]]:
    axioms: dict[str, list[str]] = {}
    for m in re.finditer(r"^'([^']+)' does not depend on any axioms$", stdout, flags=re.MULTILINE):
        axioms[m.group(1)] = []
    for m in re.finditer(
        r"^'([^']+)' depends on axioms:\s*\[([^\]]*)\]",
        stdout,
        flags=re.MULTILINE | re.DOTALL,
    ):
        raw = m.group(2)
        items = [tok.strip() for tok in raw.replace("\n", " ").split(",") if tok.strip()]
        axioms[m.group(1)] = sorted(items)
    return dict(sorted(axioms.items()))


def verify_lean(*, write_status: bool = True) -> dict[str, Any]:
    if not LEAN_BIN.exists():
        raise FileNotFoundError(f"Lean 4.36.0 binary not found at {LEAN_BIN}")
    src = LEAN_FILE.read_text(encoding="utf-8")

    # Source hygiene checks
    import_lines = [ln for ln in src.splitlines() if ln.strip().startswith("import ")]
    forbidden_hits = [tok for tok in FORBIDDEN_TOKENS if tok in src]
    if import_lines:
        raise ValueError(f"Pure-Init Lean file must have 0 imports, found: {import_lines}")
    if forbidden_hits:
        raise ValueError(f"Forbidden Lean tokens found in source: {forbidden_hits}")

    ver_proc = subprocess.run([str(LEAN_BIN), "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip().splitlines()[0]

    proc = _run_lean(LEAN_FILE)
    combined = (proc.stdout + "\n" + proc.stderr).strip()
    warning_lines = [ln for ln in combined.splitlines() if ": warning:" in ln]
    error_lines = [ln for ln in combined.splitlines() if ": error" in ln]
    axioms_map = _parse_axioms(proc.stdout)
    all_axioms = sorted({ax for axs in axioms_map.values() for ax in axs})
    disallowed = [ax for ax in all_axioms if ax not in ALLOWED_AXIOMS]

    if proc.returncode != 0 or warning_lines or error_lines or disallowed:
        raise RuntimeError(
            f"Lean verification failed: rc={proc.returncode}, warnings={len(warning_lines)}, "
            f"errors={len(error_lines)}, disallowed_axioms={disallowed}\n{combined}"
        )

    axiom_free = sorted(k for k, v in axioms_map.items() if not v)

    # Live failing mutations in isolated temp directory (deterministic error paths)
    mutation_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="xa3b_g0bpre_lean_mut_") as td:
        td_path = Path(td)
        for name, desc, target, replacement in MUTATIONS:
            count = src.count(target)
            if count != 1:
                raise ValueError(f"Mutation {name} target expected count 1, got {count}")
            mut_src = src.replace(target, replacement, 1)
            mut_file = td_path / f"{name}.lean"
            mut_file.write_text(mut_src, encoding="utf-8")
            mproc = _run_lean(mut_file)
            mcomb = (mproc.stdout + "\n" + mproc.stderr).strip()
            err_ln = next((ln for ln in mcomb.splitlines() if ": error" in ln), "")
            norm_err = re.sub(r"^.*?" + re.escape(f"{name}.lean"), f"{name}.lean", err_ln)
            failed_as_expected = mproc.returncode != 0
            mutation_results.append(
                {
                    "id": name,
                    "description": desc,
                    "returncode": mproc.returncode,
                    "failed_as_expected": failed_as_expected,
                    "first_error": norm_err,
                }
            )
            if not failed_as_expected:
                raise RuntimeError(f"Mutation {name} unexpectedly compiled!")

    status = {
        "schema": "wave25_XA3b_g0bpre_lean_status_v1",
        "lean_version": lean_version,
        "lean_file": LEAN_FILE.name,
        "lean_file_sha256": hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest(),
        "zero_imports": len(import_lines) == 0,
        "forbidden_tokens_count": len(forbidden_hits),
        "compile_returncode": proc.returncode,
        "warning_count": len(warning_lines),
        "error_count": len(error_lines),
        "theorem_count": len(axioms_map),
        "axiom_free_count": len(axiom_free),
        "axiom_free_theorems": axiom_free,
        "axioms_used_union": all_axioms,
        "classical_choice_used": "Classical.choice" in all_axioms,
        "all_axioms_allowed": len(disallowed) == 0,
        "theorem_axioms": axioms_map,
        "mutations_tested": len(mutation_results),
        "mutations_failed_as_expected": sum(1 for m in mutation_results if m["failed_as_expected"]),
        "mutations": mutation_results,
    }
    if write_status:
        STATUS_JSON.write_text(dumps_json_strict(status), encoding="utf-8")
    return status


if __name__ == "__main__":
    res = verify_lean(write_status=True)
    print(
        f"LEAN_VERIFY_PASS: version={res['lean_version']} thms={res['theorem_count']} "
        f"(axiom_free={res['axiom_free_count']}, classical_choice={res['classical_choice_used']}) "
        f"warnings={res['warning_count']} muts={res['mutations_failed_as_expected']}/{res['mutations_tested']}"
    )
