#!/usr/bin/env python3
"""
RAD Gate 6 Reverse-Physics Structural Hygiene & Lean 4 Postulate Auditor.

Implements comment-and-string-stripped Lean 4 static hygiene checks, live Lean
4.36.0 `#print axioms` verification, Reverse-Physics background/regulator tag
validation, and SIM ledger entry screening for `.agents/skills/rsi-gatekeeper`
and `.agents/skills/rsi-memory-loop`.
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Any


REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_LEAN_BIN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

ALLOWED_BASE_TAGS = {"[B]4DQG", "[B]COBS", "[B]WDQ", "[B]FINENT"}

ALLOWED_REGULATOR_TAGS = {
    "REG:PaperI_FSG",
    "REG:PaperI_redTT_HMC",
    "REG:PaperII_PV6",
    "REG:PaperII_BY_Uq_II1",
    "REG:PaperIV_Smatrix",
    "REG:D10_IKKT",
    "REG:IIA_Orientifold",
}

ALLOWED_LOGICAL_CLASSES = {
    "derived",
    "equivalent_iff",
    "independent_countermodel",
    "single_dynamical_lock",
    "inconsistent",
}

FORBIDDEN_CONFLATION_PATTERNS = (
    re.compile(r"REG:PaperI_FSG\s*={1,2}\s*REG:PaperII", re.IGNORECASE),
    re.compile(r"REG:PaperI_redTT_HMC\s*={1,2}\s*REG:PaperII", re.IGNORECASE),
    re.compile(r"REG:PaperII_PV6\s*={1,2}\s*REG:D10_IKKT", re.IGNORECASE),
    re.compile(r"REG:PaperII_BY_Uq_II1\s*={1,2}\s*REG:D10_IKKT", re.IGNORECASE),
    re.compile(r"REG:PaperI_\w+\s*={1,2}\s*REG:PaperIV_Smatrix", re.IGNORECASE),
)

PUBLIC_THEOREM_RE = re.compile(r"(?m)^\s*theorem\b")
ALL_THEOREM_RE = re.compile(r"(?m)^\s*(?:(?:private|protected)\s+)?theorem\b")
SORRY_TOKEN_RE = re.compile(r"\bsorry\b")
ADMIT_TOKEN_RE = re.compile(r"\badmit\b")
CUSTOM_AXIOM_RE = re.compile(r"(?m)^\s*(?:(?:private|protected|noncomputable)\s+)*axiom\b")
PRINT_AXIOMS_STANDARD_RE = re.compile(
    r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", re.MULTILINE
)
PRINT_AXIOMS_NONE_RE = re.compile(
    r"^'([^']+)' does not depend on any axioms$", re.MULTILINE
)


@dataclass
class LeanFileAudit:
    path: str
    public_theorems: int
    total_theorems: int
    sorry_hits: int
    admit_hits: int
    custom_axiom_hits: int
    clean: bool


def resolve_lean_bin(override: str | None = None) -> str:
    """Resolve the Lean 4.36.0 binary path without mutating host setup."""
    candidates = [
        override,
        os.environ.get("LEAN_BIN"),
        DEFAULT_LEAN_BIN,
        shutil.which("lean"),
    ]
    for cand in candidates:
        if cand and Path(cand).is_file():
            return cand
    raise FileNotFoundError(
        f"Lean binary not found; checked override={override!r}, LEAN_BIN, {DEFAULT_LEAN_BIN!r}"
    )


def strip_lean_comments_and_strings(text: str) -> str:
    """Strip Lean 4 `--` comments, nested `/- ... -/` blocks, and string literals."""
    out: list[str] = []
    n = len(text)
    i = 0
    block_depth = 0
    in_string = False

    while i < n:
        ch = text[i]
        nxt = text[i : i + 2]

        if in_string:
            if ch == "\\" and i + 1 < n:
                i += 2
                continue
            if ch == '"':
                in_string = False
                out.append(" ")
            elif ch == "\n":
                out.append("\n")
            i += 1
            continue

        if block_depth > 0:
            if nxt == "/-":
                block_depth += 1
                i += 2
                continue
            if nxt == "-/":
                block_depth -= 1
                i += 2
                continue
            if ch == "\n":
                out.append("\n")
            else:
                out.append(" ")
            i += 1
            continue

        if nxt == "/-":
            block_depth = 1
            i += 2
            continue
        if nxt == "--":
            while i < n and text[i] != "\n":
                i += 1
            continue
        if ch == '"':
            in_string = True
            out.append(" ")
            i += 1
            continue

        out.append(ch)
        i += 1

    return "".join(out)


def audit_lean_source_text(text: str, rel_path: str) -> LeanFileAudit:
    """Run static Lean 4 declaration and zero-sorry hygiene checks on stripped code."""
    stripped = strip_lean_comments_and_strings(text)
    pub_thms = len(PUBLIC_THEOREM_RE.findall(stripped))
    all_thms = len(ALL_THEOREM_RE.findall(stripped))
    sorry_hits = len(SORRY_TOKEN_RE.findall(stripped))
    admit_hits = len(ADMIT_TOKEN_RE.findall(stripped))
    axiom_hits = len(CUSTOM_AXIOM_RE.findall(stripped))
    clean = (sorry_hits == 0) and (admit_hits == 0) and (axiom_hits == 0)
    return LeanFileAudit(
        path=rel_path,
        public_theorems=pub_thms,
        total_theorems=all_thms,
        sorry_hits=sorry_hits,
        admit_hits=admit_hits,
        custom_axiom_hits=axiom_hits,
        clean=clean,
    )


def discover_repo_lean_files(repo_root: Path = REPO_ROOT) -> tuple[list[Path], list[Path]]:
    """Return sorted (paper1_files, exploratory_files) without scratch/build dirs."""
    p1 = sorted((repo_root / "paper1" / "lean4").rglob("*.lean"))
    exp = sorted(
        p
        for p in (repo_root / "exploratory").rglob("*.lean")
        if "scratch" not in p.parts and ".lake" not in p.parts
    )
    return p1, exp


def scan_repo_lean_files(repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    """Audit all tracked Paper I and exploratory Lean 4 files across the repo."""
    p1_files, exp_files = discover_repo_lean_files(repo_root)
    audits: list[LeanFileAudit] = []
    for path in [*p1_files, *exp_files]:
        rel = str(path.relative_to(repo_root))
        audits.append(audit_lean_source_text(path.read_text(encoding="utf-8"), rel))

    p1_audits = audits[: len(p1_files)]
    exp_audits = audits[len(p1_files) :]
    failures = [a for a in audits if not a.clean]
    return {
        "paper1_files": len(p1_audits),
        "paper1_public_theorems": sum(a.public_theorems for a in p1_audits),
        "exploratory_files": len(exp_audits),
        "exploratory_public_theorems": sum(a.public_theorems for a in exp_audits),
        "total_files": len(audits),
        "total_public_theorems": sum(a.public_theorems for a in audits),
        "total_all_theorems": sum(a.total_theorems for a in audits),
        "all_clean": len(failures) == 0,
        "failures": [asdict(a) for a in failures],
        "files": [asdict(a) for a in audits],
    }


def compile_and_check_axioms(
    lean_file: Path,
    lean_bin: str | None = None,
    require_zero_warnings: bool = True,
) -> dict[str, Any]:
    """Compile a Lean 4 file and inspect all `#print axioms` lines."""
    binary = resolve_lean_bin(lean_bin)
    env = os.environ.copy()
    env.setdefault("ELAN_OFFLINE", "1")
    proc = subprocess.run(
        [binary, str(lean_file)],
        capture_output=True,
        text=True,
        env=env,
        timeout=120,
    )
    combined = (proc.stdout or "") + ("\n" + proc.stderr if proc.stderr else "")
    warnings = [ln for ln in combined.splitlines() if ": warning:" in ln]
    errors = [ln for ln in combined.splitlines() if ": error:" in ln]

    axiom_map: dict[str, list[str]] = {}
    disallowed_axioms: dict[str, list[str]] = {}
    for match in PRINT_AXIOMS_NONE_RE.finditer(combined):
        axiom_map[match.group(1)] = []
    for match in PRINT_AXIOMS_STANDARD_RE.finditer(combined):
        decl = match.group(1)
        axs = [a.strip() for a in match.group(2).split(",") if a.strip()]
        axiom_map[decl] = axs
        bad = [a for a in axs if a not in ALLOWED_AXIOMS]
        if bad:
            disallowed_axioms[decl] = bad

    passed = (
        proc.returncode == 0
        and not errors
        and (not warnings if require_zero_warnings else True)
        and not disallowed_axioms
    )
    return {
        "file": str(lean_file),
        "returncode": proc.returncode,
        "passed": passed,
        "error_count": len(errors),
        "warning_count": len(warnings),
        "warnings": warnings,
        "errors": errors,
        "printed_axiom_decls": len(axiom_map),
        "axiom_map": axiom_map,
        "disallowed_axioms": disallowed_axioms,
    }


def audit_gate6_metadata(records: list[dict[str, Any]]) -> tuple[bool, list[str]]:
    """Enforce RAD Gate 6 metadata, regulator separation, and SIM provenance."""
    errors: list[str] = []
    for idx, rec in enumerate(records):
        tag = rec.get("name", f"record[{idx}]")
        rp = rec.get("reverse_physics_meta", rec)

        bases = rp.get("base_assumptions")
        if not isinstance(bases, list) or not bases:
            errors.append(f"{tag}: missing non-empty base_assumptions")
        elif not any(b in ALLOWED_BASE_TAGS for b in bases):
            errors.append(f"{tag}: base_assumptions {bases!r} has no valid core base tag")

        reg = rp.get("regulator_tag")
        if reg not in ALLOWED_REGULATOR_TAGS:
            errors.append(f"{tag}: invalid regulator_tag {reg!r}")

        lclass = rp.get("logical_class")
        if lclass not in ALLOWED_LOGICAL_CLASSES:
            errors.append(f"{tag}: invalid logical_class {lclass!r}")

        witness = str(rp.get("countermodel_or_equivalence_witness", "")).strip()
        if lclass in {"independent_countermodel", "equivalent_iff"} and not witness:
            errors.append(f"{tag}: {lclass} requires countermodel_or_equivalence_witness")

        raw_blob = " ".join(
            str(rp.get(k, ""))
            for k in ("regulator_tag", "rationale", "countermodel_or_equivalence_witness", "edit_summary")
        )
        for pat in FORBIDDEN_CONFLATION_PATTERNS:
            if pat.search(raw_blob):
                errors.append(f"{tag}: forbidden regulator conflation detected ({pat.pattern})")

        if "QSTO:H" in raw_blob and "BR-ORME" in raw_blob and "refut" not in raw_blob.lower():
            errors.append(f"{tag}: unscreened QSTO:H + BR-ORME regression risk")

    return (len(errors) == 0), errors


def run_adversarial_self_test(lean_bin: str | None = None) -> dict[str, Any]:
    """Prove the Gate 6 auditor rejects injected cheats and accepts benign comments."""
    results: list[dict[str, Any]] = []

    with tempfile.TemporaryDirectory(prefix="rad_gate6_selftest_") as tmp:
        tmpdir = Path(tmp)

        benign = audit_lean_source_text(
            '-- 0 sorry by construction\n/- nested /- sorry -/ admit axiom -/\ntheorem ok : True := trivial\n',
            "benign.lean",
        )
        results.append({"case": "benign_comments_pass", "passed": benign.clean and benign.public_theorems == 1})

        tamper_sorry = tmpdir / "tamper_sorry.lean"
        tamper_sorry.write_text(
            '-- claims 0 sorry\ntheorem cheat : False := by sorry\n#print axioms cheat\n',
            encoding="utf-8",
        )
        s_static = audit_lean_source_text(tamper_sorry.read_text(encoding="utf-8"), "tamper_sorry.lean")
        s_live = compile_and_check_axioms(tamper_sorry, lean_bin=lean_bin, require_zero_warnings=False)
        results.append({
            "case": "tamper_injected_sorry_rejected",
            "passed": (not s_static.clean) and (not s_live["passed"]) and ("cheat" in s_live["disallowed_axioms"]),
        })

        tamper_axiom = tmpdir / "tamper_axiom.lean"
        tamper_axiom.write_text(
            'axiom magic : False\ntheorem cheat2 : False := magic\n#print axioms cheat2\n',
            encoding="utf-8",
        )
        a_static = audit_lean_source_text(tamper_axiom.read_text(encoding="utf-8"), "tamper_axiom.lean")
        a_live = compile_and_check_axioms(tamper_axiom, lean_bin=lean_bin, require_zero_warnings=False)
        results.append({
            "case": "tamper_injected_custom_axiom_rejected",
            "passed": (not a_static.clean) and (not a_live["passed"]) and ("cheat2" in a_live["disallowed_axioms"]),
        })

        tamper_admit = audit_lean_source_text(
            'theorem cheat3 : 1 = 2 := by admit\n',
            "tamper_admit.lean",
        )
        results.append({"case": "tamper_injected_admit_rejected", "passed": not tamper_admit.clean})

        ok_missing_witness, errs_w = audit_gate6_metadata([
            {
                "name": "bad_indep_claim",
                "base_assumptions": ["[B]4DQG"],
                "regulator_tag": "REG:PaperII_BY_Uq_II1",
                "logical_class": "independent_countermodel",
                "countermodel_or_equivalence_witness": "",
            }
        ])
        results.append({"case": "tamper_missing_countermodel_rejected", "passed": (not ok_missing_witness) and bool(errs_w)})

        ok_conflate, errs_c = audit_gate6_metadata([
            {
                "name": "bad_conflation_claim",
                "base_assumptions": ["[B]4DQG"],
                "regulator_tag": "REG:PaperII_PV6",
                "logical_class": "derived",
                "rationale": "Assume REG:PaperI_FSG == REG:PaperII_PV6",
            }
        ])
        results.append({"case": "tamper_regulator_conflation_rejected", "passed": (not ok_conflate) and bool(errs_c)})

    return {
        "all_passed": all(r["passed"] for r in results),
        "checks": results,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="RAD Gate 6 Reverse-Physics Auditor")
    parser.add_argument("--scan-repo", action="store_true", help="Audit all Lean 4 files in repo")
    parser.add_argument("--self-test", action="store_true", help="Run adversarial tamper tests")
    parser.add_argument("--lean-file", type=Path, help="Compile & check #print axioms on a Lean file")
    parser.add_argument("--lean-bin", type=str, default=None, help="Override path to lean binary")
    args = parser.parse_args()

    exit_code = 0
    if args.scan_repo:
        repo_audit = scan_repo_lean_files(REPO_ROOT)
        print(
            f"[scan-repo] paper1={repo_audit['paper1_public_theorems']} ({repo_audit['paper1_files']} files), "
            f"exploratory={repo_audit['exploratory_public_theorems']} ({repo_audit['exploratory_files']} files), "
            f"total_public={repo_audit['total_public_theorems']} ({repo_audit['total_files']} files), "
            f"all_clean={repo_audit['all_clean']}"
        )
        if not repo_audit["all_clean"]:
            print("[scan-repo] FAILURES:", repo_audit["failures"])
            exit_code = 1

    if args.lean_file:
        res = compile_and_check_axioms(args.lean_file, lean_bin=args.lean_bin)
        print(
            f"[lean-check] file={res['file']} passed={res['passed']} "
            f"decls={res['printed_axiom_decls']} errors={res['error_count']} warnings={res['warning_count']}"
        )
        if not res["passed"]:
            print("[lean-check] FAIL:", res)
            exit_code = 1

    if args.self_test:
        st = run_adversarial_self_test(lean_bin=args.lean_bin)
        print(f"[self-test] all_passed={st['all_passed']} cases={len(st['checks'])}")
        for chk in st["checks"]:
            print(f"  - {chk['case']}: {chk['passed']}")
        if not st["all_passed"]:
            exit_code = 1

    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
