"""Probe C: independent read-only GigaLean pin audit, local zero-axiom Lean 4.36.0 audit
of PR #103's 91 theorems, and Paper I / Paper II regulator & scope audit.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
from urllib.parse import urlencode
from urllib.request import urlopen

from verdict import GATE, HERE, digest, finite_tree, parse, require

REPO = HERE.parents[1]
RESULTS = HERE / "results"
PR103_LANE = GATE["target_lane"]
PR102_LANE = GATE["companion_lane"]
GIGALEAN_BASE = "https://api.gigalean.org/api/v1/"


def _lean_binary() -> str:
    installed = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    if installed.is_file():
        return str(installed)
    found = shutil.which("lean")
    require(found is not None, "Lean 4.36.0 binary not found")
    return found


def _http_get_json(endpoint: str, **params) -> dict:
    url = GIGALEAN_BASE + endpoint
    if params:
        url += "?" + urlencode(params)
    with urlopen(url, timeout=30) as resp:
        return json.load(resp)


def audit_gigalean_live(repo: Path) -> dict:
    """Query api.gigalean.org strictly read-only to verify all 9 PR #103 pinned records."""
    pr103_path = repo / PR103_LANE / "results/gigalean_crossref.json"
    saved103 = parse(pr103_path.read_bytes())
    records103 = saved103["records"]
    require(len(records103) == 9, f"expected 9 GigaLean records in PR #103, got {len(records103)}")

    stats = _http_get_json("stats")

    def check_one(rec103: dict) -> dict:
        repo_name = rec103["repo"]
        file_path = rec103["path"]
        live = _http_get_json("decls", repo=repo_name, path=file_path)
        live_decls = [
            {
                "name": d["name"],
                "kind": d["kind"],
                "signature_sha256": sha256(d["signature"].encode()).hexdigest(),
            }
            for d in live["declarations"]
        ]
        saved_decls = rec103["declarations"]
        sigs_match = live_decls == saved_decls
        sorry_count = int(live.get("sorry_count", -1))
        axiom_count = int(live.get("axiom_count", -1))
        live_sha = str(live["head_sha"])
        saved_sha = str(rec103["sha"])

        own_blob_status = "external_repo"
        if repo_name == "ricfulop/fuzzy-null-cone-gravity":
            b_saved = subprocess.check_output(["git", "show", f"{saved_sha}:{file_path}"], cwd=repo)
            b_base = subprocess.check_output(
                ["git", "show", f"{GATE['baseline_commit']}:{file_path}"], cwd=repo
            )
            own_blob_status = "unchanged_to_pr103" if b_saved == b_base else "changed"

        return {
            "repo": repo_name,
            "path": file_path,
            "pr103_sha": saved_sha,
            "live_head_sha": live_sha,
            "sha_exact_match": live_sha == saved_sha,
            "declaration_count": len(live_decls),
            "pr103_declaration_count": len(saved_decls),
            "signatures_exact_match": sigs_match,
            "sorry_count": sorry_count,
            "axiom_count": axiom_count,
            "own_blob_status": own_blob_status,
            "live_url": str(live["url"]),
            "declarations_sha256": digest(
                json.dumps(live_decls, sort_keys=True, separators=(",", ":")).encode()
            ),
        }

    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(check_one, records103))

    require(len(rows) == 9, "GigaLean row count mismatch")
    all_sigs_ok = all(r["signatures_exact_match"] for r in rows)
    all_zero_sorry = all(r["sorry_count"] == 0 for r in rows)
    all_zero_axiom = all(r["axiom_count"] == 0 for r in rows)
    external_shas_exact = all(
        r["sha_exact_match"]
        for r in rows
        if r["repo"] != "ricfulop/fuzzy-null-cone-gravity"
    )
    own_index_shas = sorted({
        r["live_head_sha"] for r in rows if r["repo"] == "ricfulop/fuzzy-null-cone-gravity"
    })
    own_pr103_shas = sorted({
        r["pr103_sha"] for r in rows if r["repo"] == "ricfulop/fuzzy-null-cone-gravity"
    })

    return {
        "mode": "read_only_get_only",
        "vbm_writes_performed": 0,
        "endpoint": GIGALEAN_BASE + "decls",
        "pr103_crossref_sha256": digest(pr103_path.read_bytes()),
        "corpus_stats_snapshot": {
            "checked_at_utc": str(stats["checked_at_utc"]),
            "lean4_total_files": int(stats["lean4_total_files"]),
            "total_repositories": int(stats["total_repositories"]),
            "total_formalized_papers": int(stats["total_formalized_papers"]),
            "mit_cba_lean_files": int(stats["mit_cba_lean_files"]),
        },
        "total_records": len(rows),
        "all_signatures_match": all_sigs_ok,
        "all_zero_sorries": all_zero_sorry,
        "all_zero_axioms": all_zero_axiom,
        "external_shas_exact_match": external_shas_exact,
        "own_repo_pr103_index_shas": own_pr103_shas,
        "own_repo_live_index_shas": own_index_shas,
        "records": rows,
    }


def audit_gigalean_offline(saved_probe_c: dict, repo: Path) -> None:
    """Deterministically verify saved Probe C GigaLean pin records offline."""
    pr103_path = repo / PR103_LANE / "results/gigalean_crossref.json"
    saved103 = parse(pr103_path.read_bytes())
    gl = saved_probe_c["gigalean"]
    require(gl["mode"] == "read_only_get_only" and gl["vbm_writes_performed"] == 0, "GigaLean read-only mode")
    require(gl["pr103_crossref_sha256"] == digest(pr103_path.read_bytes()), "PR #103 gigalean_crossref digest")
    require(gl["total_records"] == 9 and len(gl["records"]) == 9, "GigaLean 9-record cardinality")
    require(
        gl["all_signatures_match"] is True
        and gl["all_zero_sorries"] is True
        and gl["all_zero_axioms"] is True
        and gl["external_shas_exact_match"] is True,
        "GigaLean verification flags",
    )
    for rec103, rec_audit in zip(saved103["records"], gl["records"], strict=True):
        require(
            rec103["repo"] == rec_audit["repo"]
            and rec103["path"] == rec_audit["path"]
            and rec103["sha"] == rec_audit["pr103_sha"],
            f"GigaLean record pin mismatch: {rec103['path']}",
        )
        expected_decls_sha = digest(
            json.dumps(rec103["declarations"], sort_keys=True, separators=(",", ":")).encode()
        )
        require(rec_audit["declarations_sha256"] == expected_decls_sha, f"GigaLean decls digest: {rec103['path']}")


def audit_pr103_lean_zero_axioms(repo: Path) -> dict:
    """Independently compile PR #103 ToEUnifiedMaster.lean and verify empty #print axioms on 91/91 theorems."""
    lean_bin = _lean_binary()
    version = subprocess.check_output([lean_bin, "--version"], text=True).strip()
    require("version 4.36.0," in version, f"unexpected Lean version: {version}")

    src_path = repo / PR103_LANE / "lean/ToEUnifiedMaster.lean"
    source = src_path.read_text()
    src_sha = digest(src_path.read_bytes())

    has_import = bool(re.search(r"(?m)^\s*import\b", source))
    has_sorry = bool(re.search(r"\bsorry\b", source))
    has_axiom_decl = bool(re.search(r"(?m)^\s*axiom\b", source))
    require(not has_import and not has_sorry and not has_axiom_decl, "PR #103 Lean contains import/sorry/axiom")

    theorems = re.findall(r"(?m)^theorem\s+(\w+)\b", source)
    require(len(theorems) == 91 and len(set(theorems)) == 91, f"expected 91 unique theorems, got {len(theorems)}")

    # Strip existing #print axioms lines and inject our own independent #print axioms for all 91 theorems
    stripped = "\n".join(
        line for line in source.splitlines()
        if not line.strip().startswith("#print axioms")
    )
    injected = stripped + "\n" + "\n".join(
        f"#print axioms ToEUnifiedMaster.{name}" for name in theorems
    ) + "\n"

    with TemporaryDirectory(prefix="w52-pr103-lean-audit-") as tmp:
        probe_file = Path(tmp) / "IndependentAxiomAudit.lean"
        probe_file.write_text(injected)
        res = subprocess.run(
            [lean_bin, "-j1", "-DwarningAsError=true", str(probe_file)],
            text=True,
            capture_output=True,
            timeout=120,
        )
    require(res.returncode == 0, f"PR #103 Lean compile failed:\n{res.stdout}\n{res.stderr}")
    combined = res.stdout + res.stderr
    require("warning:" not in combined, f"PR #103 Lean emitted warnings:\n{combined}")

    lines = [line.strip() for line in res.stdout.splitlines() if line.strip()]
    require(len(lines) == 91, f"expected 91 axiom output lines, got {len(lines)}")

    non_empty = []
    verified_names = []
    for line in lines:
        m = re.fullmatch(r"'ToEUnifiedMaster\.(\w+)' does not depend on any axioms", line)
        if m:
            verified_names.append(m.group(1))
        else:
            non_empty.append(line)

    require(not non_empty and verified_names == theorems, f"non-empty axioms detected: {non_empty}")
    return {
        "lean_version": "4.36.0",
        "source_path": f"{PR103_LANE}/lean/ToEUnifiedMaster.lean",
        "source_sha256": src_sha,
        "external_imports": 0,
        "sorry_count": 0,
        "axiom_declarations": 0,
        "warnings": 0,
        "theorems_total": len(theorems),
        "zero_axiom_theorems": len(verified_names),
        "axioms_union": [],
        "all_91_strictly_empty_axioms": len(verified_names) == 91 and not non_empty,
    }


def audit_regulators_and_scope(repo: Path) -> dict:
    """Audit strict separation of Paper I / Paper II regulators and scope honesty across PR #102 and PR #103."""
    p1_readme = (repo / "paper1/README.md").read_text()
    p2_readme = (repo / "paper2/README.md").read_text()
    card103 = parse((repo / PR103_LANE / "results/toe_parameter_card.json").read_bytes())
    rep103 = (repo / PR103_LANE / "report.md").read_text()
    tex102 = (repo / PR102_LANE / "paper5/paper5_preprint.tex").read_text()
    synth102 = (repo / PR102_LANE / "toe-master-synthesis-waves1-51-2026-12-10.md").read_text()

    regs = card103["regulators"]
    checks = {
        "paper1_disclaims_continuum_gr": "does **not** establish a continuum quantum theory of general relativity" in p1_readme,
        "paper2_notes_separate_paper1_folder": "Paper I" in p2_readme and "common-regulator-bridge.md" in p2_readme,
        "pr103_card_separates_four_regulators": (
            set(regs) == {"Paper I", "Paper II", "RG k", "cavity k(A)", "relation"}
            and regs["Paper I"] != regs["Paper II"]
            and regs["RG k"] != regs["cavity k(A)"]
            and "no regulator identification" in regs["relation"]
        ),
        "pr103_report_separates_regulators": (
            "distinct Paper I and Paper II nonlinear regulators" in rep103
            and "separate RG scale" in rep103
            and "separate integer cavity level" in rep103
        ),
        "pr103_report_leaves_4d_consistency_open": (
            "full dynamical four-dimensional gravitational consistency open" in rep103
        ),
        "pr103_quarantine_retains_w1_w2_w4_theorem_a": (
            card103["quarantine"]["moonshot"]["w1"] == "OBSTRUCTED"
            and card103["quarantine"]["moonshot"]["w2"] == "OBSTRUCTED"
            and card103["quarantine"]["W4_structural_walls"]["graviton_loop"] is True
            and card103["quarantine"]["W4_structural_walls"]["eternal_inflation"] is True
            and card103["quarantine"]["W4_structural_walls"]["non_circularity"] is True
            and card103["quarantine"]["Theorem_A_finite_shell_UV_edge"] > 193.0
        ),
        "pr102_paper5_separates_regulators": (
            "Paper I and Paper II nonlinear regulators are independent of each other" in tex102
            and "cavity level $k(A)$ is a representation label" in tex102
        ),
        "pr102_synthesis_separates_regulators": (
            "Paper I and Paper II retain independent nonlinear regulators" in synth102
            and "RG scale, cavity level, and both regulators are separate quantities" in synth102
        ),
        "pr102_synthesis_leaves_4d_continuum_open": (
            "joint 4D quantum-gravity continuum remain open" in synth102
        ),
    }
    require(all(checks.values()), f"regulator/scope check failed: {checks}")
    return {
        "all_checks_passed": all(checks.values()),
        "checks": checks,
        "pr103_regulator_map": regs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=REPO)
    parser.add_argument("--check", action="store_true", help="Offline deterministic verification")
    args = parser.parse_args()
    repo = args.repo.resolve()
    RESULTS.mkdir(exist_ok=True)
    out_path = RESULTS / "probe_c.json"

    lean_audit = audit_pr103_lean_zero_axioms(repo)
    reg_audit = audit_regulators_and_scope(repo)

    if args.check:
        saved = parse(out_path.read_bytes())
        audit_gigalean_offline(saved, repo)
        require(saved["pr103_lean_audit"] == lean_audit, "Probe C Lean audit drift")
        require(saved["regulator_and_scope_audit"] == reg_audit, "Probe C regulator/scope audit drift")
        print(
            f"Probe C offline check passed: 9/9 GigaLean pins, "
            f"{lean_audit['zero_axiom_theorems']}/91 zero-axiom Lean theorems, regulator/scope OK."
        )
        return

    print("Running Probe C1: independent read-only api.gigalean.org audit of 9 pins...", flush=True)
    gl = audit_gigalean_live(repo)
    print(
        f"  GigaLean: {gl['total_records']}/9 records, sigs_match={gl['all_signatures_match']}, "
        f"zero_sorries={gl['all_zero_sorries']}, zero_axioms={gl['all_zero_axioms']}, "
        f"ext_shas_exact={gl['external_shas_exact_match']}, own_live_shas={gl['own_repo_live_index_shas']}",
        flush=True,
    )

    print("Running Probe C2: local Lean 4.36.0 zero-axiom audit of PR #103 (91 theorems)...", flush=True)
    print(
        f"  PR #103 Lean: {lean_audit['zero_axiom_theorems']}/{lean_audit['theorems_total']} "
        f"strictly empty axioms, warnings={lean_audit['warnings']}",
        flush=True,
    )

    print("Running Probe C3: Paper I / Paper II regulator separation & scope audit...", flush=True)
    print(f"  Regulator/scope checks: {sum(reg_audit['checks'].values())}/{len(reg_audit['checks'])} passed", flush=True)

    payload = {
        "gigalean": gl,
        "pr103_lean_audit": lean_audit,
        "regulator_and_scope_audit": reg_audit,
    }
    finite_tree(payload, no_null=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print("Wrote results/probe_c.json", flush=True)


if __name__ == "__main__":
    main()
