"""Self-contained verification and reproduction runner for Wave 51 Track 1."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
if str(HERE / "reference") not in sys.path:
    sys.path.insert(0, str(HERE / "reference"))

import eft
import lean_check
import model
import tensor_rge as tr
import verdict

RESULTS = HERE / "results"
FIGURES = HERE / "figures"

EXPECTED_FIGURES = (
    "input_boxes.pdf",
    "input_boxes.png",
    "cosmology_leptogenesis.pdf",
    "cosmology_leptogenesis.png",
    "eft_matching.pdf",
    "eft_matching.png",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _scan_banned_token() -> list[str]:
    tok = "".join(chr(c) for c in (111, 114, 120))
    hits: list[str] = []
    for p in sorted(HERE.rglob("*")):
        if "__pycache__" in p.parts:
            continue
        if tok in p.name.lower():
            hits.append(f"filename:{p.relative_to(HERE)}")
        if p.is_file() and p.suffix.lower() not in (".pdf", ".png", ".pyc"):
            try:
                text = p.read_text()
            except UnicodeDecodeError:
                continue
            if tok in text.lower():
                hits.append(f"content:{p.relative_to(HERE)}")
    return hits


def check(*, run_lean: bool = True) -> dict:
    # 1. Verify required result files and custody hashes
    evidence_path = RESULTS / "evidence.json"
    verdict_path = RESULTS / "verdict.json"
    card_path = RESULTS / "toe_parameter_card.json"
    custody_path = RESULTS / "custody.json"
    ledger_path = RESULTS / "spark_ledger.json"
    lean_path = RESULTS / "lean_audit.json"
    for p in (evidence_path, verdict_path, card_path, custody_path, ledger_path, lean_path):
        if not p.exists():
            raise FileNotFoundError(f"Missing required artifact: {p}")

    evidence = json.loads(evidence_path.read_text())
    stored_verdict = json.loads(verdict_path.read_text())
    card = json.loads(card_path.read_text())
    custody = json.loads(custody_path.read_text())
    ledger = json.loads(ledger_path.read_text())
    stored_lean = json.loads(lean_path.read_text())

    # 2. Frozen Task-0 integrity
    for rel, expected_sha in custody["frozen_task0_sha256"].items():
        actual = _sha256(HERE / rel)
        if actual != expected_sha:
            raise ValueError(f"Frozen Task-0 file changed: {rel} ({actual} != {expected_sha})")

    # 3. Custody artifact SHA-256 match
    for rel, expected_sha in custody["artifact_sha256"].items():
        actual = _sha256(HERE / rel)
        if actual != expected_sha:
            raise ValueError(f"Artifact SHA-256 mismatch: {rel}")

    # 4. Spark harvested payload SHA-256 & byte-length binding
    for fname, meta in ledger["files"].items():
        fpath = RESULTS / fname
        if not fpath.exists():
            raise FileNotFoundError(f"Missing harvested Spark payload: {fpath}")
        if _sha256(fpath) != meta["sha256"] or fpath.stat().st_size != meta["bytes"]:
            raise ValueError(f"Spark payload hash/size mismatch: {fname}")

    # 5. Live frozen verdict reduction
    live_verdict = verdict.reduce(evidence)
    if json.loads(json.dumps(live_verdict, sort_keys=True)) != stored_verdict:
        raise ValueError("Live verdict.reduce(evidence) differs from results/verdict.json")
    if live_verdict["verdict"] != "UNIFIED_DESERT_COSMO_R2_FULL_CLOSURE":
        raise ValueError(f"Unexpected verdict: {live_verdict['verdict']}")
    if not all(live_verdict["pillars"].values()):
        raise ValueError(f"Failing pillar(s): {live_verdict['pillars']}")

    # 6. Canonical Schema v2 parameter card check (zero null Wilson fields, dual Lambda_sp)
    if card["schema"] != 2 or card["verdict"] != live_verdict["verdict"]:
        raise ValueError("Schema v2 card mismatch")
    if card["parameter_sha256"] != model.PARAMETER_SHA256:
        raise ValueError("Card parameter_sha256 mismatch")
    if set(card["wilson_channels_one_loop"]) != set(model.GATE["wilson_channels"]):
        raise ValueError("Card Wilson channel set mismatch")
    for ch, row in card["wilson_channels_one_loop"].items():
        if row is None or row.get("total_one_loop_shift") is None:
            raise ValueError(f"Null Wilson channel in Schema v2 card: {ch}")
    sp = card["species_ceilings_GeV"]
    if not (abs(sp["Lambda_sp_W49_CINF_GeV"] - 4.01219e16) < 1e12 and abs(sp["Lambda_sp_W48_GeV"] - 3.98903e16) < 1e12):
        raise ValueError(f"Species ceiling mismatch in card: {sp}")

    # 7. Live exact physics checks: mv_oracle FULL_UV, Q[i] Ward identities, AMD-01 bounds hash, portal
    bounds_sha = _sha256(HERE / "reference/gate/results/gate_bounds.json")
    if bounds_sha != model.GATE["amd_bounds_sha256"]:
        raise ValueError("Pinned AMD-01 bounds SHA-256 mismatch")
    ward_checks = eft.verify_exact_ward_and_moments()
    oracle_err = tr.verify_engine_against_mv_oracle((True, 2, 2, True, True, True), seed=77, include_relevant=True)
    if oracle_err["max_err"] > 1e-12:
        raise ValueError(f"mv_oracle FULL_UV mismatch: {oracle_err}")
    portal_live = tr.measure_fermion_det_portal(0.15, 0.25)
    if abs(portal_live["beta_lambda_HPQ_fermion_det"] - portal_live["expected_minus_12_ypq2_yd12_over_16pi2"]) > 1e-15:
        raise ValueError(f"Fermion-determinant portal mismatch: {portal_live}")

    # 8. Pure-Init Lean 4.36.0 live check (20/20 mutations killed)
    if run_lean:
        live_lean = lean_check.check()
        if live_lean != stored_lean or live_lean["kill_rate"] != 1.0 or live_lean["sorry"] != 0 or live_lean["imports"] != 0:
            raise ValueError(f"Lean audit mismatch: {live_lean}")
    else:
        live_lean = stored_lean

    # 9. Figures presence check
    for fig_name in EXPECTED_FIGURES:
        fp = FIGURES / fig_name
        if not fp.exists() or fp.stat().st_size == 0:
            raise FileNotFoundError(f"Missing or empty figure: {fp}")

    # 10. Banned token scan
    hits = _scan_banned_token()
    if hits:
        raise ValueError(f"Banned token found: {hits}")

    return {
        "ok": True,
        "verdict": live_verdict["verdict"],
        "pillars": live_verdict["pillars"],
        "box_pass_counts": live_verdict["box_pass_counts"],
        "mv_oracle_full_uv_max_err": float(oracle_err["max_err"]),
        "ward_checks_passed": len(ward_checks),
        "lean_theorems": live_lean["theorems"],
        "lean_mutations_killed": live_lean["mutations_killed"],
        "figures_verified": len(EXPECTED_FIGURES),
        "banned_token_hits": 0,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 51 Track 1 verification & reproduction CLI")
    parser.add_argument("--check", action="store_true", help="Verify all committed evidence, Lean, EFT, RGE, and custody")
    parser.add_argument("--fast", action="store_true", help="Skip re-running 20 Lean mutation compiles during --check")
    parser.add_argument("--assemble", action="store_true", help="Re-run assemble.py and make_figures.py from harvested Spark payloads")
    args = parser.parse_args()

    if args.assemble:
        import assemble
        import make_figures
        assemble.build_all()
        make_figures.main()
        lean_res = lean_check.check()
        (RESULTS / "lean_audit.json").write_text(json.dumps(lean_res, indent=2, sort_keys=True) + "\n")
    if args.check or not args.assemble:
        summary = check(run_lean=not args.fast)
        print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
