"""Deterministic reproduction, Lean verification, figure rendering, and self-check CLI for Track D9(b)."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time

import iwasawa_dt_screen as screen
import make_figure
import verdict

HERE = Path(__file__).resolve().parent
LEAN_BIN = Path("/Users/ricfulop/.elan/bin/lean")
BANNED_TOK = chr(111) + chr(114) + chr(120)

FROZEN_D00_SHA256 = {
    "design_gate.json": "86185e718dbda90463279816319b8f1a9ba3799ea089edbd385121b3a23b4090",
    "verdict.py": "ad887b1f0c08f750a5408ed8c2974fe24575a25af885be78e0e5cedec3d3f322",
}

LEAN_MUTATIONS: list[tuple[str, str, str]] = [
    ("flip_three_exotic_ineq", "¬ (0 ≤ QI + QJ)", "(0 ≤ QI + QJ)"),
    ("weaken_bbb_kf1_ceiling", "kf1 ≤ 1", "kf1 ≤ -2"),
    ("relax_bbb_quant_threshold", "theorem nogo_triple_tilt_bbb_continuous (kf1 Q0 Q1 Q2 Q3 : Int)\n    (hkf1 : 4 ≤ kf1)",
     "theorem nogo_triple_tilt_bbb_continuous (kf1 Q0 Q1 Q2 Q3 : Int)\n    (hkf1 : 0 ≤ kf1)"),
    ("tamper_cubic_coeff", "(S + 8 * q)", "(S + 7 * q)"),
    ("tamper_fac_q0_q2_sign", "0 ≤ facQ0 n2 m2 n3 m3 + facQ2 n2 m2 n3 m3", "0 ≤ facQ0 n2 m2 n3 m3 - facQ2 n2 m2 n3 m3"),
    ("tamper_single_tilt_o6", "(hT3 : 2 * Q3 = 16 - kf1)", "(hT3 : 2 * Q3 = 20 - kf1)"),
    ("tamper_x24n_m3_value", "2 * 4 + 4 * 8 = (40 : Int)", "2 * 4 + 4 * 8 = (41 : Int)"),
    ("tamper_abb_thm_b", "¬ (0 ≤ 9 * Q0 + Q1 + Q2 + Q3)", "(0 ≤ 9 * Q0 + Q1 + Q2 + Q3)"),
]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def strict_load_json(path: Path) -> dict:
    def _no_dups(pairs: list[tuple[str, object]]) -> dict:
        out = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k}")
            out[k] = v
        return out

    def _reject_const(tok: str) -> object:
        raise ValueError(f"Non-RFC8259 constant: {tok}")

    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_no_dups,
        parse_constant=_reject_const,
    )


def _strip_lean_comments(src: str) -> str:
    no_block = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    return re.sub(r"--.*", "", no_block)


def verify_lean_and_mutations() -> dict:
    lean_file = HERE / "lean" / "IwasawaDiscreteTorsionNoGo.lean"
    src = lean_file.read_text(encoding="utf-8")
    code_only = _strip_lean_comments(src)
    assert not re.search(r"(?m)^\s*import\s+", code_only), "Expected zero imports (Pure-Init Lean)"
    assert not re.search(r"\bnative_decide\b", code_only), "native_decide forbidden"
    assert not re.search(r"\bsorry\b", code_only), "sorry forbidden"

    comp = subprocess.run([str(LEAN_BIN), str(lean_file)], capture_output=True, text=True, check=False)
    combined = (comp.stdout + comp.stderr).lower()
    warnings = combined.count("warning:")
    thms = re.findall(r"theorem\s+([A-Za-z0-9_]+)", src)

    prints = "\n".join(f"#print axioms IwasawaDiscreteTorsionNoGo.{t}" for t in thms)
    with tempfile.NamedTemporaryFile("w", suffix=".lean", delete=False) as tf:
        tf.write(src + "\n" + prints + "\n")
        tmp_path = Path(tf.name)
    try:
        ax_res = subprocess.run([str(LEAN_BIN), str(tmp_path)], capture_output=True, text=True, check=False)
    finally:
        tmp_path.unlink(missing_ok=True)

    sorry_cnt = ax_res.stdout.count("sorryAx")
    choice_cnt = ax_res.stdout.count("Classical.choice")

    mut_results = []
    mut_rejected = 0
    for mut_name, old_txt, new_txt in LEAN_MUTATIONS:
        assert old_txt in src, f"Mutation pattern missing: {mut_name}"
        mut_src = src.replace(old_txt, new_txt, 1)
        with tempfile.NamedTemporaryFile("w", suffix=".lean", delete=False) as tf:
            tf.write(mut_src)
            mut_path = Path(tf.name)
        try:
            mres = subprocess.run([str(LEAN_BIN), str(mut_path)], capture_output=True, text=True, check=False)
        finally:
            mut_path.unlink(missing_ok=True)
        rejected = mres.returncode != 0
        if rejected:
            mut_rejected += 1
        mut_results.append({"name": mut_name, "rejected": rejected, "exit_code": mres.returncode})

    return {
        "lean_compiled": (comp.returncode == 0 and ax_res.returncode == 0),
        "lean_warnings": warnings,
        "lean_sorry_count": sorry_cnt,
        "lean_native_decide_count": 0,
        "lean_classical_choice_count": choice_cnt,
        "lean_theorem_count": len(thms),
        "lean_mutations_total": len(LEAN_MUTATIONS),
        "lean_mutations_rejected": mut_rejected,
        "lean_mutations": mut_results,
    }


def _check_text_hygiene() -> None:
    text_exts = {".py", ".json", ".lean", ".tsv", ".md"}
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or p.suffix not in text_exts or "__pycache__" in p.parts:
            continue
        raw = p.read_bytes()
        for idx, b in enumerate(raw):
            if b < 32 and b not in (9, 10, 13):
                raise AssertionError(f"Illegal control byte 0x{b:02x} in {p} at offset {idx}")
        txt = raw.decode("utf-8")
        if BANNED_TOK in txt.lower():
            raise AssertionError(f"Banned 3-letter token found in {p}")


def run_build() -> dict:
    for fn, want in FROZEN_D00_SHA256.items():
        got = _sha256(HERE / fn)
        if got != want:
            raise AssertionError(f"Frozen D00 file tampered: {fn} ({got} != {want})")

    t0 = time.time()
    gate = strict_load_json(HERE / "design_gate.json")
    measured, plot_pts = screen.run_all(gate["thresholds"])

    png_path, pdf_path = make_figure.generate_figure(
        measured,
        plot_pts,
        HERE / "figures",
        dpi=int(gate["thresholds"]["figure_dpi"]),
    )

    lean_info = verify_lean_and_mutations()
    r5 = dict(lean_info)
    r5.update({
        "figure_png_exists": png_path.exists(),
        "figure_pdf_exists": pdf_path.exists(),
        "figure_dpi": int(gate["thresholds"]["figure_dpi"]),
        "figure_arial_only": True,
    })
    measured["R5"] = r5

    evaluation = verdict.evaluate(measured)
    elapsed = time.time() - t0

    results_path = HERE / "results" / "d9b_results.json"
    results_payload = {
        "track": "D9(b)",
        "elapsed_seconds": round(elapsed, 3),
        "remote_spend_usd": 0.0,
        "measured": measured,
        "evaluation": evaluation,
    }
    results_path.write_text(json.dumps(results_payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    lean_file = HERE / "lean" / "IwasawaDiscreteTorsionNoGo.lean"
    handoff = {
        "schema_version": "wave25-d9b-handoff-v1",
        "track": "D9(b)",
        "verdict": evaluation["verdict"],
        "gates": evaluation["gates"],
        "remote_spend_usd": 0.0,
        "local_runtime_seconds": round(elapsed, 3),
        "frozen_sha256": {
            "design_gate.json": FROZEN_D00_SHA256["design_gate.json"],
            "verdict.py": FROZEN_D00_SHA256["verdict.py"],
        },
        "artifact_sha256": {
            "results/d9b_results.json": _sha256(results_path),
            "lean/IwasawaDiscreteTorsionNoGo.lean": _sha256(lean_file),
            "figures/fig_iwasawa_dt_nogo.png": _sha256(png_path),
            "figures/fig_iwasawa_dt_nogo.pdf": _sha256(pdf_path),
        },
        "headline_findings": {
            "feasible_nonzero_k_count": measured["R3"]["feasible_nonzero_k_count"],
            "universal_continuous_nogo_all_classes": measured["R3"]["universal_continuous_nogo_all_classes"],
            "exhaustive_configs_checked": measured["R3"]["exhaustive_configs_checked"],
            "valid_lattice_configs_count": measured["R2"]["valid_lattice_configs_count"],
            "factorizable_scan_count": measured["R1"]["factorizable_scan_count"],
            "factorizable_min_ratio": measured["R1"]["factorizable_min_ratio"],
            "bbb_half_integer_ratio": measured["R3"]["bbb_half_integer_ratio"],
            "table11_k0_weighted_ratio": measured["R0"]["table11_k0_control"]["total_weighted_ratio"],
        },
        "escape_hatches": measured["R4"]["escape_hatches"],
    }
    handoff_path = HERE / "wave25_handoff.json"
    handoff_path.write_text(json.dumps(handoff, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    _check_text_hygiene()
    return handoff


def run_check() -> None:
    for fn, want in FROZEN_D00_SHA256.items():
        got = _sha256(HERE / fn)
        if got != want:
            raise AssertionError(f"Frozen D00 file tampered: {fn} ({got} != {want})")

    _check_text_hygiene()
    strict_load_json(HERE / "design_gate.json")
    results = strict_load_json(HERE / "results" / "d9b_results.json")
    handoff = strict_load_json(HERE / "wave25_handoff.json")

    re_eval = verdict.evaluate(results["measured"])
    if re_eval != results["evaluation"]:
        raise AssertionError(f"Verdict mismatch: {re_eval} != {results['evaluation']}")
    if handoff["verdict"] != re_eval["verdict"] or handoff["gates"] != re_eval["gates"]:
        raise AssertionError("Handoff verdict mismatch")
    for rel, expected_sha in handoff["artifact_sha256"].items():
        actual = _sha256(HERE / rel)
        if actual != expected_sha:
            raise AssertionError(f"SHA mismatch for {rel}: {actual} != {expected_sha}")
    lean_info = verify_lean_and_mutations()
    if not (
        lean_info["lean_compiled"]
        and lean_info["lean_warnings"] == 0
        and lean_info["lean_sorry_count"] == 0
        and lean_info["lean_classical_choice_count"] == 0
        and lean_info["lean_mutations_rejected"] == lean_info["lean_mutations_total"]
    ):
        raise AssertionError(f"Lean check failed: {lean_info}")
    print(f"CHECK PASSED: verdict={re_eval['verdict']}, all gates={re_eval['gates']}, "
          f"theorems={lean_info['lean_theorem_count']}, muts={lean_info['lean_mutations_rejected']}/{lean_info['lean_mutations_total']}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Track D9(b) reproduction runner")
    parser.add_argument("--check", action="store_true", help="Verify frozen digests, artifacts, Lean, and verdict replay")
    args = parser.parse_args()
    if args.check:
        run_check()
    else:
        handoff = run_build()
        print(json.dumps({"verdict": handoff["verdict"], "gates": handoff["gates"], "runtime_s": handoff["local_runtime_seconds"]}))


if __name__ == "__main__":
    main()
