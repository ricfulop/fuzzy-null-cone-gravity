"""W49-XCOSMO amend trigger A11: replay of W48's five live W26-1R2 negative controls.

W48 pillar_m2.py ``run_w261r2_negative_controls`` (lines 801-829 at the audit commit)
builds five parameter dicts and scores each through the read-only W43 gate
(exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py).  This script transcribes
each dict from the W48 source text (W48 code is never imported; each transcribed
source line is verified at run time to sit on its recorded line of W48 pillar_m2.py
at the audit commit), replays them through the gate in an isolated child process
(python -I -B, working directory = the W43 lane; load_certified_bounds() then
evaluate_uv_vacuum(params, bounds=bounds); pattern copied from
exploratory/wave48_audit_x_desert_complete/c3_audit.py GATE_DRIVER), and compares the
replayed status (and, for the coupled c_hpsi wall, excluded_only_by_coupled_sdp) with
the status W48 states in results/m2_spark.json ``negative_controls``.

Transcribed inputs (audit commit 4d4348c9):
* SMG = 3.29e15, MP = 2.43536e18  (W48 cosmo_rge.py:23-24, imported by pillar_m2.py:34);
* KEYS9 (pillar_m2.py:43), EPS_STR = "1/1000000" (pillar_m2.py:44);
* ``_fmt_dec`` (pillar_m2.py:628-633): Decimal(repr(float(x))) printed with 16 digits
  after the point in exponent form, context precision 30;
* uv_base = W47 results.json C3.clean_uv_baselines_strict_chh0_cR20.mech_b_sm48_pole_free
  (the argument W48 passes at pillar_m2.py:1236 and reproduce.py:109, loaded by
  cosmo_rge.py:108-155), with c_hh = c_R2 = 0 (pillar_m2.py:804).

A11 fires iff any control does not replay to its stated status, or the c_hpsi wall's
excluded_only_by_coupled_sdp differs from True / from the stated value.

``python3 -I -B negative_controls.py`` writes results/negative_controls.json;
``--check`` recomputes and compares byte-exactly (exit 1 on mismatch).  Stdlib only.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
from decimal import Decimal, localcontext
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
DESIGN = json.loads((LANE / "design_gate.json").read_text(encoding="utf-8"))
AUDIT = DESIGN["audit_target"]["commit"]
W48 = DESIGN["audit_target"]["lane"]
W47_RESULTS = "exploratory/wave47_desert_complete_stability_unification_neutrinos/results.json"
W43 = "exploratory/wave43_w26_1r2_uv_gate_patch"
OUT = LANE / "results" / "negative_controls.json"
CHILD_ENV_KEYS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")

# (file, line, exact source text) of every W48 line this script transcribes.
SOURCE_LINES = [
    ("cosmo_rge.py", 23, "MP = 2.43536e18"),
    ("cosmo_rge.py", 24, "SMG = 3.29e15"),
    ("pillar_m2.py", 34, "from cosmo_rge import LOOP, MP, PI, SMG, evolve_architecture, repo_root"),
    ("pillar_m2.py", 42, 'EXPECTED_BOUNDS_SHA256 = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"'),
    ("pillar_m2.py", 43, 'KEYS9 = ("g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi", "c_R2F2", "c_hh", "c_4psi")'),
    ("pillar_m2.py", 44, 'EPS_STR = "1/1000000"'),
    ("pillar_m2.py", 631, "    with localcontext() as c:"),
    ("pillar_m2.py", 632, "        c.prec = 30"),
    ("pillar_m2.py", 633, '        return f"{Decimal(repr(float(x))):.{sig}e}"'),
    ("pillar_m2.py", 803, '    common = {"M_s": str(SMG), "M_KK": str(SMG), "M_P_GeV": str(int(MP)), '
                          '"units": "dimensionless_M", "m_IR_over_M": EPS_STR}'),
    ("pillar_m2.py", 804, '    base_clean = {**uv_base, "c_hh": 0.0, "c_R2": 0.0}'),
    ("pillar_m2.py", 805, '    good = {**common, **{k: ("0" if base_clean[k] == 0.0 else _fmt_dec(base_clean[k], 16)) '
                          'for k in KEYS9}}'),
    ("pillar_m2.py", 807, "    r_missing = gate.evaluate_uv_vacuum(common, bounds=bounds)"),
    ("pillar_m2.py", 808, '    r_neg_g2 = gate.evaluate_uv_vacuum({**good, "g_2": "-500"}, bounds=bounds)'),
    ("pillar_m2.py", 809, '    r_chpsi = gate.evaluate_uv_vacuum({**good, "c_hpsi": "2.5e7"}, bounds=bounds)'),
    ("pillar_m2.py", 810, '    r_mp2 = gate.evaluate_uv_vacuum({**good, "M_s": str(MP / 2.0), "M_KK": str(MP / 2.0)}, '
                          'bounds=bounds)'),
    ("pillar_m2.py", 812, '    r_neg_chh = gate.evaluate_uv_vacuum({**good, "c_hh": "-1e5"}, bounds=bounds)'),
    ("pillar_m2.py", 1236, '    neg_controls = run_w261r2_negative_controls(gate, bounds, uv_baselines["mech_b_sm48_pole_free"])'),
]
SMG = 3.29e15
MP = 2.43536e18
KEYS9 = ("g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi", "c_R2F2", "c_hh", "c_4psi")
EPS_STR = "1/1000000"
EXPECTED_BOUNDS_SHA256 = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"

# W48's own pass rule per control (pillar_m2.py:815-823), used only for the record.
W48_PASS_RULE = {
    "scale_only_missing_keys": ["FAIL_CLOSED_INVALID"],
    "wrong_sign_g2_minus500": ["REJECT_SINGLE_CHANNEL"],
    "coupled_5x5_chpsi_wall": ["REJECT_COUPLED_SDP"],
    "weak_coupling_wall_half_MP": ["FAIL_CLOSED_INVALID"],
    "negative_chh_wall": ["REJECT_SINGLE_CHANNEL", "REJECT_COUPLED_SDP"],
}
SOURCE_LINE_OF = {"scale_only_missing_keys": 807, "wrong_sign_g2_minus500": 808, "coupled_5x5_chpsi_wall": 809,
                  "weak_coupling_wall_half_MP": 810, "negative_chh_wall": 812}

GATE_DRIVER = r"""
import json, sys
sys.path.insert(0, '.')
import uv_eft_gate as g
bounds = g.load_certified_bounds()
payloads = json.loads(sys.stdin.read())
keep = ("status", "admissible", "validation_errors", "failed_bounds", "undecided_bounds",
        "excluded_only_by_coupled_sdp", "single_channel_pass", "coupled_multichannel_pass",
        "single_channel_margins", "coupled_multichannel_margins", "min_single_channel_margin",
        "min_coupled_margin")
out = []
for p in payloads:
    r = g.evaluate_uv_vacuum(p, bounds=bounds)
    out.append({k: r.get(k) for k in keep})
print(json.dumps({"bounds_sha256": bounds["sha256"], "results": out}, allow_nan=False))
"""


def git_bytes(spec: str) -> bytes:
    return subprocess.run(["git", "show", spec], cwd=REPO, check=True, capture_output=True).stdout


def rev(spec: str) -> str:
    return subprocess.run(["git", "rev-parse", spec], cwd=REPO, check=True, capture_output=True, text=True).stdout.strip()


def verify_source_lines() -> list[dict[str, Any]]:
    out = []
    for rel, line, text in SOURCE_LINES:
        lines = git_bytes(f"{AUDIT}:{W48}/{rel}").decode("utf-8").splitlines()
        ok = len(lines) >= line and lines[line - 1] == text
        if not ok:
            raise RuntimeError(f"W48 {rel}:{line} does not hold the transcribed text")
        out.append({"file": f"{W48}/{rel}", "line": line, "verified": ok})
    return out


def fmt_dec(x: float, sig: int = 16) -> str:
    """Copy of W48 pillar_m2.py:628-633 ``_fmt_dec``."""
    if x == 0.0:
        return "0"
    with localcontext() as c:
        c.prec = 30
        return f"{Decimal(repr(float(x))):.{sig}e}"


def build_controls() -> tuple[dict[str, dict[str, str]], dict[str, Any]]:
    w47 = json.loads(git_bytes(f"{AUDIT}:{W47_RESULTS}").decode("utf-8"))
    uv_base = w47["C3"]["clean_uv_baselines_strict_chh0_cR20"]["mech_b_sm48_pole_free"]
    common = {"M_s": str(SMG), "M_KK": str(SMG), "M_P_GeV": str(int(MP)), "units": "dimensionless_M",
              "m_IR_over_M": EPS_STR}
    base_clean = {**uv_base, "c_hh": 0.0, "c_R2": 0.0}
    good = {**common, **{k: ("0" if base_clean[k] == 0.0 else fmt_dec(base_clean[k], 16)) for k in KEYS9}}
    controls = {
        "scale_only_missing_keys": dict(common),
        "wrong_sign_g2_minus500": {**good, "g_2": "-500"},
        "coupled_5x5_chpsi_wall": {**good, "c_hpsi": "2.5e7"},
        "weak_coupling_wall_half_MP": {**good, "M_s": str(MP / 2.0), "M_KK": str(MP / 2.0)},
        "negative_chh_wall": {**good, "c_hh": "-1e5"},
    }
    return controls, {"uv_base_mech_b_sm48_pole_free": uv_base, "good_baseline_params": good}


def clean(v: Any) -> Any:
    if isinstance(v, float):
        return v if math.isfinite(v) else None
    if isinstance(v, dict):
        return {k: clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [clean(x) for x in v]
    return v


def run_gate(payloads: list[dict[str, str]]) -> dict[str, Any]:
    env = {"PATH": os.environ.get("PATH", ""), "PYTHONDONTWRITEBYTECODE": "1", **dict.fromkeys(CHILD_ENV_KEYS, "1")}
    proc = subprocess.run([sys.executable, "-I", "-B", "-c", GATE_DRIVER], cwd=str(REPO / W43),
                          input=json.dumps(payloads, allow_nan=False), capture_output=True, text=True, env=env,
                          timeout=1800)
    if proc.returncode != 0:
        raise RuntimeError(f"W43 gate child failed rc={proc.returncode}: {proc.stderr[-2000:]}")
    return json.loads(proc.stdout)


def compute() -> dict[str, Any]:
    src = verify_source_lines()
    gate_wt = (REPO / W43 / "uv_eft_gate.py").read_bytes()
    gate_audit = git_bytes(f"{AUDIT}:{W43}/uv_eft_gate.py")
    gate_sha = hashlib.sha256(gate_wt).hexdigest()
    m2 = json.loads(git_bytes(f"{AUDIT}:{W48}/results/m2_spark.json").decode("utf-8"))
    stated = m2["negative_controls"]["controls"]
    stated_gate_sha = m2["gate_provenance"]["gate_source_sha256"]
    controls, ctx = build_controls()
    names = list(controls)
    out = run_gate([controls[n] for n in names])
    rows = {}
    for name, res in zip(names, out["results"]):
        st = stated[name]
        status_match = res["status"] == st["status"]
        exo_ok = True
        if name == "coupled_5x5_chpsi_wall":
            exo_ok = res["excluded_only_by_coupled_sdp"] is True and st["excluded_only_by_coupled_sdp"] is True
        rows[name] = {
            "w48_source_line": f"{W48}/pillar_m2.py:{SOURCE_LINE_OF[name]}",
            "params": controls[name],
            "replayed": clean(res),
            "stated_in_w48_m2_spark": st,
            "status_matches_stated": status_match,
            "excluded_only_by_coupled_sdp_ok": exo_ok,
            "w48_pass_rule_statuses": W48_PASS_RULE[name],
            "w48_pass_rule_holds_on_replay": bool(res["status"] in W48_PASS_RULE[name] and exo_ok),
            "replays_to_stated": bool(status_match and exo_ok),
        }
    fired = not all(r["replays_to_stated"] for r in rows.values())
    return {
        "audit_commit": AUDIT,
        "trigger": "A11_negative_controls_not_reproduced",
        "trigger_text": DESIGN["amend_triggers"]["A11_negative_controls_not_reproduced"],
        "a11_fired": fired,
        "controls": rows,
        "n_controls": len(rows),
        "n_replayed_to_stated": sum(r["replays_to_stated"] for r in rows.values()),
        "w48_stated_all_negative_controls_rejected": m2["negative_controls"]["all_negative_controls_rejected"],
        "inputs": ctx,
        "gate": {
            "path": f"{W43}/uv_eft_gate.py",
            "source_sha256_worktree": gate_sha,
            "source_sha256_audit_commit": hashlib.sha256(gate_audit).hexdigest(),
            "source_sha256_stated_by_w48": stated_gate_sha,
            "source_matches_audit_commit_and_w48": bool(gate_wt == gate_audit and gate_sha == stated_gate_sha),
            "bounds_sha256": out["bounds_sha256"],
            "bounds_sha256_matches_w48_pin": out["bounds_sha256"] == EXPECTED_BOUNDS_SHA256,
            "w47_results_blob_audit": rev(f"{AUDIT}:{W47_RESULTS}"),
            "w47_results_blob_head": rev(f"HEAD:{W47_RESULTS}"),
            "w43_lane_tree_audit": rev(f"{AUDIT}:{W43}"),
            "w43_lane_tree_head": rev(f"HEAD:{W43}"),
        },
        "isolation": "python -I -B child, cwd = W43 lane, minimal env (PATH, PYTHONDONTWRITEBYTECODE, thread caps 1); "
                     "W48 code not imported (transcribed from text, lines verified)",
        "transcription_checks": src,
    }


def render(data: dict[str, Any]) -> bytes:
    return (json.dumps(data, sort_keys=True, indent=1, allow_nan=False) + "\n").encode("utf-8")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="recompute and compare byte-exactly")
    args = ap.parse_args()
    data = render(compute())
    if args.check:
        if not OUT.is_file() or OUT.read_bytes() != data:
            print("results/negative_controls.json differs from the recomputation")
            return 1
        print("negative_controls.json reproduces byte-exactly")
        return 0
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_bytes(data)
    rec = json.loads(data)
    print(f"wrote results/negative_controls.json: A11 fired={rec['a11_fired']} "
          f"({rec['n_replayed_to_stated']}/{rec['n_controls']} replay to stated)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
