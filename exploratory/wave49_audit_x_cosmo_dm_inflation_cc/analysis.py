"""W49-XCOSMO analysis: frozen triggers, W48 reducer replays on the repair sets, and the label.

Inputs (read-only):
  results/spark/*.json   harvested Spark files; each SHA-256 is checked against
                         results/spark_ledger.json before use
  results/*.json         local probe results (custody, negative controls, static flags,
                         report audit, PQ selection, singlet, supertrace, W26-1R2 audit,
                         local axion grids (reduced and frozen full grid), inflation2f
                         validation, Lean status)
  design_gate.json       the frozen gate (trigger texts, tolerances, pinned W48 numbers)

Outputs: results/analysis.json (each trigger's inputs and arithmetic) and
results/verdict.json (trigger maps, W48 reducer labels on F0-F123 and on the diagnostics,
and the label from this lane's unchanged verdict.py).

Every trigger is evaluated as its frozen text states.  Where a text leaves a reading
open, ``readings`` names the primary reading and the alternatives are evaluated next to
it; only the primary reading enters the trigger map.

    python3 -B analysis.py          write the two files
    python3 -B analysis.py --check  recompute and require byte-identical files
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import replay_flip as rf  # noqa: E402
import rge_corridor as rc  # noqa: E402
import verdict as v49  # noqa: E402

DESIGN = json.loads((LANE / "design_gate.json").read_text(encoding="utf-8"))
TOL = DESIGN["tolerances"]
PIN = DESIGN["w48_printed_claims_pinned"]
INP = DESIGN["inputs"]
FROZEN = DESIGN["audit_target"]["frozen_label"]
BASELINE = DESIGN["baseline_main_sha"]
RES = LANE / "results"
ARCHS = ("N1", "N2")
NAME = {"N1": "C1a_N1", "N2": "C1a_N2"}
FAM = {"N1": "C1a_N1_unbroken_Z3lep", "N2": "C1a_N2_broken_Z3lep_flavon"}
BENCH = 5.0e-7
SPARK_FILES = (
    "admission.json", "p1_d4_nonminimal.json", "p1a_corridor.json", "p1a_full_mode.json",
    "p1b_corridor_inflation.json", "p1b_dense_scan.json", "p1c_two_field.json", "p1d_w261r2.json",
    "p2b_fa_box.json", "p2c_axion_relic.json", "p2e_vl_decay.json", "p3a_supertrace.json",
    "snapshot_custody.json",
)
LOCAL_FILES = (
    "custody.json", "negative_controls.json", "static_flags.json", "report_audit.json", "pq_selection.json",
    "singlet.json", "supertrace.json", "w261r2_audit.json", "axion_relic_local.json",
    "axion_relic_local_fullgrid.json", "inflation2f_validation.json", "lean_status.json",
)
READINGS = {
    "A1_tuning_convention": (
        "primary: HF1 (A_s = H^2 / (8 pi^2 eps_H)), the convention W48's printed slow-roll numbers follow "
        "(W48 pillar_m2.py; verified by reproducing W48's printed sr values); alternatives: potential slow roll "
        "and Mukhanov-Sasaki, both reported"),
    "A2_slow_roll_observables": (
        "primary: W49 HF1 observables against W48's printed slow-roll triple, with the ms tolerances the frozen "
        "text names; alternative: W49 potential slow roll against the same triple, reported"),
    "A6_chirality": "primary: the chirality W48 states in pillar_m1.py rows PQ_A and PQ_E; the alternative consistent "
                    "readings are reported by pq_selection.json",
    "A7_iii_weights": "box pass counts use W48's weights (410, 404) for both spectra so that only the spectrum changes; "
                      "counts with the dof-complete weights (411, 405) are reported",
    "A13_structure": "primary: exact field rotation of Q and D (rotation_QD), as the frozen text states; the D-only "
                     "structure that W48's RGE implements is reported",
    "F2_vl_floor": "max of the W49 BBN floors over the Q and D width operators",
}


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def rel(x: float, ref: float) -> float:
    return abs(float(x) / float(ref) - 1.0)


def one(seq: list, what: str) -> Any:
    if len(seq) != 1:
        raise LookupError(f"expected exactly one {what}, found {len(seq)}")
    return seq[0]


def finite(x: Any) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def git(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["git", *args], cwd=REPO, capture_output=True)


def load_local() -> dict[str, Any]:
    return {n: json.loads((RES / n).read_text(encoding="utf-8")) for n in LOCAL_FILES}


def load_spark(spark_dir: Path, ledger_path: Path) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    led = json.loads(ledger_path.read_text(encoding="utf-8"))
    files, checks = {}, {}
    for name in SPARK_FILES:
        raw = (spark_dir / name).read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        want = (led.get("files") or {}).get(name, {}).get("sha256")
        checks[name] = digest == want
        if digest != want:
            raise RuntimeError(f"Spark file {name}: sha256 {digest} differs from the ledger ({want})")
        files[name] = json.loads(raw.decode("utf-8"))
    return files, led, checks


def count_errors(obj: Any) -> int:
    if isinstance(obj, dict):
        return int("error" in obj and obj["error"] is not None) + sum(count_errors(v) for v in obj.values())
    if isinstance(obj, list):
        return sum(count_errors(v) for v in obj)
    return 0


# ---------------------------------------------------------------------------
# provenance of the Spark run (feeds controls_resolved)
# ---------------------------------------------------------------------------
def spark_provenance(sp: dict, led: dict, checks: dict) -> dict:
    cust = sp["snapshot_custody.json"]
    lanes_ok = {}
    for lane, rec in sorted(cust["lanes"].items()):
        bad = []
        for rel_path, digest in sorted(rec["files"].items()):
            blob = git("show", f"{BASELINE}:{rel_path}")
            if blob.returncode != 0 or hashlib.sha256(blob.stdout).hexdigest() != digest:
                bad.append(rel_path)
        listed = git("ls-tree", "-r", "--name-only", BASELINE, lane).stdout.decode().split()
        lanes_ok[lane] = {"present": bool(rec["present"]), "file_count": rec["file_count"],
                          "baseline_file_count": len(listed), "mismatched_files": bad,
                          "ok": bool(rec["present"] and not bad and rec["file_count"] == len(listed))}
    exp_commit = led.get("experiment_commit")
    code_bad = []
    lane_rel = DESIGN["lane"]
    for name, digest in sorted(cust["lane_code"].items()):
        blob = git("show", f"{exp_commit}:{lane_rel}/{name}")
        if blob.returncode != 0 or hashlib.sha256(blob.stdout).hexdigest() != digest:
            code_bad.append(name)
    contract = DESIGN["spark_contract"]
    adm = led.get("admission") or {}
    errors = {n: count_errors(o) for n, o in sp.items()}
    out = {
        "files_sha256_match_ledger": checks,
        "snapshot_lanes": lanes_ok,
        "lane_code_matches_experiment_commit": not code_bad,
        "lane_code_mismatches": code_bad,
        "experiment_commit": exp_commit,
        "host": led.get("host"), "arch": led.get("arch"), "host_ip": led.get("host_ip"),
        "paid_usd": led.get("paid_usd"), "gpu_used": led.get("gpu_used"), "workers": led.get("workers"),
        "peak_rss_mb": led.get("peak_rss_mb"), "summary": led.get("summary"),
        "task_errors_ledger": led.get("task_errors"), "task_errors_recount": errors,
        "snapshot_gzip_bytes": led.get("snapshot_gzip_bytes"),
        "runtime": led.get("runtime"), "admission_python": adm.get("python"),
    }
    out["ok"] = bool(
        all(checks.values()) and all(v["ok"] for v in lanes_ok.values()) and not code_bad
        and led.get("summary") == "complete" and led.get("task_errors") == 0 and sum(errors.values()) == 0
        and led.get("host") == contract["host_name"] and led.get("arch") == contract["arch"]
        and led.get("paid_usd") == 0 and led.get("gpu_used") is False
        and (led.get("workers") or 0) <= contract["max_worker_processes"]
        and (led.get("peak_rss_mb") or 0) < contract["peak_rss_mb_max"]
        and (led.get("snapshot_gzip_bytes") or 0) < contract["snapshot_gzip_bytes_max"]
    )
    return out


# ---------------------------------------------------------------------------
# refute trigger R1
# ---------------------------------------------------------------------------
def eval_r1(loc: dict) -> dict:
    r1 = loc["custody.json"]["r1"]
    live = {}
    for sha in DESIGN["forbidden_ancestors_of_audit_head"]:
        code = git("merge-base", "--is-ancestor", sha, "HEAD").returncode
        if code not in (0, 1):
            raise RuntimeError(f"git merge-base failed for {sha}")
        live[sha] = code == 0
    fired = bool(r1["r1_fired"] or any(r1["broken_by_clause"].values()) or any(live.values()))
    return {"fired": fired, "custody_clauses_broken": r1["broken_by_clause"],
            "forbidden_ancestor_of_this_head_live": live}


# ---------------------------------------------------------------------------
# amend triggers
# ---------------------------------------------------------------------------
def eval_a1(sp: dict) -> dict:
    p1b = sp["p1b_corridor_inflation.json"]
    per, fired_by_conv = {}, {"hf": False, "sr": False, "ms": False}
    for a in ARCHS:
        row = one([r for r in p1b["records"] if r.get("arch") == NAME[a] and r.get("lambda_S_MS") == BENCH],
                  f"P1b benchmark row {a}")
        crit = {c["convention"]: c for c in p1b["ceiling"] if c.get("arch") == a and "lambda_S_crit" in c}
        blk = {}
        for conv in ("hf", "sr", "ms"):
            b = row[conv]
            ls = b["lambda_S_at_mu_star_flow"]
            i_dev = rel(ls, PIN["lambda_S_mu_inf"]) if finite(ls) else math.inf
            c = crit.get(conv)
            ii_dev = rel(c["lambda_S_crit"], PIN["corridor_ceiling_lambda_S"]) if c else math.inf
            fires = bool(i_dev > TOL["lambda_S_running_rel"] or ii_dev > TOL["corridor_ceiling_rel"])
            fired_by_conv[conv] = fired_by_conv[conv] or fires
            blk[conv] = {
                "xi_S_tuned": b["xi_S"], "mu_star_GeV": b["mu_star_GeV"], "lambda_S_at_mu_star": ls,
                "i_rel_dev_vs_5p34e-7": i_dev if finite(i_dev) else None,
                "i_fires": bool(i_dev > TOL["lambda_S_running_rel"]),
                "lambda_S_crit": c["lambda_S_crit"] if c else None,
                "lambda_S_first_fail": c["lambda_S_first_fail"] if c else None,
                "ii_rel_dev_vs_1p55e-6": ii_dev if finite(ii_dev) else None,
                "ii_fires": bool(ii_dev > TOL["corridor_ceiling_rel"]),
                "Lambda_uni_over_Lambda_sp_at_benchmark": b["ratio_Lambda_uni_to_Lambda_sp"],
            }
        per[a] = blk
    return {"fired": fired_by_conv["hf"], "fired_by_convention": fired_by_conv, "per_arch": per,
            "tolerances": {k: TOL[k] for k in ("lambda_S_running_rel", "corridor_ceiling_rel")},
            "reading": READINGS["A1_tuning_convention"]}


def _devs(obs: dict, ref: dict) -> dict:
    return {"A_s_rel": rel(obs["A_s"], ref["A_s"]), "n_s_abs": abs(obs["n_s"] - ref["n_s"]),
            "r_rel": rel(obs["r"], ref["r"])}


def _exceeds(dev: dict, kind: str) -> bool:
    return bool(dev["A_s_rel"] > TOL[f"{kind}_As_rel"] or dev["n_s_abs"] > TOL[f"{kind}_ns_abs"]
                or dev["r_rel"] > TOL[f"{kind}_r_rel"])


def p1c_record(sp: dict, arch: str, variant: str) -> dict:
    return one([r for r in sp["p1c_two_field.json"]["records"] if r.get("arch") == arch and r.get("variant") == variant],
               f"P1c record {arch}/{variant}")


def eval_a2(sp: dict) -> dict:
    per, fired, fired_alt = {}, False, False
    for a in ARCHS:
        rec = p1c_record(sp, a, "w48_xi")
        res = rec["result"]
        blk = res["N"]["55"]
        ms = {"A_s": blk["A_s_ms"], "n_s": blk["n_s_ms"], "r": blk["r_ms"]}
        hf = {"A_s": blk["A_s_hf"], "n_s": blk["n_s_hf1"], "r": blk["r_hf1"]}
        psr = {"A_s": blk["A_s_sr"], "n_s": blk["n_s_sr"], "r": blk["r_sr"]}
        d_ms, d_hf, d_psr = _devs(ms, PIN["ms_N55"]), _devs(hf, PIN["sr_N55"]), _devs(psr, PIN["sr_N55"])
        ho = p1c_record(sp, a, "h_offset")["result"]
        ho55 = (ho.get("N") or {}).get("55") or {}
        h_over_s = ho55.get("h_over_s_star")
        relaxed = bool(ho.get("ok") and finite(h_over_s) and abs(h_over_s) < TOL["valley_h_over_s_max"])
        fires = bool(not res.get("ok") or _exceeds(d_ms, "ms") or _exceeds(d_hf, "ms") or not relaxed)
        fires_alt = bool(not res.get("ok") or _exceeds(d_ms, "ms") or _exceeds(d_psr, "ms") or not relaxed)
        fired, fired_alt = fired or fires, fired_alt or fires_alt
        per[a] = {
            "xi_S": rec["xi_S"], "ok": bool(res.get("ok")), "ms": ms, "hf1": hf, "potential_sr": psr,
            "dev_ms_vs_printed_ms": d_ms, "dev_hf1_vs_printed_sr": d_hf, "dev_potential_sr_vs_printed_sr": d_psr,
            "hf1_within_sr_tolerances": not _exceeds(d_hf, "sr"),
            "h_offset_h_over_s_at_N55": h_over_s, "h_offset_valley_relaxed": relaxed,
            "H_star_GeV": blk["H_star_GeV"], "beta_iso": blk.get("beta_iso"),
            "fires": fires, "fires_potential_sr_reading": fires_alt,
        }
    return {"fired": fired, "fired_potential_sr_reading": fired_alt, "per_arch": per,
            "reading": READINGS["A2_slow_roll_observables"]}


def eval_a3(sp: dict, loc: dict) -> dict:
    s, l = sp["p1d_w261r2.json"]["triggers"], loc["w261r2_audit.json"]["triggers"]
    return {"fired": bool(s["A3_fired"]), "spark": {k: s[k] for k in ("A3_fired", "A3_i", "A3_ii", "A3_iii")},
            "local_agrees": all(s[k] == l[k] for k in ("A3_fired", "A3_i", "A3_ii", "A3_iii"))}


def eval_a7(sp: dict, loc: dict) -> dict:
    # (i) PQ scales across W48 pillars (W48 source and results at the audit commit)
    fa_dm = rf.w48_json("results/m1_spark.json")["axion_misalignment"]["post_inf_fa_xi1_GeV"]

    def literal(rel_path: str, line_no: int, name: str) -> float:
        line = rf.git_show(rel_path).decode("utf-8").splitlines()[line_no - 1]
        lhs, rhs = line.split("=", 1)
        if lhs.strip() != name:
            raise LookupError(f"W48 {rel_path}:{line_no} is not the {name} assignment: {line!r}")
        return float(rhs)

    m3_pq = literal("pillar_m3.py", 160, "m_a_pq")
    rge_fa = literal("cosmo_rge.py", 80, "AXION_FA_BENCH")
    scales = {"M1_dark_matter_f_a": float(fa_dm), "M3_pq_threshold": m3_pq, "rge_axion_benchmark": rge_fa}
    spread = max(scales.values()) / min(scales.values()) - 1.0
    i_fires = bool(spread > TOL["fa_consistency_rel"])
    # (ii) PQ field as a complex scalar
    a7ii = sp["p3a_supertrace.json"]["a7_ii_input"]
    ii_fires = bool(a7ii["pq_complex_scalar_changes_W"])
    # (iii) f_a-consistent spectrum
    box = sp["p2b_fa_box.json"]
    w48w = {"N1": PIN["species_weight_W"]["C1a_N1"], "N2": PIN["species_weight_W"]["C1a_N2"]}
    dofw = {"N1": a7ii["W_dof_complete"]["C1a_N1"], "N2": a7ii["W_dof_complete"]["C1a_N2"]}
    per = {}
    iii_fires = False
    for a in ARCHS:
        recs = [r for r in box["records"] if r.get("arch") == NAME[a]]
        ref = [r for r in recs if r.get("spectrum") == "w47_ref"]
        fac = [r for r in recs if r.get("spectrum") == "fa_consistent"]
        c_ref = one([r for r in ref if r["kt"] == 0 and r["ks"] == 0 and r["kh"] == 0], f"central w47_ref {a}")
        c_fac = one([r for r in fac if r["kt"] == 0 and r["ks"] == 0 and r["kh"] == 0], f"central fa {a}")
        mu_shift = rel(c_fac["M_U_GeV"], c_ref["M_U_GeV"])
        lh = {x["spectrum"]: x["lH_min_top_p2sigma"] for x in box["lH_min_top_p2sigma"] if x.get("arch") == a}
        lh_shift = abs(lh["fa_consistent"] - lh["w47_ref"])
        pass_w48 = {"w47_ref": sum(rc.box_pass(r, w48w[a]) for r in ref),
                    "fa_consistent": sum(rc.box_pass(r, w48w[a]) for r in fac)}
        pass_dof = {"w47_ref": sum(rc.box_pass(r, dofw[a]) for r in ref),
                    "fa_consistent": sum(rc.box_pass(r, dofw[a]) for r in fac)}
        fires = bool(mu_shift > TOL["fa_MU_rel"] or lh_shift > TOL["fa_lambda_abs"]
                     or pass_w48["fa_consistent"] < pass_w48["w47_ref"])
        iii_fires = iii_fires or fires
        per[a] = {"points_per_spectrum": {"w47_ref": len(ref), "fa_consistent": len(fac)},
                  "central_M_U_GeV": {"w47_ref": c_ref["M_U_GeV"], "fa_consistent": c_fac["M_U_GeV"]},
                  "central_M_U_rel_shift": mu_shift, "lH_min_top_p2sigma": lh, "lH_min_abs_shift": lh_shift,
                  "box_pass_w48_weight": pass_w48, "box_pass_dof_complete_weight": pass_dof, "iii_fires": fires}
    return {"fired": bool(i_fires or ii_fires or iii_fires), "i_fires": i_fires, "ii_fires": ii_fires,
            "iii_fires": iii_fires, "i_pq_scales_GeV": scales, "i_relative_spread": spread,
            "i_sources": {"M1_dark_matter_f_a": "W48 results/m1_spark.json", "M3_pq_threshold": "W48 pillar_m3.py:160",
                          "rge_axion_benchmark": "W48 cosmo_rge.py:80",
                          "dw_reference_not_scored": "W48 pillar_m1.py:191 fa_ref = 1.0e11"},
            "ii": {k: a7ii[k] for k in ("W_w48", "W_dof_complete", "Lambda_sp_w48_GeV", "Lambda_sp_dof_complete_GeV")},
            "iii_per_arch": per, "reading": READINGS["A7_iii_weights"]}


def deep_compare(a: Any, b: Any, path: str = "") -> dict:
    """Largest relative difference over the numeric leaves two JSON trees share, plus any
    non-numeric leaf that differs.  Keys present in only one tree are listed, not compared."""
    out = {"max_rel": 0.0, "max_rel_path": None, "numeric_leaves": 0, "other_mismatches": [], "one_sided_keys": []}

    def walk(x: Any, y: Any, p: str) -> None:
        if isinstance(x, dict) and isinstance(y, dict):
            out["one_sided_keys"].extend(f"{p}/{k}" for k in sorted(set(x) ^ set(y)))
            for k in sorted(set(x) & set(y)):
                walk(x[k], y[k], f"{p}/{k}")
        elif isinstance(x, list) and isinstance(y, list) and len(x) == len(y):
            for i, (u, v) in enumerate(zip(x, y)):
                walk(u, v, f"{p}[{i}]")
        elif finite(x) and finite(y):
            out["numeric_leaves"] += 1
            d = 0.0 if x == y else abs(x - y) / max(abs(x), abs(y))
            if d > out["max_rel"]:
                out["max_rel"], out["max_rel_path"] = d, p
        elif x != y:
            out["other_mismatches"].append(p)

    walk(a, b, path)
    return out


def eval_a8(sp: dict, loc: dict) -> dict:
    """A8 from the Spark file.  The Spark/local agreement control compares it with the local
    run of the same frozen full grid (axion_relic_local_fullgrid.json: 61 f_a nodes,
    Gauss-Legendre 10/6 per theta panel).  The committed reduced-grid file (9 f_a nodes,
    Gauss-Legendre 6/4) is a different quadrature, so its difference is reported only."""
    s = sp["p2c_axion_relic.json"]["A8"]
    full, small = loc["axion_relic_local_fullgrid.json"], loc["axion_relic_local.json"]
    lf = full["A8"]
    keys = ("fires", "i_fires", "ii_fires")
    nums = ("i_fa_star_exact_avg_GeV", "ii_max_H_inf_grid_GeV", "ii_continuous_max_H_inf_GeV")
    same_grid = (full["grid"] == sp["p2c_axion_relic.json"]["grid"]) and not full["smoke"]
    num_dev = {k: rel(s[k], lf[k]) for k in nums}
    agrees = bool(same_grid and all(s[k] == lf[k] for k in keys) and max(num_dev.values()) < 1e-6)
    deep = deep_compare(sp["p2c_axion_relic.json"], full)
    return {"fired": bool(s["fires"]), "spark": s, "local_agrees": agrees,
            "local_fullgrid": {"same_grid_as_spark": bool(same_grid), "a8_rel_dev": num_dev,
                               "whole_file_max_rel": deep["max_rel"], "whole_file_max_rel_path": deep["max_rel_path"],
                               "whole_file_numeric_leaves": deep["numeric_leaves"],
                               "whole_file_other_mismatches": deep["other_mismatches"],
                               "one_sided_keys": deep["one_sided_keys"]},
            "local_reduced_grid_info_only": {
                "n_f_a": small["grid"]["n_f_a"], "gauss_legendre_hi_lo": small["grid"]["gauss_legendre_hi_lo"],
                "i_fa_star_rel_dev_vs_spark": rel(small["A8"]["i_fa_star_exact_avg_GeV"], s["i_fa_star_exact_avg_GeV"]),
                "trigger_bools_agree": all(s[k] == small["A8"][k] for k in keys)}}


def eval_a12(sp: dict, loc: dict) -> dict:
    s, l = sp["p3a_supertrace.json"]["triggers"], loc["supertrace.json"]["triggers"]
    return {"fired": bool(s["A12_fired"]), "spark": {k: s[k] for k in ("A12_fired", "A12_i", "A12_ii")},
            "max_abs_digit_shift_vs_printed": s.get("A12_ii_max_abs_digit_shift_vs_printed"),
            "local_agrees": all(s[k] == l[k] for k in ("A12_fired", "A12_i", "A12_ii"))}


def vl_ceilings(sp: dict) -> dict:
    out = {}
    for c in sp["p2e_vl_decay.json"]["ceilings"]:
        out[(c["arch"], float(c["kt"]), c["structure"])] = c
    return out


def eval_a13(sp: dict) -> dict:
    ceil = vl_ceilings(sp)
    per, fired = {}, False
    for a in ARCHS:
        floors = rc.bbn_floors(a)
        pin = PIN["vl_bbn_floor"][NAME[a]]
        floor_dev = {"Q": rel(floors["y_floor_Q"], pin["Q"]), "D": rel(floors["y_floor_D"], pin["D"])}
        blk = {}
        for st in ("rotation_QD", "rotation_D_only"):
            c = ceil[(a, 2.0, st)]
            y = c["y_max"] if c.get("bracketed") else (c.get("y_max") if c.get("y_max") is not None else 0.0)
            window = math.log10(y / floors["y_floor_max"]) if y > 0 else -math.inf
            w_dev = abs(window - PIN["vl_safe_window_decades"][NAME[a]]) if finite(window) else math.inf
            outside = bool(not c.get("bracketed") or not (0.40 <= y <= 0.50))
            fires = bool(outside or max(floor_dev.values()) > TOL["bbn_floor_rel"]
                         or w_dev > TOL["safe_window_decades_abs"])
            blk[st] = {"bracketed": bool(c.get("bracketed")), "y_max": c.get("y_max"), "y_fail": c.get("y_fail"),
                       "reason": c.get("reason"), "y_max_outside_0p40_0p50": outside,
                       "safe_window_decades": window if finite(window) else None,
                       "safe_window_abs_dev": w_dev if finite(w_dev) else None, "fires": fires}
        kt0 = {st: ceil[(a, 0.0, st)].get("y_max") for st in ("rotation_QD", "rotation_D_only")}
        fired = fired or blk["rotation_QD"]["fires"]
        per[a] = {"bbn_floors": floors, "bbn_floor_rel_dev": floor_dev, "at_p2sigma_mt": blk,
                  "y_max_central_mt": kt0}
    return {"fired": fired, "per_arch": per, "reading": READINGS["A13_structure"]}


# ---------------------------------------------------------------------------
# repair sets
# ---------------------------------------------------------------------------
def dense_counts(sp: dict) -> dict:
    return sp["p1b_dense_scan.json"]["totals"]


def f1_parts(sp: dict, loc: dict, stability_mode: str = "w47") -> dict:
    p1b = sp["p1b_corridor_inflation.json"]["records"]
    corr = sp["p1a_corridor.json"]["records"] if stability_mode == "w47" else sp["p1a_full_mode.json"]["records"]
    dense = dense_counts(sp)
    w261 = sp["p1d_w261r2.json"]["f1_w261r2_clause"]["admissible_dual_unit_both_baselines"]
    w261_local = loc["w261r2_audit.json"]["f1_w261r2_clause"]["admissible_dual_unit_both_baselines"]
    neg = loc["negative_controls.json"]
    neg_ok = bool(neg["n_replayed_to_stated"] == neg["n_controls"] == 5 and not neg["a11_fired"])
    per = {}
    for a in ARCHS:
        row = one([r for r in p1b if r.get("arch") == NAME[a] and r.get("lambda_S_MS") == BENCH], f"P1b bench {a}")
        hf = row["hf"]
        stab = one([r for r in corr if r.get("arch") == NAME[a] and r.get("lambda_S_MS") == BENCH
                    and r.get("kt") == 2.0 and r.get("loops") == 2 and r.get("mode") == stability_mode],
                   f"P1a +2 sigma benchmark {a} ({stability_mode})")
        dn = dense["by_arch"][a]["all"]
        planck = bool(hf["planck_pass"] and stab["stable_and_perturbative"] and dn["planck_ms"] > 0)
        species = bool(planck and hf["species_pass"] and w261[NAME[a]] and neg_ok and dn["species_ms"] > 0)
        per[a] = {"benchmark_planck_window_and_valley": bool(hf["planck_pass"]),
                  "benchmark_species_M_P_over_xi_ge_max_Lambda_sp_M_U": bool(hf["species_pass"]),
                  "p2sigma_flow_stable_perturbative": bool(stab["stable_and_perturbative"]),
                  "dense_planck_pass_points": dn["planck_ms"], "dense_species_pass_points": dn["species_ms"],
                  "w261r2_repaired_admissible_dual_unit": bool(w261[NAME[a]]),
                  "w261r2_local_agrees": w261[NAME[a]] == w261_local[NAME[a]],
                  "planck_flag": planck, "species_flag": species}
    m2 = rf.w48_json("results/m2_spark.json")
    th = rf.w48_json("design_gate.json")["thresholds"]
    prov = sp["p1d_w261r2.json"]["provenance"]
    bounds_ok = bool(prov["bounds_file_sha256"] == rf.w48_expected_bounds_sha() and prov["bounds_sha256_pinned_ok"])
    glob = bool(dense["grid_points_evaluated_total"] >= th["spark_min_inflation_grid_points"] and neg_ok
                and bounds_ok and m2["gate_provenance"]["strict_c_hh_zero"] is True
                and m2["gate_provenance"]["strict_c_R2_zero"] is True)
    return {"per_arch": per, "negative_controls_replayed": neg_ok, "bounds_sha_pinned": bounds_ok,
            "inflation_grid_points": dense["grid_points_evaluated_total"],
            "w48_inflation_grid_threshold": th["spark_min_inflation_grid_points"],
            "global_m2_inflation_sweep_and_controls_verified": glob}


def f2_parts(sp: dict, loc: dict, require_no_wall_hazard: bool = False) -> dict:
    pq = loc["pq_selection.json"]
    rows_ok = pq["F2_inputs"]["ndw1_rows_with_all_paths_and_no_B_violation_w48_chirality"]
    ax = sp["p2c_axion_relic.json"]
    fa_star = ax["A8"]["i_fa_star_exact_avg_GeV"]
    sing = loc["singlet.json"]
    tau_ok = all(sing["points"][k]["tau_below_bbn_0p1s"] for k in ("0.04", "5e-07"))
    hazard = bool(sing["A9"]["fires"])
    ceil = vl_ceilings(sp)
    per = {}
    for a in ARCHS:
        h_inf = p1c_record(sp, a, "w48_xi")["result"]["N"]["55"]["H_star_GeV"]
        fa_ok = bool(finite(fa_star) and fa_star < h_inf / (2.0 * math.pi))
        dm = bool(rows_ok and fa_ok and tau_ok and (not require_no_wall_hazard or not hazard))
        c = ceil[(a, 2.0, "rotation_QD")]
        floor = rc.bbn_floors(a)["y_floor_max"]
        y = c.get("y_max") if c.get("bracketed") else None
        window = math.log10(y / floor) if (y and y > floor) else None
        vl = bool(window is not None and window > 10.0)
        per[a] = {"ndw1_rows_with_paths_and_no_B": rows_ok, "f_a_star_GeV": fa_star, "H_inf_benchmark_GeV": h_inf,
                  "f_a_star_below_H_over_2pi": fa_ok, "singlet_tau_below_0p1s_both": tau_ok,
                  "wall_hazard_required_absent": require_no_wall_hazard, "a9_wall_hazard": hazard,
                  "dm_flag": dm, "vl_y_max_rotation_QD": y, "vl_floor_max": floor, "vl_window_decades": window,
                  "vl_flag": vl}
    th = rf.w48_json("design_gate.json")["thresholds"]
    n_traj = ax["grid"]["ode_trajectories_main_grid"]
    dop = ax["dop853_crossvalidation"]["max_rel"]
    glob = bool(n_traj >= th["spark_min_dm_grid_points"] and len(pq["rows"]) == 8 and dop < 1e-2)
    return {"per_arch": per, "dm_ode_trajectories": n_traj, "w48_dm_grid_threshold": th["spark_min_dm_grid_points"],
            "assignments_recomputed": len(pq["rows"]), "rk4_vs_dop853_max_rel": dop,
            "global_m1_ndw_and_dm_sweep_completed": glob}


def f3_parts(sp: dict) -> dict:
    f3 = sp["p3a_supertrace.json"]["f3_inputs"]
    return {"arch_flags": {a: bool(f3["arch_flags"][FAM[a]]["m3_cc_structural_cancellation_found"]) for a in ARCHS},
            "cc_obstruction_certified": bool(f3["cc_obstruction_certified"]),
            "global_m3_cc_19decade_budget_and_supertraces_computed": bool(f3["m3_recount_completed"])}


def f123_globals(loc: dict) -> dict:
    cust = loc["custody.json"]
    parts = cust["a10"]["parts"]
    lean_ok = bool(parts["independent_lean_ok"] and parts["audit_clone_verify_lean_check_ok"])
    replay_ok = bool(parts["audit_clone_reproduce_check_ok"])
    pytest_ok = bool(parts["audit_clone_pytest_ok"])
    neg = loc["negative_controls.json"]
    neg_ok = bool(neg["n_replayed_to_stated"] == 5 and not neg["a11_fired"])
    w48_ledger = rf.w48_json("results/spark_ledger.json")
    prov_ok = not bool(cust["r1"]["broken_by_clause"]["f"])
    return {"lean_certificate_and_reproducibility_verified": bool(lean_ok and pytest_ok and replay_ok),
            "spark_provenance_verified": prov_ok,
            "controls_resolved": bool(replay_ok and neg_ok and lean_ok and w48_ledger["summary_complete"] is True),
            "parts": {"lean_ok": lean_ok, "replay_ok": replay_ok, "pytest_ok": pytest_ok, "negative_controls_ok": neg_ok,
                      "w48_ledger_summary_complete": w48_ledger["summary_complete"] is True}}


def overrides_f1(f1: dict) -> dict:
    return {"candidates": {FAM[a]: {"m2_inflation_planck_bk_viable": f1["per_arch"][a]["planck_flag"],
                                    "m2_inflation_species_unitarity_and_w261r2_admissible":
                                        f1["per_arch"][a]["species_flag"]} for a in ARCHS},
            "global_checks": {"m2_inflation_sweep_and_controls_verified":
                              f1["global_m2_inflation_sweep_and_controls_verified"]}}


def overrides_f2(f2: dict) -> dict:
    return {"candidates": {FAM[a]: {"m1_dm_dw_isocurvature_viable": f2["per_arch"][a]["dm_flag"],
                                    "m1_vl_2qd_bbn_fcnc_stability_safe": f2["per_arch"][a]["vl_flag"]}
                           for a in ARCHS},
            "global_checks": {"m1_ndw_and_dm_sweep_completed": f2["global_m1_ndw_and_dm_sweep_completed"]}}


def overrides_f3(f3: dict) -> dict:
    return {"candidates": {FAM[a]: {"m3_cc_structural_cancellation_found": f3["arch_flags"][a]} for a in ARCHS},
            "global_checks": {"m3_cc_19decade_budget_and_supertraces_computed":
                              f3["global_m3_cc_19decade_budget_and_supertraces_computed"]},
            "cc_obstruction_certified": f3["cc_obstruction_certified"]}


def merge(*ovs: dict, extra_globals: dict | None = None, controls: bool | None = None) -> dict:
    out: dict = {"candidates": {}, "global_checks": {}}
    for ov in ovs:
        for fam, row in ov.get("candidates", {}).items():
            out["candidates"].setdefault(fam, {}).update(row)
        out["global_checks"].update(ov.get("global_checks", {}))
        if "cc_obstruction_certified" in ov:
            out["cc_obstruction_certified"] = ov["cc_obstruction_certified"]
    if extra_globals:
        out["global_checks"].update(extra_globals)
    if controls is not None:
        out["controls_resolved"] = controls
    return out


def reduce(ov: dict) -> dict:
    inputs = rf.build_inputs(ov)
    res = rf.run_w48_verdict(inputs)
    return {"overrides": ov, "label": res["label"], "error": res["error"],
            "flips": bool(res["label"] != FROZEN or res["error"] is not None)}


# ---------------------------------------------------------------------------
# diagnostics reported next to the triggers
# ---------------------------------------------------------------------------
def diagnostics(sp: dict) -> dict:
    out: dict = {}
    d2 = {}
    for a in ARCHS:
        base = p1c_record(sp, a, "w48_xi")["result"]["N"]["55"]
        froz = p1c_record(sp, a, "d2_frozen_quartics")["result"]["N"]["55"]
        jor = p1c_record(sp, a, "jordan")["result"]["N"]["55"]
        d2[a] = {"frozen_minus_running": {"A_s_ms_rel": froz["A_s_ms"] / base["A_s_ms"] - 1.0,
                                          "n_s_ms": froz["n_s_ms"] - base["n_s_ms"], "r_ms_rel": froz["r_ms"] / base["r_ms"] - 1.0},
                 "jordan_minus_einstein": {"A_s_ms_rel": jor["A_s_ms"] / base["A_s_ms"] - 1.0,
                                           "n_s_ms": jor["n_s_ms"] - base["n_s_ms"], "r_ms_rel": jor["r_ms"] / base["r_ms"] - 1.0}}
    out["D2_frozen_quartics_and_jordan"] = d2
    out["D4_nonminimal_running"] = {r["arch"]: {k: r[k] for k in ("xi_S_star", "mu_star_GeV", "xi_S_rel_change_MS_to_mu_star",
                                                                 "lambda_S_star_standard", "lambda_S_star_suppressed",
                                                                 "lambda_S_star_rel_shift")}
                                    for r in sp["p1_d4_nonminimal.json"]["records"]}
    # P1a corridor summary: two-loop growth of lambda_S from M_S to M_P at the benchmark
    corr = sp["p1a_corridor.json"]["records"]
    grow = {}
    for a in ARCHS:
        for lp in (2, 1):
            for kt in (-2.0, 0.0, 2.0):
                r = one([x for x in corr if x.get("arch") == NAME[a] and x.get("lambda_S_MS") == BENCH
                         and x.get("kt") == kt and x.get("loops") == lp], f"P1a {a} {lp} {kt}")
                grow[f"{a}|loops={lp}|kt={kt:+.0f}"] = {"lS_growth_MS_to_MP": r["lS_growth_MS_to_MP"],
                                                       "stable_and_perturbative": r["stable_and_perturbative"],
                                                       "lH_min": r["lH_min"]}
    out["P1a_benchmark_growth"] = grow
    stab = {}
    for a in ARCHS:
        rows = [x for x in corr if x.get("arch") == NAME[a] and x.get("loops") == 2 and x.get("mode") == "w47"]
        stab[a] = {f"kt={kt:+.0f}": {"stable_points": sum(bool(x["stable_and_perturbative"]) for x in rows if x["kt"] == kt),
                                    "points": sum(1 for x in rows if x["kt"] == kt)} for kt in (-2.0, 0.0, 2.0)}
    out["P1a_two_loop_stability_counts"] = stab
    return out


# ---------------------------------------------------------------------------
# controls of this audit
# ---------------------------------------------------------------------------
def audit_controls(prov: dict, loc: dict, a3: dict, a8: dict, a12: dict, selftest: dict) -> dict:
    parts = {
        "spark_run_provenance_ok": bool(prov["ok"]),
        "w49_lean_all_ok": bool(loc["lean_status.json"]["all_ok"]),
        "inflation2f_validation_all_pass": bool(loc["inflation2f_validation.json"]["all_pass"]),
        "replay_flip_self_test_passed": bool(selftest["self_test_passed"]),
        "spark_and_local_agree_A3_A8_A12": bool(a3["local_agrees"] and a8["local_agrees"] and a12["local_agrees"]),
    }
    return {"controls_resolved": all(parts.values()), "parts": parts}


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def analyse(spark_dir: Path, ledger_path: Path) -> tuple[dict, dict]:
    sp, led, checks = load_spark(spark_dir, ledger_path)
    loc = load_local()
    prov = spark_provenance(sp, led, checks)
    selftest = rf.self_test()

    r1 = eval_r1(loc)
    a1, a2 = eval_a1(sp), eval_a2(sp)
    a3 = eval_a3(sp, loc)
    a7 = eval_a7(sp, loc)
    a8 = eval_a8(sp, loc)
    a12 = eval_a12(sp, loc)
    a13 = eval_a13(sp)
    amend_detail = {
        "A1_corridor_running_claim_not_reproduced": a1,
        "A2_inflation_observables_not_reproduced": a2,
        "A3_w261r2_scoring_invalid": a3,
        "A4_tautological_certification_flag": {"fired": bool(loc["static_flags.json"]["a4_fired"]),
                                               "firing_classes": loc["static_flags.json"]["firing_classes"]},
        "A5_report_number_mismatch": {"fired": bool(loc["report_audit.json"]["a5_fired"]),
                                      "counts": loc["report_audit.json"]["counts"]},
        "A6_pq_assignment_or_selection_rule_claim_wrong": {
            "fired": bool(loc["pq_selection.json"]["A6"]["fires_w48_chirality"]),
            "detail": loc["pq_selection.json"]["A6"], "reading": READINGS["A6_chirality"]},
        "A7_fa_backreaction_or_pq_completeness": a7,
        "A8_axion_relic_not_reproduced": a8,
        "A9_singlet_vev_z2_wall_hazard_unexamined": {"fired": bool(loc["singlet.json"]["A9"]["fires"]),
                                                    "detail": loc["singlet.json"]["A9"]},
        "A10_replay_or_portability_failure": {"fired": bool(loc["custody.json"]["a10"]["fired"]),
                                              "parts": loc["custody.json"]["a10"]["parts"]},
        "A11_negative_controls_not_reproduced": {"fired": bool(loc["negative_controls.json"]["a11_fired"]),
                                                 "n_replayed_to_stated": loc["negative_controls.json"]["n_replayed_to_stated"]},
        "A12_supertrace_or_cc_recount_mismatch": a12,
        "A13_vl_decay_window_not_reproduced": a13,
    }
    amend = {k: bool(v["fired"]) for k, v in amend_detail.items()}
    if set(amend) != set(DESIGN["amend_triggers"]):
        raise KeyError("amend trigger keys differ from the frozen gate")

    f1, f2, f3 = f1_parts(sp, loc), f2_parts(sp, loc), f3_parts(sp)
    g123 = f123_globals(loc)
    o1, o2, o3 = overrides_f1(f1), overrides_f2(f2), overrides_f3(f3)
    o123 = merge(o1, o2, o3, extra_globals={k: g123[k] for k in ("lean_certificate_and_reproducibility_verified",
                                                                 "spark_provenance_verified")},
                 controls=g123["controls_resolved"])
    reducer = {"F0": reduce({}), "F1": reduce(o1), "F2": reduce(o2), "F3": reduce(o3), "F123": reduce(o123)}
    f2_d1 = f2_parts(sp, loc, require_no_wall_hazard=True)
    o2_d1 = overrides_f2(f2_d1)
    f1_d3 = f1_parts(sp, loc, stability_mode="full")
    diag_reducer = {
        "D1_F2_broad_domain_wall_reading": reduce(o2_d1),
        "D1_F123_broad_domain_wall_reading": reduce(merge(o2_d1, o1, o3, extra_globals={
            k: g123[k] for k in ("lean_certificate_and_reproducibility_verified", "spark_provenance_verified")},
            controls=g123["controls_resolved"])),
        "D3_F1_full_declared_spectrum": reduce(overrides_f1(f1_d3)),
    }
    refute = {
        "R1_custody_provenance_broken": bool(r1["fired"] or reducer["F0"]["flips"]),
        "R2_w48_reducer_flips_under_F1": reducer["F1"]["flips"],
        "R3_w48_reducer_flips_under_F2": reducer["F2"]["flips"],
        "R4_w48_reducer_flips_under_F3": reducer["F3"]["flips"],
        "R5_w48_reducer_flips_under_F123": reducer["F123"]["flips"],
    }
    if set(refute) != set(DESIGN["refute_triggers"]):
        raise KeyError("refute trigger keys differ from the frozen gate")
    controls = audit_controls(prov, loc, a3, a8, a12, selftest)
    try:  # the frozen reducer fails closed: no label unless controls_resolved is strict True
        label, label_error = v49.verdict(refute, amend, controls["controls_resolved"]), None
    except (TypeError, ValueError, KeyError) as exc:
        label, label_error = None, f"{type(exc).__name__}: {exc}"

    analysis = {
        "track": DESIGN["track"], "audit_target": DESIGN["audit_target"]["commit"], "frozen_label": FROZEN,
        "readings": READINGS, "spark_provenance": prov, "R1": r1, "amend_detail": amend_detail,
        "repair_sets": {"F1": f1, "F2": f2, "F3": f3, "F123_globals": g123,
                        "D1_F2": f2_d1, "D3_F1": f1_d3},
        "diagnostics": diagnostics(sp),
        "replay_flip_self_test": {k: selftest[k] for k in (
            "f0_reproduces_frozen_label", "f0_equals_reproduce_derivation_from_records", "harness_can_flip",
            "synthetic_all_m2_false_label", "malformed_overrides_all_rejected", "self_test_passed")},
        "audit_controls": controls,
    }
    verdict_doc = {
        "track": DESIGN["track"], "audit_target": DESIGN["audit_target"]["commit"], "frozen_label": FROZEN,
        "refute_triggers": refute, "amend_triggers": amend,
        "fired_refute": v49.fired(refute), "fired_amend": v49.fired(amend),
        "w48_reducer_on_repair_sets": {k: {kk: v[kk] for kk in ("label", "error", "flips")} for k, v in reducer.items()},
        "w48_reducer_on_diagnostics": {k: {kk: v[kk] for kk in ("label", "error", "flips")}
                                       for k, v in diag_reducer.items()},
        "repair_set_overrides": {k: v["overrides"] for k, v in {**reducer, **diag_reducer}.items()},
        "controls_resolved": controls["controls_resolved"],
        "label": label,
        "label_error": label_error,
        "scope": ("Limited audit of W48's corridor, inflation, dark-matter and vacuum-energy claims with "
                  "perturbative two-loop RGEs, a single- and two-field Einstein-frame inflation solver, a "
                  "misalignment ODE and supertrace counting; it makes no claim of full nonperturbative 4D "
                  "quantum-gravity consistency."),
    }
    return analysis, verdict_doc


def dumps(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, indent=1, allow_nan=False) + "\n"


def clean(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    if hasattr(obj, "item") and not isinstance(obj, (str, bytes)):
        return clean(obj.item())
    return obj


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="recompute and compare with the committed files")
    ap.add_argument("--spark-dir", default=str(RES / "spark"))
    ap.add_argument("--ledger", default=str(RES / "spark_ledger.json"))
    ap.add_argument("--out-dir", default=str(RES))
    a = ap.parse_args()
    analysis, verdict_doc = analyse(Path(a.spark_dir), Path(a.ledger))
    texts = {"analysis.json": dumps(clean(analysis)), "verdict.json": dumps(clean(verdict_doc))}
    out = Path(a.out_dir)
    if a.check:
        bad = [n for n, t in texts.items() if (out / n).read_text(encoding="utf-8") != t]
        print(json.dumps({"label": verdict_doc["label"], "mismatched_files": bad}, sort_keys=True))
        return 1 if bad else 0
    out.mkdir(parents=True, exist_ok=True)
    for n, t in texts.items():
        (out / n).write_text(t, encoding="utf-8")
    print(json.dumps({"label": verdict_doc["label"], "fired_refute": verdict_doc["fired_refute"],
                      "fired_amend": verdict_doc["fired_amend"], "controls_resolved": verdict_doc["controls_resolved"]},
                     sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
