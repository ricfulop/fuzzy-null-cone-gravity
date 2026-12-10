"""W50-XCINF-EIKONAL sub-task C: audit every printed number in the W49 report.md.

Each printed value is tied to a committed source (W49 results/*.json, W49 design_gate.json, committed
W49 code constants, committed Wave 48 results) or to a deterministic recomputation from committed
values, and tested with the frozen rule: match when |printed - source| <= half a unit in the last
printed digit + 1e-12 * |source|. Values whose only confirmation is an external Spark run log are
checked against that log when it is present. W49 code is never imported here; the one W49 reduction
(baseline-run gate count) runs in an isolated child process on a fresh `git archive` export.
Output: results/report_numbers.json.
"""
import base64
from hashlib import sha256
import io
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tarfile
import tempfile
import zlib

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OUT = HERE / "results" / "report_numbers.json"
DESIGN = json.loads((HERE / "design_gate.json").read_text())
MERGED = DESIGN["audited"]["merged_main"]
LANE = DESIGN["audited"]["lane"]
W48 = "exploratory/wave48_unified_eikonal_horizon_bridge"
LOCAL_SH = REPO / "exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/local.sh"
RUN_LOGS = Path.home() / ".local/share/openresearch/run-logs"
BASE_RUN = "6f415356-d35c-48b4-9bf1-96d0ebb7c64d"
CHILD_RUN = "ac82fa43-c18d-4116-8b92-ee7897f3cc61"
SCRATCH_ROOT = Path(os.environ.get("W50_SCRATCH_ROOT", tempfile.gettempdir()))
LANE_FIX_COMMIT = "ba419048"  # W49 commit before the alpha_ladder rounding fix (report line 9)


def show(path, rev=MERGED):
    return subprocess.run(["git", "show", f"{rev}:{path}"], cwd=REPO, capture_output=True, check=True).stdout


def js(path, rev=MERGED):
    return json.loads(show(path, rev))


def code_num(path, pattern, rev=MERGED, group=1):
    m = re.search(pattern, show(path, rev).decode(), re.M)
    if not m:
        raise ValueError(f"pattern not found in {path}: {pattern}")
    return float(m.group(group))


REPORT = show(f"{LANE}/report.md").decode().splitlines()
E1 = js(f"{LANE}/results/e1.json")
E2 = js(f"{LANE}/results/e2.json")
EFT = js(f"{LANE}/results/eft.json")
LEAN = js(f"{LANE}/results/lean.json")
LEDGER = js(f"{LANE}/results/spark_ledger.json")
VERD = js(f"{LANE}/results/verdict.json")
D49 = js(f"{LANE}/design_gate.json")
W48E = js(f"{W48}/results/eikonal.json")
CUSTODY_PATH = HERE / "results" / "custody.json"
CUSTODY = json.loads(CUSTODY_PATH.read_text()) if CUSTODY_PATH.is_file() else None

BND = {r["alpha"]: r for r in E2["boundary"]}
TP = E2["transplanckian_sub_ceiling"]
PM = E2["pm"]
SA = E2["spin_anchor"]
W48B = {r["alpha"]: r for r in W48E["boundary"]}
SPH = E1["species"]["horizons"]
ADM = {r["label"]: r for r in EFT["admissible_rungs"]}
MP_GEV = code_num(f"{LANE}/verdict.py", r"^MP_GEV = (\d+)")
W1 = E1["kernel"]["moments_float"]["1"]

# W48 sub-ceiling minimum restricted to the requested energy window [0.01, 20] M_P (W48 report convention)
W48_SM48_WINDOW_MIN = min(
    min(r[6]) for r in W48E["rows"]
    if abs(r[1] - 0.01943270798886) < 1e-12 and 0.01 * (1 - 1e-12) <= r[2] <= 20.0 * (1 + 1e-12)
)
W48_SUB_ALL_MIN = min(min(r[6]) for r in W48E["rows"] if r[1] < 0.02)


# ---------------------------------------------------------------- external run logs
def decode_log(run):
    path = RUN_LOGS / f"{run}.log"
    if not path.is_file():
        return None
    raw = path.read_bytes()
    parts, hashes, ledger = {}, {}, None
    for line in raw.decode().splitlines():
        if line.startswith("DATA "):
            _, name, idx, count, piece = line.split()
            parts.setdefault(name, {})[int(idx)] = piece
        elif line.startswith("HASH "):
            _, name, dg = line.split()
            hashes[name] = dg
        elif line.startswith("LEDGER "):
            ledger = json.loads(line[7:])
    payloads = {}
    for name, chunks in parts.items():
        data = zlib.decompress(base64.b64decode("".join(chunks[i] for i in sorted(chunks))))
        if sha256(data).hexdigest() != hashes.get(name):
            raise ValueError(f"payload hash mismatch in run log {run}: {name}")
        payloads[name] = data
    return {"sha256": sha256(raw).hexdigest(), "ledger": ledger, "payloads": payloads}


BASE_LOG = decode_log(BASE_RUN)
CHILD_LOG = decode_log(CHILD_RUN)
CHILD_LOG_OK = CHILD_LOG is not None and CHILD_LOG["sha256"] == LEDGER["raw_log_sha256"]


def baseline_gate_count():
    """Reduce (committed e1, baseline-run e2, committed eft) with the unchanged W49 verdict.py in an isolated child."""
    if BASE_LOG is None:
        return None, "baseline run log absent"
    assert BASE_LOG["payloads"]["e1_spark.json"] == show(f"{LANE}/results/e1_spark.json")
    assert BASE_LOG["payloads"]["eft.json"] == show(f"{LANE}/results/eft.json")
    SCRATCH_ROOT.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="w50_xcinf_rn_", dir=SCRATCH_ROOT) as tmp:
        tar = subprocess.run(["git", "archive", "--format=tar", MERGED, LANE], cwd=REPO, capture_output=True, check=True).stdout
        with tarfile.open(fileobj=io.BytesIO(tar)) as tf:
            tf.extractall(tmp, filter="data")
        lane = Path(tmp) / LANE
        base_e2 = Path(tmp) / "baseline_e2.json"
        base_e2.write_bytes(BASE_LOG["payloads"]["e2.json"])
        code = (
            "import importlib.util, json, sys; from pathlib import Path; lane = Path(sys.argv[1]); "
            "spec = importlib.util.spec_from_file_location('w49_verdict_child', lane / 'verdict.py'); "
            "v = importlib.util.module_from_spec(spec); spec.loader.exec_module(v); "
            "rd = lambda p: json.loads(Path(p).read_text()); "
            "r = v.evaluate(rd(lane / 'results/e1.json'), rd(sys.argv[2]), rd(lane / 'results/eft.json')); "
            "print(json.dumps(r, sort_keys=True))"
        )
        p = subprocess.run(["nice", "-n", "10", str(LOCAL_SH), "-I", "-W", "error", "-c", code, str(lane), str(base_e2)],
                           cwd=tmp, capture_output=True, text=True, timeout=1800)
        if p.returncode != 0:
            return None, "child reduction failed: " + p.stderr.strip()[-300:]
        res = json.loads(p.stdout)
    passed = sum(bool(v) for v in res["flags"].values())
    twin = sorted(r["alpha"] for r in json.loads(BASE_LOG["payloads"]["e2.json"])["boundary"])
    return passed, f"child reduction of baseline e2 (run log sha256 {BASE_LOG['sha256'][:16]}): failed={res['failed']}, baseline boundary alphas={twin}"


BASE_PASSED, BASE_NOTE = baseline_gate_count()
TWIN = float(np.linspace(0.9, 2.7, 19)[16])
LADDER_OLD = show(f"{LANE}/e2_eikonal_3pm.py", LANE_FIX_COMMIT).decode()
LADDER_M = re.search(r"bump = np\.linspace\(([\d.]+), ([\d.]+), (\d+)\)", LADDER_OLD)

WORDS = {"zero": 0, "one": 1, "three": 3, "five": 5, "Seventy-five": 75}


def parse(printed):
    """Return (value, half_unit) for a printed token."""
    s = printed.split("=")[-1].strip()
    s = s.replace("\\le", "").replace("\\,", "").replace("$", "").strip()
    if s in WORDS:
        return float(WORDS[s]), 0.5
    if s == "4/3":
        return 4.0 / 3.0, 0.0
    pct = s.endswith("\\%")
    s = s.replace("\\%", "")
    m = re.fullmatch(r"([+\-]?[\d,]*\.?\d*)\s*\\times\s*10\^\{?(-?\d+)\}?", s)
    if m:
        mant, exp = m.group(1).replace(",", ""), int(m.group(2))
    else:
        m = re.fullmatch(r"10\^\{?(-?\d+)\}?", s)
        if m:
            mant, exp = "1", int(m.group(1))
        else:
            mant, exp = s.replace(",", ""), 0
    dec = len(mant.split(".")[1]) if "." in mant else 0
    val = float(mant) * 10.0**exp
    half = 0.5 * 10.0 ** (exp - dec)
    return val, half


RECORDS, MISMATCH, UNSOURCED, SKIPPED, NOTES = [], [], [], [], []


def chk(line, printed, source, value, note="", mode="value"):
    """mode: value | upper (printed is an upper bound on the source) | exact (string identity)."""
    text = REPORT[line - 1]
    probe = printed.split("|")[0]
    if probe not in text:
        raise ValueError(f"printed token {probe!r} not on report line {line}")
    shown = printed.split("|")[-1] if "|" in printed else printed
    if value is None:
        RECORDS.append({"line": line, "printed": shown, "source": source, "source_value": None, "match": None})
        UNSOURCED.append({"line": line, "printed": shown, "note": note or source})
        return
    if mode == "exact":
        ok = str(value) == shown.split("=")[-1].strip()
        sv = None
    else:
        pv, half = parse(shown)
        sv = float(value)
        ok = (sv <= pv * (1 + 1e-12)) if mode == "upper" else abs(pv - sv) <= half + 1e-12 * abs(sv)
    rec = {"line": line, "printed": shown, "source": source, "source_value": sv, "match": bool(ok)}
    if note:
        rec["note"] = note
    RECORDS.append(rec)
    if not ok:
        MISMATCH.append({"line": line, "printed": shown, "source": source, "source_value": sv if sv is not None else str(value),
                         "note": note or "outside half-unit rule"})


def skip(line, token, reason):
    SKIPPED.append({"line": line, "token": token, "reason": reason})


R = "W49 results/"
W48S = "W48 results/eikonal.json "
DG = "W49 design_gate.json "


def build():
    nflags = len(VERD["flags"])
    # ---- line 3
    chk(3, "13 frozen|13", R + "verdict.json len(flags)", nflags)
    chk(3, "zero failed|zero", R + "verdict.json len(failed)", len(VERD["failed"]))
    chk(3, "75", "e1_precision.py mp.workdps(75)", code_num(f"{LANE}/e1_precision.py", r"mp\.workdps\((\d+)\)"))
    chk(3, "[1.0, 2.5]|1.0", R + "e1.json kernel.support[0]", E1["kernel"]["support"][0])
    chk(3, "[1.0, 2.5]|2.5", R + "e1.json kernel.support[1]", E1["kernel"]["support"][1])
    chk(3, "1.73593", W48S + "boundary[alpha=1].one_sided_slope_gap_scaled", W48B[1.0]["one_sided_slope_gap_scaled"])
    chk(3, "5.81\\times10^{-6}", R + "e2.json boundary[alpha=1].one_sided_slope_gap_1st_fine", BND[1.0]["one_sided_slope_gap_1st_fine"])
    chk(3, "2.5\\times10^{-6}", DG + "e2.boundary_first_order_steps[1]", D49["e2"]["boundary_first_order_steps"][1])
    chk(3, "0.5000", R + "e2.json boundary[alpha=1].slope_halving_ratio", BND[1.0]["slope_halving_ratio"])
    chk(3, "1.30\\times10^{-9}", R + "e2.json boundary[alpha=1].one_sided_slope_gap_2nd", BND[1.0]["one_sided_slope_gap_2nd"])
    chk(3, "10^{-4}", DG + "e2.boundary_second_order_step", D49["e2"]["boundary_second_order_step"])
    chk(3, "five", R + "e2.json len(grid.mass_rungs_over_mp)", len(E2["grid"]["mass_rungs_over_mp"]))
    chk(3, "0.63246", DG + "e2.heavy_masses_over_mp[-1]", D49["e2"]["heavy_masses_over_mp"][-1])
    chk(3, "-485.9", W48S + "min(grid.min_delay_by_mode)", min(W48E["grid"]["min_delay_by_mode"]))
    chk(3, "+20.36", R + "e2.json w48_diagnostic[alpha=1000].w49_min_delay_128", E2["w48_diagnostic"][1]["w49_min_delay_128"])
    chk(3, "0.1247", W48S + "max(quadrature_errors)", max(W48E["quadrature_errors"]))
    chk(3, "4.84\\times10^{-7}", R + "e2.json max(quadrature_errors)", max(E2["quadrature_errors"]))
    chk(3, "4/3", R + "e2.json pm.theta_3pm_exact", PM["theta_3pm_exact"])
    chk(3, "7.73\\times10^{-6}", R + "e2.json pm.theta_3pm_rel_err", PM["theta_3pm_rel_err"],
        "the sentence applies 7.73e-6 to all four PM matches; the other three scaled errors are smaller (max 6.19e-7)")
    skip(3, "2G_N^3 s^2/b^2, (R_s/b_J)^3", "formula exponents/coefficients")
    skip(3, "alpha = 1", "boundary location label (design boundary alpha)")
    # ---- line 7
    chk(7, "22", "W50 custody replay pytest_passed (external run confirmation)", CUSTODY["pytest_passed"] if CUSTODY else None)
    chk(7, "three", DG + "len(quarantined)", len(D49["quarantined"]))
    chk(7, "exit 1|1", "W50 custody forbidden-ancestor exit codes (all)", (lambda v: v[0] if len(set(v)) == 1 else -1)(
        list(CUSTODY["w49_forbidden_ancestor_exit_codes"].values())) if CUSTODY else None)
    skip(7, "commit SHAs, Task 0", "hashes / task labels")
    # ---- line 9
    hw = LEDGER["hardware"]
    chk(9, "Python 3.12.3|3.12.3", R + "spark_ledger.json hardware.python", hw["python"], mode="exact")
    chk(9, "NumPy 1.26.4|1.26.4", R + "spark_ledger.json hardware.numpy", hw["numpy"], mode="exact")
    chk(9, "SciPy 1.11.4|1.11.4", R + "spark_ledger.json hardware.scipy", hw["scipy"], mode="exact")
    chk(9, "4-thread|4", "spark_run.sh OPENBLAS_NUM_THREADS", code_num(f"{LANE}/spark_run.sh", r"OPENBLAS_NUM_THREADS=(\d+)"))
    chk(9, "3 multiprocessing|3", R + "spark_ledger.json max_workers", LEDGER["max_workers"])
    chk(9, "0 USD|0", R + "spark_ledger.json paid_usd", LEDGER["paid_usd"])
    chk(9, "1,788,410", "no committed source; external run log carries no archive size", None,
        "baseline snapshot archive gzip bytes: not in spark_ledger.json, not in the run log")
    bl = BASE_LOG["ledger"] if BASE_LOG else None
    chk(9, "24.331", f"external run log {BASE_RUN[:8]} LEDGER wall_s", bl["wall_s"] if bl else None,
        "" if bl else "baseline run log absent")
    chk(9, "232.67", f"external run log {BASE_RUN[:8]} LEDGER peak_rss_mb", bl["peak_rss_mb"] if bl else None,
        "" if bl else "baseline run log absent")
    chk(9, "12 of|12", "isolated child reduction of the baseline run payloads with the unchanged W49 verdict.py", BASE_PASSED, BASE_NOTE)
    chk(9, "of 13|13", R + "verdict.json len(flags)", nflags)
    chk(9, "1-ULP|1", "recomputed (2.5000000000000004 - 2.5) / numpy.spacing(2.5)", (TWIN - 2.5) / float(np.spacing(2.5)))
    chk(9, "2.5000000000000004", "recomputed numpy.linspace(0.9, 2.7, 19)[16]", TWIN, mode="exact")
    chk(9, "beside `2.5`|2.5", DG + "e2.boundary_alphas[1]", D49["e2"]["boundary_alphas"][1])
    chk(9, "0.9", f"e2_eikonal_3pm.py at {LANE_FIX_COMMIT} alpha_ladder linspace start", float(LADDER_M.group(1)))
    chk(9, "2.7", f"e2_eikonal_3pm.py at {LANE_FIX_COMMIT} alpha_ladder linspace stop", float(LADDER_M.group(2)))
    chk(9, "19", f"e2_eikonal_3pm.py at {LANE_FIX_COMMIT} alpha_ladder linspace num", float(LADDER_M.group(3)))
    chk(9, "1,788,427", "no committed source; external run log carries no archive size", None,
        "child snapshot archive gzip bytes: not in spark_ledger.json, not in the run log")
    chk(9, "26.999", R + "spark_ledger.json wall_s", LEDGER["wall_s"])
    chk(9, "232.89", R + "spark_ledger.json peak_rss_mb", LEDGER["peak_rss_mb"])
    skip(9, "100.76.107.42, AArch64", "host address / architecture label")
    # ---- lines 13-15
    skip(13, "30(u-1)^2(2-u)^2, x^{-2}sqrt(1-1/x)", "formula of the replaced W48 weights")
    chk(13, "[1.0, 2.5]|1.0", R + "e1.json kernel.support[0]", E1["kernel"]["support"][0])
    chk(13, "[1.0, 2.5]|2.5", R + "e1.json kernel.support[1]", E1["kernel"]["support"][1])
    chk(14, "1.75", "recomputed (support[0] + support[1]) / 2", sum(E1["kernel"]["support"]) / 2)
    chk(14, "0.75", "recomputed (support[1] - support[0]) / 2", (E1["kernel"]["support"][1] - E1["kernel"]["support"][0]) / 2)
    chk(14, "0.3329953621260591", R + "e1.json kernel.Z_inf", E1["kernel"]["Z_inf"])
    chk(15, "[1.0, 2.5]|1.0", R + "e1.json kernel.support[0]", E1["kernel"]["support"][0])
    chk(15, "[1.0, 2.5]|2.5", R + "e1.json kernel.support[1]", E1["kernel"]["support"][1])
    chk(15, "1.9207865523", "recomputed 2/(3 w1^2) from e1.json kernel.moments_float[1]", 2.0 / (3.0 * W1 * W1))
    chk(15, "0.9603932762", "recomputed 1/(3 w1^2) from e1.json kernel.moments_float[1]", 1.0 / (3.0 * W1 * W1))
    chk(15, "0.5891349900408515", R + "e1.json kernel.moments_float[1]", W1)
    chk(15, "g_2 = 2", R + "eft.json admissible M_SMG dimensionless_M parameters.g_2", float(ADM["M_SMG"]["units"]["dimensionless_M"]["parameters"]["g_2"]),
        "input normalization fixed by construction (see static.json)")
    chk(15, "c_{4\\psi} = 1", R + "eft.json admissible M_SMG dimensionless_M parameters.c_4psi", float(ADM["M_SMG"]["units"]["dimensionless_M"]["parameters"]["c_4psi"]),
        "input normalization fixed by construction (see static.json)")
    chk(15, "c_{hh} = c_{R^2} = 0|c_{hh} = 0", R + "e1.json kernel.c_hh_strict", E1["kernel"]["c_hh_strict"], "committed value is a literal (static.json)")
    chk(15, "c_{R^2} = 0", R + "e1.json kernel.c_R2", E1["kernel"]["c_R2"], "committed value is a literal (static.json)")
    # ---- line 17
    off = D49["e1"]["endpoint_probe_offset"]
    chk(17, "1.001", DG + "support[0] + endpoint_probe_offset", D49["e1"]["support"][0] + off)
    chk(17, "2.499", DG + "support[1] - endpoint_probe_offset", D49["e1"]["support"][1] - off)
    chk(17, "3.22\\times10^{-163}", R + "e1.json kernel.endpoint_left_val (= right)", max(E1["kernel"]["endpoint_left_val"], E1["kernel"]["endpoint_right_val"]))
    chk(17, "2.66\\times10^{-15}", R + "e1.json kernel.norm_error", E1["kernel"]["norm_error"])
    chk(17, "128-node|128", "e1_spark.py UV.gl(128)", code_num(f"{LANE}/e1_spark.py", r"UV\.gl\((\d+)\)"))
    chk(17, "75-digit `mpmath`|75", "e1_precision.py mp.workdps(75)", code_num(f"{LANE}/e1_precision.py", r"mp\.workdps\((\d+)\)"))
    chk(17, "`0.0`|0.0", R + "e1.json kernel.decimal_vs_mpmath_moments_max_rel", E1["kernel"]["decimal_vs_mpmath_moments_max_rel"])
    chk(17, "at 75 digits|75", "e1_precision.py mp.workdps(75)", code_num(f"{LANE}/e1_precision.py", r"mp\.workdps\((\d+)\)"))
    ys = re.search(r"for y_val in \(([^)]*)\):", show(f"{LANE}/e1_precision.py").decode()).group(1)
    chk(17, "13 on-cut|13", "e1_precision.py count of Hilbert probe points", len([t for t in ys.split(",") if t.strip()]))
    chk(17, "2.16\\times10^{-14}", R + "e1.json kernel.hilbert_max_rel_err", E1["kernel"]["hilbert_max_rel_err"])
    chk(17, "Seventy-five", "e1_precision.py mp.workdps(75)", code_num(f"{LANE}/e1_precision.py", r"mp\.workdps\((\d+)\)"))
    ns = re.search(r"for n in \(([^)]*)\):", show(f"{LANE}/e1_precision.py").decode()).group(1)
    nvals = [int(t) for t in ns.split(",") if t.strip()]
    chk(17, "n=40|40", "e1_precision.py residue probe n tuple max", max(nvals),
        f"'through n=40' is a sample of n in {nvals}, not every n <= 40")
    chk(17, "2.54\\times10^{-61}", R + "e1.json kernel.residue_factorial_max_rel_err", E1["kernel"]["residue_factorial_max_rel_err"])
    chk(17, "48-node|48", "e1_precision.py _cauchy_mp default n=48", code_num(f"{LANE}/e1_precision.py", r"def _cauchy_mp\(fn, ks, r, n=(\d+)\)"))
    chk(17, "0.05", "e1_precision.py Taylor radius", code_num(f"{LANE}/e1_precision.py", r'for r_str in \("(0\.05)", "0\.02"\)'))
    chk(17, "0.02", "e1_precision.py Taylor radius", code_num(f"{LANE}/e1_precision.py", r'for r_str in \("0\.05", "(0\.02)"\)'))
    chk(17, "6.11\\times10^{-67}", R + "e1.json kernel.taylor_max_scaled_err", E1["kernel"]["taylor_max_scaled_err"],
        "the maximum is the definitional c_4psi term (static.json)")
    chk(17, "0.54087891393401", R + "e1.json kernel.a2d_g0_R4", E1["kernel"]["a2d_g0_R4"])
    chk(17, "0.373519", R + "e1.json kernel.a2d_g2_over_g0", E1["kernel"]["a2d_g2_over_g0"])
    chk(17, "0.357738", R + "e1.json kernel.a2d_g3_over_g0", E1["kernel"]["a2d_g3_over_g0"])
    skip(17, "1/((n-1)!n!), (0, 1)", "formula / open-interval statement")
    # ---- line 18
    wcr = E1["weyl_crossing_regge"]
    chk(18, "v=(1,-\\sqrt{3},2\\sqrt{3})|v=(1,-sqrt3,2sqrt3)", "e1_precision.py:261 literal vector (hard-coded, static.json)",
        "(1,-sqrt3,2sqrt3)", "symbolic vector equals the code literal np.array([1.0, -sqrt(3), 2 sqrt(3)])", mode="exact")
    chk(18, "trace $-16|-16", R + "e1.json weyl_crossing_regge.annihilation_trace", wcr["annihilation_trace"])
    chk(18, "$-36|-36", R + "e1.json weyl_crossing_regge.annihilation_signed_cycle", wcr["annihilation_signed_cycle"])
    chk(18, "t = -0.5|-0.5", R + "e1.json weyl_crossing_regge.regge_t_fixed", wcr["regge_t_fixed"])
    for a in (200, 400, 600, 800, 1000):
        chk(18, str(a), R + "e1.json weyl_crossing_regge.regge_alphas", a if float(a) in wcr["regge_alphas"] else -1)
    chk(18, "1.4715", R + "e1.json min(regge_exponents_by_channel)", min(wcr["regge_exponents_by_channel"].values()))
    chk(18, "1.4770", R + "e1.json max(regge_exponents_by_channel)", max(wcr["regge_exponents_by_channel"].values()))
    chk(18, "all 12|12", R + "e1.json len(regge_exponents_by_channel)", len(wcr["regge_exponents_by_channel"]))
    chk(18, "below $2|2", R + "e1.json max(regge_exponents_by_channel) (upper bound)", max(wcr["regge_exponents_by_channel"].values()), mode="upper")
    chk(18, "-0.00128", R + "e1.json weyl_crossing_regge.contact_regge_exponent", wcr["contact_regge_exponent"])
    skip(18, "6-family, -1 crossing sign, s^0", "family label / sign convention / exponent")
    # ---- line 19
    lp = E1["linear_pw"]
    chk(19, "171", R + "e1.json linear_pw.alpha_count", lp["alpha_count"])
    chk(19, "10^{-4}", R + "e1.json linear_pw.alpha_min", lp["alpha_min"])
    chk(19, "100.5", R + "e1.json linear_pw.alpha_max", lp["alpha_max"])
    lin = re.search(r"dense_thr = np\.linspace\(([\d.]+), ([\d.]+), (\d+)\)", show(f"{LANE}/e1_spark.py").decode())
    chk(19, "91", "e1_spark.py linear_pw_alphas linspace num", float(lin.group(3)), "91 points (90 uniform steps)")
    chk(19, "0.85", "e1_spark.py linear_pw_alphas linspace start", float(lin.group(1)))
    chk(19, "2.65", "e1_spark.py linear_pw_alphas linspace stop", float(lin.group(2)))
    chk(19, "J \\le 60|60", R + "e1.json linear_pw.max_integer_j", lp["max_integer_j"], "literal in e1_spark.py (static.json)")
    chk(19, "2J \\le 79|79", R + "e1.json linear_pw.max_half_two_j", lp["max_half_two_j"], "literal in e1_spark.py (static.json)")
    chk(19, "all 12|12", R + "e2.json len(grid.channels)", len(E2["grid"]["channels"]))
    chk(19, "3\\times3|3", R + "e2.json grid.block_size", E2["grid"]["block_size"])
    chk(19, "72,846", R + "e1.json linear_pw.entries_checked", lp["entries_checked"])
    chk(19, "**0 resolved|0", R + "e1.json linear_pw.resolved_linear_negatives", lp["resolved_linear_negatives"])
    chk(19, "10\\,\\text{err}|10", "e1_spark.py margin = e2 + 10.0 * err", code_num(f"{LANE}/e1_spark.py", r"margin = e2 \+ (\d+)\.0 \* err"))
    chk(19, "+1.00\\times10^{-13}", R + "e1.json linear_pw.min_eigenvalue_plus_10err", lp["min_eigenvalue_plus_10err"])
    # ---- line 20
    margins = [u["min_margin"] for r in EFT["admissible_rungs"] for u in r["units"].values()]
    chk(20, "108.1333", R + "eft.json min over admissible rungs and units of min_margin", min(margins),
        f"all {len(margins)} unit records give the same margin" if len(set(margins)) == 1 else "")
    chk(20, "3.29\\times10^{15}", R + "eft.json admissible M_SMG mass_gev", ADM["M_SMG"]["mass_gev"])
    chk(20, "4.73256\\times10^{16}", R + "eft.json admissible Lambda_sp_W48 mass_gev", ADM["Lambda_sp_W48"]["mass_gev"])
    chk(20, "(100.5)|100.5", R + "e1.json species horizon key", 100.5 if "100.5" in SPH else -1)
    chk(20, "4.76005\\times10^{16}", R + "e1.json species.horizons[100.5].root_gev_250", SPH["100.5"]["root_gev_250"])
    chk(20, "0.019546", R + "e1.json species.horizons[100.5].root_over_mp_250", SPH["100.5"]["root_over_mp_250"])
    chk(20, "0.63246", R + "eft.json rejected heavy_0p632_MP mass_gev / MP_GEV",
        [r for r in EFT["rejected_rungs"] if r["label"] == "heavy_0p632_MP"][0]["mass_gev"] / MP_GEV)
    for h in ("10.5", "20.5", "40.5", "60.5"):
        chk(20, h, R + "e1.json species.horizons keys", float(h) if h in SPH else -1)
    chk(20, "4-state|4", "e1_spark.py species vector length (hh, gg, psipsi, scalar)",
        len(re.search(r'for i, ch in enumerate\(\(([^)]*)\)\)', show(f"{LANE}/e1_spark.py").decode()).group(1).split(",")))
    chk(20, "5.3936\\times10^{17}", R + "e1.json species.horizons[10.5].root_gev_250", SPH["10.5"]["root_gev_250"])
    chk(20, "4.7600\\times10^{16}", R + "e1.json species.horizons[100.5].root_gev_250", SPH["100.5"]["root_gev_250"])
    chk(20, "125-to|125", "e1_spark.py tau2(a, 125)", code_num(f"{LANE}/e1_spark.py", r"tau2\(a, (125)\)"))
    chk(20, "to-250|250", "e1_spark.py tau2(a, 250)", code_num(f"{LANE}/e1_spark.py", r"tau2\(a, (250)\)"))
    chk(20, "0.65\\%", R + "e1.json 100 * max(species.horizons[*].rel_truncation_shift)", 100 * max(h["rel_truncation_shift"] for h in SPH.values()))
    chk(20, "9.0\\times10^{-13}", R + "e1.json species.horizons[100.5].rel_truncation_shift", SPH["100.5"]["rel_truncation_shift"])
    chk(20, "c_2[1..250]|250", "e1_spark.py c2_numeric_all(250)", code_num(f"{LANE}/e1_spark.py", r"c2 = c2_numeric_all\((\d+)\)"))
    chk(20, "6.41\\times10^{-13}", R + "e1.json weyl_crossing_regge.c2_numeric_vs_flint_exact_max_rel", wcr["c2_numeric_vs_flint_exact_max_rel"])
    skip(20, "M_P/2, J=2, SM48, bounds SHA", "symbolic wall / label / hash")
    # ---- line 24 (Figure 1 caption)
    chk(24, "\\pm10\\times|10", "make_figures.py / e1_spark.py 10x quadrature-doubling band", code_num(f"{LANE}/e1_spark.py", r"margin = e2 \+ (\d+)\.0 \* err"))
    chk(24, "0.85", "e1_spark.py linear_pw_alphas linspace start", float(lin.group(1)))
    chk(24, "2.65", "e1_spark.py linear_pw_alphas linspace stop", float(lin.group(2)))
    chk(24, "at 250|250", "e1_spark.py tau2(a, 250)", code_num(f"{LANE}/e1_spark.py", r"tau2\(a, (250)\)"))
    chk(24, "and 125|125", "e1_spark.py tau2(a, 125)", code_num(f"{LANE}/e1_spark.py", r"tau2\(a, (125)\)"))
    skip(24, "alpha=1, J=2, M_P/2", "location / label / symbolic wall")
    # ---- line 28-30
    g = E2["grid"]
    chk(28, "10^{-4}", R + "e2.json grid.alpha_min", g["alpha_min"])
    chk(28, "1000", R + "e2.json grid.alpha_max", g["alpha_max"])
    chk(28, "[1, 10]|1", R + "e2.json grid.min_b_over_rs", g["min_b_over_rs"])
    chk(28, "[1, 10]|10", R + "e2.json grid.max_b_over_rs", g["max_b_over_rs"])
    skip(29, "delta_0 + delta_1 + delta_2", "formula indices")
    chk(30, "all 12|12", R + "e2.json len(grid.channels)", len(g["channels"]))
    chk(30, "3\\times3|3", R + "e2.json grid.block_size", g["block_size"])
    chk(30, "1.55\\times10^{-15}", R + "e2.json pm.hankel_3pm_identity_rel_err", PM["hankel_3pm_identity_rel_err"])
    skip(30, "exp(1-1/(1-2r^2)), G_N^2, 2G_N^3 s^2/b^2, 2D, 1-loop/2-loop", "formula constants and labels")
    # ---- table lines 34-44
    chk(34, "38,610", W48S + "grid.size", W48E["grid"]["size"])
    chk(34, "42,240", R + "e2.json grid.size", g["size"])
    chk(34, "+1,600", R + "e2.json transplanckian_sub_ceiling.points", TP["points"])
    chk(34, "25,000", DG + "e2.min_points", D49["e2"]["min_points"])
    chk(35, "$\\le 10^{-15}$|10^{-15}", W48S + "max(grid.max_singular_excess_by_mode) (upper bound)", max(W48E["grid"]["max_singular_excess_by_mode"]), mode="upper")
    chk(35, "1.33\\times10^{-15}", R + "e2.json max(grid.max_singular_excess_by_mode)", max(g["max_singular_excess_by_mode"]))
    chk(35, "10^{-9}", DG + "e2.contraction_abs_tol", D49["e2"]["contraction_abs_tol"])
    chk(36, "\\alpha = 32|32", R + "e2.json spin_anchor.alpha", SA["alpha"])
    chk(36, "2J = 104|104", R + "e2.json spin_anchor.two_j", SA["two_j"])
    chk(36, "-2.53\\times10^{-9}", W48S + "spin_anchor.eikonal_max_singular_excess", W48E["spin_anchor"]["eikonal_max_singular_excess"])
    chk(36, "2.49\\times10^{-5}", W48S + "spin_anchor.phase_matching_error", W48E["spin_anchor"]["phase_matching_error"])
    chk(36, "1.12\\times10^{-16}", R + "e2.json spin_anchor.eikonal_max_singular_excess", SA["eikonal_max_singular_excess"])
    chk(36, "5.94\\times10^{-5}", R + "e2.json spin_anchor.phase_matching_error", SA["phase_matching_error"])
    chk(36, "\\le 10^{-9}|10^{-9}", DG + "e2.contraction_abs_tol", D49["e2"]["contraction_abs_tol"])
    chk(36, "2\\times10^{-3}", DG + "e2.quadrature_scaled_tol (phase-matching tolerance)", D49["e2"]["quadrature_scaled_tol"])
    chk(37, "1.73593", W48S + "boundary[alpha=1].one_sided_slope_gap_scaled", W48B[1.0]["one_sided_slope_gap_scaled"])
    chk(37, "5.81\\times10^{-6}", R + "e2.json boundary[alpha=1].one_sided_slope_gap_1st_fine", BND[1.0]["one_sided_slope_gap_1st_fine"])
    chk(37, "1.30\\times10^{-9}", R + "e2.json boundary[alpha=1].one_sided_slope_gap_2nd", BND[1.0]["one_sided_slope_gap_2nd"])
    chk(37, "10^{-4}", DG + "e2.slope_gap_scaled_tol", D49["e2"]["slope_gap_scaled_tol"])
    for a, tok in ((2.5, "2.5"), (25.0, "25"), (32.0, "32")):
        chk(38, tok, DG + "e2.boundary_alphas", a if a in D49["e2"]["boundary_alphas"] else -1)
    chk(38, "1.73593", W48S + "max(boundary[*].one_sided_slope_gap_scaled)", max(r["one_sided_slope_gap_scaled"] for r in W48E["boundary"]))
    chk(38, "2.31\\times10^{-5}", R + "e2.json max(boundary[*].one_sided_slope_gap_1st_fine)", max(r["one_sided_slope_gap_1st_fine"] for r in E2["boundary"]))
    chk(38, "2.50\\times10^{-7}", R + "e2.json max(boundary[*].one_sided_slope_gap_2nd)", max(r["one_sided_slope_gap_2nd"] for r in E2["boundary"]))
    chk(38, "10^{-4}", DG + "e2.slope_gap_scaled_tol", D49["e2"]["slope_gap_scaled_tol"])
    chk(39, "+0.01785", W48S + "min sub-ceiling (M=0.0194327) delay over rows with E in [0.01, 20] M_P", W48_SM48_WINDOW_MIN,
        f"not like-for-like: the W49 cell (+3.41e-5) is the minimum over all alphas incl. E < 0.01 M_P; on that domain W48 gives {W48_SUB_ALL_MIN:.6g}")
    chk(39, "+3.41\\times10^{-5}", R + "e2.json grid.sub_ceiling_min_delay_minus_fd_error", g["sub_ceiling_min_delay_minus_fd_error"])
    chk(39, "20\\,M_P|20", R + "e2.json transplanckian_sub_ceiling.energy_max", TP["energy_max"])
    chk(39, "+0.6924", R + "e2.json transplanckian_sub_ceiling.min_delay_minus_fd_error", TP["min_delay_minus_fd_error"])
    chk(40, "-485.918", W48S + "min(grid.min_delay_by_mode)", min(W48E["grid"]["min_delay_by_mode"]))
    chk(40, "+1.84\\times10^{-3}", R + "e2.json grid.heavy_rungs_min_delay_minus_fd_error", g["heavy_rungs_min_delay_minus_fd_error"])
    chk(40, "20\\,M_P|20", R + "e2.json w48_diagnostic[alpha=1000].energy", E2["w48_diagnostic"][1]["energy"])
    chk(40, "+20.36", R + "e2.json w48_diagnostic[alpha=1000].w49_min_delay_128", E2["w48_diagnostic"][1]["w49_min_delay_128"])
    chk(41, "+0.104", W48S + "control.original_delay", W48E["control"]["original_delay"])
    chk(41, "-11.944", W48S + "control.injected_delay", W48E["control"]["injected_delay"])
    chk(41, "+0.1057", R + "e2.json control.original_delay", E2["control"]["original_delay"])
    chk(41, "-11.9423", R + "e2.json control.injected_delay", E2["control"]["injected_delay"])
    chk(42, "0.12471", W48S + "max(quadrature_errors)", max(W48E["quadrature_errors"]))
    chk(42, "4.84\\times10^{-7}", R + "e2.json max(quadrature_errors)", max(E2["quadrature_errors"]))
    chk(42, "(65 checks)|65", R + "e2.json len(quadrature_errors)", len(E2["quadrature_errors"]))
    chk(42, "2\\times10^{-3}", DG + "e2.quadrature_scaled_tol", D49["e2"]["quadrature_scaled_tol"])
    chk(43, "2.8\\times10^{-7}", W48S + "pm.scaled_errors[0]", W48E["pm"]["scaled_errors"][0])
    chk(43, "$1.0$|1.0", W48S + "pm.scaled_errors[2]", W48E["pm"]["scaled_errors"][2])
    chk(43, "2.82\\times10^{-7}", R + "e2.json pm.scaled_errors[0]", PM["scaled_errors"][0], "self-referential check (static.json)")
    chk(43, "1.36\\times10^{-7}", R + "e2.json pm.scaled_errors[1]", PM["scaled_errors"][1], "measures the inserted delta_1^{2PM,q} (static.json)")
    chk(43, "6.19\\times10^{-7}", R + "e2.json pm.scaled_errors[2]", PM["scaled_errors"][2], "self-referential check (static.json)")
    chk(43, "10^{-4}", DG + "e2.pm_scaled_tol", D49["e2"]["pm_scaled_tol"])
    skip(43, "W48 2PM 'n/a'", f"not a number; W48 committed 2PM scaled error is {W48E['pm']['scaled_errors'][1]:.4g}")
    chk(44, "4/3", R + "e2.json pm.theta_3pm_exact", PM["theta_3pm_exact"])
    chk(44, "1.333344", R + "e2.json pm.theta_3pm_coeff", PM["theta_3pm_coeff"])
    chk(44, "7.73\\times10^{-6}", R + "e2.json pm.theta_3pm_rel_err", PM["theta_3pm_rel_err"])
    chk(44, "10^{-4}", DG + "e2.pm_scaled_tol", D49["e2"]["pm_scaled_tol"])
    skip(32, "Wave 48/49 header", "wave labels")
    # ---- lines 46-49
    chk(46, "1.736", W48S + "boundary[alpha=1].one_sided_slope_gap_scaled", W48B[1.0]["one_sided_slope_gap_scaled"])
    chk(46, "-485.9", W48S + "min(grid.min_delay_by_mode)", min(W48E["grid"]["min_delay_by_mode"]))
    chk(46, "0.125", W48S + "max(quadrature_errors)", max(W48E["quadrature_errors"]))
    chk(46, "five", R + "e2.json len(grid.mass_rungs_over_mp)", len(g["mass_rungs_over_mp"]))
    skip(46, "alpha = 1, q^{-2}ln(q/mu), (M/M_P)^4", "location label / formula exponents")
    for a, tok in ((1.0, "1.0"), (2.5, "2.5"), (25.0, "25.0"), (32.0, "32.0")):
        chk(47, tok, DG + "e2.boundary_alphas", a if a in D49["e2"]["boundary_alphas"] else -1)
    chk(47, "five", R + "e2.json len(grid.mass_rungs_over_mp)", len(g["mass_rungs_over_mp"]))
    chk(47, "64 impact|64", R + "e2.json boundary[*].points (min)", min(r["points"] for r in E2["boundary"]))
    chk(47, "5\\times10^{-6}", DG + "e2.boundary_first_order_steps[0]", D49["e2"]["boundary_first_order_steps"][0])
    chk(47, "2.5\\times10^{-6}", DG + "e2.boundary_first_order_steps[1]", D49["e2"]["boundary_first_order_steps"][1])
    for a, tok in ((1.0, "0.5000"), (2.5, "0.4981"), (25.0, "0.5000"), (32.0, "0.5000")):
        chk(47, tok, R + f"e2.json boundary[alpha={a}].slope_halving_ratio", BND[a]["slope_halving_ratio"])
    chk(47, "2.50\\times10^{-7}", R + "e2.json max(boundary[*].one_sided_slope_gap_2nd)", max(r["one_sided_slope_gap_2nd"] for r in E2["boundary"]))
    skip(47, "O(h), O(1), O(h^{-1/2})", "order symbols")
    chk(48, "0.63246", DG + "e2.heavy_masses_over_mp[-1]", D49["e2"]["heavy_masses_over_mp"][-1])
    chk(48, "+9.77\\times10^{-3}", R + "e2.json grid.per_mass_min_delay[0.63245553]", g["per_mass_min_delay"]["0.63245553"])
    chk(48, "+20.36", R + "e2.json w48_diagnostic[alpha=1000].w49_min_delay_128", E2["w48_diagnostic"][1]["w49_min_delay_128"])
    chk(48, "E = 20\\,M_P, b|20", R + "e2.json w48_diagnostic[alpha=1000].energy", E2["w48_diagnostic"][1]["energy"])
    chk(48, "0.01955", R + "e1.json species.horizons[100.5].root_over_mp_250", SPH["100.5"]["root_over_mp_250"])
    chk(48, "0.0194327", DG + "e2.sub_ceiling_masses_over_mp[1]", D49["e2"]["sub_ceiling_masses_over_mp"][1])
    chk(48, "[1000, |1000", R + "e2.json transplanckian_sub_ceiling.alpha_min", TP["alpha_min"])
    chk(48, "1.0592\\times10^6", R + "e2.json transplanckian_sub_ceiling.alpha_max", TP["alpha_max"])
    chk(48, "1,600", R + "e2.json transplanckian_sub_ceiling.points", TP["points"])
    chk(48, "4.57\\times10^{-14}", R + "e2.json transplanckian_sub_ceiling.voronoi_regge_overlap_alpha1000", TP["voronoi_regge_overlap_alpha1000"])
    chk(48, "at $\\alpha = 1000|1000", "e2_eikonal_3pm.py overlap evaluated at smear_cinf(1000.0, ...)",
        code_num(f"{LANE}/e2_eikonal_3pm.py", r"v_vor = smear_cinf\(([\d.]+), theta"))
    chk(48, "E = 20\\,M_P$ strictly|20", R + "e2.json transplanckian_sub_ceiling.energy_max", TP["energy_max"])
    chk(48, "+0.6924", R + "e2.json transplanckian_sub_ceiling.min_delay_minus_fd_error", TP["min_delay_minus_fd_error"])
    chk(48, "-6.66\\times10^{-3}", R + "e2.json max(transplanckian_sub_ceiling.max_singular_excess_by_mode)", max(TP["max_singular_excess_by_mode"]))
    chk(48, "+1.67\\times10^{-3}", R + "e2.json transplanckian_sub_ceiling.min_absorption_scaled", TP["min_absorption_scaled"])
    skip(48, "M_P/2, b = R_s", "symbolic wall / unit radius")
    chk(49, "\\alpha = 32|32", R + "e2.json spin_anchor.alpha", SA["alpha"])
    chk(49, "2J = 104|104", R + "e2.json spin_anchor.two_j", SA["two_j"])
    chk(49, "-4.5238\\times10^{-13}", R + "e2.json spin_anchor.born_min", SA["born_min"])
    chk(49, "2.36\\times10^{-22}", R + "e2.json spin_anchor.born_quadrature_error", SA["born_quadrature_error"])
    chk(49, "105", R + "e2.json spin_anchor.two_j + 1", SA["two_j"] + 1)
    chk(49, "2.259\\times10^7", R + "e2.json spin_anchor.b_over_rs", SA["b_over_rs"])
    chk(49, "1.12\\times10^{-16}", R + "e2.json spin_anchor.eikonal_max_singular_excess", SA["eikonal_max_singular_excess"])
    chk(49, "5.94\\times10^{-5}", R + "e2.json spin_anchor.phase_matching_error", SA["phase_matching_error"])
    # ---- line 53 (Figure 2 caption)
    chk(53, "all 12|12", R + "e2.json len(grid.channels)", len(g["channels"]))
    chk(53, "3\\times3|3", R + "e2.json grid.block_size", g["block_size"])
    chk(53, "64 impact|64", R + "e2.json len(impact_ratios)", len(E2["impact_ratios"]))
    chk(53, "five", R + "e2.json len(grid.mass_rungs_over_mp)", len(g["mass_rungs_over_mp"]))
    chk(53, "[10^{-4}, 1000]|10^{-4}", R + "e2.json grid.alpha_min", g["alpha_min"])
    chk(53, "1000]|1000", R + "e2.json grid.alpha_max", g["alpha_max"])
    chk(53, "20\\,M_P|20", R + "e2.json transplanckian_sub_ceiling.energy_max", TP["energy_max"])
    chk(53, "2.5\\times10^{-6}", DG + "e2.boundary_first_order_steps[1]", D49["e2"]["boundary_first_order_steps"][1])
    chk(53, "($h = 10^{-4}$)|10^{-4}", DG + "e2.boundary_second_order_step", D49["e2"]["boundary_second_order_step"])
    chk(53, "frozen $10^{-4}$|10^{-4}", DG + "e2.slope_gap_scaled_tol", D49["e2"]["slope_gap_scaled_tol"])
    chk(53, "1.736", W48S + "boundary[alpha=1].one_sided_slope_gap_scaled", W48B[1.0]["one_sided_slope_gap_scaled"])
    chk(53, "4/3", R + "e2.json pm.theta_3pm_exact", PM["theta_3pm_exact"])
    skip(53, "alpha=1, N -> 2N", "location label / doubling symbol")
    # ---- line 57
    lean_src = show(f"{LANE}/lean/Wave49.lean").decode()
    chk(57, "Lean 4.36.0|4.36.0", R + "lean.json version", LEAN["version"], mode="exact")
    chk(57, "0 imports|0", R + "lean.json imports", LEAN["imports"])
    chk(57, "0 `sorry`|0", R + "lean.json sorry", LEAN["sorry"])
    chk(57, "0 warnings|0", R + "lean.json warnings", LEAN["warnings"])
    chk(57, "14 theorems|14", R + "lean.json theorem_count", LEAN["theorem_count"])
    chk(57, "3c_3 = 4|4", "lean/Wave49.lean deflection3PMCubicCoeff conclusion c3_num = 4", code_num(f"{LANE}/lean/Wave49.lean", r"c3_num = (\d+) := by"),
        "Lean hypothesis encodes the conclusion (static.json)")
    chk(57, "-2+6=4|4", "lean/Wave49.lean dhrvUltraRelativisticSum", 4 if "(-2 : Int) + 6 = 4" in lean_src else -1)
    chk(57, "($-36, -16$)|-36", "lean/Wave49.lean annihilationSignedCycle", -36 if "= -36 :=" in lean_src else 0)
    chk(57, "-16$)|-16", "lean/Wave49.lean annihilationTrace", -16 if "= -16 :=" in lean_src else 0)
    chk(57, "factor $105|105", "lean/Wave49.lean highSpinLanger", code_num(f"{LANE}/lean/Wave49.lean", r"2 \* 52 \+ 1 = (\d+)"))
    chk(57, "All 14|14", R + "lean.json mutations_killed_count", LEAN["mutations_killed_count"])
    skip(57, "N_f=48, SM48, -j1", "labels / flag")
    for ln in (1, 26, 59):
        skip(ln, "C^infty, 2-loop, 3PM, 1PM+2PM+3PM, 4D", "title / scope labels")


def main():
    build()
    out = {
        "audited_commit": MERGED,
        "report": f"{LANE}/report.md",
        "report_lines": len(REPORT),
        "tolerance_rule": DESIGN["report_numbers"]["tolerance_rule"],
        "checked": len(RECORDS),
        "records": RECORDS,
        "mismatches": MISMATCH,
        "unsourced": UNSOURCED,
        "skipped_tokens": SKIPPED,
        "external_run_logs": {
            BASE_RUN: {"present": BASE_LOG is not None, "sha256": BASE_LOG["sha256"] if BASE_LOG else None},
            CHILD_RUN: {"present": CHILD_LOG is not None, "sha256": CHILD_LOG["sha256"] if CHILD_LOG else None,
                        "matches_committed_ledger_raw_log_sha256": CHILD_LOG_OK},
        },
        "w48_sources": [f"{W48}/results/eikonal.json"],
        "notes": [r for r in RECORDS if r.get("note") and r["match"]],
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({"checked": out["checked"], "mismatches": MISMATCH, "unsourced": UNSOURCED}, indent=1))


if __name__ == "__main__":
    main()
