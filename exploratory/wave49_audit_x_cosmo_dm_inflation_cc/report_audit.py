"""W49-XCOSMO report-number audit (amend trigger A5, probe P3c_report_numbers).

Every W48 input is read from git at the frozen audit commit (``git show``); the
audit is pinned to ``design_gate.json`` ``audit_target.commit`` and never imports
W48 code.  W48 Python sources are read as text (regex) or parsed with ``ast``.

Each quantitative claim of W48 ``report.md`` is declared in ``CLAIMS`` with its
report line, an exact substring of that line, the printed number, a unit scale,
a support specification and a kind.  At run time the script checks that the
substring really sits on that line, resolves the support from W48
``results/*.json`` or W48 code, and classifies the claim:

* MATCH            |claimed - support| <= one unit of the last printed digit
                   (``tolerances.report_digit_units``), for at least one support.
* MISMATCH         a computed output with support that differs by more than that.
* CONTRADICTS_CODE an input the code actually uses differs from the printed value
                   (including a grid size or averaging rule described wrongly).
* UNSUPPORTED      no value in W48 results/ or W48 code supports the claim.

Derived supports (sums, ratios, log10, interpolations of code constants) are
recomputed here from JSON or code values and say so in their reference.
Version strings, SHAs, run/experiment ids, exit codes of custody commands and
section labels are not counted as quantitative claims (see ``EXCLUSIONS``).

Usage (from this lane): ``python3 -I -B report_audit.py`` writes
``results/report_audit.json``; ``--check`` recomputes and compares byte-for-byte.
Stdlib only.
"""
# Pattern provenance: CLAIMS table, unit_of(), jptr(), classify loop and --check
# flow copied and adapted from exploratory/wave48_audit_x_desert_complete/report_audit.py.
from __future__ import annotations

import argparse
import ast
import json
import math
import re
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path
from typing import Any, Callable

sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parent


def _repo_root() -> Path:
    try:
        out = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=LANE, check=True,
                             capture_output=True, text=True)
        return Path(out.stdout.strip())
    except (OSError, subprocess.CalledProcessError):
        return LANE.parents[1]


REPO = _repo_root()
DESIGN = json.loads((LANE / "design_gate.json").read_text(encoding="utf-8"))
AUDIT = DESIGN["audit_target"]["commit"]
W48 = DESIGN["audit_target"]["lane"]
OUT = LANE / "results" / "report_audit.json"
DIGIT_UNITS = DESIGN["tolerances"]["report_digit_units"]
TRIGGER = DESIGN["amend_triggers"]["A5_report_number_mismatch"]
PROBE = DESIGN["probes"]["P3c_report_numbers"]

CLASSES = ("MATCH", "MISMATCH", "CONTRADICTS_CODE", "UNSUPPORTED")
FIRING = ("MISMATCH", "CONTRADICTS_CODE", "UNSUPPORTED")


# ---------------------------------------------------------------------------
# Pinned W48 sources (read-only git)
# ---------------------------------------------------------------------------
_CACHE: dict[str, Any] = {}


def src(rel: str) -> str:
    if rel not in _CACHE:
        out = subprocess.run(["git", "show", f"{AUDIT}:{W48}/{rel}"], cwd=REPO, check=True,
                             capture_output=True, text=True)
        _CACHE[rel] = out.stdout
    return _CACHE[rel]


def res(name: str) -> Any:
    key = "json:" + name
    if key not in _CACHE:
        _CACHE[key] = json.loads(src(f"results/{name}.json"))
    return _CACHE[key]


def lane_files() -> list[str]:
    if "ls" not in _CACHE:
        out = subprocess.run(["git", "ls-tree", "-r", "--name-only", AUDIT, "--", W48], cwd=REPO,
                             check=True, capture_output=True, text=True)
        _CACHE["ls"] = [p[len(W48) + 1:] for p in out.stdout.splitlines()]
    return _CACHE["ls"]


def report_lines() -> list[str]:
    return src("report.md").splitlines()


def jptr(doc: Any, ptr: str) -> Any:
    cur = doc
    for raw in ptr.strip("/").split("/"):
        tok = raw.replace("~1", "/").replace("~0", "~")
        cur = cur[int(tok)] if isinstance(cur, list) else cur[tok]
    return cur


def J(name: str, ptr: str) -> float:
    return float(jptr(res(name), ptr))


def code_line(rel: str, pattern: str) -> tuple[int, re.Match[str]]:
    rx = re.compile(pattern)
    for i, ln in enumerate(src(rel).splitlines(), 1):
        m = rx.search(ln)
        if m:
            return i, m
    raise LookupError(f"pattern not found in {rel}: {pattern}")


def code_lineno(rel: str, pattern: str) -> int:
    return code_line(rel, pattern)[0]


# ---------------------------------------------------------------------------
# Support specification constructors.  A spec is a zero-argument callable that
# returns a list of (value, reference) pairs; value None means "no support".
# ---------------------------------------------------------------------------
Spec = Callable[[], list[tuple[Any, str]]]


def j(name: str, ptr: str) -> Spec:
    return lambda: [(J(name, ptr), f"results/{name}.json {ptr}")]


def code(rel: str, pattern: str, conv: Callable[[re.Match[str]], float] | None = None) -> Spec:
    def f() -> list[tuple[Any, str]]:
        ln, m = code_line(rel, pattern)
        val = conv(m) if conv else float(Fraction(m.group(1)))
        return [(val, f"{rel}:{ln}")]
    return f


def anyof(*specs: Spec) -> Spec:
    return lambda: [p for s in specs for p in s()]


def derived(fn: Callable[[], float], ref: str) -> Spec:
    return lambda: [(fn(), "derived: " + ref)]


def none(reason: str) -> Spec:
    return lambda: [(None, reason)]


# Pointer prefixes
A1 = "/architectures/C1a_N1_unbroken_Z3lep/"
A2 = "/architectures/C1a_N2_broken_Z3lep_flavon/"
SAFE, HO, SW, TF = "singlet_valley_unitarity_safe", "higgs_only_w47", "singlet_w47_lS0p04", "twofield_turn_to_singlet"
N1C, N1W = "/C1a_N1_inflation_corridor_lS5e_7/", "/C1a_N1_w47_lS0p04/"
N2C, N2W = "/C1a_N2_inflation_corridor_lS5e_7/", "/C1a_N2_w47_lS0p04/"
VL1, VL2 = "/vl_2qd_bbn_decay/C1a_N1/", "/vl_2qd_bbn_decay/C1a_N2/"
PIP = "/joint_dm_isocurvature/post_inflationary_ndw1_solution/"
BEST = "/joint_dm_isocurvature/best_pre_inflationary_pure_axion_point/"
SB = "/singlet_boltzmann/"
ZS = SB + "z2_pure_singlet_viable_samples/0/"
LR = "/local_replay_verification/"
M3CFG = (N1C, N1W, N2C, N2W)


def bm(arch: str, bench: str) -> str:
    return (A1 if arch == "N1" else A2) + "benchmarks/" + bench + "/"


def ms(arch: str, bench: str, nstar: int, field: str) -> Spec:
    return j("m2_spark", bm(arch, bench) + f"observables_by_Nstar/{nstar}/mukhanov_sasaki/{field}")


def sr(arch: str, bench: str, nstar: int, field: str) -> Spec:
    return j("m2_spark", bm(arch, bench) + f"observables_by_Nstar/{nstar}/slow_roll/{field}")


def wmu(arch: str, bench: str, mech: str, field: str) -> Spec:
    return j("m2_spark", bm(arch, bench) + f"w261r2_live_at_min_Luni_MU/by_uv_baseline/{mech}/{field}")


def ceiling_ratio(arch: str, bench: str) -> Spec:
    def f() -> float:
        b = jptr(res("m2_spark"), bm(arch, bench))
        return float(b["Lambda_uni_GeV"]) / float(b["species_ceiling_100p5_GeV"])
    return derived(f, f"results/m2_spark.json {bm(arch, bench)}Lambda_uni_GeV / species_ceiling_100p5_GeV")


def below_factor(arch: str, bench: str) -> Spec:
    def f() -> float:
        b = jptr(res("m2_spark"), bm(arch, bench))
        return float(b["species_ceiling_100p5_GeV"]) / float(b["Lambda_uni_GeV"])
    return derived(f, f"results/m2_spark.json {bm(arch, bench)}species_ceiling_100p5_GeV / Lambda_uni_GeV")


def all_benchmarks() -> list[tuple[str, str]]:
    return [(a, b) for a in ("N1", "N2") for b in (SAFE, HO, SW, TF)]


def m2_all(field_path: str, agg: Callable[[list[float]], float], name: str) -> Spec:
    def f() -> float:
        return agg([float(jptr(res("m2_spark"), bm(a, b) + field_path)) for a, b in all_benchmarks()])
    return derived(f, f"{name} over results/m2_spark.json */benchmarks/*/{field_path} (8 benchmarks)")


def dual_diffs() -> list[float]:
    out = []
    for a, b in all_benchmarks():
        for blk in ("w261r2_live_at_min_Luni_MU", "w261r2_live_at_min_Luni_SMG"):
            for mech in ("mech_b_sm48_pole_free", "mech_c_sm48_hybrid"):
                out.append(float(jptr(res("m2_spark"), bm(a, b) + f"{blk}/by_uv_baseline/{mech}/dual_unit_max_rel_diff")))
    return out


def rung(cfg: str, name: str, field: str) -> Spec:
    def f() -> list[tuple[Any, str]]:
        for i, r in enumerate(jptr(res("m3_spark"), cfg + "rungs")):
            if r["name"] == name:
                return [(float(r[field]), f"results/m3_spark.json {cfg}rungs/{i}/{field}")]
        raise LookupError(name)
    return f


def vl_scan(vl: str, y: float, field: str) -> Spec:
    def f() -> list[tuple[Any, str]]:
        for i, r in enumerate(jptr(res("m1_spark"), vl + "rge_decay_scan")):
            if abs(float(r["y_mix"]) - y) < 1e-12:
                return [(float(r[field]), f"results/m1_spark.json {vl}rge_decay_scan/{i}/{field}")]
        raise LookupError(y)
    return f


def m3_max_rung_str(cfgs: tuple[str, ...]) -> Spec:
    def f() -> float:
        return float(max(r["Str_M0"] for c in cfgs for r in jptr(res("m3_spark"), c + "rungs")))
    return derived(f, "max Str_M0 over results/m3_spark.json " + ",".join(c + "rungs/*" for c in cfgs))


def collapse(seq: list[int]) -> list[int]:
    out: list[int] = []
    for x in seq:
        if not out or out[-1] != x:
            out.append(x)
    return out


def staircase(cfg: str) -> Spec:
    def f() -> list[tuple[Any, str]]:
        seq = [int(r["Str_M0"]) for r in jptr(res("m3_spark"), cfg + "rungs")]
        return [(collapse(seq), f"results/m3_spark.json {cfg}rungs/*/Str_M0 {seq} (consecutive repeats collapsed)")]
    return f


def frac_field(ptr: str) -> Spec:
    return lambda: [(Fraction(str(jptr(res("m1_spark"), ptr))), f"results/m1_spark.json {ptr}")]


def m_phys(name: str) -> float:
    ln, m = code_line("cosmo_rge.py", r"^MP = ([0-9.e]+)")
    return float(m.group(1))


def species_ceiling_at(weight: int) -> float:
    _, a = code_line("cosmo_rge.py", r'^ANCHOR_100P5 = Q\("([0-9.e]+)"\)')
    _, b = code_line("cosmo_rge.py", r"^BASE_WEIGHT = (\d+)")
    return float(a.group(1)) * math.sqrt(int(b.group(1)) / weight)


def gate_test_count() -> float:
    d = json.loads(src("design_gate.json"))
    tree = ast.parse(src("tests/test_gate.py"))
    n = 0
    param_len = {"CANDIDATE_FAMILIES": len(d["candidate_families"]),
                 "M1_M2_REQUIREMENTS": len(d["m1_m2_requirements"]),
                 "GLOBAL_REQUIREMENTS": len(d["global_requirements"])}
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name.startswith("test_"):
            k = 1
            for dec in node.decorator_list:
                if isinstance(dec, ast.Call) and getattr(dec.func, "attr", "") == "parametrize":
                    arg = dec.args[1]
                    if isinstance(arg, ast.Call) and isinstance(arg.args[0], ast.Name):
                        k = param_len[arg.args[0].id]
            n += k
    return float(n)


def plain_test_count(rel: str) -> float:
    tree = ast.parse(src(rel))
    return float(sum(1 for n in tree.body if isinstance(n, ast.FunctionDef) and n.name.startswith("test_")))


# ---------------------------------------------------------------------------
# Special-attention helpers
# ---------------------------------------------------------------------------
def corridor_points(arch_key: str) -> dict[str, Any]:
    ds = jptr(res("m2_spark"), f"/architectures/{arch_key}/dense_scan")
    curve = [(float(r["lambda_S_init"]), float(r["Lambda_uni_over_species"]), bool(r["species_unitarity_pass"]))
             for r in ds["singlet_valley_curve_by_lambdaS"]]
    passing = [(float(r["lambda_S_init"]), float(r["N_star"])) for r in ds["singlet_viable_samples"]
               if r["species_unitarity_pass"] is True]
    lo = max(c for c in curve if c[2])
    hi = min(c for c in curve if not c[2])
    slope = math.log(lo[1] / hi[1]) / math.log(hi[0] / lo[0])
    cross = hi[0] * hi[1] ** (1.0 / slope)
    return {
        "singlet_species_unitarity_pass_count": int(ds["singlet_species_unitarity_pass_count"]),
        "passing_points_lambda_S_and_N_star": [[a, b] for a, b in passing],
        "max_passing_lambda_S": max(a for a, _ in passing),
        "N55_curve_last_pass": {"lambda_S": lo[0], "Lambda_uni_over_species": lo[1]},
        "N55_curve_first_fail": {"lambda_S": hi[0], "Lambda_uni_over_species": hi[1]},
        "N55_loglog_interpolated_crossing_lambda_S": cross,
        "interpolation_note": "derived here by log-log interpolation of the two bracketing N*=55 curve points; "
                              "no W48 results/ field or code line stores a corridor ceiling",
    }


def corridor_max_pass() -> Spec:
    def f() -> list[tuple[Any, str]]:
        out = []
        for key in ("C1a_N1_unbroken_Z3lep", "C1a_N2_broken_Z3lep_flavon"):
            out.append((corridor_points(key)["max_passing_lambda_S"],
                        f"derived: max lambda_S_init over results/m2_spark.json /architectures/{key}/dense_scan/"
                        "singlet_viable_samples/* with species_unitarity_pass true"))
        return out
    return f


def theta_average_facts() -> dict[str, Any]:
    ln_th, _ = code_line("pillar_m1.py", r"theta_vals = np\.linspace\(0\.03, 3\.05, 45\)")
    ln_cm, _ = code_line("pillar_m1.py", r"Post-inflationary spatial average <Omega_a h\^2> over theta_i in \[0, pi\]")
    ln_tr, _ = code_line("pillar_m1.py", r"post_inf_omega = np\.sum\(0\.5 \* \(omega_grid")
    th = [float(x) for x in jptr(res("m1_spark"), "/axion_misalignment/theta_vals")]
    width = th[-1] - th[0]

    def trap_mean(vals: list[float]) -> float:
        return sum(0.5 * (vals[i] + vals[i + 1]) * (th[i + 1] - th[i]) for i in range(len(th) - 1)) / width

    # Replay check: the archived post-inflationary average equals the code's trapezoid rule applied to
    # the archived (rounded) omega grid rows.
    grid = jptr(res("m1_spark"), "/axion_misalignment/omega_grid_rounded")
    post = [float(x) for x in jptr(res("m1_spark"), "/axion_misalignment/post_inf_omega_misalignment")]
    max_rel = max(abs(trap_mean([float(v) for v in row]) / post[i] - 1.0) for i, row in enumerate(grid))
    # Harmonic and anharmonic proxies (illustrative; not W48 values).
    exact_theta2 = math.pi ** 2 / 3.0
    code_theta2 = trap_mean([t * t for t in th])

    def anh(t: float) -> float:
        return t * t * math.log(math.e / (1.0 - (t / math.pi) ** 2)) ** (7.0 / 6.0)

    n = 200000
    h = math.pi / n
    exact_anh = sum(anh((k + 0.5) * h) for k in range(n)) * h / math.pi
    code_anh = trap_mean([anh(t) for t in th])
    return {
        "report_description": "<theta_i^2> averaged (report.md:57); implies a uniform average over theta_i in [0, pi]",
        "code_rule": f"pillar_m1.py:{ln_tr}-{ln_tr + 2}: trapezoid mean of the nonlinear Omega_a(theta_i) over the "
                     f"45-node grid pillar_m1.py:{ln_th} linspace(0.03, 3.05, 45), normalised by 3.05 - 0.03 = {width:.2f}; "
                     f"the comment at pillar_m1.py:{ln_cm} says [0, pi] (uniform)",
        "theta_grid": {"first": th[0], "last": th[-1], "n": len(th), "omitted_intervals": [[0.0, th[0]], [th[-1], math.pi]]},
        "replay_trapezoid_vs_archived_post_inf_omega_max_rel_diff": max_rel,
        "harmonic_proxy": {"uniform_0_pi_theta2": exact_theta2, "code_grid_theta2": code_theta2,
                           "ratio_code_over_uniform": code_theta2 / exact_theta2},
        "anharmonic_proxy_theta2_ln_e_over_1_minus_theta2_pi2_pow_7_6": {
            "uniform_0_pi": exact_anh, "code_grid": code_anh, "ratio_code_over_uniform": code_anh / exact_anh,
            "implied_f_a_true_over_code_if_Omega_scales_as_f_a_pow_7_6": (code_anh / exact_anh) ** (6.0 / 7.0),
            "note": "illustrative proxy computed here, not a W48 value; the W48 code averages its own nonlinear ODE "
                    "Omega_a(theta_i), which includes anharmonicity but drops the theta_i > 3.05 tail",
        },
    }


def theta_method() -> Spec:
    def f() -> list[tuple[Any, str]]:
        facts = theta_average_facts()
        return [(False, facts["code_rule"])]
    return f


# ---------------------------------------------------------------------------
# Claims table: C(line, substring, printed, spec, kind, scale, scope, note)
#   kind: out (fail -> MISMATCH), in (fail -> CONTRADICTS_CODE), count / count_in (exact),
#         lb / ub (printed bound must hold for every support), seq, frac, method.
#   scope: result | input | process | upstream  (auto from kind unless given)
# ---------------------------------------------------------------------------
CLAIMS: list[dict[str, Any]] = []


def C(line: int, sub: str, printed: str, spec: Spec, kind: str = "out", scale: float = 1.0,
      scope: str | None = None, note: str | None = None) -> None:
    if scope is None:
        scope = "input" if kind in ("in", "count_in", "method") else "result"
    CLAIMS.append({"line": line, "sub": sub, "printed": printed, "spec": spec, "kind": kind,
                   "scale": scale, "scope": scope, "note": note})


CORRIDOR_NOTE = ("no W48 results/ field or code line holds 1.55e-6; the N*=55 curve passes at lambda_S=5.76e-7 "
                 "and fails at 1.587e-6 (Lambda_uni/Lambda_sp 0.991 N1, 0.984 N2), while the N*=50 grid point at "
                 "1.587e-6 passes; see special_attention.corridor_ceiling")

# --- line 3: verdict summary ---
C(3, r"$95\text{ to }119$", "95", derived(lambda: min(J("m3_spark", c + "totals/modeled_desert_tuning_digits") for c in M3CFG),
                                          "min modeled_desert_tuning_digits over results/m3_spark.json */totals"))
C(3, r"$95\text{ to }119$", "119", derived(lambda: max(J("m3_spark", c + "totals/uv_MP_tuning_digits") for c in M3CFG),
                                           "max uv_MP_tuning_digits over results/m3_spark.json */totals"))
C(3, r"\le -61$ across all 19 decades", "-61", m3_max_rung_str(M3CFG))
C(3, "across all 19 decades", "19", derived(lambda: math.log10(m_phys("MP") / 0.15), "log10(cosmo_rge.py MP / 0.15 GeV QCD rung)"))
C(3, "all five global checks", "5", derived(lambda: float(len(jptr(res("verdict"), "/global_checks"))), "len results/verdict.json /global_checks"), "count")
C(3, "all five live `W26-1R2` negative controls", "5",
  derived(lambda: float(len(jptr(res("m2_spark"), "/negative_controls/controls"))), "len results/m2_spark.json /negative_controls/controls"), "count")
C(3, "pass all four cosmology", "4",
  derived(lambda: float(sum(1 for k in jptr(res("verdict"), "/candidates/C1a_N1_unbroken_Z3lep") if k.startswith(("m1_", "m2_")))),
          "number of m1_/m2_ requirement flags per architecture in results/verdict.json /candidates/*"), "count",
  note="the sentence then lists six areas against 'four'; the four gate flags are counted")

# --- line 10: provenance ---
C(10, "`1.30 MB` gzip archive", "1.30", none("no archive size in W48 results/ or code"), scope="process")
C(10, "wall time `129.006 s`", "129.006", anyof(j("spark_ledger", "/wall_s"), j("spark_summary", "/timings_s/total_wall_s")), scope="process")
C(10, "peak RSS `70.68 MB`", "70.68", j("spark_ledger", "/peak_rss_mb"), scope="process")
C(10, "total metered cloud spend `$0.00`", "0.00", j("spark_ledger", "/paid_usd"), scope="process")
C(10, "`119.481 s`", "119.481", none("superseded baseline run; no record in W48 results/ or code"), scope="process")
C(10, "`69.97 MB`", "69.97", none("superseded baseline run; no record in W48 results/ or code"), scope="process")
C(10, r"with doubled $\xi$ resolution", "2", none("no pre-fix xi grid recorded; pillar_m2.py has a single commit in the audit history"),
  scope="process")
C(10, "(`7,632` inflation points", "7632", anyof(j("m2_spark", "/grid_counts/total_inflation_grid_points"),
                                                 j("spark_summary", "/grid_counts/inflation_grid_points")), "count")
C(10, "`4,360` dark-matter points", "4360", anyof(j("m1_spark", "/grid_counts/total_dm_grid_points"),
                                                  j("spark_summary", "/grid_counts/dm_grid_points")), "count")
C(10, "`11,992` grid evaluations total", "11992",
  derived(lambda: J("m2_spark", "/grid_counts/total_inflation_grid_points") + J("m1_spark", "/grid_counts/total_dm_grid_points"),
          "m2 total_inflation_grid_points + m1 total_dm_grid_points"), "count")

# --- line 11: replay and Lean ---
C(11, "verifies all four archived Spark SHA-256 digests", "4",
  derived(lambda: float(len(jptr(res("verdict"), "/spark_provenance/file_sha256"))), "len results/verdict.json /spark_provenance/file_sha256"), "count")
C(11, "to `3.6e-13` (M3 desert total)", "3.6e-13", j("verdict", LR + "m3_desert_total_local_vs_spark_rel_diff"))
C(11, "`5.0e-12` (live", "5.0e-12", j("verdict", LR + "w26_coupled_margin_local_vs_spark_rel_diff"))
C(11, "`3.9e-11` (Mukhanov-Sasaki $n_s$)", "3.9e-11", j("verdict", LR + "mukhanov_sasaki_ns_local_vs_spark_diff"))
C(11, "`6.1e-7` (axion DOP853 anchor)", "6.1e-7", j("verdict", LR + "axion_anchor_local_vs_spark_rel_diff"))
C(11, "`4.9e-7` (singlet", "4.9e-7", j("verdict", LR + "singlet_1e7_local_vs_spark_rel_diff"))
C(11, r"(singlet $10^7\text{ GeV}$ Boltzmann anchor)", "1e7", code("pillar_m1.py", r"solve_singlet_boltzmann\((1\.0e7),"), "in")
C(11, "proves `20` theorems", "20", j("lean_status", "/theorems"), "count")
C(11, "with `0` imports", "0", j("lean_status", "/import_statements"), "count")
C(11, "`0` imports, `0` `sorry`", "0", j("lean_status", "/sorry"), "count")
C(11, "`0` warnings, and `20/20`", "0", j("lean_status", "/warnings"), "count")
C(11, "`20/20` live adversarial mutations rejected", "20", j("lean_status", "/mutations_killed"), "count")

# --- line 18: Wave 47 inputs ---
C(18, r"$\alpha_{\max} = 100.5$", "100.5", code("cosmo_rge.py", r"^ANCHOR_(100)P(5) =", lambda m: float(f"{m.group(1)}.{m.group(2)}")), "in",
  note="support is the code identifier ANCHOR_100P5 (alpha_max = 100.5 anchor)")
C(18, r"$\eta_B = 6.12\times 10^{-10}$", "6.12e-10", none("Wave 47 value; no eta_B in W48 results/ or code"), scope="upstream")
C(18, r"$W = 410$", "410", j("m3_spark", N1C + "W"), "count")
C(18, r"$M_{\rm VL} = 3.402\times 10^9", "3.402e9", anyof(j("m1_spark", VL1 + "M_VL_GeV"), j("m3_spark", N1C + "accidental_cancellation_audit/actual_unification_M_VL_GeV")))
C(18, r"$M_U = 1.447\times 10^{16}", "1.447e16", j("m2_spark", A1 + "M_U_GeV"))
C(18, r"species ceiling $3.994\times 10^{16}", "3.994e16", j("m2_spark", A1 + "ceiling_100p5_GeV"))
C(18, r"$W = 404$", "404", j("m3_spark", N2C + "W"), "count")
C(18, r"$M_{\rm VL} = 8.984\times 10^8", "8.984e8", anyof(j("m1_spark", VL2 + "M_VL_GeV"), j("m3_spark", N2C + "accidental_cancellation_audit/actual_unification_M_VL_GeV")))
C(18, r"$M_U = 3.311\times 10^{16}", "3.311e16", j("m2_spark", A2 + "M_U_GeV"))
C(18, r"species ceiling $4.023\times 10^{16}", "4.023e16", j("m2_spark", A2 + "ceiling_100p5_GeV"))

# --- line 24: summary row C1a-N1 ---
C(24, r"($W=410$, $\Lambda_{\rm sp}=3.994\times 10^{16}", "410", j("m3_spark", N1C + "W"), "count")
C(24, r"$\Lambda_{\rm sp}=3.994\times 10^{16}", "3.994e16", j("m2_spark", A1 + "ceiling_100p5_GeV"))
C(24, r"gives $N_{\rm DW}=1$ with no new colored fields", "1", j("m1_spark", "/ndw_catalog/assignments/0/N_DW"), "count")
C(24, r"$\Omega_a h^2=0.1200$", "0.1200", code("pillar_m1.py", r"^OMEGA_DM_TARGET = ([0-9.]+)"), "in")
C(24, r"$f_a=2.22\times 10^{11}", "2.22e11", j("m1_spark", PIP + "f_a_pure_misalignment_GeV"))
C(24, r"$m_a=25.7\ \mu", "25.7", j("m1_spark", PIP + "m_a0_pure_misalignment_uEV"))
C(24, r"$\beta_{\rm iso}=0$)", "0", j("m1_spark", PIP + "beta_iso"))
C(24, r"VEV-bearing $S(10^7)$", "1e7", code("pillar_m1.py", r"v_s_w47 = (1\.0e7) /"), "in")
C(24, r"decays in $1.65\times 10^{-29}", "1.65e-29", j("m1_spark", SB + "w47_S_1e7_comparison/if_VEV_bearing_w47_lS0p04_tau_s"))
C(24, "across `14.96` decades", "14.96", j("m1_spark", VL1 + "safe_yukawa_window_decades"))
C(24, r"$\xi_H=10{,}510$", "10510", j("m2_spark", bm("N1", HO) + "xi_H"))
C(24, r"$\Lambda_{\rm uni}=2.32\times 10^{14}$", "2.32e14", j("m2_spark", bm("N1", HO) + "Lambda_uni_GeV"))
C(24, r"fixed $\lambda_S=0.04$", "0.04", j("m2_spark", bm("N1", SW) + "lambda_S_init"), "in")
C(24, r"$\xi_S=10{,}084$", "10084", j("m2_spark", bm("N1", SW) + "xi_S"))
C(24, r"break unitarity $172\times$ below", "172", below_factor("N1", HO), note="as applied to the Higgs-only benchmark")
C(24, r"break unitarity $172\times$ below", "172", below_factor("N1", SW),
  note="the same sentence applies 172x to the fixed lambda_S = 0.04 singlet benchmark, whose factor is 165.4")
C(24, r"Singlet corridor ($\lambda_S \lesssim 1.55\times 10^{-6}$", "1.55e-6", none("corridor ceiling: " + CORRIDOR_NOTE))
C(24, r"benchmark $\lambda_S=5\times 10^{-7}$", "5e-7", j("m2_spark", bm("N1", SAFE) + "lambda_S_init"), "in")
C(24, r"$\xi_S=33.81$", "33.81", j("m2_spark", bm("N1", SAFE) + "xi_S"))
C(24, r"$\Lambda_{\rm uni}=7.20\times 10^{16}\text{ GeV} = 1.80\,", "7.20e16", j("m2_spark", bm("N1", SAFE) + "Lambda_uni_GeV"))
C(24, r"= 1.80\,\Lambda_{\rm sp}$", "1.80", ceiling_ratio("N1", SAFE))
C(24, r"Mukhanov-Sasaki $n_s=0.96490$", "0.96490", ms("N1", SAFE, 55, "n_s_ms"))
C(24, r"$r=0.00357$", "0.00357", ms("N1", SAFE, 55, "r_ms"))
C(24, "(coupled margin `285.73`)", "285.73", anyof(wmu("N1", SAFE, "mech_b_sm48_pole_free", "min_coupled_margin"),
                                                   wmu("N1", SAFE, "mech_c_sm48_hybrid", "min_coupled_margin")))
C(24, r"$\mathrm{Str}(M^0) = -68 \to -130$", "-68", rung(N1C, "QCD_chiral_transition", "Str_M0"), "count")
C(24, r"$\mathrm{Str}(M^0) = -68 \to -130$", "-130", j("m3_spark", N1C + "Str_M0_uv"), "count")
C(24, r"(strictly $\le -67$ at all rungs)", "-67", m3_max_rung_str((N1C, N1W)))
C(24, r"$\mathrm{Str}(M^2)=+4.10\times 10^{25}", "4.10e25", j("m3_spark", N1C + "Str_M2_total_GeV2"))
C(24, r"$\mathrm{Str}(M^4)=+3.29\times 10^{50}", "3.29e50", j("m3_spark", N1C + "Str_M4_total_GeV4"))
C(24, "Overshoot `95.51` digits", "95.51", j("m3_spark", N1C + "totals/modeled_desert_tuning_digits"))
C(24, r"`110.56` ($M_U$)", "110.56", j("m3_spark", N1C + "totals/uv_MU_tuning_digits"))
C(24, r"`112.32` ($\Lambda_{\rm sp}$)", "112.32", j("m3_spark", N1C + "totals/uv_species_tuning_digits"))
C(24, r"`119.46` ($M_P$)", "119.46", j("m3_spark", N1C + "totals/uv_MP_tuning_digits"))

# --- line 25: summary row C1a-N2 ---
C(25, r"($W=404$, $\Lambda_{\rm sp}=4.023\times 10^{16}", "404", j("m3_spark", N2C + "W"), "count")
C(25, r"$\Lambda_{\rm sp}=4.023\times 10^{16}", "4.023e16", j("m2_spark", A2 + "ceiling_100p5_GeV"))
C(25, r"Same $N_{\rm DW}=1$ KSVZ", "1", j("m1_spark", "/ndw_catalog/assignments/1/N_DW"), "count")
C(25, r"($f_a=2.22\times 10^{11}\text{ GeV}$, $\beta_{\rm iso}=0$)", "2.22e11", j("m1_spark", PIP + "f_a_pure_misalignment_GeV"))
C(25, r"$\beta_{\rm iso}=0$)", "0", j("m1_spark", PIP + "beta_iso"))
C(25, r"decays in $1.65\times 10^{-29}", "1.65e-29", j("m1_spark", SB + "w47_S_1e7_comparison/if_VEV_bearing_small_lS1e_6_tau_s"))
C(25, "across `14.67` decades", "14.67", j("m1_spark", VL2 + "safe_yukawa_window_decades"))
C(25, r"$\xi_H=10{,}877$", "10877", j("m2_spark", bm("N2", HO) + "xi_H"))
C(25, r"$\Lambda_{\rm uni}=2.24\times 10^{14}$", "2.24e14", j("m2_spark", bm("N2", HO) + "Lambda_uni_GeV"))
C(25, r"breaks unitarity $180\times$ below", "180", below_factor("N2", HO))
C(25, r"benchmark ($\lambda_S=5\times 10^{-7}$", "5e-7", j("m2_spark", bm("N2", SAFE) + "lambda_S_init"), "in")
C(25, r"$\xi_S=33.81$)", "33.81", j("m2_spark", bm("N2", SAFE) + "xi_S"))
C(25, r"$\Lambda_{\rm uni}=7.20\times 10^{16}\text{ GeV} = 1.79\,", "7.20e16", j("m2_spark", bm("N2", SAFE) + "Lambda_uni_GeV"))
C(25, r"= 1.79\,\Lambda_{\rm sp}$", "1.79", ceiling_ratio("N2", SAFE))
C(25, r"Mukhanov-Sasaki $n_s=0.96490$", "0.96490", ms("N2", SAFE, 55, "n_s_ms"))
C(25, r"$r=0.00357$", "0.00357", ms("N2", SAFE, 55, "r_ms"))
C(25, "(coupled margin `280.80`)", "280.80", anyof(wmu("N2", SAFE, "mech_b_sm48_pole_free", "min_coupled_margin"),
                                                   wmu("N2", SAFE, "mech_c_sm48_hybrid", "min_coupled_margin")))
C(25, r"$\mathrm{Str}(M^0) = -62 \to -136$", "-62", rung(N2C, "QCD_chiral_transition", "Str_M0"), "count")
C(25, r"$\mathrm{Str}(M^0) = -62 \to -136$", "-136", j("m3_spark", N2C + "Str_M0_uv"), "count")
C(25, r"(strictly $\le -61$ at all rungs)", "-61", m3_max_rung_str((N2C, N2W)))
C(25, r"$\mathrm{Str}(M^2)=-1.82\times 10^{25}", "-1.82e25", j("m3_spark", N2C + "Str_M2_total_GeV2"))
C(25, r"$\mathrm{Str}(M^4)=-1.62\times 10^{50}", "-1.62e50", j("m3_spark", N2C + "Str_M4_total_GeV4"))
C(25, "Overshoot `95.24` digits", "95.24", j("m3_spark", N2C + "totals/modeled_desert_tuning_digits"))
C(25, r"`112.01` ($M_U$)", "112.01", j("m3_spark", N2C + "totals/uv_MU_tuning_digits"))
C(25, r"`112.35` ($\Lambda_{\rm sp}$)", "112.35", j("m3_spark", N2C + "totals/uv_species_tuning_digits"))
C(25, r"`119.48` ($M_P$)", "119.48", j("m3_spark", N2C + "totals/uv_MP_tuning_digits"))

# --- line 28 ---
SAFE_H = anyof(sr("N1", SAFE, 55, "H_inf_GeV"), sr("N2", SAFE, 55, "H_inf_GeV"))
C(28, r"$H_{\rm inf} \approx 1.50\times 10^{13}", "1.50e13", SAFE_H,
  note="benchmark N*=55 value; the 34 Planck-passing grid samples span 1.32e13-1.64e13 GeV")
C(28, r"$H_{\rm inf}/(2\pi) = 2.39\times 10^{12}", "2.39e12",
  derived(lambda: J("m2_spark", bm("N1", SAFE) + "observables_by_Nstar/55/slow_roll/H_inf_GeV") / (2 * math.pi), "safe N1 N*=55 H_inf / (2 pi)"))
C(28, r"f_a \sim 10^{11}", "11", derived(lambda: math.log10(J("m1_spark", PIP + "f_a_pure_misalignment_GeV")), "log10 m1 f_a_pure_misalignment_GeV"),
  note="order-of-magnitude claim compared in log10")
C(28, r"($\beta_{\rm iso} < 0.038$ caps", "0.038", code("pillar_m1.py", r"^BETA_ISO_MAX = ([0-9.]+)"), "in")
C(28, r"caps $H_{\rm inf} \le 2.15\times 10^7", "2.15e7", j("m1_spark", "/joint_dm_isocurvature/max_H_inf_pre_inflationary_pure_axion_GeV"))
C(28, r"sets $\beta_{\rm iso} = 0$ identically", "0", j("m1_spark", PIP + "beta_iso"))
C(28, r"(which overcloses by $1.79\times 10^{14}$)", "1.79e14", j("m1_spark", "/ndw_catalog/dw_catastrophe_diagnostics_fa_1e11/rho_DW_over_rho_crit_today_if_NDW_gt_1"))
C(28, r"admit two $N_{\rm DW} = 1$ KSVZ", "2", derived(lambda: float(len(jptr(res("m1_spark"), "/ndw_catalog/ndw1_viable_ids"))), "len m1 /ndw_catalog/ndw1_viable_ids"), "count")

# --- line 29 ---
DLH = code("pillar_m2.py", r"lambda_s=ls_f, delta_lH=([0-9.]+),")
C(29, r"$\Delta\lambda_H = 0.05$-preserving", "0.05", DLH, "in")
C(29, r"Maintaining $+2\sigma\ m_t$", "2", code("pillar_m2.py", r"delta_lH=0\.05, top_sigma=(2), rtol"), "in",
  note="first top_sigma=... match in pillar_m2.py (top_sigma=0 and =2 both evaluated)")
C(29, r"$\lambda_H(\mu_{\rm inf}) \approx 0.051\text{ to }0.055$", "0.051", m2_all("observables_by_Nstar/55/slow_roll/quartics_at_exit/lH", min, "min"))
C(29, r"$\lambda_H(\mu_{\rm inf}) \approx 0.051\text{ to }0.055$", "0.055", m2_all("observables_by_Nstar/55/slow_roll/quartics_at_exit/lH", max, "max"))
C(29, r"$\xi_H \approx 1.05\times 10^4$", "1.05e4", anyof(j("m2_spark", bm("N1", HO) + "xi_H"), j("m2_spark", bm("N2", HO) + "xi_H")))
C(29, r"\approx 2.3\times 10^{14}\text{ GeV}$", "2.3e14", anyof(j("m2_spark", bm("N1", HO) + "Lambda_uni_GeV"), j("m2_spark", bm("N2", HO) + "Lambda_uni_GeV")))
C(29, r"($172\times\text{ to }180\times$ below", "172", below_factor("N1", HO))
C(29, r"($172\times\text{ to }180\times$ below", "180", below_factor("N2", HO))
C(29, r"Lowering $\lambda_S \lesssim 1.55\times 10^{-6}$", "1.55e-6", none("corridor ceiling: " + CORRIDOR_NOTE))
C(29, r"= \lambda_{HS}^2/(4\lambda_S) = 0.05$ fixed", "0.05", DLH, "in")

# --- lines 35-52: Pillar M1 ---
C(35, "(`4,360` ODE grid evaluations", "4360", j("m1_spark", "/grid_counts/total_dm_grid_points"), "count")
C(35, "`2,160` lattice-QCD axion trajectories", "2160", j("m1_spark", "/grid_counts/axion_ode_trajectories"), "count")
C(35, "`2,200` singlet Boltzmann", "2200", j("m1_spark", "/grid_counts/singlet_boltzmann_odes"), "count")
C(39, "we catalog eight PQ charge assignments", "8",
  derived(lambda: float(len(jptr(res("m1_spark"), "/ndw_catalog/assignments"))), "len m1 /ndw_catalog/assignments"), "count")

NDROWS = [  # (line, index, 2N, N_DW, E/N, |E/N-1.92|, rho_DW)
    (43, 0, "1", "1", "2/3", "1.253", "0"),
    (44, 1, "1", "1", "8/3", "0.747", "0"),
    (45, 2, "2", "2", "2/3", "1.253", "1.79e+14"),
    (46, 3, "2", "2", "5/3", "0.253", "1.79e+14"),
    (47, 4, "6", "6", "4/3", "0.587", "1.79e+14"),
    (48, 5, "6", "6", "8/3", "0.747", "1.79e+14"),
    (49, 6, "6", "6", "2/3", "1.253", "1.79e+14"),
    (50, 7, "3", "3", "8/3", "0.747", "1.79e+14"),
]
for _ln, _i, _tn, _nd, _en, _ab, _rho in NDROWS:
    _p = f"/ndw_catalog/assignments/{_i}/"
    C(_ln, f"| `{_tn}` | ", _tn, (lambda p=_p: [(float(Fraction(str(jptr(res("m1_spark"), p + "two_N_exact")))), f"results/m1_spark.json {p}two_N_exact")]), "count")
    C(_ln, f"`{_nd}`** |" if _i < 2 else f"| `{_nd}` | `{_en}`", _nd, j("m1_spark", _p + "N_DW"), "count")
    C(_ln, f"`{_en}`", _en, frac_field(_p + "E_over_N_exact"), "frac")
    C(_ln, f"`{_ab}`", _ab, j("m1_spark", _p + "abs_E_over_N_minus_1p92"))
    C(_ln, f"| `{_rho}` |", _rho, j("m1_spark", _p + "post_inflationary_dw_overclosure_at_fa_1e11"))

C(52, r"$T_{\rm DW} = 4.16\times 10^{-5}", "4.16e-5", j("m1_spark", "/ndw_catalog/dw_catastrophe_diagnostics_fa_1e11/T_DW_domination_GeV"))
C(52, r"($f_a = 10^{11}\text{ GeV}$), overclosing", "1e11", j("m1_spark", "/ndw_catalog/dw_catastrophe_diagnostics_fa_1e11/f_a_GeV"), "in")
C(52, r"overclosing by $1.79\times 10^{14}$", "1.79e14", j("m1_spark", "/ndw_catalog/dw_catastrophe_diagnostics_fa_1e11/rho_DW_over_rho_crit_today_if_NDW_gt_1"))
C(52, r"= 0.0481$ (`C1a-N1`)", "0.0481", j("m1_spark", "/ndw_catalog/assignments/0/y_D1_at_fa_1e11_N1"))
C(52, r"or $0.0127$ (`C1a-N2`)", "0.0127", j("m1_spark", "/ndw_catalog/assignments/0/y_D1_at_fa_1e11_N2"))
C(52, r"perturbative at $f_a = 10^{11}\text{ GeV}$", "1e11", j("m1_spark", "/ndw_catalog/dw_catastrophe_diagnostics_fa_1e11/f_a_GeV"), "in")

# --- line 56-64: axion and singlet ---
C(56, r"(`2,160` trajectories, $48\,f_a \times 45\,\theta_i$)", "2160", j("m1_spark", "/grid_counts/axion_ode_trajectories"), "count")
C(56, r"$48\,f_a \times 45\,\theta_i$", "48", anyof(code("pillar_m1.py", r"f_a_vals = np\.geomspace\(1\.0e9, 1\.0e14, (\d+)\)"),
                                                   j("m1_spark", "/grid_counts/axion_fa_points")), "count_in")
C(56, r"$48\,f_a \times 45\,\theta_i$", "45", anyof(code("pillar_m1.py", r"theta_vals = np\.linspace\(0\.03, 3\.05, (\d+)\)"),
                                                   j("m1_spark", "/grid_counts/axion_theta_points")), "count_in")
C(56, r"$m_a(T)/H(T) = 120$", "120", code("pillar_m1.py", r"t_end = _find_T_ratio\(fa, ([0-9.]+)\)"), "in")
C(56, 'method="DOP853", rtol=1e-10)', "1e-10",
  code("pillar_m1.py", r"def solve_axion_ode_exact\(f_a: float, theta_i: float, rtol: float = ([0-9.e-]+),"), "in",
  note="the DOP853 reference call (pillar_m1.py:404) passes no rtol, so the default rtol=1e-9 applies; "
       "pillar_m1.py:397 comment also says rtol=1e-9 while the module docstring (pillar_m1.py:9) says 1e-10")
C(56, "maximum relative error of `5.39e-6`", "5.39e-6", j("m1_spark", "/axion_misalignment/max_rk4_vs_dop853_rel_err"))
C(56, "across six validation anchors", "6",
  derived(lambda: float(len(jptr(res("m1_spark"), "/axion_misalignment/dop853_validation"))), "len m1 /axion_misalignment/dop853_validation"), "count")
C(57, r"($\langle\theta_i^2\rangle$ averaged", "<theta_i^2> over [0, pi]", theta_method(), "method",
  note="see special_attention.theta_average")
C(57, r"$\beta_{\rm iso} = 0$):", "0", j("m1_spark", PIP + "beta_iso"))
C(57, r"$\Omega_{\rm DM} h^2 = 0.1200 \pm 0.0012$", "0.1200", code("pillar_m1.py", r"^OMEGA_DM_TARGET = ([0-9.]+)"), "in")
C(57, r"$\Omega_{\rm DM} h^2 = 0.1200 \pm 0.0012$", "0.0012", code("pillar_m1.py", r"^OMEGA_DM_SIGMA = ([0-9.]+)"), "in")
C(57, r"at **$f_a = 2.22\times 10^{11}", "2.22e11", j("m1_spark", PIP + "f_a_pure_misalignment_GeV"))
C(57, r"($m_a = 25.7\ \mu", "25.7", j("m1_spark", PIP + "m_a0_pure_misalignment_uEV"))
C(57, r"boost $\xi_{\rm str} = 2$", "2", code("pillar_m1.py", r"OMEGA_DM_TARGET / ([0-9.]+)\), np\.log\(post_inf_omega\)"), "in")
C(57, r"$f_a = 1.23\times 10^{11}", "1.23e11", j("m1_spark", PIP + "f_a_with_strings_xi2_GeV"))
C(57, r"($m_a = 46.6\ \mu", "46.6", j("m1_spark", PIP + "m_a0_xi2_uEV"))
C(57, r"$f_a = 8.68\times 10^{10}", "8.68e10", j("m1_spark", PIP + "f_a_with_strings_xi3_GeV"))
C(57, r"for $\xi_{\rm str} = 3$", "3", code("pillar_m1.py", r"fa_post_xi3 = .*OMEGA_DM_TARGET / ([0-9.]+)\)"), "in")
H_GRID = r"h_inf_grid = np\.geomspace\(1\.0e6, 1\.0e14, (\d+)\)"
C(58, "Scanning `25` values", "25", anyof(code("pillar_m1.py", H_GRID), j("m1_spark", "/grid_counts/H_inf_points"),
                                          derived(lambda: float(len(jptr(res("m1_spark"), "/joint_dm_isocurvature/pre_inflationary_by_H_inf"))),
                                                  "len m1 /joint_dm_isocurvature/pre_inflationary_by_H_inf")), "count_in")
C(58, r"$H_{\rm inf} \in [10^6, 10^{14}]", "1e6", code("pillar_m1.py", r"h_inf_grid = np\.geomspace\(([0-9.e]+), 1\.0e14"), "in")
C(58, r"$H_{\rm inf} \in [10^6, 10^{14}]", "1e14", code("pillar_m1.py", r"h_inf_grid = np\.geomspace\(1\.0e6, ([0-9.e]+),"), "in")
C(58, r"against Planck $\beta_{\rm iso} < 0.038$", "0.038", code("pillar_m1.py", r"^BETA_ISO_MAX = ([0-9.]+)"), "in")
C(58, r"caps $H_{\rm inf} \le 2.15\times 10^7", "2.15e7", j("m1_spark", "/joint_dm_isocurvature/max_H_inf_pre_inflationary_pure_axion_GeV"))
C(58, r"best point $f_a = 1.55\times 10^{12}", "1.55e12", j("m1_spark", BEST + "f_a_GeV"))
C(58, r"$\theta_i = 0.716$", "0.716", j("m1_spark", BEST + "theta_i"))
C(58, r"$\Omega_a h^2 = 0.1180$", "0.1180", j("m1_spark", BEST + "omega_a_h2"))
C(58, r"$\beta_{\rm iso} = 0.0183$", "0.0183", j("m1_spark", BEST + "beta_iso"))
C(58, r"$H_{\rm inf} \le 4.64\times 10^8", "4.64e8", j("m1_spark", "/joint_dm_isocurvature/max_H_inf_pre_inflationary_10pct_axion_GeV"))
C(58, "for a 10% axion sub-component", "10", code("pillar_m1.py", r"if ([0-9.]+) \* OMEGA_DM_TARGET <= om <= ([0-9.]+) \* OMEGA_DM_TARGET",
                                                  lambda m: 100.0 * 0.5 * (float(m.group(1)) + float(m.group(2)))), "in",
  note="code window is 5%-15% of Omega_DM (support = window centre in percent)")
C(58, r"Pillar M2 yields $H_{\rm inf} = 1.50\times 10^{13}", "1.50e13", SAFE_H)
C(58, r"($H_{\rm inf}/(2\pi) = 2.39\times 10^{12}", "2.39e12",
  derived(lambda: J("m2_spark", bm("N1", SAFE) + "observables_by_Nstar/55/slow_roll/H_inf_GeV") / (2 * math.pi), "safe N1 N*=55 H_inf / (2 pi)"))
C(59, r"(`2,200` Boltzmann ODEs, $50\,m_S \times 44\,\lambda_{HS}$)", "2200", j("m1_spark", "/grid_counts/singlet_boltzmann_odes"), "count")
C(59, r"$50\,m_S \times 44\,\lambda_{HS}$", "50", j("m1_spark", "/grid_counts/singlet_mS_points"), "count_in")
C(59, r"$50\,m_S \times 44\,\lambda_{HS}$", "44", anyof(code("pillar_m1.py", r"lam_hs_vals = np\.geomspace\(1\.0e-4, 1\.0, (\d+)\)"),
                                                       j("m1_spark", "/grid_counts/singlet_lamHS_points")), "count_in")
C(60, "relative error `9.79e-5`", "9.79e-5", j("m1_spark", SB + "goldstone_equivalence_rel_err"))
C(61, r"stabilizing scale $M_S = 10^7\text{ GeV}$", "1e7", code("pillar_m1.py", r"z2_1e7 = solve_singlet_boltzmann\(([0-9.e]+),"), "in")
C(61, r"($\Omega_S h^2 = 3.05\times 10^8$)", "3.05e8", j("m1_spark", SB + "w47_S_1e7_comparison/if_Z2_symmetric_thermal_omega_h2"))
C(61, r"= \lambda_{HS}^2/(4\lambda_S) = 0.05$ explicitly", "0.05",
  code("pillar_m1.py", r"gamma_s_w47 = \(([0-9.]+) \*\* 2", lambda m: float(m.group(1)) ** 2 / (4.0 * 0.04)), "in",
  note="derived from the code inputs lambda_HS = 0.0894427191 and lambda_S = 0.04 of the decay check")
C(62, r"= 3.979\times 10^4\text{ GeV}", "3.979e4", anyof(j("m1_spark", SB + "w47_S_1e7_comparison/if_VEV_bearing_w47_lS0p04_Gamma_GeV"),
                                                        j("m1_spark", SB + "w47_S_1e7_comparison/if_VEV_bearing_small_lS1e_6_Gamma_GeV")))
C(62, r"\tau_S = 1.654\times 10^{-29}", "1.654e-29", j("m1_spark", SB + "w47_S_1e7_comparison/if_VEV_bearing_w47_lS0p04_tau_s"))
C(63, r"$S(10^7\text{ GeV})$ decays", "1e7", code("pillar_m1.py", r"v_s_w47 = (1\.0e7) /"), "in")
C(63, r"Wave 47 $\lambda_S = 0.04$ benchmark", "0.04", code("pillar_m1.py", r"v_s_w47 = 1\.0e7 / math\.sqrt\(2\.0 \* ([0-9.]+)\)"), "in")
C(63, r"Pillar M2 $\lambda_S = 5\times 10^{-7}$ inflation corridor", "5e-7",
  anyof(j("m2_spark", bm("N1", SAFE) + "lambda_S_init"),
        code("pillar_m1.py", r"v_s_inf = 1\.0e7 / math\.sqrt\(2\.0 \* ([0-9.e-]+)\)")), "in",
  note="names the M2 corridor benchmark (5e-7 in m2); the M1 decay check itself evaluates lambda_S = 1e-6 "
       "(pillar_m1.py v_s_inf), harmless because the width is lambda_S-independent")
C(64, r"($\mathrm{BR}_{\rm inv} < 0.107$)", "0.107", code("pillar_m1.py", r"^BR_H_INV_MAX = ([0-9.]+)"), "in")
C(64, r"($m_S = 62.0\text{ GeV}$", "62.0", j("m1_spark", ZS + "m_S_GeV"))
C(64, r"$\lambda_{HS} = 5.55\times 10^{-4}$", "5.55e-4", j("m1_spark", ZS + "lambda_HS"))
C(64, r"$\Omega_S h^2 = 0.1190$", "0.1190", j("m1_spark", ZS + "omega_S_h2"))
C(64, r"$\sigma_{\rm SI} = 6.86\times 10^{-49}", "6.86e-49", j("m1_spark", ZS + "sigma_SI_cm2"))
C(64, r"\text{LZ } 2.79\times 10^{-48}", "2.79e-48", j("m1_spark", ZS + "lz2024_limit_cm2"))
C(64, r"$\mathrm{BR}_{\rm inv} = 5.03\times 10^{-5}$", "5.03e-5", j("m1_spark", ZS + "br_h_inv"))
C(64, "alongside `32` viable", "32", j("m1_spark", "/joint_dm_isocurvature/two_component_axion_plus_Z2_singlet_viable_cells"), "count")
C(68, r"\tfrac{1}{2} : \tfrac{1}{4} : \tfrac{1}{4}", "1/2", lambda: [(Fraction(str(J("m1_spark", VL1 + "goldstone_BR_D/W_u"))), "results/m1_spark.json " + VL1 + "goldstone_BR_D/W_u")], "frac")
C(68, r"\tfrac{1}{2} : \tfrac{1}{4} : \tfrac{1}{4}", "1/4", lambda: [(Fraction(str(J("m1_spark", VL1 + "goldstone_BR_D/Z_d"))), "results/m1_spark.json " + VL1 + "goldstone_BR_D/Z_d")], "frac")
C(68, r"\tfrac{1}{2} : \tfrac{1}{4} : \tfrac{1}{4}", "1/4", lambda: [(Fraction(str(J("m1_spark", VL1 + "goldstone_BR_D/h_d"))), "results/m1_spark.json " + VL1 + "goldstone_BR_D/h_d")], "frac")

# --- lines 70-78: VL table ---
TAU_BBN = code("pillar_m1.py", r"tau_bbn_max = ([0-9.]+)  # seconds")
C(70, r"($\tau_Q < 0.1\text{ s}$)", "0.1", TAU_BBN, "in")
for _ln, _vl, _mvl, _q, _d, _fc, _lh, _un, _win, _tau in (
        (72, VL1, "3.402e+09", "4.41e-16", "3.12e-16", "10.76", "0.0200", "-0.0546", "14.96", "5.77e-18"),
        (73, VL2, "8.984e+08", "8.58e-16", "6.07e-16", "2.84", "0.0206", "-0.0592", "14.67", "2.18e-17")):
    C(_ln, f"| `{_mvl}` |", _mvl, j("m1_spark", _vl + "M_VL_GeV"))
    C(_ln, f"`{_q}` ($D$", _q, j("m1_spark", _vl + "y_min_Q_bbn_0p1s"))
    C(_ln, f"($D$: `{_d}`)", _d, j("m1_spark", _vl + "y_min_D_bbn_0p1s"))
    C(_ln, f"`{_fc}` (non-binding)", _fc, j("m1_spark", _vl + "y_max_fcnc_kaon"))
    C(_ln, r"**`0.40`** ($\lambda_H^{\min}", "0.40", j("m1_spark", _vl + "y_max_2loop_higgs_stability_p2sigma"))
    C(_ln, f"=+{_lh}$", _lh, vl_scan(_vl, 0.4, "lH_min_top_p2sigma"))
    C(_ln, f"unstable at `0.50`: `{_un}`", "0.50", vl_scan(_vl, 0.5, "y_mix"), "in")
    C(_ln, f"unstable at `0.50`: `{_un}`", _un, vl_scan(_vl, 0.5, "lH_min_top_p2sigma"))
    C(_ln, f"**`{_win}` decades**", _win, j("m1_spark", _vl + "safe_yukawa_window_decades"))
    C(_ln, f"`{_tau} s`", _tau, j("m1_spark", _vl + "dim5_pq_fallback_tau_D_s"))
    C(_ln, r"($y_{\rm eff}=4.11\times 10^{-8}$)", "4.11e-8", j("m1_spark", _vl + "dim5_pq_fallback_y_eff"))
C(75, r"($y_{\rm mix} \le 0.40$)", "0.40", j("m1_spark", VL1 + "y_max_2loop_higgs_stability_p2sigma"))
C(75, r"$y_{\rm eff} = f_a/M_P = 4.1\times 10^{-8}$", "4.1e-8", j("m1_spark", VL1 + "dim5_pq_fallback_y_eff"))
C(75, "decay 16 orders of magnitude before BBN", "16",
  lambda: [(math.log10(0.1 / (k * J("m1_spark", v + "dim5_pq_fallback_tau_D_s"))),
            f"derived: log10(0.1 s / tau), tau = {k} x results/m1_spark.json {v}dim5_pq_fallback_tau_D_s"
            + (" (tau_Q = 2 tau_D since Gamma_Q = Gamma_D / 2)" if k == 2 else ""))
           for v in (VL1, VL2) for k in (1, 2)], "lb",
  note="'both Q and D' read as a lower bound over Q and D in both architectures")
C(78, r"($H_{\rm inf} \approx 1.5\times 10^{13}", "1.5e13", SAFE_H)
C(78, r"$N_{\rm DW} = 1$ at $f_a = 2.22\times 10^{11}", "2.22e11", j("m1_spark", PIP + "f_a_pure_misalignment_GeV"))
C(78, r"bound $\beta_{\rm iso} < 0.038$ across", "0.038", code("pillar_m1.py", r"^BETA_ISO_MAX = ([0-9.]+)"), "in")
C(78, r"($\tau_S = 1.65\times 10^{-29}", "1.65e-29", j("m1_spark", SB + "w47_S_1e7_comparison/if_VEV_bearing_w47_lS0p04_tau_s"))
C(78, "Continuous `14.96`-decade", "14.96", j("m1_spark", VL1 + "safe_yukawa_window_decades"))
C(78, "and `14.67`-decade", "14.67", j("m1_spark", VL2 + "safe_yukawa_window_decades"))
C(78, r"clearing BBN ($\tau < 0.1\text{ s}$)", "0.1", TAU_BBN, "in")

# --- lines 86-103: Pillar M2 ---
C(86, "across `7,632` Spark grid points", "7632", j("m2_spark", "/grid_counts/total_inflation_grid_points"), "count")
C(86, "plus eight full 2-field benchmark trajectories", "8", derived(lambda: float(len(all_benchmarks())) if all(
    isinstance(jptr(res("m2_spark"), bm(a, b)), dict) for a, b in all_benchmarks()) else 0.0,
    "4 benchmarks x 2 architectures present in results/m2_spark.json /architectures/*/benchmarks"), "count")
C(90, "Across the `3,816` Spark grid points per architecture", "3816",
  anyof(j("m2_spark", A1 + "dense_scan/grid_points_evaluated"), j("m2_spark", A2 + "dense_scan/grid_points_evaluated")), "count")
C(90, "(`7,632` total)", "7632", j("m2_spark", "/grid_counts/total_inflation_grid_points"), "count")
C(90, "**`0` Higgs-only points**", "0", anyof(j("m2_spark", A1 + "dense_scan/higgs_only_species_unitarity_pass_count"),
                                              j("m2_spark", A2 + "dense_scan/higgs_only_species_unitarity_pass_count")), "count")
C(90, "**`6` singlet-valley corridor points**", "6", anyof(j("m2_spark", A1 + "dense_scan/singlet_species_unitarity_pass_count"),
                                                           j("m2_spark", A2 + "dense_scan/singlet_species_unitarity_pass_count")), "count")
C(90, r"($\lambda_S \in [10^{-8}, 1.55\times 10^{-6}]$)", "1e-8", code("pillar_m2.py", r"lambda_s_grid = np\.geomspace\(([0-9.e-]+), 0\.04, 16\)"), "in")
C(90, r"($\lambda_S \in [10^{-8}, 1.55\times 10^{-6}]$)", "1.55e-6", corridor_max_pass(),
  note="upper end of the lambda_S range that holds the 6 passing points; the 6th point sits at lambda_S = 1.587e-6 (N*=50)")


def table_row(ln: int, arch: str, bench: str, lam: tuple[str, str], xi: tuple[str, str], xi_kinds: tuple[str, str],
              luni: str, ratio: str, obs: tuple[str, str, str], ab: tuple[str, str], marg: tuple[str, str], diff: str) -> None:
    b = bm(arch, bench)
    C(ln, f"`({lam[0]}, {lam[1]})`", lam[0], j("m2_spark", b + "lambda_S_init"), "in")
    C(ln, f"`({lam[0]}, {lam[1]})`", lam[1], j("m2_spark", b + "lambda_HS_init"), "in")
    C(ln, f"`({xi[0]}, {xi[1]})`", xi[0], j("m2_spark", b + "xi_H"), xi_kinds[0])
    C(ln, f"`({xi[0]}, {xi[1]})`", xi[1], j("m2_spark", b + "xi_S"), xi_kinds[1])
    C(ln, f"`{luni}`", luni, j("m2_spark", b + "Lambda_uni_GeV"))
    C(ln, f"`{ratio}x`", ratio, ceiling_ratio(arch, bench))
    for val, field in zip(obs, ("A_s_ms", "n_s_ms", "r_ms")):
        C(ln, f"`({obs[0]}, {obs[1]}, {obs[2]})`", val, ms(arch, bench, 55, field))
    C(ln, f"`{ab[0]}` / `{ab[1]}`", ab[0], ms(arch, bench, 55, "alpha_s_ms"))
    C(ln, f"`{ab[0]}` / `{ab[1]}`", ab[1], ms(arch, bench, 55, "beta_iso_inf_ms"))
    C(ln, f"(`{marg[0]}` / `{marg[1]}`", marg[0], wmu(arch, bench, "mech_b_sm48_pole_free", "min_coupled_margin"))
    C(ln, f"(`{marg[0]}` / `{marg[1]}`", marg[1], wmu(arch, bench, "mech_c_sm48_hybrid", "min_coupled_margin"))
    C(ln, f"diff `{diff}`)", diff, anyof(wmu(arch, bench, "mech_b_sm48_pole_free", "dual_unit_max_rel_diff"),
                                        wmu(arch, bench, "mech_c_sm48_hybrid", "dual_unit_max_rel_diff")))


table_row(94, "N1", SAFE, ("5.0e-7", "3.16e-4"), ("1.0", "33.81"), ("in", "out"), "7.203e+16", "1.80",
          ("2.156e-9", "0.96490", "0.00357"), ("-6.21e-4", "3.51e-8"), ("285.73", "285.73"), "0.0")
table_row(95, "N1", HO, ("4.0e-2", "8.94e-2"), ("10510.2", "1.0"), ("out", "in"), "2.317e+14", "0.0058",
          ("2.155e-9", "0.96490", "0.00355"), ("-6.20e-4", "3.34e-8"), ("20557.4", "20556.6"), "4.2e-15")
table_row(96, "N1", SW, ("4.0e-2", "8.94e-2"), ("1.0", "10083.9"), ("in", "out"), "2.415e+14", "0.0060",
          ("2.155e-9", "0.96490", "0.00355"), ("-6.21e-4", "2.05e-8"), ("18993.0", "18992.2"), "3.3e-15")
table_row(97, "N1", TF, ("4.0e-2", "8.94e-2"), ("9602.8", "10082.9"), ("out", "out"), "2.415e+14", "0.0060",
          ("2.156e-9", "0.96490", "0.00355"), ("-6.20e-4", "1.78e-8"), ("18989.3", "18988.6"), "1.6e-15")
table_row(98, "N2", SAFE, ("5.0e-7", "3.16e-4"), ("1.0", "33.81"), ("in", "out"), "7.203e+16", "1.79",
          ("2.156e-9", "0.96490", "0.00357"), ("-6.21e-4", "1.08e-9"), ("280.80", "280.80"), "0.0")
table_row(99, "N2", HO, ("4.0e-2", "8.94e-2"), ("10877.4", "1.0"), ("out", "in"), "2.239e+14", "0.0056",
          ("2.155e-9", "0.96490", "0.00355"), ("-6.21e-4", "2.52e-8"), ("13996.4", "13995.7"), "1.8e-15")
table_row(100, "N2", SW, ("4.0e-2", "8.94e-2"), ("1.0", "10083.4"), ("in", "out"), "2.415e+14", "0.0060",
          ("2.155e-9", "0.96490", "0.00355"), ("-6.21e-4", "4.26e-10"), ("12150.5", "12149.7"), "2.5e-15")
table_row(101, "N2", TF, ("4.0e-2", "8.94e-2"), ("9602.3", "10082.4"), ("out", "out"), "2.415e+14", "0.0060",
          ("2.156e-9", "0.96490", "0.00355"), ("-6.21e-4", "2.57e-8"), ("12148.2", "12147.4"), "2.5e-15")

NSTAR = code("pillar_m2.py", r"for n_st in \(([0-9.]+), 55\.0, 60\.0\):")
NSTAR_HI = code("pillar_m2.py", r"for n_st in \(50\.0, 55\.0, ([0-9.]+)\):")
C(103, r"Across $N_* \in [50, 60]$", "50", NSTAR, "in")
C(103, r"Across $N_* \in [50, 60]$", "60", NSTAR_HI, "in")
C(103, r"$n_s \in [0.96149, 0.96775]$", "0.96149", anyof(ms("N1", SAFE, 50, "n_s_ms"), ms("N2", SAFE, 50, "n_s_ms")))
C(103, r"$n_s \in [0.96149, 0.96775]$", "0.96775", anyof(ms("N1", SAFE, 60, "n_s_ms"), ms("N2", SAFE, 60, "n_s_ms")))
C(103, r"$r \in [0.00428, 0.00302]$", "0.00428", anyof(ms("N1", SAFE, 50, "r_ms"), ms("N2", SAFE, 50, "r_ms")))
C(103, r"$r \in [0.00428, 0.00302]$", "0.00302", anyof(ms("N1", SAFE, 60, "r_ms"), ms("N2", SAFE, 60, "r_ms")))
C(103, r"Planck $n_s = 0.9649 \pm 0.0042$", "0.9649", derived(lambda: 0.5 * (code_val("PLANCK_NS_MIN") + code_val("PLANCK_NS_MAX")),
                                                              "centre of pillar_m2.py PLANCK_NS_MIN/MAX window"), "in")
C(103, r"Planck $n_s = 0.9649 \pm 0.0042$", "0.0042", derived(lambda: 0.5 * (code_val("PLANCK_NS_MAX") - code_val("PLANCK_NS_MIN")),
                                                              "half-width of pillar_m2.py PLANCK_NS_MIN/MAX window"), "in")
C(103, r"BICEP/Keck $r < 0.036$", "0.036", code("pillar_m2.py", r"^BICEP_R_MAX = ([0-9.]+)"), "in")
C(103, r"$H_{\rm inf} = 1.500\times 10^{13}", "1.500e13", SAFE_H)
C(103, r"= 2.08\times 10^{-4}\Lambda_{\rm uni}$", "2.08e-4", anyof(sr("N1", SAFE, 55, "H_inf_over_Lambda_uni"), sr("N2", SAFE, 55, "H_inf_over_Lambda_uni")))
C(103, r"$\lambda_H^{\min} = +0.02061$", "0.02061", anyof(j("m2_spark", bm("N1", SAFE) + "lH_min_top_p2sigma"), j("m2_spark", bm("N2", SAFE) + "lH_min_top_p2sigma")))
C(103, r"Jordan-frame ($\mu = \phi$) at $N_* = 55$", "55", code("pillar_m2.py", r"for n_st in \(50\.0, ([0-9.]+), 60\.0\):"), "in")


def jordan_shift(field_j: str, field_e: str, rel: bool) -> Spec:
    def f() -> list[tuple[Any, str]]:
        out = []
        for a in ("N1", "N2"):
            jv = J("m2_spark", bm(a, SAFE) + "jordan_prescription_N55/" + field_j)
            ev = J("m2_spark", bm(a, SAFE) + "observables_by_Nstar/55/slow_roll/" + field_e)
            out.append(((jv / ev - 1.0) if rel else (jv - ev),
                        f"derived: {a} safe jordan_prescription_N55/{field_j} {'/' if rel else '-'} observables_by_Nstar/55/slow_roll/{field_e}"
                        + (" - 1" if rel else "")))
        return out
    return f


C(103, r"$\Delta A_s/A_s = +1.46\%$", "1.46", jordan_shift("A_s_sr", "A_s_sr", True), scale=0.01)
C(103, r"$\Delta n_s = +1.75\times 10^{-4}$", "1.75e-4", jordan_shift("n_s_sr", "n_s_sr", False),
  note="N1 gives 1.763e-4 (outside 1 unit); N2 gives 1.759e-4 (inside)")
C(103, r"$\Delta r = -3.5\times 10^{-5}$", "-3.5e-5", jordan_shift("r_sr", "r_sr", False))
C(103, r"requires $\lambda_S \lesssim 1.55\times 10^{-6}$ (giving", "1.55e-6", none("corridor ceiling: " + CORRIDOR_NOTE))
C(103, r"= 1.00\times 10^{10}\text{ GeV}$ at", "1.00e10",
  derived(lambda: J("m3_spark", "/C1a_N1_inflation_corridor_lS5e_7/rungs/2/scale_GeV") / math.sqrt(2.0 * J("m2_spark", bm("N1", SAFE) + "lambda_S_init")),
          "M_S (m3 Singlet_portal_S scale) / sqrt(2 x m2 safe lambda_S_init)"))
C(103, r"at $\lambda_S = 5\times 10^{-7}$)", "5e-7", j("m2_spark", bm("N1", SAFE) + "lambda_S_init"), "in")
C(103, r"because $\lambda_{HS} = 3.16\times 10^{-4}$", "3.16e-4", j("m2_spark", bm("N1", SAFE) + "lambda_HS_init"), "in")
C(103, r"\propto \lambda_{HS}^2 \sim 10^{-7}$", "1e-7", derived(lambda: J("m2_spark", bm("N1", SAFE) + "lambda_HS_init") ** 2, "m2 safe lambda_HS_init^2"))
C(103, r"$\lambda_S(\mu_{\rm inf}) = 5.34\times 10^{-7}$", "5.34e-7",
  anyof(sr("N1", SAFE, 55, "quartics_at_exit/lS"), sr("N2", SAFE, 55, "quartics_at_exit/lS")))


def code_val(name: str) -> float:
    _, m = code_line("pillar_m2.py", rf"^{name} = ([0-9.e-]+)")
    return float(m.group(1))


# --- lines 108-125 ---
C(108, "is `0.00` to `4.16e-15`", "0.00", derived(lambda: min(dual_diffs()), "min dual_unit_max_rel_diff over all m2 benchmark W26-1R2 blocks"))
C(108, "is `0.00` to `4.16e-15`", "4.16e-15", derived(lambda: max(dual_diffs()), "max dual_unit_max_rel_diff over all m2 benchmark W26-1R2 blocks"))
C(108, "(threshold `< 1e-11`)", "1e-11", code("pillar_m2.py", r"and max_rel < ([0-9.e-]+)"), "in")
C(109, "All `5/5` live negative controls rejected", "5",
  derived(lambda: float(sum(1 for v in jptr(res("m2_spark"), "/negative_controls/controls").values() if v["passed"] is True)),
          "count passed true in m2 /negative_controls/controls"), "count")
C(117, r"across the $\Delta\lambda_H = 0.05$ singlet corridor", "0.05", DLH, "in")
C(117, r"failing $172\times\text{ to }180\times$ below", "172", below_factor("N1", HO))
C(117, r"failing $172\times\text{ to }180\times$ below", "180", below_factor("N2", HO))
C(117, r"while $\lambda_S \lesssim 1.55\times 10^{-6}$ clears", "1.55e-6", none("corridor ceiling: " + CORRIDOR_NOTE))
C(117, r"for $N_* \in [50, 60]$ inside", "50", NSTAR, "in")
C(117, r"for $N_* \in [50, 60]$ inside", "60", NSTAR_HI, "in")
C(117, r"dual-unit discrepancy $\le 4.2\times 10^{-15}$", "4.2e-15", lambda: [(v, "dual_unit_max_rel_diff (any m2 benchmark block)") for v in dual_diffs()], "ub")
C(117, "with `5/5` negative controls rejected", "5",
  derived(lambda: float(sum(1 for v in jptr(res("m2_spark"), "/negative_controls/controls").values() if v["passed"] is True)),
          "count passed true in m2 /negative_controls/controls"), "count")
C(123, r"from QCD ($0.15\text{ GeV}$)", "0.15", rung(N1C, "QCD_chiral_transition", "scale_GeV"), "in")
C(123, r"$M_P$ ($2.435\times 10^{18}", "2.435e18", code("cosmo_rge.py", r"^MP = ([0-9.e]+)"), "in")
C(123, r"$\rho_\Lambda^{\rm obs} = 2.51\times 10^{-47}", "2.51e-47", code("pillar_m3.py", r"^RHO_LAMBDA_OBS = ([0-9.e-]+)"), "in")
C(125, "to `6.57e-10` relative error", "6.57e-10", j("m3_spark", "/rg_invariance_2loop_qcd_check/max_rel_err"))

# --- lines 131-141: 19-decade table ---
def m3row(ln: int, scale: tuple[str, ...] | None, rung1: str | None, rung2: str | None, s1: str | None, d1: str | None,
          two: str | None, s2: str | None, d2: str | None) -> None:
    if scale:
        C(ln, f"`{scale[0]}`", scale[0], rung(N1C, rung1 or rung2, "scale_GeV") if rung1 else rung(N2C, rung2, "scale_GeV"), "in")
    if s1:
        C(ln, f"| `{s1}` |", s1, rung(N1C, rung1, "Str_M0"), "count")
    if d1:
        C(ln, f"`{d1}`", d1, rung(N1C, rung1, "tuning_digits_log10"))
    if two:
        C(ln, f"`{two}`", two, rung(N1C, rung1, "delta_rho_2loop_GeV4"))
    if s2:
        C(ln, f"| `{s2}` |", s2, rung(N2C, rung2, "Str_M0"), "count")
    if d2:
        C(ln, f"`{d2}` |", d2, rung(N2C, rung2, "tuning_digits_log10"))


m3row(131, ("1.50e-01",), "QCD_chiral_transition", "QCD_chiral_transition", "-68", "43.85", "0", "-62", "43.85")
m3row(132, ("1.73e+02",), "EW_breaking_SM", "EW_breaking_SM", "-68", "54.76", "+3.48e+06", "-62", "54.76")
C(133, r"($\lambda_S=0.04$ / $5\times 10^{-7}$)", "0.04", j("m3_spark", N1W + "lambda_S_evaluated"), "in")
C(133, r"($\lambda_S=0.04$ / $5\times 10^{-7}$)", "5e-7", j("m3_spark", N1C + "lambda_S_evaluated"), "in")
C(133, "`1.00e+07`", "1.00e+07", rung(N1C, "Singlet_portal_S", "scale_GeV"), "in")
C(133, "| `-67` |", "-67", rung(N1C, "Singlet_portal_S", "Str_M0"), "count")
C(133, "`74.79` / `79.70`", "74.79", rung(N1W, "Singlet_portal_S", "tuning_digits_log10"))
C(133, "`74.79` / `79.70`", "79.70", rung(N1C, "Singlet_portal_S", "tuning_digits_log10"))
C(133, "`+1.20e+22` / `+1.50e+17`", "+1.20e+22", rung(N1W, "Singlet_portal_S", "delta_rho_2loop_GeV4"))
C(133, "`+1.20e+22` / `+1.50e+17`", "+1.50e+17", rung(N1C, "Singlet_portal_S", "delta_rho_2loop_GeV4"))
C(133, "| `-61` |", "-61", rung(N2C, "Singlet_portal_S", "Str_M0"), "count")
C(133, "`74.79` / `79.70` |", "74.79", rung(N2W, "Singlet_portal_S", "tuning_digits_log10"))
C(133, "`74.79` / `79.70` |", "79.70", rung(N2C, "Singlet_portal_S", "tuning_digits_log10"))
C(134, "`3.40e+09` / `8.98e+08`", "3.40e+09", rung(N1C, "VL_2Q_plus_2D", "scale_GeV"), "in")
C(134, "`3.40e+09` / `8.98e+08`", "8.98e+08", rung(N2C, "VL_2Q_plus_2D", "scale_GeV"), "in")
m3row(134, None, "VL_2Q_plus_2D", "VL_2Q_plus_2D", "-139", "83.98", "+1.03e+36", "-133", "81.67")
for _nm, _sc, _st, _dg in (("Majorana_N1", "2e11", "-135", "89.48"), ("Flavon_sigma", "3e11", "-133", "90.68"),
                           ("Majorana_N2", "8e11", "-135", "91.89")):
    C(135, "`2e11` / `3e11` / `8e11`", _sc, rung(N2C, _nm, "scale_GeV"), "in")
    C(135, "`-135 / -133 / -135`", _st, rung(N2C, _nm, "Str_M0"), "count")
    C(135, "`89.48 / 90.68 / 91.89`", _dg, rung(N2C, _nm, "tuning_digits_log10"))
C(136, "`1.00e+12`", "1.00e+12", anyof(rung(N1C, "Axion_PQ_and_Phi1", "scale_GeV"), rung(N2C, "Axion_PQ", "scale_GeV")), "in")
m3row(136, None, "Axion_PQ_and_Phi1", "Axion_PQ", "-134", "92.94", "+1.08e+43", "-134", "92.69")
C(137, "`3.00e+12`", "3.00e+12", anyof(rung(N1C, "Dirac_mediator_Phi2", "scale_GeV"), rung(N2C, "Majorana_N3", "scale_GeV")), "in")
m3row(137, None, "Dirac_mediator_Phi2", "Majorana_N3", "-130", "94.49", "+7.80e+44", "-136", "94.19")
C(138, "`<= 3.00e+12`", "3.00e+12", derived(lambda: max(r["scale_GeV"] for c in (N1C, N2C) for r in jptr(res("m3_spark"), c + "rungs")),
                                            "max rung scale over m3 corridor configs"), "ub")
C(138, "**`-130`**", "-130", j("m3_spark", N1C + "Str_M0_uv"), "count")
C(138, "**`95.51`**", "95.51", j("m3_spark", N1C + "totals/modeled_desert_tuning_digits"))
C(138, r"($+8.06\times 10^{48}\text{ GeV}^4$)", "8.06e48", j("m3_spark", N1C + "totals/net_modeled_desert_total_GeV4"))
C(138, "`+7.90e+44`", "+7.90e+44", j("m3_spark", N1C + "totals/cum_2loop_GeV4"))
C(138, "**`-136`**", "-136", j("m3_spark", N2C + "Str_M0_uv"), "count")
C(138, "**`95.24`**", "95.24", j("m3_spark", N2C + "totals/modeled_desert_tuning_digits"))
C(138, r"($-4.39\times 10^{48}\text{ GeV}^4$)", "-4.39e48", j("m3_spark", N2C + "totals/net_modeled_desert_total_GeV4"))
for _ln, _sc, _f, _d1, _d2 in ((139, ("1.45e+16", "3.31e+16"), "uv_MU_tuning_digits", "110.56", "112.01"),
                               (140, ("3.99e+16", "4.02e+16"), "uv_species_tuning_digits", "112.32", "112.35"),
                               (141, ("2.435e+18",), "uv_MP_tuning_digits", "119.46", "119.48")):
    if _ln == 139:
        C(_ln, f"`{_sc[0]}` / `{_sc[1]}`", _sc[0], j("m2_spark", A1 + "M_U_GeV"), "in")
        C(_ln, f"`{_sc[0]}` / `{_sc[1]}`", _sc[1], j("m2_spark", A2 + "M_U_GeV"), "in")
    elif _ln == 140:
        C(_ln, f"`{_sc[0]}` / `{_sc[1]}`", _sc[0], j("m2_spark", A1 + "ceiling_100p5_GeV"), "in")
        C(_ln, f"`{_sc[0]}` / `{_sc[1]}`", _sc[1], j("m2_spark", A2 + "ceiling_100p5_GeV"), "in")
    else:
        C(_ln, f"`{_sc[0]}`", _sc[0], code("cosmo_rge.py", r"^MP = ([0-9.e]+)"), "in")
    C(_ln, "| `-130` |", "-130", j("m3_spark", N1C + "Str_M0_uv"), "count")
    C(_ln, f"**`{_d1}`**", _d1, j("m3_spark", N1C + "totals/" + _f))
    C(_ln, "| `-136` |", "-136", j("m3_spark", N2C + "Str_M0_uv"), "count")
    C(_ln, f"**`{_d2}`**", _d2, j("m3_spark", N2C + "totals/" + _f))

# --- lines 145-152 ---
C(145, r"$-68 \to -67 \to -139 \to -134 \to -130$", "-68 -67 -139 -134 -130", staircase(N1C), "seq")
C(145, r"$-62 \to -61 \to -133 \to -135 \to -133 \to -135 \to -134 \to -136$", "-62 -61 -133 -135 -133 -135 -134 -136", staircase(N2C), "seq")
C(145, "requires adding `130` real bosonic", "130", j("m3_spark", N1C + "accidental_cancellation_audit/missing_bosonic_dof_to_zero_Str_M0"), "count")
C(145, "or `136` to `C1a-N2`", "136", j("m3_spark", N2C + "accidental_cancellation_audit/missing_bosonic_dof_to_zero_Str_M0"), "count")
C(145, r"$W = 540$ in both cases", "540", anyof(j("m3_spark", N1C + "accidental_cancellation_audit/W_if_bosons_added_to_zero_Str_M0"),
                                               j("m3_spark", N2C + "accidental_cancellation_audit/W_if_bosons_added_to_zero_Str_M0")), "count")
C(145, r"the $\alpha_{\max} = 100.5$ species ceiling", "100.5",
  code("cosmo_rge.py", r"^ANCHOR_(100)P(5) =", lambda m: float(f"{m.group(1)}.{m.group(2)}")), "in")
C(145, r"ceiling to $3.48\times 10^{16}", "3.48e16", derived(lambda: species_ceiling_at(540), "cosmo_rge.py ANCHOR_100P5 x sqrt(BASE_WEIGHT / 540)"))
C(147, r"$\mathrm{Str}(M^2) = +4.100\times 10^{25}", "4.100e25", j("m3_spark", N1C + "Str_M2_total_GeV2"))
C(147, r"$\mathrm{Str}(M^4) = +3.290\times 10^{50}", "3.290e50", j("m3_spark", N1C + "Str_M4_total_GeV4"))
C(147, r"$\beta_\rho^{(1)} = +1.042\times 10^{48}", "1.042e48", j("m3_spark", N1C + "beta_rho_1loop_GeV4"))
C(147, r"($M_{\rm VL} = 7.55\times 10^{11}", "7.55e11", j("m3_spark", N1C + "accidental_cancellation_audit/M_VL_where_Str_M2_would_vanish_GeV"))
C(147, r"vs $1.46\times 10^{12}", "1.46e12", j("m3_spark", N1C + "accidental_cancellation_audit/M_VL_where_Str_M4_would_vanish_GeV"))
_ACC = N1C + "accidental_cancellation_audit/"
C(147, r"both $220\times\text{ to }430\times$ above", "220",
  derived(lambda: J("m3_spark", _ACC + "M_VL_where_Str_M2_would_vanish_GeV") / J("m3_spark", _ACC + "actual_unification_M_VL_GeV"),
          "m3 M_VL_where_Str_M2_would_vanish_GeV / actual_unification_M_VL_GeV"),
  note="221.8 rounds to 222; strict last-digit rule on the printed integer 220")
C(147, r"both $220\times\text{ to }430\times$ above", "430",
  derived(lambda: J("m3_spark", _ACC + "M_VL_where_Str_M4_would_vanish_GeV") / J("m3_spark", _ACC + "actual_unification_M_VL_GeV"),
          "m3 M_VL_where_Str_M4_would_vanish_GeV / actual_unification_M_VL_GeV"))
C(147, r"root $M_{\rm VL} = 3.40\times 10^9", "3.40e9", j("m3_spark", _ACC + "actual_unification_M_VL_GeV"))
C(148, r"$\mathrm{Str}(M^2) = -1.818\times 10^{25}", "-1.818e25", j("m3_spark", N2C + "Str_M2_total_GeV2"))
C(148, r"$\mathrm{Str}(M^4) = -1.618\times 10^{50}", "-1.618e50", j("m3_spark", N2C + "Str_M4_total_GeV4"))
C(148, r"$\beta_\rho^{(1)} = -5.123\times 10^{47}", "-5.123e47", j("m3_spark", N2C + "beta_rho_1loop_GeV4"))
C(149, "cancellation to `95.5` (`95.2`) digits", "95.5", j("m3_spark", N1C + "totals/modeled_desert_tuning_digits"))
C(149, "cancellation to `95.5` (`95.2`) digits", "95.2", j("m3_spark", N2C + "totals/modeled_desert_tuning_digits"))
C(149, "and `112.3` (`112.4`) digits", "112.3", j("m3_spark", N1C + "totals/uv_species_tuning_digits"))
C(149, "and `112.3` (`112.4`) digits", "112.4", j("m3_spark", N2C + "totals/uv_species_tuning_digits"))
C(152, "from QCD (`43.8`)", "43.8", rung(N1C, "QCD_chiral_transition", "tuning_digits_log10"))
C(152, "through EW (`54.8`)", "54.8", rung(N1C, "EW_breaking_SM", "tuning_digits_log10"))
C(152, r"$S(10^7)$ (`74.8`)", "74.8", anyof(rung(N1W, "Singlet_portal_S", "tuning_digits_log10"), rung(N1C, "Singlet_portal_S", "tuning_digits_log10")))
C(152, "`2(Q+D)` (`84.0`/`81.7`)", "84.0", rung(N1C, "VL_2Q_plus_2D", "tuning_digits_log10"))
C(152, "`2(Q+D)` (`84.0`/`81.7`)", "81.7", rung(N2C, "VL_2Q_plus_2D", "tuning_digits_log10"))
C(152, r"$\Phi_2/N_3$ (`94.5`/`94.2`)", "94.5", rung(N1C, "Dirac_mediator_Phi2", "tuning_digits_log10"))
C(152, r"$\Phi_2/N_3$ (`94.5`/`94.2`)", "94.2", rung(N2C, "Majorana_N3", "tuning_digits_log10"))
C(152, r"$M_U$ (`110.6`/`112.0`)", "110.6", j("m3_spark", N1C + "totals/uv_MU_tuning_digits"))
C(152, r"$M_U$ (`110.6`/`112.0`)", "112.0", j("m3_spark", N2C + "totals/uv_MU_tuning_digits"))
C(152, r"$\Lambda_{\rm sp}$ (`112.3`/`112.4`)", "112.3", j("m3_spark", N1C + "totals/uv_species_tuning_digits"))
C(152, r"$\Lambda_{\rm sp}$ (`112.3`/`112.4`)", "112.4", j("m3_spark", N2C + "totals/uv_species_tuning_digits"))
C(152, r"$M_P$ (`119.5`)", "119.5", anyof(j("m3_spark", N1C + "totals/uv_MP_tuning_digits"), j("m3_spark", N2C + "totals/uv_MP_tuning_digits")))
C(152, r"remaining strictly $\le -61$ across all 19 decades", "-61", m3_max_rung_str(M3CFG))
C(152, r"remaining strictly $\le -61$ across all 19 decades", "19", derived(lambda: math.log10(m_phys("MP") / 0.15), "log10(cosmo_rge.py MP / 0.15 GeV)"))

# --- lines 158-186: Lean, tests, figures ---
C(158, "(`0` external imports", "0", j("lean_status", "/import_statements"), "count")
C(158, "`20` theorems, `0` `sorry`", "20", j("lean_status", "/theorems"), "count")
C(158, "`20` theorems, `0` `sorry`", "0", j("lean_status", "/sorry"), "count")
C(158, "`0` warnings under", "0", j("lean_status", "/warnings"), "count")
C(158, "and `20/20` live semantic mutations rejected", "20", j("lean_status", "/mutations_killed"), "count")
C(159, "`27` declarations", "27", j("verdict", "/gigalean_readonly_crosscheck/decl_count"), "count")
C(159, "declarations, `0` `sorry`", "0", j("verdict", "/gigalean_readonly_crosscheck/sorry_count"), "count")
C(159, "`0` axioms)", "0", j("verdict", "/gigalean_readonly_crosscheck/axiom_count"), "count")
C(164, r"corridor $\lambda_S \lesssim 1.55\times 10^{-6}$ ($\lambda_{HS}", "1.55e-6", none("corridor ceiling: " + CORRIDOR_NOTE))
C(164, r"\sqrt{4\lambda_S \cdot 0.05}", "0.05", code("pillar_m2.py", r"\"lambda_HS_init\": math\.sqrt\(4\.0 \* ls_f \* ([0-9.]+)\)"), "in")
C(174, "all 3 figures byte-for-byte", "3",
  derived(lambda: float(sum(1 for p in lane_files() if p.startswith("figures/") and p.endswith(".png"))), "count figures/*.png in W48 lane at audit commit"), "count")
C(180, "gate tests (15)", "15", derived(gate_test_count, "tests/test_gate.py test functions x parametrize lengths from W48 design_gate.json"), "count")
C(180, "calculation/physics tests (6)", "6", derived(lambda: plain_test_count("tests/test_calculations.py"), "test_ functions in tests/test_calculations.py"), "count")
C(186, "(20 theorems, 0 sorry, 0 warnings, 20/20 mutations killed)", "20", j("lean_status", "/theorems"), "count")
C(186, "(20 theorems, 0 sorry, 0 warnings, 20/20 mutations killed)", "0", j("lean_status", "/sorry"), "count")
C(186, "0 sorry, 0 warnings, 20/20", "0", j("lean_status", "/warnings"), "count")
C(186, "20/20 mutations killed", "20", j("lean_status", "/mutations_killed"), "count")

EXCLUSIONS = [
    "commit SHAs, branch names, experiment/run ids, gate and bounds SHA-256 digests (lines 7-12, 107)",
    "exit codes of custody commands (line 7) and the host name",
    "software and toolchain versions (Python, NumPy, SciPy, Lean, pinned uv packages; lines 10, 158, 176-186)",
    "thread-count environment settings in commands (lines 11, 175-184)",
    "formula coefficients inside displayed equations (e.g. 8 pi, 16 pi^2, 32 pi) and model labels such as SM48, W26-1R2, "
    "2(Q+D), C1a-N1/N2, Q_B = +1/3 charge labels and the label '+2 sigma m_t' after its first occurrence (line 29)",
    "figure/section numbering and the literature year in 'LZ 2024'",
]


# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------
def unit_of(printed: str) -> float:
    p = printed.replace(",", "").lstrip("+-")
    mant, _, exp = p.lower().partition("e")
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return 10.0 ** ((int(exp) if exp else 0) - dec)


def _num(x: Any) -> Any:
    if isinstance(x, Fraction):
        return f"{x.numerator}/{x.denominator}"
    if isinstance(x, float) and not math.isfinite(x):
        return None
    return x


def classify(c: dict[str, Any], lines: list[str]) -> dict[str, Any]:
    ln, sub, printed, kind = c["line"], c["sub"], c["printed"], c["kind"]
    if sub not in lines[ln - 1]:
        raise AssertionError(f"report line {ln} lacks substring {sub!r}")
    cands = c["spec"]()
    known = [(v, r) for v, r in cands if v is not None]
    rec: dict[str, Any] = {"report_line": ln, "substring": sub, "printed": printed, "kind": kind, "scope": c["scope"]}
    fail_cls = "CONTRADICTS_CODE" if kind in ("in", "count_in", "method") else "MISMATCH"
    if not known:
        rec.update({"claimed": None, "tolerance": None, "support_value": None, "support_ref": cands[0][1],
                    "abs_diff": None, "class": "UNSUPPORTED"})
    elif kind == "method":
        v, r = known[0]
        rec.update({"claimed": None, "tolerance": None, "support_value": None, "support_ref": r, "abs_diff": None,
                    "class": "MATCH" if v is True else fail_cls})
    elif kind == "seq":
        claimed = [int(x) for x in printed.split()]
        v, r = known[0]
        rec.update({"claimed": claimed, "tolerance": 0, "support_value": v, "support_ref": r, "abs_diff": None,
                    "class": "MATCH" if v == claimed else fail_cls})
    elif kind == "frac":
        claimed_f = Fraction(printed)
        best = min(known, key=lambda p: abs(Fraction(p[0]) - claimed_f))
        diff = abs(Fraction(best[0]) - claimed_f)
        rec.update({"claimed": printed, "tolerance": 0, "support_value": _num(Fraction(best[0])), "support_ref": best[1],
                    "abs_diff": _num(diff), "class": "MATCH" if diff == 0 else fail_cls})
    else:
        claimed = float(printed.replace(",", "")) * c["scale"]
        tol = 0.0 if kind in ("count", "count_in") else unit_of(printed) * abs(c["scale"]) * DIGIT_UNITS
        slack = tol * (1.0 + 1e-9)
        if kind in ("ub", "lb"):
            pick = max(known, key=lambda p: p[0]) if kind == "ub" else min(known, key=lambda p: p[0])
            ok = pick[0] <= claimed + slack if kind == "ub" else pick[0] >= claimed - slack
            best_val, best_ref, diff = pick[0], pick[1], abs(claimed - pick[0])
        else:
            best_val, best_ref = min(known, key=lambda p: abs(claimed - p[0]))
            diff = abs(claimed - best_val)
            ok = diff <= slack
        rec.update({"claimed": claimed, "tolerance": tol, "support_value": float(best_val), "support_ref": best_ref,
                    "abs_diff": diff, "class": "MATCH" if ok else fail_cls})
        if len(known) > 1:
            rec["all_supports"] = [[float(v), r] for v, r in known]
    if c["note"]:
        rec["note"] = c["note"]
    return rec


def special_attention(records: list[dict[str, Any]]) -> dict[str, Any]:
    def recs(ln: int, printed: str) -> list[dict[str, Any]]:
        return [{"report_line": r["report_line"], "class": r["class"], "support_value": r["support_value"],
                 "support_ref": r["support_ref"]} for r in records if r["report_line"] == ln and r["printed"] == printed]

    h_ln = code_lineno("pillar_m1.py", r"h_inf_grid = np\.geomspace\(1\.0e6, 1\.0e14, 25\)")
    sw_ln = code_lineno("spark_sweep.py", r"m1 = run_pillar_m1\(w47\)")
    jsh = {}
    for a in ("N1", "N2"):
        jsh[a] = {
            "dA_s_over_A_s": J("m2_spark", bm(a, SAFE) + "jordan_prescription_N55/A_s_sr") / J("m2_spark", bm(a, SAFE) + "observables_by_Nstar/55/slow_roll/A_s_sr") - 1.0,
            "dn_s": J("m2_spark", bm(a, SAFE) + "jordan_prescription_N55/n_s_sr") - J("m2_spark", bm(a, SAFE) + "observables_by_Nstar/55/slow_roll/n_s_sr"),
            "dr": J("m2_spark", bm(a, SAFE) + "jordan_prescription_N55/r_sr") - J("m2_spark", bm(a, SAFE) + "observables_by_Nstar/55/slow_roll/r_sr"),
        }
    return {
        "H_inf_scan_25": {
            "verdict": "CONFIRMED",
            "code": f"pillar_m1.py:{h_ln} h_inf_grid = np.geomspace(1.0e6, 1.0e14, 25); spark_sweep.py:{sw_ln} calls run_pillar_m1 unchanged",
            "json": {"m1 /grid_counts/H_inf_points": J("m1_spark", "/grid_counts/H_inf_points"),
                     "len m1 /joint_dm_isocurvature/pre_inflationary_by_H_inf": len(jptr(res("m1_spark"), "/joint_dm_isocurvature/pre_inflationary_by_H_inf"))},
            "records": recs(58, "25"),
        },
        "theta_average": dict(theta_average_facts(), verdict="REJECTED (description contradicts code)", records=recs(57, "<theta_i^2> over [0, pi]")),
        "corridor_ceiling": {
            "verdict": "REJECTED: 1.55e-6 is not stored in W48 results/ or code (UNSUPPORTED where printed as the ceiling); "
                       "the printed interval [1e-8, 1.55e-6] excludes the 6th passing grid point at 1.587e-6 (MISMATCH); "
                       "1.55e-6 lies between the log-log interpolated N*=55 crossings computed here (C1a-N2 1.536e-6, "
                       "C1a-N1 1.559e-6), so it reads as an interpolated value rather than a computed one",
            "C1a_N1": corridor_points("C1a_N1_unbroken_Z3lep"),
            "C1a_N2": corridor_points("C1a_N2_broken_Z3lep_flavon"),
            "records": [r for ln in (24, 29, 90, 103, 117, 164) for r in recs(ln, "1.55e-6")],
        },
        "lambda_S_mu_inf_5p34e-7": {"verdict": "CONFIRMED", "records": recs(103, "5.34e-7")},
        "six_corridor_points": {
            "verdict": "CONFIRMED as a count (6 per architecture), but the 6 points span lambda_S 1e-8 to 1.587e-6 across N* in "
                       "{50, 55, 60}, not lambda_S <= 1.55e-6",
            "records": recs(90, "6"),
        },
        "grid_totals_7632_4360_11992": {
            "verdict": "CONFIRMED",
            "decomposition": {"inflation_per_arch": "16 lambda_S x 72 xi x 3 N* + 120 xi_H x 3 N* = 3816 (pillar_m2.py)",
                              "dm": "48 f_a x 45 theta_i + 50 m_S x 44 lambda_HS = 4360 (pillar_m1.py)"},
            "records": recs(10, "7632") + recs(10, "4360") + recs(10, "11992"),
        },
        "staircases_supertraces_digits": {
            "verdict": "CONFIRMED (all Str(M^0) staircases, Str(M^2), Str(M^4) and tuning digits match within one printed digit)",
            "records": [r for ln in (24, 25, 138, 139, 140, 141, 145, 147, 148, 149) for r in
                        [x for x in records if x["report_line"] == ln and ("Str" in x["support_ref"] or "digits" in x["support_ref"]
                                                                           or x["kind"] == "seq")]],
        },
        "jordan_frame_shifts": {
            "verdict": "CONFIRMED within one printed digit (dn_s matches via C1a-N2 only; C1a-N1 gives 1.763e-4)",
            "values": jsh,
            "records": recs(103, "1.46") + recs(103, "1.75e-4") + recs(103, "-3.5e-5"),
        },
        "summary_table_rows": {
            "lines": [24, 25, 72, 73, 94, 95, 96, 97, 98, 99, 100, 101, 137, 138, 139, 140, 141, 145, 146, 147, 148],
            "non_match": [{"report_line": r["report_line"], "printed": r["printed"], "class": r["class"]} for r in records
                          if r["report_line"] in (24, 25, 72, 73, 94, 95, 96, 97, 98, 99, 100, 101, 137, 138, 139, 140, 141,
                                                  145, 146, 147, 148) and r["class"] != "MATCH"],
        },
    }


def findings_outside_a5() -> list[dict[str, Any]]:
    c540 = species_ceiling_at(540)
    mu2 = J("m2_spark", A2 + "M_U_GeV")
    lean_ln = code_lineno("lean/CosmoDMInflationCC.lean", r"theorem zeroingStrM0BreachesTightenedSpeciesHeadroom")
    return [{
        "report_line": 145,
        "text": "tightening the alpha_max = 100.5 species ceiling to 3.48e16 GeV, which erases C1a-N2's unification headroom",
        "finding": "qualitative claim not borne out by the numbers: ceiling(W=540) = %.4e GeV still exceeds C1a-N2 M_U = %.4e GeV "
                   "(ratio %.3f); the Lean theorem at lean/CosmoDMInflationCC.lean:%d only bounds the ceiling below 3.49e16 GeV "
                   "and does not compare it with M_U" % (c540, mu2, c540 / mu2, lean_ln),
        "counted_in_a5": False,
    }]


def build() -> dict[str, Any]:
    lines = report_lines()
    if len(lines) != 192:
        raise AssertionError(f"report.md has {len(lines)} lines, expected 192")
    records = [classify(c, lines) for c in CLAIMS]
    counts = Counter(r["class"] for r in records)
    by_scope: dict[str, dict[str, int]] = {}
    for r in records:
        by_scope.setdefault(r["scope"], {k: 0 for k in CLASSES})[r["class"]] += 1
    non_match = [{
        "report_line": r["report_line"], "printed": r["printed"], "substring": r["substring"], "class": r["class"],
        "scope": r["scope"], "support_value": r["support_value"], "support_ref": r["support_ref"],
        "abs_diff": r["abs_diff"], "tolerance": r["tolerance"], **({"note": r["note"]} if "note" in r else {}),
    } for r in records if r["class"] != "MATCH"]
    fired = any(r["class"] in FIRING for r in records)
    fired_results = any(r["class"] in FIRING for r in records if r["scope"] in ("result", "input"))
    return {
        "track": "W49-XCOSMO",
        "probe": "P3c_report_numbers",
        "probe_text": PROBE,
        "amend_trigger": "A5_report_number_mismatch",
        "trigger_text": TRIGGER,
        "audit_target": {"commit": AUDIT, "lane": W48, "report": "report.md", "report_lines": len(lines)},
        "tolerance_rule": f"MATCH iff |claimed - support| <= report_digit_units ({DIGIT_UNITS}) x unit of the last printed digit "
                          "for at least one support; counts, sequences and fractions must match exactly; "
                          "bounds (lb/ub) must hold for every support",
        "n_claims": len(records),
        "counts": {k: counts.get(k, 0) for k in CLASSES},
        "counts_by_scope": by_scope,
        "a5_fired": fired,
        "a5_fired_excluding_process_and_upstream_scope": fired_results,
        "non_match": non_match,
        "special_attention": special_attention(records),
        "findings_outside_a5": findings_outside_a5(),
        "exclusions": EXCLUSIONS,
        "claims": records,
    }


def render(obj: dict[str, Any]) -> bytes:
    return (json.dumps(obj, allow_nan=False, sort_keys=True, indent=1) + "\n").encode("utf-8")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="recompute and compare with results/report_audit.json")
    args = ap.parse_args()
    data = render(build())
    d = json.loads(data)
    summary = f"{d['n_claims']} claims {d['counts']}; a5_fired={d['a5_fired']}"
    if args.check:
        if not OUT.is_file() or OUT.read_bytes() != data:
            print("report_audit.json mismatch")
            return 1
        print("report audit OK: " + summary)
        return 0
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_bytes(data)
    print("wrote results/report_audit.json: " + summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
