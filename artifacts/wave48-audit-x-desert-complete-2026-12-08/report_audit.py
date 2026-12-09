"""W48-XDESERT report-number audit (amend trigger A3) and static flag audit (A4).

Every W47 input is read from git at the frozen audit commit (``git show``), so the
audit is pinned to ``design_gate.json`` ``audit_target.commit`` and never imports
W47 code.  W47 Python sources are parsed with ``ast`` from their text only.

A3: each quantitative claim of W47 ``report.md`` is declared in ``CLAIMS`` with its
report line, an exact substring of that line, the printed number, a unit scale and
a support specification.  At runtime the script checks the substring really sits
on that line, resolves the supporting value from W47 ``results.json``,
``lean_status.json`` or W47 code, and classifies the claim:

* MATCH            |claimed - support| <= one unit of the last printed digit
                   (``tolerances.report_digit_units``), for at least one support.
* MISMATCH         an output value with support that differs by more than that.
* CONTRADICTS_CODE an input the code actually uses differs from the printed value.
* UNSUPPORTED      no value in results.json or code supports the claim.

A4: reducer inputs (W47 ``reproduce.py`` lines 77-154) and the pillar criterion
flags that feed them are located with ``ast`` and classified as RECOMPUTED,
HARD_CODED_TRUE, CONSTANT_STRUCTURE_COUNT, IDENTITY_BY_CONSTRUCTION or
SELF_ATTESTED (HARD_CODED_FALSE is listed for completeness and never fires A4).

Usage: ``python3 -B report_audit.py`` writes ``results/report_audit.json``;
``--check`` recomputes and compares byte-for-byte.  Stdlib only.
"""
from __future__ import annotations

import argparse
import ast
import json
import math
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
DESIGN = json.loads((LANE / "design_gate.json").read_text(encoding="utf-8"))
AUDIT = DESIGN["audit_target"]["commit"]
W47 = DESIGN["audit_target"]["lane"]
OUT = LANE / "results" / "report_audit.json"
DIGIT_UNITS = DESIGN["tolerances"]["report_digit_units"]

CLASSES = ("MATCH", "MISMATCH", "UNSUPPORTED", "CONTRADICTS_CODE")
FLAG_CLASSES_FIRING = (
    "HARD_CODED_TRUE",
    "CONSTANT_STRUCTURE_COUNT",
    "IDENTITY_BY_CONSTRUCTION",
    "SELF_ATTESTED",
)
FLAG_CLASSES = ("RECOMPUTED", "HARD_CODED_FALSE") + FLAG_CLASSES_FIRING


# ---------------------------------------------------------------------------
# Pinned W47 sources
# ---------------------------------------------------------------------------
def _git_show(rel: str) -> str:
    out = subprocess.run(
        ["git", "show", f"{AUDIT}:{W47}/{rel}"],
        cwd=REPO, check=True, capture_output=True, text=True,
    )
    return out.stdout


_CACHE: dict[str, Any] = {}


def src(rel: str) -> str:
    if rel not in _CACHE:
        _CACHE[rel] = _git_show(rel)
    return _CACHE[rel]


def results() -> dict[str, Any]:
    if "results" not in _CACHE:
        _CACHE["results"] = json.loads(src("results.json"))
    return _CACHE["results"]


def lean_status() -> dict[str, Any]:
    if "lean" not in _CACHE:
        _CACHE["lean"] = json.loads(src("lean_status.json"))
    return _CACHE["lean"]


def report_lines() -> list[str]:
    return src("report.md").splitlines()


def jptr(doc: Any, ptr: str) -> Any:
    cur = doc
    for raw in ptr.lstrip("/").split("/"):
        tok = raw.replace("~1", "/").replace("~0", "~")
        cur = cur[int(tok)] if isinstance(cur, list) else cur[tok]
    return cur


def code_line(rel: str, pattern: str) -> tuple[int, re.Match[str]]:
    """Return (1-based line, match) of the first line of a W47 file matching pattern."""
    rx = re.compile(pattern)
    for i, ln in enumerate(src(rel).splitlines(), 1):
        m = rx.search(ln)
        if m:
            return i, m
    raise LookupError(f"pattern not found in {rel}: {pattern}")


# ---------------------------------------------------------------------------
# Independent helpers (no W47 import)
# ---------------------------------------------------------------------------
def _sbench() -> dict[str, float]:
    tree = ast.parse(src("pillar_c1.py"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "S_BENCH" for t in node.targets):
            return ast.literal_eval(node.value)
    raise LookupError("S_BENCH not found")


def portal_lambda_hs() -> tuple[float, str]:
    """lambda_HS the W47 code actually uses: sqrt(4 lambda_S delta_lambda_H) from S_BENCH."""
    text = src("pillar_c1.py").splitlines()
    hits = [i for i, ln in enumerate(text, 1) if "lHS0 = math.sqrt(4.0 * lS0 * dlam)" in ln]
    if len(hits) < 2:
        raise LookupError("portal formula not found twice")
    sb = _sbench()
    val = math.sqrt(4.0 * sb["lambda_S"] * sb["delta_lambda_H"])
    return val, f"pillar_c1.py:{hits[0]},{hits[1]} lHS0 = sqrt(4*lambda_S*delta_lambda_H) with S_BENCH (pillar_c1.py:44)"


_SPECIES = [  # (name, 6Y, 3B, L, su2 doublet, fermion) as declared by W47 pillar_c2.py:287-296
    ("Q", 1, 1, 0, True, True), ("uc", -4, -1, 0, False, True), ("dc", 2, -1, 0, False, True),
    ("L", -3, 0, 1, True, True), ("ec", 6, 0, -1, False, True), ("nuc", 0, 0, -1, False, True),
    ("H", 3, 0, 0, True, False), ("sig", 0, 0, 2, False, False),
]


def independent_scan() -> dict[str, Any]:
    """Re-implementation of W47's signed field-content rules (dim 4..9), for counting only."""
    if "scan" in _CACHE:
        return _CACHE["scan"]
    ops: list[dict[str, int | bool]] = []

    def visit(counts: tuple[int, ...]) -> None:
        nf = sum(abs(c) for c in counts[:6])
        ns = sum(abs(c) for c in counts[6:])
        if (nf == 0 and ns == 0) or nf % 2:
            return
        dim = (3 * nf) // 2 + ns
        if dim < 4 or dim > 9:
            return
        d3b = sum(c * _SPECIES[i][2] for i, c in enumerate(counts))
        if d3b % 3:
            return
        if sum(abs(c) for i, c in enumerate(counts) if _SPECIES[i][4]) % 2:
            return
        if sum(c * _SPECIES[i][1] for i, c in enumerate(counts)):
            return
        if next(c for c in counts if c) < 0:
            return
        db = d3b // 3
        dl = sum(c * _SPECIES[i][3] for i, c in enumerate(counts))
        nsig = counts[7]
        if db or (dl - 2 * nsig) or nsig:
            ops.append({"dim": dim, "post": dim - abs(nsig), "dB": db, "z3": dl % 3 == 0})

    def rec(idx: int, rem: int, counts: tuple[int, ...]) -> None:
        if idx == len(_SPECIES):
            visit(counts)
            return
        w2 = 3 if _SPECIES[idx][5] else 2
        kmax = rem // w2
        for k in range(-kmax, kmax + 1):
            rec(idx + 1, rem - w2 * abs(k), counts + (k,))

    rec(0, 18, ())
    coll = [o for o in ops if o["z3"] and abs(o["dB"]) == 1 and o["post"] == 6]
    res = {
        "total": len(ops),
        "z3_only_dB1_le9": sum(1 for o in ops if o["z3"] and abs(o["dB"]) == 1),
        "collapse_to_dim6_total": len(coll),
        "collapse_to_dim6_by_uv_dim": {str(k): v for k, v in sorted(Counter(o["dim"] for o in coll).items())},
    }
    _CACHE["scan"] = res
    return res


def sigma_vev_lookup() -> tuple[None, str]:
    """Search results.json keys and W47 code for any flavon VEV quantity."""
    keys: list[str] = []

    def walk(o: Any, p: str) -> None:
        if isinstance(o, dict):
            for k, v in o.items():
                keys.append(p + "/" + k)
                walk(v, p + "/" + k)
        elif isinstance(o, list):
            for i, v in enumerate(o):
                walk(v, f"{p}/{i}")

    walk(results(), "")
    rx = re.compile(r"(?i)\b(v_sigma|sigma_vev|vev_sigma|vev_sig|sig_vev|flavon_vev|vev_flavon)\b")
    hits = [k for k in keys if rx.search(k)]
    code_hits = [
        f"{f}:{i}" for f in ("pillar_c1.py", "pillar_c2.py", "rge_core.py")
        for i, ln in enumerate(src(f).splitlines(), 1) if rx.search(ln.split("#")[0])
    ]
    m1, _ = code_line("pillar_c1.py", r'"M_sigma_GeV":\s*3\.0e11')
    m2, _ = code_line("pillar_c2.py", r'"M_sigma_GeV":\s*3\.0e11')
    note = (
        f"no flavon VEV key in results.json ({len(hits)} hits) or code ({len(code_hits)} hits); "
        f"3e11 occurs only as the flavon MASS M_sigma_GeV (pillar_c1.py:{m1}, pillar_c2.py:{m2}; "
        "results.json /C2/option_N2_broken_Z3lep_flavon_seesaw/thermal_leptogenesis_benchmark/M_sigma_GeV)"
    )
    if hits or code_hits:
        raise AssertionError(f"unexpected VEV hits {hits} {code_hits}")
    return None, note


SPECIAL = {
    "portal_lambda_hs": portal_lambda_hs,
    "sigma_vev": sigma_vev_lookup,
    "scan_total": lambda: (float(independent_scan()["total"]), "independent recount (report_audit.independent_scan)"),
    "scan_z3_db1": lambda: (float(independent_scan()["z3_only_dB1_le9"]), "independent recount"),
    "scan_collapse_uv_dim7": lambda: (
        float(independent_scan()["collapse_to_dim6_by_uv_dim"].get("7", 0)),
        "independent recount: Z3lep-only |dB|=1 ops collapsing to post-VEV dim 6 split by UV dim "
        + json.dumps(independent_scan()["collapse_to_dim6_by_uv_dim"], sort_keys=True)
        + "; W47 count_dim7_collapsing_to_eff_dim6_proton = 20 counts UV dim 7 AND 8 (pillar_c2.py:386,445); "
        "W47's own sample entry collapsing_dim7_operators/0 has dim_uv 8",
    ),
}


# ---------------------------------------------------------------------------
# Support resolution
# ---------------------------------------------------------------------------
def resolve(spec: str) -> list[tuple[float | None, str]]:
    """Return candidate (value, reference) pairs for a support spec."""
    if spec.startswith("ANY:"):
        out: list[tuple[float | None, str]] = []
        for part in spec[4:].split("||"):
            out.extend(resolve(part))
        return out
    kind, _, arg = spec.partition(":")
    if kind == "J":
        return [(float(jptr(results(), arg)), "results.json " + arg)]
    if kind == "LEAN":
        return [(float(jptr(lean_status(), arg)), "lean_status.json " + arg)]
    if kind == "R":
        a, b = arg.split(" / ")
        va = float(jptr(results(), a)) if a.startswith("/") else float(a)
        vb = float(jptr(results(), b)) if b.startswith("/") else float(b)
        return [(va / vb, f"ratio results.json {a} / {b}")]
    if kind in ("MAX", "MIN"):
        ptr, field = arg.rsplit(":", 1)
        coll = jptr(results(), ptr)
        vals = [float(jptr(v, "/" + field)) for v in (coll.values() if isinstance(coll, dict) else coll)]
        return [((max if kind == "MAX" else min)(vals), f"{kind.lower()} over results.json {ptr}/*/{field}")]
    if kind in ("MAXIF", "MINIF"):
        ptr, field, cond = arg.rsplit(":", 2)
        vals = [float(v[field]) for v in jptr(results(), ptr) if v[cond] is True]
        return [((max if kind == "MAXIF" else min)(vals), f"{kind[:3].lower()} over results.json {ptr}/*/{field} where {cond}")]
    if kind == "MINLIST":
        lst = [float(x) for x in jptr(results(), arg)]
        return [(min(lst), "min of results.json " + arg)]
    if kind == "LEN":
        return [(float(len(jptr(results(), arg))), "len results.json " + arg)]
    if kind == "COUNTTRUE":
        ptr, field = arg.rsplit(":", 1)
        coll = jptr(results(), ptr)
        return [(float(sum(1 for v in coll if v[field] is True)), f"count {field} True in {ptr}")]
    if kind == "CODE":
        rel, pattern = arg.split(":", 1)
        ln, m = code_line(rel, pattern)
        return [(float(Fraction_eval(m.group(1))), f"{rel}:{ln}")]
    if kind == "SPECIAL":
        v, ref = SPECIAL[arg]()
        return [(v, ref)]
    if kind == "NONE":
        return [(None, arg)]
    raise ValueError(f"unknown spec {spec}")


def Fraction_eval(text: str) -> float:  # noqa: N802 - tiny exact parser for code literals like "28.0 / 79.0"
    from fractions import Fraction

    parts = [p.strip() for p in text.split("/")]
    val = Fraction(parts[0])
    for p in parts[1:]:
        val /= Fraction(p)
    return float(val)


def unit_of(printed: str) -> float:
    mant, _, exp = printed.lower().partition("e")
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return 10.0 ** ((int(exp) if exp else 0) - dec)


# ---------------------------------------------------------------------------
# Declared claims table.  (line, exact substring, printed, scale, support, kind)
# kind: "out" = computed result (fail -> MISMATCH); "in" = value the code uses
# (fail -> CONTRADICTS_CODE); "upper_bound"/"lower_bound" = a printed bound that
# must hold for the extreme support value over every listed architecture.  claimed = float(printed) * scale.
# ---------------------------------------------------------------------------
N1 = "/C1/C1a_N1_benchmark/"
N2 = "/C1/C1a_N2_benchmark/"
N1U = N1 + "unification/"
N2U = N2 + "unification/"
PS = "/C1/C1b_pati_salam/spectra/"
MIX = "/C1/mixed_vs_full_2loop_singlet_audit/"
SM = "/C1/sm_baseline/"
D1 = "/C2/option_N1_unbroken_Z3lep_dirac/benchmark/"
D2 = "/C2/option_N2_broken_Z3lep_flavon_seesaw/thermal_leptogenesis_benchmark/"
OPS = "/C2/option_N2_broken_Z3lep_flavon_seesaw/operator_enumeration/"
U1 = "/C3/C1a_N1/uv_scale_matching/"
U2 = "/C3/C1a_N2/uv_scale_matching/"
MB = "/live_scores_by_uv_baseline/mech_b_sm48_pole_free/"
NC = "/C3/negative_controls/controls/"
FLOOR = "ANY:R:{f} / {mu}||R:1.11e16 / {mu}"


def _floor(spec_floor: str, mu: str) -> str:
    return FLOOR.format(f=spec_floor, mu=mu)


def _ps(name: str) -> str:
    return PS + name + "/"


CLAIMS: list[tuple[int, str, str, float, str, str]] = [
    # --- provenance / process ---
    (9, "`$0` remote cloud / GPU spend", "0", 1.0, "NONE:process claim; no spend record in results.json or W47 code", "out"),
    (9, "`arb` 200-bit precision", "200", 1.0, r"CODE:rge_core.py:ctx\.prec = (\d+)", "in"),
    # --- executive summary ---
    (16, r"$4.73 \times 10^{16}\text{ GeV} \times \sqrt{292/W}$", "4.73e16", 1.0, r'CODE:rge_core.py:ANCHOR_100P5 = Q\("([0-9.e]+)"\)', "in"),
    (16, r"\sqrt{292/W}", "292", 1.0, r"CODE:rge_core.py:BASE_WEIGHT = (\d+)", "in"),
    (22, r"$S(10^7)$", "1e7", 1.0, "J:" + N1 + "portal_params/M_S_GeV", "in"),
    (22, r"$a(10^{12})$", "1e12", 1.0, "J:" + N1 + "axion_fa_GeV", "in"),
    (22, r"$2(Q{+}D)(3.40\times 10^9)$", "3.40e9", 1.0, "J:" + N1U + "M_VL_GeV", "out"),
    (22, r"$\Phi_{1,2}(1,3\times 10^{12})$", "3e12", 1.0, "J:" + N1 + "phi_params/M_Phi2_GeV", "in"),
    (22, r"($W=410$, $41/12$)", "410", 1.0, "J:" + N1 + "species/W", "out"),
    (22, "**`1.447e+16`**", "1.447e16", 1.0, "J:" + N1U + "M_U_GeV", "out"),
    (22, r"$\alpha_U = 0.02841$", "0.02841", 1.0, "J:" + N1U + "alpha_U", "out"),
    (22, r"($\alpha_U = 0.02841$, res $= 0.0$)", "0.0", 1.0, "J:" + N1U + "max_inv_alpha_residual", "out"),
    (22, "`1.049e+16`", "1.049e16", 1.0, "J:" + N1U + "superk_M_X_floor_GeV", "out"),
    (22, r"(and $\ge 1.11\times 10^{16}$)", "1.11e16", 1.0, r"CODE:pillar_c1.py:mu >= sk_floor and mu >= ([0-9.e]+)\)", "in"),
    (22, "**`3.994e+16`**", "3.994e16", 1.0, "J:" + N1 + "species/ceiling_alpha100p5_GeV", "out"),
    (22, "(`2.76x` margin)", "2.76", 1.0, "R:" + N1 + "species/ceiling_alpha100p5_GeV / " + N1U + "M_U_GeV", "out"),
    (22, "**`+0.02061`** / **`+0.05324`**", "0.02061", 1.0, "J:" + N1 + "stress_tests/top_sigma_rows/2/lH_min", "out"),
    (22, "**`+0.05324`**", "0.05324", 1.0, "J:" + N1U + "lH_at_MP", "out"),
    (22, r"$\eta_B = 6.12\times 10^{-10}$, $\Delta N_{\rm eff} = 0.0266", "6.12e-10", 1.0, "J:" + D1 + "eta_B", "out"),
    (22, r"$\Delta N_{\rm eff} = 0.0266 \le 0.17$", "0.0266", 1.0, "J:" + D1 + "Delta_Neff_integrated", "out"),
    (22, r"rel diff $1.2\times 10^{-16}$", "1.2e-16", 1.0, "J:" + U1 + "M_U" + MB + "dual_unit_max_rel_diff", "out"),
    (22, "coupled margin `285.73`", "285.73", 1.0, "J:" + U1 + "M_U" + MB + "dimensionless_M/min_coupled_margin", "out"),
    (22, r"$\Delta = +5.76$", "5.76", 1.0, "J:" + U1 + "M_U" + MB + "delta_min_coupled_margin_from_1loop", "out"),
    (23, r"$2(Q{+}D)(8.98\times 10^8)$", "8.98e8", 1.0, "J:" + N2U + "M_VL_GeV", "out"),
    (23, r"$\sigma(3\times 10^{11})$", "3e11", 1.0, "J:" + N2 + "flavon_params/M_sigma_GeV", "in"),
    (23, r"($W=404$, $101/30$)", "404", 1.0, "J:" + N2 + "species/W", "out"),
    (23, "**`3.311e+16`**", "3.311e16", 1.0, "J:" + N2U + "M_U_GeV", "out"),
    (23, r"$\alpha_U = 0.02884$", "0.02884", 1.0, "J:" + N2U + "alpha_U", "out"),
    (23, r"res $= 5.7\times 10^{-14}$", "5.7e-14", 1.0, "J:" + N2U + "max_inv_alpha_residual", "out"),
    (23, "`1.057e+16`", "1.057e16", 1.0, "J:" + N2U + "superk_M_X_floor_GeV", "out"),
    (23, "**`4.023e+16`**", "4.023e16", 1.0, "J:" + N2 + "species/ceiling_alpha100p5_GeV", "out"),
    (23, "(`1.22x` margin)", "1.22", 1.0, "R:" + N2 + "species/ceiling_alpha100p5_GeV / " + N2U + "M_U_GeV", "out"),
    (23, "**`+0.02061`** / **`+0.05713`**", "0.02061", 1.0, "J:" + N2 + "stress_tests/top_sigma_rows/2/lH_min", "out"),
    (23, "**`+0.05713`**", "0.05713", 1.0, "J:" + N2U + "lH_at_MP", "out"),
    (23, r"Type-I seesaw $\eta_B = 6.12\times 10^{-10}$", "6.12e-10", 1.0, "J:" + D2 + "eta_B", "out"),
    (23, r"$m_{\beta\beta} \in [0.20, 5.09]\text{ meV}$", "0.20", 1e-3, "J:" + D2 + "m_beta_beta_range_eV/0", "out"),
    (23, r"[0.20, 5.09]\text{ meV}", "5.09", 1e-3, "J:" + D2 + "m_beta_beta_range_eV/1", "out"),
    (23, r"rel diff $1.8\times 10^{-16}$", "1.8e-16", 1.0, "J:" + U2 + "M_U" + MB + "dual_unit_max_rel_diff", "out"),
    (23, "coupled margin `280.80`", "280.80", 1.0, "J:" + U2 + "M_U" + MB + "dimensionless_M/min_coupled_margin", "out"),
    (23, r"$\Delta = +0.83$", "0.83", 1.0, "J:" + U2 + "M_U" + MB + "delta_min_coupled_margin_from_1loop", "out"),
    (24, r"$W = 416\text{–}580$", "416", 1.0, "MIN:" + PS[:-1] + ":species/W", "out"),
    (24, r"$W = 416\text{–}580$", "580", 1.0, "MAX:" + PS[:-1] + ":species/W", "out"),
    (24, "`8.05e+14` to `8.54e+16`", "8.05e14", 1.0, "MIN:" + PS[:-1] + ":M_U_GeV", "out"),
    (24, "`8.05e+14` to `8.54e+16`", "8.54e16", 1.0, "MAX:" + PS[:-1] + ":M_U_GeV", "out"),
    (24, r"$\lambda_{\Delta,\Phi\Delta}\ge 0.05$", "0.05", 1.0, "J:" + _ps("PS1_W46_10R_126C") + "scalar_quartic_grid/2/lDel0", "out"),
    (24, "(`0/7` realistic", "7", 1.0, "LEN:" + PS[:-1], "out"),
    # --- section 2.1 ---
    (35, r"$M_S = 10^7\text{ GeV}$, $\lambda_{HS} = 0.06$", "1e7", 1.0, "J:" + N1 + "portal_params/M_S_GeV", "in"),
    (35, r"$\lambda_{HS} = 0.06$", "0.06", 1.0, "SPECIAL:portal_lambda_hs", "in"),
    (35, r"$\lambda_S = 0.04$, $\Delta\lambda_H = 0.05$)", "0.04", 1.0, "J:" + N1 + "portal_params/lambda_S", "in"),
    (35, r"$\Delta\lambda_H = 0.05$)", "0.05", 1.0, "J:" + N1 + "portal_params/delta_lambda_H", "in"),
    (35, "$\\lambda_H(M_P) = 0.048136308784$", "0.048136308784", 1.0, "J:" + MIX + "mixed_order_lH_MP", "out"),
    (35, "$\\lambda_H(M_P) = 0.048134329142$", "0.048134329142", 1.0, "J:" + MIX + "full_2loop_lH_MP", "out"),
    (35, r"$\Delta\lambda_H = -1.98\times 10^{-6}$", "-1.98e-6", 1.0, "J:" + MIX + "delta_lH_MP", "out"),
    (35, r"$\Delta\lambda_{HS} = +3.63\times 10^{-4}$", "3.63e-4", 1.0, "J:" + MIX + "delta_lHS_MP", "out"),
    (35, r"$\Delta\lambda_S = -7.86\times 10^{-6}$", "-7.86e-6", 1.0, "J:" + MIX + "delta_lS_MP", "out"),
    (35, r"$\mu_0 = 3.408\times 10^{10}\text{ GeV}$", "3.408e10", 1.0, "J:" + SM + "0/first_quartic_zero_GeV", "out"),
    (35, r"$\lambda_H(M_P) = -0.01099$ central", "-0.01099", 1.0, "J:" + SM + "0/lH_at_MP", "out"),
    (35, r"$-0.01480$ at $+2\sigma\ m_t$", "-0.01480", 1.0, "J:" + SM + "2/lH_at_MP", "out"),
    # --- section 2.2 ---
    (38, "over 11 degenerate vector-like combinations", "11", 1.0, "LEN:/C1/C1a_vl_scan", "out"),
    (38, r"plus 6 split $1Q + 1D$ mass points", "6", 1.0, "LEN:/C1/C1a_split_QD_scan", "out"),
    (39, r"$M_U = 1.26\times 10^{15}\text{ GeV}$", "1.26e15", 1.0, "J:/C1/C1a_vl_scan/Q/unification/M_U_GeV", "out"),
    (39, r"($9\times$ below the Super-K floor)", "9", 1.0,
     _floor("/C1/C1a_vl_scan/Q/unification/superk_M_X_floor_GeV", "/C1/C1a_vl_scan/Q/unification/M_U_GeV"), "out"),
    (40, r"$M_Q$ down to $10^4\text{ GeV}$", "1e4", 1.0, "J:/C1/C1a_split_QD_scan/0/M_Q_GeV", "in"),
    (40, r"$M_U \le 8.32\times 10^{15}\text{ GeV}$", "8.32e15", 1.0, "J:/C1/C1a_split_QD_scan/0/M_U_GeV", "out"),
    (40, r"(or $8.44\times 10^{15}\text{ GeV}$ with $2\Phi$)", "8.44e15", 1.0, "J:/C1/C1a_split_QD_scan/1/M_U_GeV", "out"),
    (40, r"$1.04\text{–}1.11\times 10^{16}\text{ GeV}$", "1.04e16", 1.0, "MAX:/C1/C1a_split_QD_scan:superk_floor_GeV", "out"),
    (41, r"$\Delta b^{(1)} = (\tfrac{4}{5}, 4, 4)$", "0.8", 1.0, "J:" + N1 + "db_1loop/0", "out"),
    (41, r"$\Delta b^{(1)} = (\tfrac{4}{5}, 4, 4)$", "4", 1.0, "J:" + N1 + "db_1loop/1", "out"),
    (41, r"$\Delta b^{(1)} = (\tfrac{4}{5}, 4, 4)$", "4", 1.0, "J:" + N1 + "db_1loop/2", "out"),
    (41, r"($b_3^{\rm tot} = -3 < 0$)", "-3", 1.0, r"CODE:lean/DesertComplete.lean:\(-\(7 : Rat\) \+ 4 = (-\d+)\)", "out"),
    (41, r"$4.73256\times 10^{16}\sqrt{292/W}\text{ GeV}$", "4.73256e16", 1.0, r'CODE:rge_core.py:ANCHOR_100P5 = Q\("([0-9.e]+)"\)', "in"),
    (43, r"($M_S = 10^7\text{ GeV}$, $\Delta\lambda_H = 0.05$", "1e7", 1.0, "J:" + N1 + "portal_params/M_S_GeV", "in"),
    (43, r"$\Delta\lambda_H = 0.05$, $\lambda_{HS}", "0.05", 1.0, "J:" + N1 + "portal_params/delta_lambda_H", "in"),
    (43, r"$\lambda_{HS} = 0.06$", "0.06", 1.0, "SPECIAL:portal_lambda_hs", "in"),
    (43, r"$\lambda_S = 0.04$), QCD axion", "0.04", 1.0, "J:" + N1 + "portal_params/lambda_S", "in"),
    (43, r"($M_a = 10^{12}\text{ GeV}$)", "1e12", 1.0, "J:" + N1 + "axion_fa_GeV", "in"),
    (44, r"$W = 410$, $c_W = 41/12$", "410", 1.0, "J:" + N1 + "species/W", "out"),
    (45, r"$M_{\rm VL} = 3.4024\times 10^9\text{ GeV}$", "3.4024e9", 1.0, "J:" + N1U + "M_VL_GeV", "out"),
    (45, r"$M_U = 1.4471\times 10^{16}\text{ GeV}$", "1.4471e16", 1.0, "J:" + N1U + "M_U_GeV", "out"),
    (45, r"$\alpha_U = 0.028406$", "0.028406", 1.0, "J:" + N1U + "alpha_U", "out"),
    (45, r"$\alpha_U^{-1} = 35.2040$", "35.2040", 1.0, "J:" + N1U + "alpha_U_inv", "out"),
    (45, "residual `0.00e+00`", "0.00e0", 1.0, "J:" + N1U + "max_inv_alpha_residual", "out"),
    (45, r"relative drift $8.53\times 10^{-14}$", "8.53e-14", 1.0, "J:" + N1 + "rtol_1e10_vs_1e12_MU_rel_diff", "out"),
    (46, r"$M_X^{\rm SK}(\alpha_U) = 1.0489\times 10^{16}\text{ GeV}$", "1.0489e16", 1.0, "J:" + N1U + "superk_M_X_floor_GeV", "out"),
    (46, r"$\tau_p \approx 8.70\times 10^{34}\text{ yr}$", "8.70e34", 1.0, "J:" + N1U + "tau_p_if_MX_eq_MU_yr", "out"),
    (46, "sits `2.76x` below", "2.76", 1.0, "R:" + N1 + "species/ceiling_alpha100p5_GeV / " + N1U + "M_U_GeV", "out"),
    (46, r"ceiling $3.9939\times 10^{16}\text{ GeV}$", "3.9939e16", 1.0, "J:" + N1 + "species/ceiling_alpha100p5_GeV", "out"),
    (46, "`22.9x` below", "22.9", 1.0, "R:" + N1 + "species/ceiling_alpha20p5_GeV / " + N1U + "M_U_GeV", "out"),
    (46, r"ceiling $3.3101\times 10^{17}\text{ GeV}$", "3.3101e17", 1.0, "J:" + N1 + "species/ceiling_alpha20p5_GeV", "out"),
    (47, r"$\lambda_H^{\min} = +0.02321$ (central)", "0.02321", 1.0, "J:" + N1U + "lH_min_central", "out"),
    (47, r"$+0.02061$ ($+2\sigma\ m_t = 173.15\text{ GeV}$)", "0.02061", 1.0, "J:" + N1 + "stress_tests/top_sigma_rows/2/lH_min", "out"),
    (47, r"$+2\sigma\ m_t = 173.15\text{ GeV}$", "173.15", 1.0, "J:" + N1 + "stress_tests/top_sigma_rows/2/mt_GeV", "in"),
    (47, r"$\lambda_H(M_P) = +0.05324$ (central)", "0.05324", 1.0, "J:" + N1U + "lH_at_MP", "out"),
    (47, r"$+0.04843$ ($+2\sigma$)", "0.04843", 1.0, "J:" + N1 + "stress_tests/top_sigma_rows/2/lH_MP", "out"),
    (47, r"$\lambda_S^{\min} = 0.04$", "0.04", 1.0, "MIN:" + N1 + "stress_tests/top_sigma_rows:lS_min", "out"),
    (47, r"$\max\alpha = 0.1080 < 1$", "0.1080", 1.0, "MAX:" + N1 + "stress_tests/top_sigma_rows:max_alpha", "out"),
    (47, r"$\max|\lambda| = 0.1262 \ll 4\pi$", "0.1262", 1.0, "MAX:" + N1 + "stress_tests/top_sigma_rows:max_quart", "out"),
    (48, r"$W = 404$, $c_W = 101/30$", "404", 1.0, "J:" + N2 + "species/W", "out"),
    (49, r"$M_{\rm VL} = 8.9836\times 10^8\text{ GeV}$", "8.9836e8", 1.0, "J:" + N2U + "M_VL_GeV", "out"),
    (49, r"$M_U = 3.3105\times 10^{16}\text{ GeV}$", "3.3105e16", 1.0, "J:" + N2U + "M_U_GeV", "out"),
    (49, r"$\alpha_U = 0.028841$", "0.028841", 1.0, "J:" + N2U + "alpha_U", "out"),
    (49, r"$\alpha_U^{-1} = 34.6725$", "34.6725", 1.0, "J:" + N2U + "alpha_U_inv", "out"),
    (49, r"residual $5.68\times 10^{-14}$", "5.68e-14", 1.0, "J:" + N2U + "max_inv_alpha_residual", "out"),
    (49, r"drift $1.14\times 10^{-13}$", "1.14e-13", 1.0, "J:" + N2 + "rtol_1e10_vs_1e12_MU_rel_diff", "out"),
    (50, r"$M_X^{\rm SK} = 1.0569\times 10^{16}\text{ GeV}$", "1.0569e16", 1.0, "J:" + N2U + "superk_M_X_floor_GeV", "out"),
    (50, r"$\tau_p \approx 2.31\times 10^{36}\text{ yr}$", "2.31e36", 1.0, "J:" + N2U + "tau_p_if_MX_eq_MU_yr", "out"),
    (50, r"ceiling $4.0234\times 10^{16}\text{ GeV}$", "4.0234e16", 1.0, "J:" + N2 + "species/ceiling_alpha100p5_GeV", "out"),
    (50, "(`1.22x` headroom)", "1.22", 1.0, "R:" + N2 + "species/ceiling_alpha100p5_GeV / " + N2U + "M_U_GeV", "out"),
    (50, r"ceiling $3.3346\times 10^{17}\text{ GeV}$", "3.3346e17", 1.0, "J:" + N2 + "species/ceiling_alpha20p5_GeV", "out"),
    (51, r"$\lambda_H^{\min} = +0.02321$ (central)", "0.02321", 1.0, "J:" + N2U + "lH_min_central", "out"),
    (51, r"$+0.02061$ ($+2\sigma$), $\lambda_H(M_P)", "0.02061", 1.0, "J:" + N2 + "stress_tests/top_sigma_rows/2/lH_min", "out"),
    (51, r"$\lambda_H(M_P) = +0.05713$ (central)", "0.05713", 1.0, "J:" + N2U + "lH_at_MP", "out"),
    (51, r"$+0.05232$ ($+2\sigma$)", "0.05232", 1.0, "J:" + N2 + "stress_tests/top_sigma_rows/2/lH_MP", "out"),
    (51, r"$\max\alpha = 0.1080$", "0.1080", 1.0, "MAX:" + N2 + "stress_tests/top_sigma_rows:max_alpha", "out"),
    (51, r"$\max|\lambda| = 0.1262$", "0.1262", 1.0, "MAX:" + N2 + "stress_tests/top_sigma_rows:max_quart", "out"),
    (53, "(`0/7` Realistic Spectra Pass)", "7", 1.0, "LEN:" + PS[:-1], "out"),
    (54, "across seven canonical scalar spectra", "7", 1.0, "LEN:" + PS[:-1], "out"),
]

# Pati-Salam table rows (lines 58-64): W, M_PS, M_U, ceiling, lambda_H central / +2 sigma.
_PS_ROWS = [
    (58, "PS1_W46_10R_126C", "580", "7.99e+09", "6.73e+16", "3.36e+16", "+0.0028", "-0.0006"),
    (59, "PS2a_min_PhiR_DelR", "460", "9.61e+10", "1.12e+16", "3.77e+16", "-0.0017", "-0.0053"),
    (60, "PS2b_PhiC_DelR", "464", "1.51e+11", "7.42e+15", "3.75e+16", "-0.0024", "-0.0060"),
    (61, "PS2c_PhiC_DelR_Sig15", "479", "1.00e+10", "8.54e+16", "3.70e+16", "+0.0023", "-0.0011"),
    (62, "PS2d_LR_PhiC_DelR_DelL", "524", "4.34e+13", "8.05e+14", "3.53e+16", "-0.0084", "-0.0121"),
    (63, "PS3_PhiR_ChiR", "416", "3.66e+13", "1.23e+15", "3.97e+16", "-0.0082", "-0.0120"),
    (64, "PS3b_PhiC_ChiR_Sig15", "435", "3.61e+13", "1.64e+15", "3.88e+16", "-0.0082", "-0.0120"),
]
for _ln, _nm, _w, _mps, _mu, _ce, _lc, _lp in _PS_ROWS:
    _p = _ps(_nm)
    CLAIMS += [
        (_ln, f"| {_w} |", _w, 1.0, "J:" + _p + "species/W", "out"),
        (_ln, f"`{_mps}`", _mps, 1.0, "J:" + _p + "M_PS_GeV", "out"),
        (_ln, f"`{_mu}`", _mu, 1.0, "J:" + _p + "M_U_GeV", "out"),
        (_ln, f"`{_ce}`", _ce, 1.0, "J:" + _p + "species/ceiling_alpha100p5_GeV", "out"),
        (_ln, f"`{_lc}` /", _lc, 1.0, "J:" + _p + "lH_below_MPS_central", "out"),
        (_ln, f"/ `{_lp}`", _lp, 1.0, "J:" + _p + "lH_below_MPS_plus2sigma", "out"),
    ]
CLAIMS += [
    (58, "breaches tightened ceiling `2.0x`", "2.0", 1.0,
     "R:" + _ps("PS1_W46_10R_126C") + "M_U_GeV / " + _ps("PS1_W46_10R_126C") + "species/ceiling_alpha100p5_GeV", "out"),
    (58, r"$\Delta_R$ Landau pole for $\lambda_{\Delta,\Phi\Delta}\ge 0.05$", "0.05", 1.0,
     "J:" + _ps("PS1_W46_10R_126C") + "scalar_quartic_grid/2/lDel0", "out"),
    (59, r"($1.69\times 10^{18}\text{ GeV}$)", "1.69e18", 1.0,
     "J:" + _ps("PS2a_min_PhiR_DelR") + "auxiliary_S_diagnostic/reached_GeV", "out"),
    (60, "(`9.26e+15` / `1.11e+16`)", "9.26e15", 1.0, "J:" + _ps("PS2b_PhiC_DelR") + "superk_M_X_floor_GeV", "out"),
    (61, "Breaches tightened ceiling `2.3x`", "2.3", 1.0,
     "R:" + _ps("PS2c_PhiC_DelR_Sig15") + "M_U_GeV / " + _ps("PS2c_PhiC_DelR_Sig15") + "species/ceiling_alpha100p5_GeV", "out"),
    (62, "$M_U$ `12x` below Super-K", "12", 1.0,
     _floor(_ps("PS2d_LR_PhiC_DelR_DelL") + "superk_M_X_floor_GeV", _ps("PS2d_LR_PhiC_DelR_DelL") + "M_U_GeV"), "out"),
    (63, "$M_U$ `9x` below Super-K", "9", 1.0,
     _floor(_ps("PS3_PhiR_ChiR") + "superk_M_X_floor_GeV", _ps("PS3_PhiR_ChiR") + "M_U_GeV"), "out"),
    (64, "$M_U$ `7x` below Super-K", "7", 1.0,
     _floor(_ps("PS3b_PhiC_ChiR_Sig15") + "superk_M_X_floor_GeV", _ps("PS3b_PhiC_ChiR_Sig15") + "M_U_GeV"), "out"),
    (67, r"$M_U = 1.45\times 10^{16}\text{ GeV}$", "1.45e16", 1.0, "J:" + N1U + "M_U_GeV", "out"),
    (67, r"($\min = +0.0206$ at $+2\sigma$)", "0.0206", 1.0, "J:" + N1 + "stress_tests/top_sigma_rows/2/lH_min", "out"),
    (67, r"$S$ at $10^7\text{ GeV}$", "1e7", 1.0, "J:" + N1 + "portal_params/M_S_GeV", "in"),
    # --- section 3 ---
    (73, r"$M_{\Phi_1} = 10^{12}\text{ GeV}$ ($g_2", "1e12", 1.0, "J:" + D1 + "M_Phi1_GeV", "in"),
    (73, r"$g_2 = 0.5808$", "0.5808", 1.0, "J:/coupled_C1_to_C2_running_couplings_at_MPhi1/g2_MPhi1", "out"),
    (73, r"$g_Y = 0.4186$", "0.4186", 1.0, "J:/coupled_C1_to_C2_running_couplings_at_MPhi1/gY_MPhi1", "out"),
    (76, r"$\mu_1 = 7.59\times 10^6\text{ GeV}$", "7.59e6", 1.0, "J:" + D1 + "soft_mixing_mu1_GeV", "out"),
    (76, r"$\langle\Phi_1\rangle = 1.00\times 10^{-8}\text{ GeV}$", "1.00e-8", 1.0, "J:" + D1 + "induced_vev_Phi1_GeV", "out"),
    (76, r"$y_\nu^{\rm eff} = 2.88\times 10^{-13}$", "2.88e-13", 1.0, "J:" + D1 + "y_nu_eff_dim4", "out"),
    (76, r"$(0.001, 0.00867, 0.05011)\text{ eV}$", "0.001", 1.0, "J:" + D1 + "dirac_neutrino_masses_eV/0", "in"),
    (76, r"$(0.001, 0.00867, 0.05011)\text{ eV}$", "0.00867", 1.0, "J:" + D1 + "dirac_neutrino_masses_eV/1", "out"),
    (76, r"$(0.001, 0.00867, 0.05011)\text{ eV}$", "0.05011", 1.0, "J:" + D1 + "dirac_neutrino_masses_eV/2", "out"),
    (76, r"($\sum m_\nu = 0.0598\text{ eV}$)", "0.0598", 1.0, "J:" + D1 + "sum_m_nu_eV", "out"),
    (78, r"relative difference $4.33\times 10^{-10}$", "4.33e-10", 1.0, "J:/C2/option_N1_unbroken_Z3lep_dirac/benchmark/ode_rtol_1e10_vs_1e12_rel_diff", "out"),
    (78, r"washout with $g_* = 171.75$)", "171.75", 1.0, "J:" + D1 + "gstar_at_M1", "in"),
    (78, r"at $M_{\Phi_1} = 10^{12}\text{ GeV}$, $M_{\Phi_2}", "1e12", 1.0, "J:" + D1 + "M_Phi1_GeV", "in"),
    (78, r"$M_{\Phi_2} = 3\times 10^{12}\text{ GeV}$", "3e12", 1.0, "J:" + D1 + "M_Phi2_GeV", "in"),
    (78, r"$y_{\nu 1} = 0.005$", "0.005", 1.0, "J:" + D1 + "y_nu1", "in"),
    (78, r"$y_{u1} = 0.04$", "0.04", 1.0, "J:" + D1 + "y_u1", "in"),
    (78, r"$y_{\nu 2} = y_{u2} = 0.08$", "0.08", 1.0, "J:" + D1 + "y_nu2", "in"),
    (78, r"$y_{\nu 2} = y_{u2} = 0.08$", "0.08", 1.0, "J:" + D1 + "y_u2", "in"),
    (78, r"$\sin\delta = 0.2025$", "0.2025", 1.0, "J:" + D1 + "sin_delta", "out"),
    (79, r"$\varepsilon_\nu = -\varepsilon_u = +8.017\times 10^{-7}$", "8.017e-7", 1.0, "J:" + D1 + "eps_nu", "out"),
    (79, r"($\varepsilon_\nu + \varepsilon_u = 0$)", "0", 1.0, "J:" + D1 + "cpt_sum_eps", "out"),
    (79, r"$K_{\rm decay} = 53.87$", "53.87", 1.0, "J:" + D1 + "K_decay", "out"),
    (79, r"$B_\nu = 0.00518$", "0.00518", 1.0, "J:" + D1 + "B_nu", "out"),
    (80, r"Y_{\Delta\nu_R}(\infty) = 2.453\times 10^{-10}", "2.453e-10", 1.0, "J:" + D1 + "Y_Delta_nuR_final", "out"),
    (80, r"Y_B = 8.694\times 10^{-11}", "8.694e-11", 1.0, "J:" + D1 + "Y_B_final", "out"),
    (80, r"**$\eta_B = 6.120\times 10^{-10}$**", "6.120e-10", 1.0, "J:" + D1 + "eta_B", "out"),
    (81, r"freeze-in fraction $0.3565$", "0.3565", 1.0, "J:" + D1 + "nu_R_thermalization_fraction", "out"),
    (81, r"**$\Delta N_{\rm eff} = 0.0266 \le 0.17$**", "0.0266", 1.0, "J:" + D1 + "Delta_Neff_integrated", "out"),
    (81, r"**$\Delta N_{\rm eff} = 0.0266 \le 0.17$**", "0.17", 1.0, r"CODE:pillar_c2.py:^DELTA_NEFF_MAX = ([0-9.]+)", "in"),
    (81, r"cap at $g_* = 171.75$ is $0.0746 \le 0.17$", "0.0746", 1.0, "J:" + D1 + "Delta_Neff_full_thermal_cap_g171", "out"),
    (81, r"$\Gamma_{\rm LR}/H(T_{\rm EW}) = 4.48\times 10^{-12} \ll 1$", "4.48e-12", 1.0, "J:" + D1 + "Gamma_LR_over_H_at_TEW", "out"),
    (81, "Eight of twelve points", "8", 1.0, "J:/C2/option_N1_unbroken_Z3lep_dirac/viable_corridor_points", "out"),
    (81, "Eight of twelve points", "12", 1.0, "LEN:/C2/option_N1_unbroken_Z3lep_dirac/corridor_scan", "out"),
    (81, r"$\Delta N_{\rm eff} \in [0.0051, 0.0624]$", "0.0051", 1.0, "MINIF:/C2/option_N1_unbroken_Z3lep_dirac/corridor_scan:Delta_Neff:viable_for_some_phase", "out"),
    (81, r"$\Delta N_{\rm eff} \in [0.0051, 0.0624]$", "0.0624", 1.0, "MAXIF:/C2/option_N1_unbroken_Z3lep_dirac/corridor_scan:Delta_Neff:viable_for_some_phase", "out"),
    (84, r"at $\langle\sigma\rangle = 3\times 10^{11}\text{ GeV}$", "3e11", 1.0, "SPECIAL:sigma_vev", "in"),
    (84, "all **631** SM48", "631", 1.0, "J:" + OPS + "total_gauge_invariant_ops_enumerated_dim4_to_9", "out"),
    (84, "all **631** SM48", "631", 1.0, "SPECIAL:scan_total", "out"),
    (85, r"forbidding **all 0** $\Delta B = \pm 1$", "0", 1.0, "J:" + OPS + "regime_1_INV1_full_U1BL_x_Z3lep/count_dB1_dim6_proton_decay", "out"),
    (85, r"**all 0** $\Delta B = \pm 2$", "0", 1.0, "J:" + OPS + "regime_1_INV1_full_U1BL_x_Z3lep/count_dB2_dim9_nnbar_oscillation", "out"),
    (85, r"$\Delta B = -3$ at **dim-15**", "-3", 1.0, "J:" + OPS + "regime_1_INV1_full_U1BL_x_Z3lep/first_allowed_dB_nonzero_witnesses/dim15_with_nuR/dB", "out"),
    (85, "at **dim-15**", "15", 1.0, "J:" + OPS + "regime_1_INV1_full_U1BL_x_Z3lep/first_allowed_dB_nonzero_witnesses/dim15_with_nuR/post_vev_dim", "out"),
    (85, "(UV dim 16)", "16", 1.0, "J:" + OPS + "regime_1_INV1_full_U1BL_x_Z3lep/first_allowed_dB_nonzero_witnesses/dim15_with_nuR/uv_dim", "out"),
    (85, "**dim-16** `((uc dc dc)^3 L^dag H^dag)`", "16", 1.0, "J:" + OPS + "regime_1_INV1_full_U1BL_x_Z3lep/first_allowed_dB_nonzero_witnesses/dim16_SM_only_no_nuR/post_vev_dim", "out"),
    (85, "(UV dim 17,", "17", 1.0, "J:" + OPS + "regime_1_INV1_full_U1BL_x_Z3lep/first_allowed_dB_nonzero_witnesses/dim16_SM_only_no_nuR/uv_dim", "out"),
    (85, r"$\sigma^3$ term ($\Delta L = 6$)", "6", 1.0, "J:" + OPS + "regime_1_INV1_full_U1BL_x_Z3lep/majoron_gapping_operator/dL", "out"),
    (86, "Twenty dim-7 operators", "20", 1.0, "SPECIAL:scan_collapse_uv_dim7", "out"),
    (86, r"(86 $\Delta B = \pm 1$ operators through dim 9)", "86", 1.0, "ANY:J:" + OPS + "regime_2_Z3lep_only_no_U1BL/count_dB1_le_9||SPECIAL:scan_z3_db1", "out"),
    (86, "admits all 6 standard dim-6", "6", 1.0, "J:" + OPS + "regime_3_U1BL_only_no_Z3lep/count_dim6_proton_decay_allowed", "out"),
    (87, r"$M_R = (2\times 10^{11}", "2e11", 1.0, "J:" + D2 + "M_R_GeV/0", "in"),
    (87, r"8\times 10^{11}", "8e11", 1.0, "J:" + D2 + "M_R_GeV/1", "in"),
    (87, r"3\times 10^{12})\text{ GeV}$", "3e12", 1.0, "J:" + D2 + "M_R_GeV/2", "in"),
    (87, r"$(0.002, 0.00884, 0.05014)\text{ eV}$", "0.002", 1.0, "J:" + D2 + "light_neutrino_masses_eV/0", "in"),
    (87, r"$(0.002, 0.00884, 0.05014)\text{ eV}$", "0.00884", 1.0, "J:" + D2 + "light_neutrino_masses_eV/1", "out"),
    (87, r"$(0.002, 0.00884, 0.05014)\text{ eV}$", "0.05014", 1.0, "J:" + D2 + "light_neutrino_masses_eV/2", "out"),
    (87, r"($\sum m_\nu = 0.0610\text{ eV}$", "0.0610", 1.0, "J:" + D2 + "sum_m_nu_eV", "out"),
    (87, r"reconstruction error $2.10\times 10^{-16}$", "2.10e-16", 1.0, "J:" + D2 + "seesaw_matrix_rel_err", "out"),
    (87, r"($g_* = 171.75$, $\varepsilon_{N_1}", "171.75", 1.0, "J:" + D2 + "gstar_at_M1", "in"),
    (87, r"$\varepsilon_{N_1} = -5.546\times 10^{-6}$", "-5.546e-6", 1.0, "J:" + D2 + "eps_N1", "out"),
    (87, r"$K_1 = 9.641$", "9.641", 1.0, "J:" + D2 + "K_1", "out"),
    (87, r"`rtol` diff $2.00\times 10^{-13}$", "2.00e-13", 1.0, "J:" + D2 + "ode_rtol_1e10_vs_1e12_rel_diff", "out"),
    (87, r"**$\eta_B = 6.120\times 10^{-10}$**", "6.120e-10", 1.0, "J:" + D2 + "eta_B", "out"),
    (87, r"$\Delta N_{\rm eff} = 0$, and Majorana", "0", 1.0, "J:" + D2 + "Delta_Neff_contribution", "out"),
    (87, r"**$m_{\beta\beta} \in [0.20, 5.09]\text{ meV}$**", "0.20", 1e-3, "J:" + D2 + "m_beta_beta_range_eV/0", "out"),
    (87, r"**$m_{\beta\beta} \in [0.20, 5.09]\text{ meV}$**", "5.09", 1e-3, "J:" + D2 + "m_beta_beta_range_eV/1", "out"),
    (89, r"N1 predicts $m_{\beta\beta} = 0$", "0", 1.0, "J:/C2/experimental_fork_comparison/N1_m_beta_beta_eV", "out"),
    (89, r"$\Delta N_{\rm eff} = 0.027$ (within CMB-S4 reach)", "0.027", 1.0, "J:/C2/experimental_fork_comparison/N1_Delta_Neff", "out"),
    (89, r"N2 predicts $m_{\beta\beta} \in [0.20, 5.09]\text{ meV}$", "0.20", 1e-3, "J:/C2/experimental_fork_comparison/N2_m_beta_beta_range_eV/0", "out"),
    (89, r"N2 predicts $m_{\beta\beta} \in [0.20, 5.09]\text{ meV}$", "5.09", 1e-3, "J:/C2/experimental_fork_comparison/N2_m_beta_beta_range_eV/1", "out"),
    (89, r"and $\Delta N_{\rm eff} = 0$.", "0", 1.0, "J:/C2/experimental_fork_comparison/N2_Delta_Neff", "out"),
]

# Section 4 table (lines 99-102).
_C3_ROWS = [
    (99, U1 + "M_U", "1.45\\times 10^{16}", "1.45e16", "/C3/C1a_N1/M_U_GeV",
     ("+5.761", "-0.714", "+0.108", "+7.32e-6", "-2.83e-5"), "285.733", "108.133", "+5.761", "1.23e-16"),
    (100, U1 + "Lambda_SMG", "3.29\\times 10^{15}", "3.29e15", U1 + "Lambda_SMG/M_eff_GeV",
     ("+111.45", "-13.82", "+2.083", "+7.32e-6", "-2.83e-5"), "391.426", "108.133", "+111.45", "1.32e-16"),
    (101, U2 + "M_U", "3.31\\times 10^{16}", "3.31e16", "/C3/C1a_N2/M_U_GeV",
     ("+0.825", "-0.225", "+0.018", "+1.78e-6", "-3.83e-5"), "280.797", "108.133", "+0.825", "1.77e-16"),
    (102, U2 + "Lambda_SMG", "3.29\\times 10^{15}", "3.29e15", U2 + "Lambda_SMG/M_eff_GeV",
     ("+83.56", "-22.79", "+1.850", "+1.78e-6", "-3.83e-5"), "363.534", "108.133", "+83.56", "1.52e-16"),
]
for _ln, _base, _mtxt, _mprint, _mptr, _shifts, _cm, _sm, _d, _dual in _C3_ROWS:
    CLAIMS.append((_ln, _mtxt, _mprint, 1.0, "J:" + _mptr, "out"))
    _tuple_text = "`(" + ", ".join(_shifts) + ")`"
    for _key, _val in zip(("g_2", "f_2", "c_4psi", "c_hpsi", "beta"), _shifts):
        CLAIMS.append((_ln, _tuple_text, _val.lstrip("+"), 1.0, "J:" + _base + "/total_1loop_shift_hat/" + _key, "out"))
    CLAIMS += [
        (_ln, f"`{_cm}` / `{_sm}`", _cm, 1.0, "J:" + _base + MB.rstrip("/") + "/dimensionless_M/min_coupled_margin", "out"),
        (_ln, f"`{_cm}` / `{_sm}`", _sm, 1.0, "J:" + _base + MB.rstrip("/") + "/dimensionless_M/min_single_channel_margin", "out"),
        (_ln, f"**`{_d}`**", _d.lstrip("+"), 1.0, "J:" + _base + MB.rstrip("/") + "/delta_min_coupled_margin_from_1loop", "out"),
        (_ln, f"`{_dual}`", _dual, 1.0, "J:" + _base + MB.rstrip("/") + "/dual_unit_max_rel_diff", "out"),
    ]
CLAIMS += [
    (103, "All 4 rungs (`C1a-N1`)", "4", 1.0, "LEN:/C3/C1a_N1/sequential_desert_rungs", "out"),
    (103, "& 7 rungs (`C1a-N2`)", "7", 1.0, "LEN:/C3/C1a_N2/sequential_desert_rungs", "out"),
    (103, "(`min_coupled >= 285.9`)", "285.9", 1.0,
     "ANY:MIN:/C3/C1a_N1/sequential_desert_rungs:min_coupled_margin||MIN:/C3/C1a_N2/sequential_desert_rungs:min_coupled_margin",
     "lower_bound"),
    (103, "`<= 1.44e-15`", "1.44e-15", 1.0,
     "ANY:MAX:/C3/C1a_N1/sequential_desert_rungs:dual_unit_max_rel_diff||MAX:/C3/C1a_N2/sequential_desert_rungs:dual_unit_max_rel_diff",
     "upper_bound"),
    (105, "(6 missing keys)", "6", 1.0, "LEN:" + NC + "scale_only_missing_keys/validation_errors", "out"),
    (114, "(`0` imports", "0", 1.0, "LEAN:/import_statements", "out"),
    (114, "`22` theorems", "22", 1.0, "LEAN:/theorems", "out"),
    (114, "`0` `sorry`", "0", 1.0, "LEAN:/sorry", "out"),
    (114, "`0` warnings", "0", 1.0, "LEAN:/warnings", "out"),
    (114, "`22/22` live adversarial mutations", "22", 1.0, "LEAN:/mutations_killed", "out"),
    (115, "`AnomalyCancellation/Basic.lean` 27 decls", "27", 1.0, "J:/gigalean_readonly_crosschecks/physlib_anomaly_cancellation/decl_count", "out"),
    (115, "`Representations.lean` 4 decls", "4", 1.0, "J:/gigalean_readonly_crosschecks/physlib_representations/decl_count", "out"),
    (115, "InstantonSafe.lean` 30 decls", "30", 1.0, "J:/gigalean_readonly_crosschecks/w42_inv1_instanton_safe/decl_count", "out"),
    (119, r"at $m_{\rm IR}/M = 10^{-6}$", "1e-6", 1.0, r'CODE:pillar_c3.py:^EPS_STR = "([0-9/]+)"', "in"),
    (119, r"contributes $\mathcal{O}(280)$", "280", 1.0,
     "J:/C3/C1a_N2/uv_scale_matching/M_U/live_scores_by_uv_baseline/mech_b_sm48_pole_free/dimensionless_M/min_coupled_margin", "out"),
    (119, "(`+0.83` to `+111.5`)", "0.83", 1.0, "J:" + U2 + "M_U" + MB + "delta_min_coupled_margin_from_1loop", "out"),
    (119, "(`+0.83` to `+111.5`)", "111.5", 1.0, "J:" + U1 + "Lambda_SMG" + MB + "delta_min_coupled_margin_from_1loop", "out"),
]

# Notes attached to specific claims (keyed by line and substring).
NOTES = {
    (115, "`AnomalyCancellation/Basic.lean` 27 decls"): "self-attested: literal in reproduce.py gigalean_crosschecks, not recomputed",
    (115, "`Representations.lean` 4 decls"): "self-attested: literal in reproduce.py gigalean_crosschecks, not recomputed",
    (115, "InstantonSafe.lean` 30 decls"): "self-attested: literal in reproduce.py gigalean_crosschecks, not recomputed",
    (119, r"contributes $\mathcal{O}(280)$"): "order-of-magnitude claim; compared at one unit of the leading digit",
    (62, "$M_U$ `12x` below Super-K"): "matches the alpha-dependent floor only (9.76e15); vs the 1.11e16 effective floor the ratio is 13.8",
    (63, "$M_U$ `9x` below Super-K"): "matches the fixed 1.11e16 floor only; vs the alpha-dependent floor (9.32e15) the ratio is 7.6",
    (64, "$M_U$ `7x` below Super-K"): "matches the fixed 1.11e16 floor only; vs the alpha-dependent floor the ratio is 5.7",
    (39, r"($9\times$ below the Super-K floor)"): "matches the fixed 1.11e16 floor; vs the alpha-dependent floor the ratio is 8.0",
}
# The O(280) claim compares at the leading digit: override its unit.
UNIT_OVERRIDE = {(119, r"contributes $\mathcal{O}(280)$"): 100.0}


def classify_claims() -> list[dict[str, Any]]:
    lines = report_lines()
    out = []
    for ln, text, printed, scale, spec, kind in CLAIMS:
        if text not in lines[ln - 1]:
            raise AssertionError(f"report line {ln} lacks substring {text!r}")
        claimed = float(printed) * scale
        unit = UNIT_OVERRIDE.get((ln, text), unit_of(printed)) * abs(scale) * DIGIT_UNITS
        cands = resolve(spec)
        best_val, best_ref, best_diff = None, cands[0][1], math.inf
        known = [(v, r) for v, r in cands if v is not None]
        if kind in ("upper_bound", "lower_bound") and known:
            # a printed bound must hold for every architecture: test the extreme support value
            pick = max(known) if kind == "upper_bound" else min(known)
            best_val, best_ref = pick
            ok = best_val <= claimed + unit if kind == "upper_bound" else best_val >= claimed - unit
            best_diff = 0.0 if ok else math.inf
        else:
            for val, ref in known:
                diff = abs(claimed - val)
                if diff < best_diff:
                    best_val, best_ref, best_diff = val, ref, diff
        if best_val is None:
            cls = "UNSUPPORTED"
        elif best_diff <= unit * (1.0 + 1e-9):
            cls = "MATCH"
        else:
            cls = "CONTRADICTS_CODE" if kind == "in" else "MISMATCH"
        rec = {
            "report_line": ln,
            "substring": text,
            "printed": printed,
            "unit_scale": scale,
            "claimed": claimed,
            "tolerance": unit,
            "support_value": best_val,
            "support_ref": best_ref,
            "kind": kind,
            "class": cls,
        }
        if (ln, text) in NOTES:
            rec["note"] = NOTES[(ln, text)]
        out.append(rec)
    return out


# ---------------------------------------------------------------------------
# Non-numeric findings (identifiers, code comments): recorded, not counted in A3
# ---------------------------------------------------------------------------
def identifier_findings() -> list[dict[str, Any]]:
    line6 = report_lines()[5]
    toks = re.findall(r"`([0-9a-f]{30,45})`", line6)
    quarantined = DESIGN["quarantined_commits"]
    found = []
    for tok in toks:
        if tok in quarantined or tok == "56500fcfed15b9e5d6fe6d9d8d44ec16c45d62fc":
            continue
        near = [q for q in quarantined if q[:8] == tok[:8]]
        found.append({
            "report_line": 6,
            "printed": tok,
            "printed_length": len(tok),
            "expected": near[0] if near else None,
            "finding": "quarantined SHA misprinted in the W47 provenance line (not a valid 40-hex commit id)",
        })
    return found


def code_comment_findings() -> list[dict[str, Any]]:
    out = []
    ln_g, m = code_line("pillar_c2.py", r"^GSTAR_N2 = ([0-9.]+)\s+#.*M_N1 = ([0-9.e]+) GeV")
    ln_r, mr = code_line("pillar_c2.py", r"M_R = \(([0-9.e]+),")
    if float(m.group(2)) != float(mr.group(1)):
        out.append({
            "file_line": f"pillar_c2.py:{ln_g}",
            "comment_value": m.group(2),
            "code_value": mr.group(1),
            "code_ref": f"pillar_c2.py:{ln_r}",
            "finding": "GSTAR_N2 comment places the N2 bath at M_N1 = 5e10 GeV, but the benchmark uses M_R[0] = 2e11 GeV; "
                       "g_* = 171.75 itself is unchanged by this (no species enters between 5e10 and 2e11 GeV)",
        })
    ln_c, mc = code_line("pillar_c2.py", r"Gamma_LR ~ ([0-9.e-]+) \*")
    ln_k, mk = code_line("pillar_c2.py", r"Gamma_LR_over_H_EW = \(([0-9.]+) \*")
    if float(mc.group(1)) != float(mk.group(1)):
        out.append({
            "file_line": f"pillar_c2.py:{ln_c}",
            "comment_value": mc.group(1),
            "code_value": mk.group(1),
            "code_ref": f"pillar_c2.py:{ln_k}",
            "finding": "Gamma_LR prefactor comment (5e-3) differs from the code (0.01); report line 81 (4.48e-12) follows the code",
        })
    ln_t, mt = code_line("pillar_c1.py", r'"Tr_Ynu_sq_total": ([0-9.]+)')
    c2_tr = float(jptr(results(), D2 + "Tr_Ynu_dag_Ynu"))
    rel = abs(float(mt.group(1)) / c2_tr - 1.0)
    if rel > 1e-6:
        out.append({
            "file_line": f"pillar_c1.py:{ln_t}",
            "comment_value": mt.group(1),
            "code_value": repr(c2_tr),
            "code_ref": "results.json " + D2 + "Tr_Ynu_dag_Ynu",
            "finding": f"C1 hard-codes Tr(Y_nu^dag Y_nu) = 0.0042416 while its comment says it is the exact C2 value; "
                       f"C2 computes {c2_tr:.10g} (relative difference {rel:.2e})",
        })
    return out


# ---------------------------------------------------------------------------
# A4: static flag audit
# ---------------------------------------------------------------------------
def _dict_items(tree: ast.AST) -> list[tuple[str, ast.expr, ast.Dict, int]]:
    out = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Dict):
            for k, v in zip(node.keys, node.values):
                if isinstance(k, ast.Constant) and isinstance(k.value, str):
                    out.append((k.value, v, node, k.lineno))
    return out


def _is_len_eq_const(node: ast.AST) -> bool:
    return (
        isinstance(node, ast.Compare)
        and isinstance(node.left, ast.Call)
        and isinstance(node.left.func, ast.Name)
        and node.left.func.id == "len"
        and len(node.comparators) == 1
        and isinstance(node.comparators[0], ast.Constant)
        and isinstance(node.ops[0], ast.Eq)
    )


def _find_enclosing_func(tree: ast.AST, lineno: int) -> ast.FunctionDef | None:
    best = None
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.lineno <= lineno <= (node.end_lineno or node.lineno):
            if best is None or node.lineno > best.lineno:
                best = node
    return best


def flag_audit() -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    rep = ast.parse(src("reproduce.py"))

    # lean_ok provenance: assigned from fields of a JSON record read from disk
    lean_ok_line = None
    lean_status_from_json = False
    for node in ast.walk(rep):
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "lean_ok" for t in node.targets):
            lean_ok_line = node.lineno
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "lean_status" for t in node.targets):
            seg = ast.unparse(node.value)
            lean_status_from_json = "json.loads" in seg and "read_text" in seg
    runs_lean = "verify_lean" in src("reproduce.py") or "subprocess" in src("reproduce.py")

    # candidates and global_checks in reproduce.py
    for node in ast.walk(rep):
        if not (isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)):
            continue
        name = node.targets[0].id
        if name == "candidates" and isinstance(node.value, ast.Dict):
            for arch_k, arch_v in zip(node.value.keys, node.value.values):
                for k, v in zip(arch_v.keys, arch_v.values):
                    rows.append(_classify_reducer_value(f"candidates.{arch_k.value}.{k.value}", v))
        if name == "global_checks" and isinstance(node.value, ast.Dict):
            for k, v in zip(node.value.keys, node.value.values):
                if isinstance(v, ast.Name) and v.id == "lean_ok":
                    rows.append({
                        "flag": f"global_checks.{k.value}",
                        "file_line": f"reproduce.py:{v.lineno}",
                        "class": "SELF_ATTESTED" if lean_status_from_json and not runs_lean else "RECOMPUTED",
                        "evidence": f"lean_ok (reproduce.py:{lean_ok_line}) reads lean_status.json fields "
                                    "(reproduce.py:57-58); reproduce.py never runs Lean",
                    })
                else:
                    rows.append(_classify_reducer_value(f"global_checks.{k.value}", v))
        if name == "controls_resolved":
            expr = node.value.args[0] if isinstance(node.value, ast.Call) else node.value
            for i, term in enumerate(expr.values if isinstance(expr, ast.BoolOp) else [expr]):
                seg = ast.unparse(term)
                if _is_len_eq_const(term):
                    cls, ev = "CONSTANT_STRUCTURE_COUNT", f"{seg}: fixed-size loop/config output length"
                elif isinstance(term, ast.Name) and term.id == "lean_ok":
                    cls, ev = "SELF_ATTESTED", "lean_ok reads lean_status.json"
                else:
                    cls, ev = "RECOMPUTED", f"{seg}: live W26-1R2 gate replay (pillar_c3.py:508-558)"
                rows.append({"flag": f"controls_resolved[{i}]", "file_line": f"reproduce.py:{term.lineno}", "class": cls, "evidence": ev})

    # pillar criterion flags feeding the reducer
    rows += _pillar_flags()
    return rows


def _classify_reducer_value(flag: str, v: ast.expr) -> dict[str, Any]:
    if isinstance(v, ast.Constant) and v.value is True:
        return {"flag": flag, "file_line": f"reproduce.py:{v.lineno}", "class": "HARD_CODED_TRUE",
                "evidence": "literal True; no computation behind the reducer input"}
    if isinstance(v, ast.Constant) and v.value is False:
        return {"flag": flag, "file_line": f"reproduce.py:{v.lineno}", "class": "HARD_CODED_FALSE",
                "evidence": "literal False (cannot certify; listed for completeness)"}
    inner = v.args[0] if isinstance(v, ast.Call) and getattr(v.func, "id", "") == "bool" and v.args else v
    if _is_len_eq_const(inner):
        return {"flag": flag, "file_line": f"reproduce.py:{v.lineno}", "class": "CONSTANT_STRUCTURE_COUNT",
                "evidence": f"{ast.unparse(inner)}: the spectra dict always holds the 7 declared spectra "
                            "(pillar_c1.py:444-668), so the check cannot fail"}
    seg = ast.unparse(inner)
    names = sorted(set(re.findall(r"\[\s*'([A-Za-z0-9_]+)'\s*\]", seg)) - {"unification", "stress_tests", "negative_controls", "spectra"})
    return {"flag": flag, "file_line": f"reproduce.py:{v.lineno}", "class": "RECOMPUTED",
            "evidence": "derived from pillar flags " + ", ".join(names)}


# Pillar flags: (flag, file, dict key, optional term regex, forced class, evidence)
PILLAR_FLAGS: list[tuple[str, str, str, str | None, str | None, str]] = [
    ("C1.unification.found", "pillar_c1.py", "found", None, None,
     "literal True only on the root-found branch (pillar_c1.py:270); the else branch writes False (pillar_c1.py:328); "
     "reproduce asserts it (pillar_c1.py:789,831), so a failed root aborts instead of issuing a label"),
    ("C1.unification.above_superk_floor", "pillar_c1.py", "above_superk_floor", None, None, "mu >= max(SK(alpha_U), 1.11e16)"),
    ("C1.unification.below_ceiling_20p5", "pillar_c1.py", "below_ceiling_20p5", None, None, "mu < arb ceiling"),
    ("C1.unification.below_ceiling_100p5", "pillar_c1.py", "below_ceiling_100p5", None, None, "mu < arb ceiling"),
    ("C1.unification.stable_and_perturbative_central", "pillar_c1.py", "stable_and_perturbative_central", None, None,
     "lambda_H, lambda_S, portal margin, alpha, y^2, |lambda| over the evolved flow"),
    ("C1.stress_tests.all_top_2sigma_stable_perturbative", "pillar_c1.py", "all_top_2sigma_stable_perturbative", None, None,
     "full criterion per top row (pillar_c1.py:401-409)"),
    ("C1.stress_tests.all_higgs_1sigma_stable_perturbative", "pillar_c1.py", "all_higgs_1sigma_stable_perturbative", None, None,
     "recomputed, but the Higgs-mass rows check only perturbative, lambda_H_min > 0 and max|lambda| < 4 pi "
     "(pillar_c1.py:432): no lambda_S, portal-margin, alpha or y^2 terms"),
    ("C1b.spectra.passes_M_PS_ge_1e10", "pillar_c1.py", "passes_M_PS_ge_1e10", None, None, "mi >= 1e10 from the PS root"),
    ("C1b.spectra.passes_superk_floor", "pillar_c1.py", "passes_superk_floor", None, None, "mu >= max(SK, 1.11e16)"),
    ("C1b.spectra.passes_ceiling_20p5", "pillar_c1.py", "passes_ceiling_20p5", None, None, "mu < ceiling"),
    ("C1b.spectra.passes_ceiling_100p5", "pillar_c1.py", "passes_ceiling_100p5", None, None, "mu < ceiling"),
    ("C1b.spectra.passes_lH_below_MPS_2sigma", "pillar_c1.py", "passes_lH_below_MPS_2sigma", None, None, "lambda_H below M_PS at 0 and +2 sigma"),
    ("C1b.spectra.any_scalar_grid_ok_to_MU", "pillar_c1.py", "any_scalar_grid_ok_to_MU", None, None, "PS scalar quartic grid flows"),
    ("C1b.spectra.splits_mt_mb", "pillar_c1.py", "splits_mt_mb", None, "HARD_CODED_TRUE",
     "per-spectrum literal in the spectrum config (True for 5 of 7, False for 2; pillar_c1.py:457-526); a declared "
     "model property, not computed; it cannot make C1b pass because the other C1b terms fail"),
    ("C2.N1.dim6_proton_decay_exact_zero", "pillar_c2.py", "dim6_proton_decay_exact_zero", None, "HARD_CODED_TRUE",
     "literal True in the N1 benchmark record; the N1 path never runs the operator scan (the scan is run only for N2, "
     "pillar_c2.py:600)"),
    ("C2.N1.passes_N1_criteria", "pillar_c2.py", "passes_N1_criteria", None, None,
     "eta_B window (sin_delta root-solved to the target), Delta N_eff, Gamma_LR/H"),
    ("C2.N1.passes_N1_criteria[cpt term]", "pillar_c2.py", "passes_N1_criteria", r"abs\(eps_nu \+ eps_u\) == 0\.0",
     "IDENTITY_BY_CONSTRUCTION", "eps_u = -eps_nu is assigned at pillar_c2.py:107, so abs(eps_nu + eps_u) == 0.0 always holds"),
    ("C2.N2.passes_N2_leptogenesis_criteria", "pillar_c2.py", "passes_N2_leptogenesis_criteria", None, None,
     "eta_B window (z13_im root-solved to the target), Tr(Y^dag Y) < 4 pi"),
    ("C2.N2.passes_N2_leptogenesis_criteria[seesaw term]", "pillar_c2.py", "passes_N2_leptogenesis_criteria", r"seesaw_err < 1e-13",
     "IDENTITY_BY_CONSTRUCTION",
     "Casas-Ibarra Y_nu (pillar_c2.py:511) reproduces m_nu algebraically whenever R^T R = 1, which is asserted at "
     "pillar_c2.py:507; the term only tests float round-off"),
    ("C2.N2.passes_N2_all_criteria", "pillar_c2.py", "passes_N2_all_criteria", None, None,
     "leptogenesis flag AND operator-scan counts of regime 1 (U(1)_{B-L} x Z3lep); counts are recomputed by the "
     "enumeration, and their zero value is forced by the selection rule at dim <= 9 (|dB| >= 3 needs >= 9 quarks)"),
    ("C2.both_options_resolved", "pillar_c2.py", "both_options_resolved", None, None,
     "N1 pass AND N2 pass (the name says 'analyzed' but the value is the joint pass)"),
    ("C3.passes_C3_criteria", "pillar_c3.py", "passes_C3_criteria", None, None,
     "every UV and sequential rung ADMISSIBLE in both units via the live read-only W43 gate (pillar_c3.py:281-286)"),
    ("C3.negative_controls.all_negative_controls_rejected", "pillar_c3.py", "all_negative_controls_rejected", None, None,
     "four live gate calls with expected statuses (pillar_c3.py:519-557)"),
]


def _pillar_flags() -> list[dict[str, Any]]:
    rows = []
    for flag, rel, key, term_rx, forced, evidence in PILLAR_FLAGS:
        tree = ast.parse(src(rel))
        items = [(k, v, d, ln) for k, v, d, ln in _dict_items(tree) if k == key]
        if not items:
            raise LookupError(f"{key} not found in {rel}")
        lits = [ln for _, v, _, ln in items if isinstance(v, ast.Constant) and v.value is True]
        nonlit = [(v, ln) for _, v, _, ln in items if not (isinstance(v, ast.Constant) and isinstance(v.value, bool))]
        if term_rx is not None:
            v, ln = nonlit[0]
            seg = ast.unparse(v)
            if not re.search(term_rx, seg):
                raise AssertionError(f"term {term_rx} not in {flag}")
            func = _find_enclosing_func(tree, ln)
            fsrc = ast.unparse(func) if func else ""
            if "cpt" in flag and "eps_u = -eps_nu" not in fsrc:
                raise AssertionError("cpt identity source missing")
            if "seesaw" in flag and "R.T @ R - np.eye(3)" not in fsrc:
                raise AssertionError("Casas-Ibarra orthogonality assert missing")
            rows.append({"flag": flag, "file_line": f"{rel}:{ln}", "class": forced, "evidence": evidence})
            continue
        if forced == "HARD_CODED_TRUE":
            # configuration literal(s): splits_mt_mb is read from cfg; report the literal lines
            if key == "splits_mt_mb":
                lit_lines = [ln for _, v, _, ln in items if isinstance(v, ast.Constant) and v.value is True]
                if not lit_lines:
                    raise AssertionError("expected literal True")
                rows.append({"flag": flag, "file_line": f"{rel}:{lit_lines[0]}", "class": forced, "evidence": evidence})
                continue
            if len(lits) != 1 or nonlit:
                raise AssertionError(f"{flag}: expected a single literal True")
            rows.append({"flag": flag, "file_line": f"{rel}:{lits[0]}", "class": forced, "evidence": evidence})
            continue
        # literal True guarded by a sibling literal False in the same function -> branch-conditional
        if lits and not nonlit:
            falses = [ln for _, v, _, ln in items if isinstance(v, ast.Constant) and v.value is False]
            cls = "RECOMPUTED" if falses else "HARD_CODED_TRUE"
            rows.append({"flag": flag, "file_line": f"{rel}:{lits[0]}", "class": cls, "evidence": evidence})
            continue
        v, ln = nonlit[0]
        rows.append({"flag": flag, "file_line": f"{rel}:{ln}", "class": "RECOMPUTED", "evidence": evidence})
    return rows


# ---------------------------------------------------------------------------
def build() -> dict[str, Any]:
    claims = classify_claims()
    counts = {c: sum(1 for r in claims if r["class"] == c) for c in CLASSES}
    flags = flag_audit()
    fcounts = {c: sum(1 for r in flags if r["class"] == c) for c in FLAG_CLASSES}
    scan = independent_scan()
    return {
        "audit_commit": AUDIT,
        "w47_lane": W47,
        "trigger_text_a3": DESIGN["amend_triggers"]["A3_report_number_mismatch"],
        "trigger_text_a4": DESIGN["amend_triggers"]["A4_tautological_certification_flag"],
        "report_digit_units": DIGIT_UNITS,
        "claims": claims,
        "counts": counts,
        "n_claims": len(claims),
        "non_match": [
            {k: r[k] for k in ("report_line", "substring", "claimed", "support_value", "support_ref", "class")}
            for r in claims if r["class"] != "MATCH"
        ],
        "a3_fired": any(r["class"] != "MATCH" for r in claims),
        "identifier_findings": identifier_findings(),
        "code_comment_findings": code_comment_findings(),
        "independent_operator_recount": scan,
        "flags": flags,
        "flag_counts": fcounts,
        "a4_firing_flags": sorted(r["flag"] for r in flags if r["class"] in FLAG_CLASSES_FIRING),
        "a4_fired": any(r["class"] in FLAG_CLASSES_FIRING for r in flags),
    }


def render(data: dict[str, Any]) -> bytes:
    return (json.dumps(data, sort_keys=True, indent=1, allow_nan=False) + "\n").encode("utf-8")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="recompute and compare with results/report_audit.json")
    args = ap.parse_args()
    data = render(build())
    if args.check:
        if not OUT.is_file() or OUT.read_bytes() != data:
            print("report_audit.json mismatch")
            return 1
        d = json.loads(data)
        print(f"report audit OK: {d['n_claims']} claims {d['counts']}; a3_fired={d['a3_fired']}; a4_fired={d['a4_fired']}")
        return 0
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_bytes(data)
    d = json.loads(data)
    print(f"wrote results/report_audit.json: {d['n_claims']} claims {d['counts']}; a3_fired={d['a3_fired']}; a4_fired={d['a4_fired']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
