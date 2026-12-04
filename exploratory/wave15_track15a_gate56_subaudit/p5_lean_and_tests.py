#!/usr/bin/env python3
"""Probe 5: the audited Lean file and the audited pytest suite.

Lean: compile wave14_gate5_6.lean (bytes from commit 90ccf20) with Lean 4.36.0
in a temporary directory, record #print axioms, check that each statement's
premises are satisfiable (non-vacuous) by instantiating it at concrete values,
and run statement mutations that must fail to compile.

Tests: run the audited test file in a temporary copy of the audited folder
(offline uv environment from its requirements.txt), then mutate the stored
JSON results in that copy (never the committed files) and re-run the affected
tests to see whether they recompute or only re-read stored values.

The audited code is executed only inside temporary copies, as the object of
this probe; no number from it is used as independent evidence.

Usage: python3 p5_lean_and_tests.py   (writes p5_lean_tests_results.json, about 3-6 min)
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
OUT = HERE / "p5_lean_tests_results.json"
GATE6 = "90ccf207dba76260721ac9f98326e2b9e073a5d5"
G6DIR = "exploratory/wave14_gate5_6_noncl_ikkt_and_cosmology"
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
UV = Path.home() / ".local/bin/uv"
TMP_ROOT = os.environ.get("W15_TMP", None)


def git_bytes(path):
    return subprocess.run(["git", "-C", str(REPO), "show", f"{GATE6}:{path}"], capture_output=True, check=True).stdout


def lean_compile(src: str, workdir: Path, name="T.lean"):
    p = workdir / name
    p.write_text(src)
    env = dict(os.environ, ELAN_OFFLINE="1")
    r = subprocess.run([str(LEAN), str(p)], capture_output=True, text=True, env=env, cwd=str(workdir))
    return r.returncode, r.stdout + r.stderr


MUTATIONS = {
    "radial_orders_54_to_55": ("= (54 : Nat)", "= (55 : Nat)"),
    "radial_orders_120_to_121": ("8 * (4^2 - 1) = (120 : Nat)", "8 * (4^2 - 1) = (121 : Nat)"),
    "saddle_rhs_2_to_3": ("(2 * c * u * u + u = 2)", "(2 * c * u * u + u = 3)"),
    "saddle_coefficient_4_to_3": ("(4 * (30 * c * u * u) + 2 * (30 * u) = 120) ↔", "(3 * (30 * c * u * u) + 2 * (30 * u) = 120) ↔"),
    "passive_pole_drop_gain_bound": ("(hgain : gn ≤ gd)", "(hgain : gn ≤ gd + 1)"),
    "passive_pole_drop_nonneg": ("(hg : 0 ≤ gn)", "(hg : gn ≤ gn)"),
    "thawing_factor_sign": ("(b-a) * (a*b*(b*b+a*b+a*a)", "(a-b) * (a*b*(b*b+a*b+a*a)"),
}

NONVACUITY = """
-- Non-vacuity: every premise set is satisfiable; instantiate at concrete values.
example : (4 * (30 * (1:Int) * 1 * 1) + 2 * (30 * 1) = 120) ↔ (2 * (1:Int) * 1 * 1 + 1 = 2) :=
  Wave14.saddle_radial_equivalence 1 1
example : ((1:Int) * 3) * (1 * 3) ≤ (2 * 2) * (3 * 3 + 5 * 5) :=
  Wave14.passive_pole 1 2 3 5 (by decide) (by decide)
example : (3:Int)^4 * (2+1) - 2^4 * (3+1) = (3-2) * (2*3*(3*3+2*3+2*2) + 1*(3^3+3*3*2+3*2*2+2^3)) :=
  Wave14.thawing_numerator_factor 2 3 1
-- The radial-saddle theorem is stated over Int; its complex root u = (-1 + sqrt(17-16i))/(4(1-i)) is not an instance.
"""


def lean_probe(td: Path):
    src = git_bytes(f"{G6DIR}/wave14_gate5_6.lean").decode()
    out = {"source_sha_lines": len(src.splitlines())}
    rc, log = lean_compile(src, td)
    axioms = re.findall(r"depends on axioms: \[(.*?)\]", log)
    out["baseline"] = {"returncode": rc, "warnings": log.lower().count("warning"), "sorry": len(re.findall(r"\bsorry\b", src)),
                       "axiom_lines": axioms, "output": log.strip()}
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    no_axiom = len(re.findall(r"does not depend on any axioms", log))
    out["axioms_standard_only"] = all(set(a.split(", ")) <= allowed for a in axioms) and len(axioms) + no_axiom == 4
    muts = {}
    for name, (old, new) in MUTATIONS.items():
        assert src.count(old) == 1, name
        rc_m, log_m = lean_compile(src.replace(old, new), td, f"M_{name}.lean")
        muts[name] = {"compiles": rc_m == 0 and "error" not in log_m.lower()}
    out["mutations"] = muts
    out["mutations_all_rejected"] = all(not v["compiles"] for v in muts.values())
    nv_src = src.replace("end Wave14", "end Wave14\n" + NONVACUITY, 1)
    rc_n, log_n = lean_compile(nv_src, td, "NV.lean")
    out["nonvacuity_examples_compile"] = rc_n == 0 and "error" not in log_n.lower()
    out["nonvacuity_log"] = log_n.strip()[:2000]
    return out


def uv_pytest(workdir: Path, select=None):
    env = dict(os.environ, UV_CACHE_DIR="/private/tmp/wave14-uv-cache", MPLCONFIGDIR=str(workdir / ".mpl"),
               PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
               ELAN_OFFLINE="1", PATH=os.environ.get("PATH", "") + ":/opt/homebrew/bin")
    cmd = [str(UV), "run", "--offline", "--no-project", "--python", "3.12", "--with-requirements", "requirements.txt",
           "python", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q", "test_wave14_gate5_6.py"]
    if select:
        cmd += ["-k", select]
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=str(workdir), env=env)
    tail = (r.stdout + r.stderr).strip().splitlines()[-1] if (r.stdout + r.stderr).strip() else ""
    return {"returncode": r.returncode, "summary": tail}


def mutate_json(path: Path, fn):
    d = json.loads(path.read_text())
    fn(d)
    path.write_text(json.dumps(d, indent=2) + "\n")


def tests_probe(td: Path):
    work = td / "audited"
    arch = subprocess.run(["git", "-C", str(REPO), "archive", GATE6, "--", G6DIR], capture_output=True, check=True).stdout
    tarp = td / "a.tar"; tarp.write_bytes(arch)
    subprocess.run(["tar", "-x", "-f", str(tarp), "-C", str(td)], check=True)
    shutil.move(str(td / G6DIR), str(work))
    out = {"baseline_full_suite": uv_pytest(work)}

    # static classification of the 12 audited tests
    text = (work / "test_wave14_gate5_6.py").read_text()
    names = re.findall(r"^def (test_\w+)", text, flags=re.M)
    out["test_names"] = names
    out["static_classification"] = {
        "test_ikkt_finite_Pfaffian_and_full_saddles": "recomputes (Pfaffian vs LU, live SU(4) saddles)",
        "test_pole_free_su2_and_su3_gate": "mixed: recomputes one 2^15 spectral rule at 1% tolerance; re-reads stored passes/verdict flags",
        "test_su3_radial_rule_against_independent_quadrature": "recomputes (radial rule vs quad)",
        "test_linear_contour_damping_and_jacobian": "recomputes (contour phases)",
        "test_thawing_continuity_stability_and_early_limit": "recomputes (thawing algebra)",
        "test_growth_and_distance_independent_solver": "recomputes (growth vs solve_ivp)",
        "test_hardened_inputs": "recomputes (SHA of loader/manifest and 27 cached files)",
        "test_campaign_likelihood_and_result_integrity": "re-reads stored JSON only; no chi2 is recomputed; R-hat bound 1.08 set just above the observed 1.072",
        "test_euclid_joint_forecast": "re-reads stored JSON only",
        "test_verified_echo_replay_inputs_and_contracting_response": "mixed: live SHA of supplement and wall response; stored p, grid match re-read",
        "test_lean_436_core_and_no_placeholders": "recomputes (compiles Lean)",
        "test_arial_only_figures_and_package_token": "recomputes (pdffonts, token scan is case-sensitive bytes match)",
    }

    # live JSON mutations in the temporary copy
    muts = {}
    cos = work / "cosmology_results.json"
    original = cos.read_text()

    def shift_lcdm(d):
        for fits in d["groups"].values():
            row = fits["LambdaCDM"]
            row["components"]["sn"] += 100.0
            for k in ("chi2", "aic", "bic"):
                row[k] += 100.0
            for m, r in fits.items():
                r["delta_vs"] = {ref: {k: r[k] - fits[ref][k] for k in ("chi2", "aic", "bic")} for ref in ("LambdaCDM", "CPL")}
    mutate_json(cos, shift_lcdm)
    muts["cosmology_lcdm_chi2_plus_100_consistent"] = uv_pytest(work, "campaign_likelihood")
    cos.write_text(original)

    def thawing_worse(d):
        for fits in d["groups"].values():
            r = fits["thawing"]
            r["components"]["sn"] += 30.0
            for k in ("chi2", "aic", "bic"):
                r[k] += 30.0
            for m, x in fits.items():
                x["delta_vs"] = {ref: {k: x[k] - fits[ref][k] for k in ("chi2", "aic", "bic")} for ref in ("LambdaCDM", "CPL")}
    mutate_json(cos, thawing_worse)
    muts["cosmology_thawing_worse_than_lcdm"] = uv_pytest(work, "campaign_likelihood")
    cos.write_text(original)

    ik = work / "ikkt_results.json"
    ik_orig = ik.read_text()
    def bogus_spectral(d):
        d["su2"]["independent_spectral_rules"]["tilted_17"]["re"] = 0.0600
    mutate_json(ik, bogus_spectral)
    muts["ikkt_stored_spectral_value_bogus_flag_kept"] = uv_pytest(work, "pole_free")
    ik.write_text(ik_orig)

    ms = work / "messenger_results.json"
    ms_orig = ms.read_text()
    def bogus_p(d):
        d["events"]["GW190519_153544"]["empirical_p_nominal"] = 0.001
        d["events"]["GW190519_153544"]["template"]["grid_match"] = 0.981
    mutate_json(ms, bogus_p)
    muts["messenger_p_0p001_and_grid_match_0p981"] = uv_pytest(work, "echo_replay")
    ms.write_text(ms_orig)
    out["json_mutations"] = muts
    out["mutations_that_still_pass"] = [k for k, v in muts.items() if v["returncode"] == 0]
    return out


def main():
    res = {"probe": "P5 Lean and audited tests"}
    with tempfile.TemporaryDirectory(dir=TMP_ROOT) as td:
        td = Path(td)
        res["lean"] = lean_probe(td)
        print(json.dumps({k: v for k, v in res["lean"].items() if k not in ("nonvacuity_log",)}, indent=1)[:3000], flush=True)
        res["tests"] = tests_probe(td)
    OUT.write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    print(json.dumps(res["tests"], indent=1)[:4000])


if __name__ == "__main__":
    main()
