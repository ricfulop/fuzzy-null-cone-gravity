"""Reproduce every result in this folder and write wave25_handoff.json.

Run:  uv run --isolated --no-project --with python-flint==0.9.0 --with sympy --with mpmath --with pytest \
          python reproduce.py            (add --handoff-only to rebuild only wave25_handoff.json)
Total CPU ~1-2 minutes (single thread).  No network, no remote compute.
"""
import hashlib
import json
import os
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(k, "2")

STEPS = [
    ["g0_exact_algebra.py"],
    ["g1_exact_ig1.py", "200"],
    ["g1_exact_ig2.py", "200"],
    ["cinf_cert.py"],
    ["tail_lemma_a.py"],
    ["g2_g3_sm.py"],
    ["g1_verdict_dump.py"],
]


def sha(p):
    return hashlib.sha256((HERE / p).read_bytes()).hexdigest()


# R_tail (finite l > 200, all m >= M) provenance: two independent audited routes, vendored byte-identical
# from their source commits and pinned by sha256 (D23).  Both routes must certify a rung, and both
# cross-family audits must be AUDIT_CONFIRMED[_WITH_NOTES] with 0 CRITICAL / 0 MAJOR.
RTAIL_ROUTES = {
    "lumen_45fde00c": {
        "file": "provenance/lumen_45fde00c_rtail_allspin_handoff.json",
        "sha256": "c7fdcfed92a2beb0d16581163a3f80226a9496977515526f3b40ebcfbc3d04b3",
        "source_commit": "45fde00c",
        "source_path": "exploratory/wave25_A1_rtail_allspin_cert/wave25_handoff.json",
        "audit_file": "provenance/lumen_audit_339ac8b1_verdict.json",
        "audit_source_path": "exploratory/wave25_XA1_lumen_allspin_audit/audit_verdict.json",
        "audit_sha256": "86591946d22ca26e26c71a4aabeee3c8356faf06db0bf91833c5fcda5fd80d4f",
        "audit_commit": "339ac8b1",
        "audit_scope": "T1-T3 cipher+krypton (board #2335); T4 swift-basalt (#1563/#1615, co-audit record)",
        "audit_tasks": ["T1", "T2", "T3"],
        "required_tasks": ["T1", "T2", "T3", "T4"],  # load-bearing proof tasks of this route (D34)
    },
    "vertex_3fcc1d44": {
        "file": "provenance/vertex_3fcc1d44_rtail_unconditional_handoff.json",
        "sha256": "cc572cf2b213969cb8f0ae4250ad67e15b17beaf7343a91c014314d83bb4dac1",
        "source_commit": "3fcc1d44",
        "source_path": "exploratory/wave25_XA1_rtail_unconditional/wave25_handoff.json",
        "audit_file": "provenance/vertex_audit_24a465dc_verdict.json",
        "audit_source_path": "exploratory/wave25_XA1_T1T2_audit/audit_verdict.json",
        "audit_sha256": "efbe9f9d880ec588fc8f63b8ae86eecfabd19b257b3f198b99dea2efeb4497db",
        "audit_commit": "24a465dc",
        "audit_scope": "T1-T2 cipher (board #1671); T3 pumice (#1467, co-audit record)",
        "audit_tasks": ["T1", "T2"],
        "required_tasks": ["T1", "T2", "T3"],  # load-bearing proof tasks of this route (D34)
    },
}
G1C_PIN = {"file": "provenance/pumice_g1c_exact_ceiling_handoff.json",
           "sha256": "6eacaef9ed0992d3246e4f80cc004f3166564fbfeae9b778e36db8062ff7d72e",
           "board": "#1871"}
G1C_COORD_FACTORS = {"vertex_bands": "0.97596155", "lumen_region2_component_shift_informational": "0.96188315"}
AUDIT_OK = ("AUDIT_CONFIRMED", "AUDIT_CONFIRMED_WITH_NOTES")
# D34 (swift-basalt #2440, Director #2784): component co-audits, pinned and fail-closed
COAUDIT_PIN = {"file": "provenance/coaudit_signoffs.json",
               "sha256": "8d6925c4e13a1a674c45d49fcc220f8a1960eff380d1c5402a48ddda111d52cc"}
COAUDIT_OK = ("PASS", "VERIFIED_PASS")
# D37 (pumice #2978): exact audited file set and digests per (route, task), bound in code independently of the record
COAUDIT_EXPECTED_FILES = {
    ("lumen_45fde00c", "T4"): {
        "t4_region2_small_x_arb.py": "c2a537da90a95454138ff4d2415da3386ffd7429dadc257ced9a8bc3520999c1",
        "results/t4_results.json": "1d89a981eff48b5d5b90c12c3e24062f6cff232087a487608351955710512260"},
    ("vertex_3fcc1d44", "T3"): {
        "certify_rtail_unconditional.py": "56e477d9a2e03f57cf4e0cdcb97933cfa977dade8ac0e7fd6d6aec56faca7642",
        "results/rtail_unconditional_results.json": "37af874e8636954d94f2a5c009db48b653dd70a3f7b5defe23fe2d1a251e393f",
        "AuditRtailUnconditional.lean": "8be4fb9db9d664900b932f2a42436e9c6a4b2ec8bef5c282c6bc8a36895019b9"},
}
RLOW_L = 200  # frozen R_low spin cutoff (header "L" of both g1_*_results_L200.json)
RLOW_IG2_K = 60  # frozen Ig2 lower-bound remainder order (header "K_remainder")
RLOW_COUNTS = {"Ig1": 101, "Ig2": 199}  # Ig1: even l in [0, 200] (l = 0 row is the constant 1); Ig2: all l in [2, 200]; L = 200 (frozen)
G2_FROZEN_C1 = "28.01"  # frozen G2 rung (pumice #1596); never re-derived from c1_star


def _strict(b, name):
    """RFC-8259 strict: no NaN/Infinity, no overflowing (1e999) or underflowing (1e-400) literals, no duplicate keys, no raw control bytes (D27/D28)."""
    def bad(c):
        raise ValueError(f"non-RFC-8259 constant {c} in {name}")

    def no_dup(pairs):
        keys = [k for k, _ in pairs]
        if len(keys) != len(set(keys)):
            raise ValueError(f"duplicate key in {name}")
        return dict(pairs)
    if any(c < 0x20 and c not in (0x09, 0x0A, 0x0D) for c in b):
        raise ValueError(f"control byte in {name}")
    def finite(x):
        v = float(x)
        if v in (float("inf"), float("-inf")):
            raise ValueError(f"non-finite float literal {x} in {name}")
        if v == 0 and any(c in "123456789" for c in x.lower().split("e")[0]):
            raise ValueError(f"nonzero float literal {x} underflows to 0 in {name}")  # D32
        return v
    return json.loads(b, parse_constant=bad, object_pairs_hook=no_dup, parse_float=finite)


def load_pinned(rel, h):
    b = (HERE / rel).read_bytes()
    if hashlib.sha256(b).hexdigest() != h:
        raise ValueError(f"pin mismatch: {rel}")
    return _strict(b, rel)


def route_rungs(name, d):
    """Rungs (as Fractions) a route certifies for R_tail, plus whether it refutes 28.0033."""
    if name.startswith("lumen"):
        ok = (d["rtail_verdict"] == "RTAIL-ALLSPIN-CERTIFIED" and d["g1_rtail_status"] == "CERTIFIED"
              and all(v == "CERTIFIED" for v in d["gate_grades"].values()) and d["link1_full_pass_granted"] is False)
        rungs = {Fraction(r) for r in d["certified_rungs_c1"]
                 if d["per_rung_summary"][r]["global_allspin_positive_certified"]}
        refutes = Fraction(d["refuted_control_c1"]) == Fraction("28.0033")
    else:
        v = d["verdict_summary"]
        ok = (v["overall_verdict"] == "RTAIL_UNCONDITIONAL_CERTIFIED" and all(v["task_pass"].values())
              and d["scope_disclosure"]["link1_pass_claimed"] is False)
        rungs = {Fraction(r) for r, g in v["rung_grades"].items() if g == "CERTIFIED_UNCONDITIONAL"}
        refutes = v["rung_grades"].get("28.0033") == "REFUTED_NEGATIVE_WITNESS"
    return (rungs if ok else set()), refutes


def coaudit_ok(c, handoff, route=None):
    """One component co-audit record: passing verdict, exact-int 0 CRITICAL / 0 MAJOR / 0 open MINOR, and (where the
    route handoff lists artifact shas) the audited target files equal the route's artifacts."""
    tf = c.get("target_files_sha256")
    ok = (c.get("verdict") in COAUDIT_OK and all(type(c.get(k)) is int and c[k] == 0
                                                  for k in ("critical", "major", "minor_open"))
          # D36 (swift-krypton #2932): a co-audit must bind at least one target file by a 64-hex sha
          and isinstance(tf, dict) and len(tf) > 0
          and all(isinstance(h, str) and len(h) == 64 and all(ch in "0123456789abcdef" for ch in h) for h in tf.values()))
    if route is not None:
        ok = ok and tf == COAUDIT_EXPECTED_FILES.get((route, c.get("task")))  # D37: exact set and digests
    arts = handoff.get("artifact_sha256")
    if arts is not None:
        ok = ok and all(arts.get(f) == h for f, h in tf.items())
    return ok


def rtail_provenance():
    out = {}
    co = load_pinned(COAUDIT_PIN["file"], COAUDIT_PIN["sha256"])["routes"]
    for name, r in RTAIL_ROUTES.items():
        hd = load_pinned(r["file"], r["sha256"])
        rungs, refutes = route_rungs(name, hd)
        a = load_pinned(r["audit_file"], r["audit_sha256"])
        cos = co.get(name, [])
        cos_ok = [coaudit_ok(c, hd, name) for c in cos]
        covered = set(r["audit_tasks"]) | {c["task"] for c, k in zip(cos, cos_ok) if k}
        audit_ok = (a["verdict"] in AUDIT_OK and all(type(a.get(k)) is int and a[k] == 0 for k in ("critical", "major"))
                    and a["link1_pass_claimed"] is False
                    and all(cos_ok) and set(r["required_tasks"]) <= covered)
        out[name] = {"handoff_sha256": r["sha256"], "source_commit": r["source_commit"],
                     "source_path": r["source_path"], "audit_verdict": a["verdict"],
                     "audit_verdict_sha256": r["audit_sha256"], "audit_commit": r["audit_commit"],
                     "audit_scope": r["audit_scope"], "audit_ok": audit_ok,
                     "coaudits": [{"task": c["task"], "auditor": c["auditor"], "board_posts": c["board_posts"],
                                   "verdict": c["verdict"], "method": c["method"], "ok": k}
                                  for c, k in zip(cos, cos_ok)],
                     "tasks_required": sorted(r["required_tasks"]), "tasks_covered": sorted(covered),
                     "coaudit_record_sha256": COAUDIT_PIN["sha256"],
                     "certified_rungs": sorted(str(x) for x in rungs), "refutes_28p0033": refutes,
                     "_rungs": rungs if audit_ok else set()}
    return out


def g1c_import(g2):
    d = load_pinned(G1C_PIN["file"], G1C_PIN["sha256"])
    inp = d["inputs"]
    h0 = Fraction(inp["H0_factors"][0]) * Fraction(inp["H0_factors"][1])
    consistent = (Fraction(inp["c1"]) == Fraction(g2["c1_star"]) and Fraction(inp["H0_GeV"]) == h0
                  and float(Fraction(inp["M_GeV"])) == g2["M_eq_me_primary"]["M_GeV"]
                  and abs(float(h0) / g2["H0_GeV"] - 1) < 1e-15 and d["link1_pass_claimed"] is False)
    return {"sha256": G1C_PIN["sha256"], "board": G1C_PIN["board"], "H0_GeV": inp["H0_GeV"],
            "b_tilde_ceilings": {r["scheme"]: r["b_tilde_ceiling"] for r in d["rows"]},
            "nu_ceilings": {r["scheme"]: r["nu_ceiling"] for r in d["rows"]},
            "coordinate_factors": dict(G1C_COORD_FACTORS), "consistent_with_G2_inputs": consistent,
            "scope": d["scope"]}


def build_handoff():
    # D31 (cobalt XA1G-m3): every result file goes through the strict loader (no NaN/Infinity, no duplicates)
    g0, i1, i2, ci, la, g2 = (_strict((HERE / n).read_bytes(), n) for n in (
        "g0_results.json", "g1_ig1_results_L200.json", "g1_ig2_results_L200.json", "cinf_cert_results.json",
        "tail_lemma_a.json", "g2_g3_results.json"))
    r_v0 = g0["G0a_pass"] is True  # gate: R_V0 = M^4/m^4 x G0a, computed, never a literal (D31)
    ladder = ["28.0033", "28.01", "28.1", "29", "30"]
    cinf = {r["c1"]: r for r in ci["results"]}
    prov = rtail_provenance()
    per_c1 = {}
    # D30 (pumice #2552): the declared cutoff (and Ig2 remainder order) must match the promoted label
    hdr_ok = (type(i1.get("L")) is int and i1["L"] == RLOW_L and type(i2.get("L")) is int and i2["L"] == RLOW_L
              and type(i2.get("K_remainder")) is int and i2["K_remainder"] == RLOW_IG2_K)
    for s in ladder:
        # D25 (pumice #2402): require the frozen L = 200 counts, not just "all certified"
        rlow = hdr_ok and all(type(f["ladder"][s][k]) is int and f["ladder"][s][k] == RLOW_COUNTS[lab]
                              for f, lab in ((i1, "Ig1"), (i2, "Ig2")) for k in ("n_spins", "n_certified_positive"))
        linf = cinf[s]["certified"] is True  # D31: a truthy string such as "false" is not True
        linf_neg = cinf[s]["mid"]["status"] == "NEGATIVE" or cinf[s]["low"]["status"] == "NEGATIVE"
        rtail_rigorous = all(Fraction(s) in p["_rungs"] for p in prov.values())  # D23: both audited routes
        if linf_neg:
            grade = "FAIL"
        elif r_v0 and rlow and linf and rtail_rigorous:
            grade = "CERTIFIED"
        elif r_v0 and rlow and linf:
            grade = "CERTIFIED-FINITE"
        else:
            grade = "OPEN"
        per_c1[s] = {"R_V0": r_v0, "R_low_l_le_200_exact": rlow, "l_infinity_limit_certified": linf,
                     "l_infinity_negative_certified": linf_neg, "R_tail_finite_l_gt_200_rigorous": rtail_rigorous,
                     "G1_grade": grade}
    c1_star = next((s for s in ladder if per_c1[s]["G1_grade"] in ("CERTIFIED", "CERTIFIED-FINITE")), None)
    prim = g2["M_eq_me_primary"]
    g2_c1 = next((k for k in ladder if Fraction(k) == Fraction(g2["c1_star"])), None)
    g2_grade_c1 = per_c1.get(G2_FROZEN_C1, {}).get("G1_grade")
    g1c = g1c_import(g2)
    # D25 (pumice #2402): G2 is bound to the frozen rung 28.01 (#1596), independent of the recomputed c1_star,
    # and PASS requires the G1c import to agree with the G2 inputs.
    # D31 (cobalt XA1G-m3): PASS also needs the sign-discrimination control, with exact booleans
    if not (g2["G2_pass_primary"] is True and g2["G2_discriminates_sign"] is True and g2_c1 == G2_FROZEN_C1
            and g1c["consistent_with_G2_inputs"] is True):
        g2_grade = "FAIL"
    elif g2_grade_c1 == "CERTIFIED":
        g2_grade = "PASS"
    elif g2_grade_c1 == "CERTIFIED-FINITE":
        g2_grade = "PASS-CONDITIONAL-ON-R_TAIL"
    else:
        g2_grade = "FAIL"
    handoff = {
        "schema": "wave25_A1_loop_handoff_v1",
        "lane": "Wave 25 lane A1-loop (Link 1): HMRV Example-1 IR-regulated functional, SM positive control",
        "design_gate_sha256": sha("design_gate.json"),
        "G0_all_pass": all(g0[k] is True for k in ("G0a_pass", "G0b_pass", "G0c_pass", "G0d_pass")),
        "G1_per_c1": per_c1,
        "c1_star": c1_star,
        "hmrv_delta_0p0033_refuted": per_c1["28.0033"]["G1_grade"] == "FAIL",
        "c1_28p0033_negative_at_b": cinf["28.0033"]["mid"].get("at"),
        "tail_lemma_A_all_ladder": all(r["lemma_holds"] is True for r in la),
        "R_tail_provenance": {k: {kk: vv for kk, vv in v.items() if kk != "_rungs"} for k, v in prov.items()},
        "R_tail_routes_agree_28p0033_refuted": all(v["refutes_28p0033"] for v in prov.values()),
        "G2": {"c1_used": g2_c1, "M_GeV": prim["M_GeV"], "log_M_over_mIR": prim["log_M_over_mIR"],
               "allowed_negativity_units_1_over_M2MP2": prim["allowed_negativity_units_1_over_M2MP2"],
               "g2_SM_lower_units_1_over_M2MP2": prim["g2_SM_lower_units_1_over_M2MP2"],
               "g2_SM_total_units_1_over_M2MP2": prim["g2_SM_total_units_1_over_M2MP2"],
               "k_star": prim["k_star"], "k_star_total_informational": prim["k_star_total_informational"],
               "SM_inside": g2["G2_pass_primary"],
               "reverse_SM_excluded": g2["G2_discriminates_sign"],
               "grade": g2_grade, "G1c_import": g1c},
        "G3_beta_SM_GeV-2": g2["G3"]["beta_SM_fermions_plus_W_GeV-2"],
        "G3_beta_SM_interval_GeV-2": g2["G3"]["beta_SM_interval_GeV-2"],
        "G3_beta_SM_interval_HMRV_mostly_plus_GeV-2": g2["G3"]["beta_SM_interval_HMRV_mostly_plus_GeV-2"],
        "G3_sign_convention": g2["G3"]["sign_convention"],
        "inputs_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((HERE / "inputs").iterdir())},
        "link1_pass_claimed": False,
        "remote_spend_usd": 0,
    }
    return handoff


def main():
    steps = [] if "--handoff-only" in sys.argv else STEPS
    for step in steps:
        print(">>", " ".join(step), flush=True)
        subprocess.run([sys.executable, *step], cwd=HERE, check=True)
    h = build_handoff()
    with open(HERE / "wave25_handoff.json", "w") as fh:
        json.dump(h, fh, indent=2, allow_nan=False)
    print(json.dumps({k: h[k] for k in ("G0_all_pass", "c1_star", "hmrv_delta_0p0033_refuted", "G2")}, indent=1))


if __name__ == "__main__":
    main()
