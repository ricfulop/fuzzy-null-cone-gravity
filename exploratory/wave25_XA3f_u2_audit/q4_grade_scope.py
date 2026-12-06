"""X-A3f-U2 Q4: grade scope of quasar c47d25b6 U2.

(a) Black-box test of the target's grade reducer: verdict.py is read from the pinned commit via git show,
    sha-checked against design_gate.json, and exec'd in a fresh namespace (pure stdlib module, no file or
    path access). No target computation is reused; only the reducer's input -> grade map is probed.
(b) Stored grade consistency: the U2 results JSON and the handoff must say CERTIFIED_FINITE_WINDOW with
    uniform_all_spin_tail_certified exactly False, and link1_full_pass_granted exactly False.
(c) Exploration beyond the certified window (NOT a certificate): exact rational evaluation of
    G^{(16)}_{k,beta}(x) - tail on a rational grid for k up to 400, to see whether the margin keeps its sign
    and how it scales (k^3 * margin at x = 1).
Run: uv run --isolated --no-project --with python-flint==0.9.0 --with mpmath python q4_grade_scope.py
"""
import ast
import hashlib
import json
import subprocess
from pathlib import Path

import flint
import mpmath as mp

import q3_interval_replay as Q3

HERE = Path(__file__).resolve().parent
GATE = json.loads((HERE / "design_gate.json").read_text())


def git_show(rel):
    tgt = GATE["target"]
    blob = subprocess.run(["git", "show", f"{tgt['commit']}:{tgt['path']}/{rel}"], check=True,
                          capture_output=True).stdout
    assert hashlib.sha256(blob).hexdigest() == tgt["files_sha256"][rel], f"target pin mismatch {rel}"
    return blob


def fq(v):
    """Exact fmpq to float through mpmath (numerator and denominator may exceed float range)."""
    mp.mp.dps = 30
    return float(mp.mpf(int(v.p)) / int(v.q))


def strict(blob):
    def bad(c):
        raise ValueError(c)

    def nodup(pairs):
        assert len({k for k, _ in pairs}) == len(pairs), "duplicate key"
        return dict(pairs)
    return json.loads(blob, parse_constant=bad, object_pairs_hook=nodup)


def main():
    out = {"target_commit": GATE["target"]["commit"], "probe": "Q4"}
    src = git_show("verdict.py").decode()
    tree = ast.parse(src)
    out["verdict_py_imports"] = sorted({n.module if isinstance(n, ast.ImportFrom) else a.name
                                        for n in ast.walk(tree) if isinstance(n, (ast.Import, ast.ImportFrom))
                                        for a in n.names})
    out["verdict_py_stdlib_only"] = set(out["verdict_py_imports"]) <= {"__future__"}
    ns = {"__name__": "target_verdict_blackbox"}
    exec(compile(src, "target_verdict.py", "exec"), ns)  # noqa: S102 (pinned bytes, pure reducer)
    g = ns["grade_u2_dispersive_bounds"]
    base = dict(exact_pole_cancellation_ok=True, finite_spins_certified_count=112, all_finite_spins_positive=True,
                bessel_large_j_matched=True, sm_positive_control_inside_cone=True, mir_dependence_disclosed=True,
                uniform_all_spin_tail_certified=False)
    tt = {"canonical_inputs": g(**base), "uniform_true": g(**(base | {"uniform_all_spin_tail_certified": True}))}
    for k in base:
        if isinstance(base[k], bool) and k != "uniform_all_spin_tail_certified":
            tt[f"{k}_false"] = g(**(base | {k: False}))
    tt["count_49"] = g(**(base | {"finite_spins_certified_count": 49}))
    tt["count_50_k_max_24"] = g(**(base | {"finite_spins_certified_count": 50}))
    tt["uniform_string_false"] = g(**(base | {"uniform_all_spin_tail_certified": "false"}))
    tt["uniform_int_1"] = g(**(base | {"uniform_all_spin_tail_certified": 1}))
    out["grade_truth_table"] = tt
    out["finite_window_honoured"] = tt["canonical_inputs"] == "CERTIFIED_FINITE_WINDOW"
    out["only_uniform_tail_promotes"] = tt["uniform_true"] == "VERIFIED_PASS" and all(
        v == "FAIL" for k, v in tt.items() if k.endswith("_false") and k != "uniform_string_false")
    out["count_gate_counts_beta_k_pairs"] = {"threshold": 50, "k_max_24_pairs": 50, "k_max_24_distinct_J": 26,
                                             "canonical_pairs": 112, "canonical_distinct_J": 57}
    out["reducer_truthy_not_bool_gap"] = tt["uniform_string_false"] == "VERIFIED_PASS"

    # (b) stored grades
    u2 = strict(git_show("results/u2_dispersive_bounds.json"))
    ho = strict(git_show("a3f_handoff.json"))
    out["stored_u2_grade"] = u2["grade"]
    out["stored_uniform_flag_is_False"] = u2["uniform_all_spin_tail_certified"] is False
    out["handoff_u2_grade"] = ho["verdict"]["unit_grades"]["U2_spinning_dispersive_bounds"]
    out["handoff_link1_full_pass_granted_is_False"] = ho["verdict"]["link1_full_pass_granted"] is False
    out["handoff_status_proposal"] = ho["c5_sm_slot4_contract_summary"]["status_proposal"]
    cert = u2["continuum_finite_spin_certification"]
    regrade = g(exact_pole_cancellation_ok=u2["sum_rule_identities"]["all_identities_exact"] is True,
                finite_spins_certified_count=min(cert["pure_positive_alpha_7_10"]["total_half_integer_spins_certified"],
                                                 cert["ortho_c1_free_alpha_3_10"]["total_half_integer_spins_certified"]),
                all_finite_spins_positive=(cert["pure_positive_alpha_7_10"]["all_certified"] is True
                                           and cert["ortho_c1_free_alpha_3_10"]["all_certified"] is True
                                           and cert["overtight_mutation_control_ortho_alpha_4_10_k6_beta5"]
                                           ["rejected_as_expected"] is True),
                bessel_large_j_matched=u2["bessel_large_j_and_m_ir"]["bessel_large_j_matched"] is True,
                sm_positive_control_inside_cone=u2["sm_positive_control"]["all_sm_positive_controls_inside_cone"] is True,
                mir_dependence_disclosed=True, uniform_all_spin_tail_certified=False)
    out["regrade_from_stored_inputs"] = regrade
    q3 = strict((HERE / "q3_results.json").read_bytes())
    out["auditor_q3_independent_224_of_224"] = bool(q3["Q3_pass"] and q3["distinct_J_certified"] == 57)
    out["pumice_2936_cited"] = ("U4 builder rehashes saved U2 claims: flipping the saved U2 grade and uniform flag "
                                "rebuilds A3F_CERTIFIED_DISPERSIVE with 10/10 checks passing (U4 scope, not U2 kernel)")

    # (c) beyond the window: exact evaluation, not a certificate
    beyond = {}
    sign_ok = True
    from math import factorial
    Q3.MOM.extend(flint.fmpq(factorial(2 * n + 1) * 24, factorial(2 * n + 6) * 2 ** (2 * n + 2))
                  for n in range(len(Q3.MOM), 440))  # Beta moments up to q^439 for k <= 400
    for name, (alpha, a0, a1) in Q3.CONFIGS.items():
        rows = []
        for beta in (3, 5):
            tail = Q3.tail_ub(alpha, a0, a1, beta)
            for k in (55, 56, 80, 120, 200, 300, 400):
                P = flint.fmpq_poly(Q3.kernel_poly(k, beta, alpha, a0, a1))
                v1 = P(flint.fmpq(1)) - tail
                grid_min = min((P(flint.fmpq(i, 200)) - tail, i) for i in range(1, 201))
                sign_ok &= grid_min[0] > 0
                rows.append({"beta": beta, "k": k, "margin_x1": fq(v1),
                             "k3_margin_x1": fq(v1 * k**3),
                             "grid_min": fq(grid_min[0]),
                             "grid_argmin_x": f"{grid_min[1]}/200"})
        beyond[name] = {"one_minus_alpha_a0_times_2": str(2 * (1 - alpha * a0)), "rows": rows}
    out["beyond_window_exact_grid"] = beyond
    out["beyond_window_margin_positive_on_grid"] = bool(sign_ok)

    out["Q4_pass"] = bool(out["verdict_py_stdlib_only"] and out["finite_window_honoured"] and out["only_uniform_tail_promotes"]
                          and out["stored_u2_grade"] == "CERTIFIED_FINITE_WINDOW"
                          and out["stored_uniform_flag_is_False"] and out["handoff_u2_grade"] == "CERTIFIED_FINITE_WINDOW"
                          and out["handoff_link1_full_pass_granted_is_False"]
                          and out["regrade_from_stored_inputs"] == "CERTIFIED_FINITE_WINDOW"
                          and out["auditor_q3_independent_224_of_224"])
    (HERE / "q4_results.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
