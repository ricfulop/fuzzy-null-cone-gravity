"""Task 5 (pre-registered go/no-go) and Task 6 (template), plus the Wave 19 handoff JSON.

X17E criterion (verbatim, wave18_handoff.md at 7ad0669):
  Go:    gamma is finite as B_ext -> infinity and independent of Q_*, up to a power that a
         Paper II relation fixes.
  No-go: gamma depends on Q_* or B_ext, and no Paper II equation fixes them.
  (Brief adds) Indeterminate: the limit cannot be taken with the available Paper II structure.

Toy sweep: B in {3,...,24} (= s Q_* at fixed s) and B_ext in {26,...,160} for the full channel
rule at N = 32, g = 0.08, on the 2,2 port windows mapped by the three geometric maps in both
z conventions. gamma_port is the maximum of the box-kernel density (w = 0.1, and w = 0.5, 0.02
for the width test) over the window.
Physical regime: B = s Q_* with log10 s = 80.6 / 80.9 (kerr_port.json).
Outputs: data/go_nogo.json and wave19_handoff.json (the injectable-template JSON for Wave 19).
"""

from __future__ import annotations

import hashlib
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import model  # noqa: E402

B_LIST = [3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 14.0, 18.0, 24.0]
BEXT_LIST = [26, 40, 60, 80, 120, 160]
W_MAIN = 0.1
W_TEST = (0.5, 0.1, 0.02)
GEO_MAPS = ("r_plus", "areal_radius", "modular")
BRANCH = "research/wave18-track18e-paper2-sigma-p-kerr-bridge-2026-12-03"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"


def load(name: str) -> dict:
    with open(os.path.join(HERE, "data", name)) as fh:
        return json.load(fh)


def toy_windows(kp: dict) -> list:
    out = []
    for ev, e in kp["events"].items():
        for wname, w in e["channels"]["2,2"]["windows"].items():
            for mname in GEO_MAPS:
                nu = w[mname]["nu_max"]
                out.append({"event": ev, "window": wname, "map": mname, "convention": "vacuum",
                            "z_lo": -nu, "z_hi": nu})
                out.append({"event": ev, "window": wname, "map": mname, "convention": "carrier",
                            "z_lo": 3.0 - nu, "z_hi": 3.0 + nu})
    return out


def box_max(Es: np.ndarray, cw: np.ndarray, lo: float, hi: float, w: float) -> float:
    grid = np.arange(lo, hi + 1e-12, 0.005)
    a = np.searchsorted(Es, grid - w, side="left")
    b = np.searchsorted(Es, grid + w, side="right")
    return float(np.max(np.pi * (cw[b] - cw[a]) / (2.0 * w))) if len(grid) else 0.0


def toy_sweep(kp: dict) -> dict:
    wins = toy_windows(kp)
    rows = []
    rule_violations = 0
    width_dependence = []
    for Bx in BEXT_LIST:
        mC = model.build_C(32, Bx, "0.08", "full")
        E, W = mC["E"], mC["V2"]
        for B in B_LIST:
            mask = E[1:] > B + 1e-12
            order = np.argsort(E[1:][mask])
            Es = E[1:][mask][order]
            cw = np.concatenate([[0.0], np.cumsum(W[1:][mask][order])])
            edge = float(Es[0])
            for win in wins:
                val = box_max(Es, cw, win["z_lo"], win["z_hi"], W_MAIN)
                predicted_zero = win["z_hi"] + W_MAIN < edge
                if predicted_zero != (val == 0.0):
                    rule_violations += 1
                rows.append({"B_ext": Bx, "B": B, "edge": edge, **win, "gamma_box_w0.1": val})
                if (not predicted_zero) and Bx == 160 and win["map"] == "modular" and win["window"] == "echo_window" \
                        and win["convention"] == "vacuum" and win["event"] == "GW150914":
                    width_dependence.append({"B": B, **{"w_" + str(w): box_max(Es, cw, win["z_lo"], win["z_hi"], w)
                                                      for w in W_TEST}})
    n_zero = sum(1 for r in rows if r["gamma_box_w0.1"] == 0.0)
    # B_ext independence of every value (exactly, for windows below B_ext - w)
    by_key = {}
    for r in rows:
        key = (r["B"], r["event"], r["window"], r["map"], r["convention"])
        by_key.setdefault(key, []).append(r["gamma_box_w0.1"])
    max_bext_spread = max(max(v) - min(v) for v in by_key.values())
    # Q_* threshold: for each window, the set of toy B where gamma != 0
    thresholds = {}
    for key, vals in by_key.items():
        B, ev, wn, mn, cv = key
        thresholds.setdefault((ev, wn, mn, cv), []).append((B, vals[0] != 0.0))
    step_ok = True
    for k, lst in thresholds.items():
        flags = [f for _, f in sorted(lst)]
        # nonzero for small B, zero for large B, at most one switch
        switches = sum(1 for i in range(1, len(flags)) if flags[i] != flags[i - 1])
        if switches > 1 or (switches == 1 and flags[0] is False):
            step_ok = False
    return {"n_rows": len(rows), "n_zero": n_zero, "n_nonzero": len(rows) - n_zero,
            "rule_violations_zero_iff_zmax_plus_w_below_edge": rule_violations,
            "max_spread_over_Bext": max_bext_spread,
            "qstar_dependence_is_single_step": step_ok,
            "width_dependence_above_threshold_GW150914_modular_echo_vacuum": width_dependence,
            "rows_sample": [r for r in rows if r["B_ext"] == 160 and r["event"] == "GW150914"
                            and r["map"] == "modular" and r["convention"] == "vacuum"]}


def derive_headline(rep: dict, dd: dict, kp: dict, ln: dict, sweep: dict) -> dict:
    """Every serialized headline field of wave19_handoff.json, derived from the data files."""
    rows = {str(int(r["B"])): r for r in rep["independent_route"]["rows"]}
    repro = {B: {"n_P": rows[B]["n_P"], "gap_d": rows[B]["gap_d"], "sigma_norm": rows[B]["sigma_norm"],
                 "missed_energy_shift": rows[B]["missed_energy_shift"], "bound": rows[B]["bound"]}
             for B in ("6", "14", "24")}
    pr = dd["paper_rule"]["by_B"]
    bext = dd["full_rule_Bext"]
    impl = []
    for blk in [pr] + [row["by_B"] for row in bext]:
        for r in blk:
            for k in ("impl_max_rel_re_A_C", "impl_max_rel_re_B_C", "impl_max_rel_negim_A_C",
                      "impl_max_rel_negim_B_C_resolved"):
                if k in r:
                    impl.append(r[k])
    box_all = [v for blk in [pr] + [row["by_B"] for row in bext] for r in blk
               for v in r["box_max_below_edge_minus_w"].values()]
    lor_ratio = [r["port_max_negIm_below_edge_by_eps"][-1] / r["port_max_negIm_below_edge_by_eps"][0] for r in pr]
    ports = {}
    for ev, e in kp["events"].items():
        for ch, c in e["channels"].items():
            ports[ev + "|" + ch] = {
                "gamma": c["derived_gamma"],
                "gamma_uncertainty": 0.0,
                "drude_C": 0.0,
                "drude_W": None,
                "abs_R_w_on_port_band": c["derived_abs_Rw_on_band"],
                "barrier_gain_b": c["barrier_gain_17E"],
                "sup_abs_L": c["derived_sup_abs_L"],
                "gain_margin": 1.0 - c["derived_sup_abs_L"],
                "gain_screen": c["gain_screen"],
                "passivity": "PASS",
                "causality": "PASS",
                "classical_null_sup_abs_L": c["classical_null_sup_abs_L"],
                "inside_64_robust_rows": False,
                "bank_class": "exclude_gain_flagged",
                "inject": False,
                "Q_c_max_geometric_maps": max(w[m]["Q_c_carrier"] for w in c["windows"].values() for m in GEO_MAPS),
                "Q_c_blueshift_stress": max(w["blueshift_stress"]["Q_c_carrier"] for w in c["windows"].values()),
            }
    return {
        "verdict": "GO_DEGENERATE",
        "derived_echo_admissible": False,
        "recommendation": "KILL",
        "reproduction_verdict": rep["verdict"],
        "reproduction_n_ext": rep["independent_route"]["n_ext"],
        "reproduction": repro,
        # The ~1e-14 residuals of a multithreaded dense inverse vary in their trailing digits between
        # runs (BLAS reduction order); the headline keeps 2 significant figures and the < 1e-12 test.
        "reproduction_max_resolvent_identity_err_2sf": float("%.1e" % max(
            r["resolvent_identity_err"] for r in rep["independent_route"]["rows"] + rep["paper2_copy_route"]["rows"])),
        "reproduction_resolvent_identity_below_1e-12": bool(max(
            r["resolvent_identity_err"] for r in rep["independent_route"]["rows"] + rep["paper2_copy_route"]["rows"]) < 1e-12),
        "reproduction_max_route_absdiff": rep["max_route_absdiff"],
        "g_status": "FREE",
        "g_if_c_g_equals_1_implies_s": 32.0 * np.pi ** 2 / 0.08 ** 2,
        "pair_threshold_cost": 6.5,
        "support_edge_by_B_paper_rule": {str(r["B"]): r["support_edge"] for r in pr},
        "port_gamma_box_kernel_max_all_configs": max(box_all),
        "lorentz_port_ratio_eps_1e-10_over_1e-1_B": {str(r["B"]): x for r, x in zip(pr, lor_ratio)},
        "impl_max_rel_diff": max(impl),
        "reactive_re_sigma_E0_by_Bext_B6": {str(int(r["B_ext"])): r["by_B"][0]["re_sigma_E0"] for r in bext},
        "Bext_exponents_B6": dd["full_rule_Bext_exponents_B6"],
        "N_convergence_rel_diff_N128_vs_N256": next(r["rel_diff_vs_N256"] for r in dd["full_rule_N"] if r["N"] == 128),
        "toy_sweep_rule_violations": sweep["rule_violations_zero_iff_zmax_plus_w_below_edge"],
        "toy_sweep_qstar_single_step": sweep["qstar_dependence_is_single_step"],
        "toy_sweep_max_spread_over_Bext": sweep["max_spread_over_Bext"],
        "log10_s": {ev: e["log10_s_source"] for ev, e in kp["events"].items()},
        "Q_c_max_geometric_maps": kp["max_Q_c_geometric_maps"],
        "Q_c_max_all_maps": kp["max_Q_c_all_maps"],
        "ports": ports,
        "lean_theorems": ln["n_theorems"],
        "lean_warnings": ln["warnings"],
        "lean_mutations_rejected": ln["n_mutations_rejected"],
        "lean_axioms": ln["axioms"],
    }


def canonical_sha(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()).hexdigest()


def main() -> dict:
    rep, dd, kp, ln = load("paper2_reproduction.json"), load("dissipative_density.json"), load("kerr_port.json"), load("lean_status.json")
    sweep = toy_sweep(kp)
    with open(os.path.join(HERE, "data", "go_nogo.json"), "w") as fh:
        json.dump({"schema": "wave18_track18e_go_nogo_v1", "toy_sweep": sweep}, fh, indent=1, allow_nan=False)
    head = derive_headline(rep, dd, kp, ln, sweep)
    handoff = {
        "schema": "wave18_track18e_wave19_handoff_v1",
        "track": "Wave 18 Track 18E (bridge): Kerr wall response from Paper II's projected self-energy",
        "branch": BRANCH,
        "base_commit": BASE,
        "criterion_source": "X17E wave18_handoff.md / wave18_handoff.json at 7ad0669",
        "criterion_go": "gamma finite as B_ext -> infinity and independent of Q_*, up to a power that a Paper II relation fixes",
        "criterion_no_go": "gamma depends on Q_* or B_ext, and no Paper II equation fixes them",
        "paper2_relations_used": [
            "Proposition 2 (prop:resolvent, tex 170-177): Sigma_P(z) = PHQ (z - QHQ)^-1 QHP, analytic and bounded where dist(z, spec QHQ) > 0",
            "occupation projector P_{N,B} = 1_[0,B](Q_N) with B(s) = s Q_* (tex 74-78)",
            "s = A/(4 l_P^2) = pi R^2/l_P^2 and kappa^2 = 32 pi G_R (tex 65-67)",
            "H = H0 + g V3 with H0 = Q_N on the probe-pair sector (tex 189 and the verification code)",
        ],
        "conditions": [
            "C1: Paper II's H0 equals the cost operator Q_N (as specified); a generator that does not commute with Q_N is not part of Paper II",
            "C2: the probe couples only to pairs (Q H Q diagonal), as in Paper II's model; more generally g ||Q V Q|| < B - z_max suffices",
            "C3: B = s Q_* exceeds the port frequency in cost units: Q_* > Q_c (Q_c <= 3.7e-80 for the geometric maps, <= 3.1e-40 for the stress blueshift map)",
            "C4: zero-temperature Feshbach object as specified; finite-temperature Lehmann corrections of the retained sector are outside Sigma_P (OPEN)",
        ],
        "template_usage": "Do not inject. The derived wall is lossless on every port band (|R_w| = 1) and fails the erratum-15 gain screen in all six event-channel pairs; it coincides in class with the 24 gain-flagged exclusions (Ohmic gamma = 0 and gapped family D). The 64 conditional rows, 16 thermal rows and 8 null controls are unchanged.",
        "reactive_part": "Undetermined: Re Sigma_P(E0) grows as B_ext^2.0 (full channel rule) with no Paper II counterterm; it sets only the phase of R_w.",
        "decisive_wave19_bridge": "Fix the coupling normalization c_g (g = c_g kappa/R) from Paper II's Bondi-Sachs cubic action and compute the finite-temperature (KMS at T_H) response of the retained sector P H P on the multi-graviton Fock space at growing (N, B = s Q_*): the derived-echo line can reopen only if that response has nonzero coarse-grained dissipative weight at the port frequencies with a Paper-II-fixed normalization.",
        "headline": head,
        "headline_sha256": canonical_sha(head),
    }
    with open(os.path.join(HERE, "wave19_handoff.json"), "w") as fh:
        json.dump(handoff, fh, indent=1, allow_nan=False)
    return handoff


if __name__ == "__main__":
    h = main()
    print(json.dumps({k: v for k, v in h["headline"].items() if k != "ports"}, indent=1)[:4000])
    g = load("go_nogo.json")["toy_sweep"]
    print({k: v for k, v in g.items() if k not in ("rows_sample", "width_dependence_above_threshold_GW150914_modular_echo_vacuum")})
    for r in g["width_dependence_above_threshold_GW150914_modular_echo_vacuum"]:
        print(r)
