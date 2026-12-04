"""Wilson coefficients of the 4D graviton amplitude and joint membership in the Attack 1 cone (R = 6, 8).

Units of Attack 1: 8 pi G = 1, gap mass M_gap = 1 (string level).  Type II Virasoro-Shapiro tree:
f = 1/(s t u) + 2 zeta(3) + 2 zeta(5) sigma2 + 2 zeta(3)^2 sigma3 + ...  so (g0, g2, g3) = (2z3, 2z5, 2z3^2),
a3 = f0 = 0.  a3 = 0 is justified ONLY by unbroken 4D N = 1 supersymmetry (the R^3 helicity structure is
forbidden by the SUSY Ward identity; heavy-multiplet loops enter as supertraces sum (-1)^(2s)(2s+1) c = 0 for
complete N = 1 multiplets).  Photon LIV bounds are not used.  After SUSY breaking a3 is bounded below by an
explicit estimate and the cone window in a3 is measured.
The cone test re-uses the pinned Attack 1 kernel (exact_sum_rules_4d.py on main) and the Gate 0 hardened
Farkas verifier (export_hardened_farkas.py, Wave 14 Gate 0 mirror); the fixed-point Clarabel formulation follows
the clean Wave 14 Gate 4 gravity.py.  Writes wilson_coefficients.json and cone_membership.json.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import sys
import time
from hashlib import sha256
from pathlib import Path

import clarabel
import mpmath as mp
import numpy as np
from scipy.sparse import csc_matrix, coo_matrix, vstack

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
ATTACK = REPO / "exploratory/nonstring_4d_graviton/attack1_extremal_spectrum"
GATE0 = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate0-hardening-and-dispatch-2026-12-02")
from fractions import Fraction
LOOP_A3_PER_STATE_OVER_G = {"0": Fraction(2, 630), "1/2": Fraction(-4, 630), "1": Fraction(6, 630),
                            "3/2": Fraction(-8, 630), "2": Fraction(10, 630)}


def wilson_coefficients(m32_over_mgap_sq=1e-16):
    z3, z5 = mp.zeta(3), mp.zeta(5)
    G = 1 / (8 * mp.pi)
    # massive N = 1 multiplets: chiral (0, 0, 1/2), vector (1, 1/2, 1/2, 0), gravitino (3/2, 1, 1, 1/2),
    # spin-2 (2, 3/2, 3/2, 1); per-state coefficient 2 (-1)^(2s) (2s+1) / 630 (loop_1_models, arXiv:2201.06602)
    multiplets = {"chiral": {"0": 2, "1/2": 1}, "vector": {"1": 1, "1/2": 2, "0": 1},
                  "gravitino": {"3/2": 1, "1": 2, "1/2": 1}, "massive_spin2": {"2": 1, "3/2": 2, "1": 1}}
    supertraces = {}
    for name, content in multiplets.items():
        # per-state coefficients from loop_1_models are (-1)^(2s)(2s+1)/630 x 2 ; weight by multiplicity
        tot = Fraction(0)
        for spin, mult in content.items():
            tot += mult * LOOP_A3_PER_STATE_OVER_G[spin]
        supertraces[name] = str(tot)
    n_split = 4 * (49 + 12) + 4 * 315
    a3_bound = float(G * n_split * float(max(abs(v) for v in LOOP_A3_PER_STATE_OVER_G.values())) * m32_over_mgap_sq)
    return {
        "units": "8 pi G = 1, M_gap = 1 (string scale)",
        "g0": float(2 * z3), "g2": float(2 * z5), "g3": float(2 * z3 ** 2), "a3": 0.0, "f0": 0.0,
        "exact": {"g0": "2 zeta(3)", "g2": "2 zeta(5)", "g3": "2 zeta(3)^2", "a3": "0", "f0": "0"},
        "a3_justification": "unbroken 4D N=1 SUSY Ward identity (tree and loops); NOT photon LIV data",
        "one_loop_supertrace_per_multiplet_a3_over_G": supertraces,
        "a3_after_susy_breaking_estimate": {"formula": "|a3| <~ G N_split max|c_s| (m_3/2/M_gap)^2",
                                            "N_split": n_split, "m32_over_Mgap_sq": m32_over_mgap_sq,
                                            "value": a3_bound},
        "missing": ["KK-graviton and KK-mode exchange (LVS: M_KK < M_s) not computed",
                    "flux/orientifold alpha'^3 and g_s corrections to g0 beyond the tree level not computed",
                    "the 315 U(1)_X singlets and moduli loops enter g0 with positive sign (O(N G^2)); not included"],
    }


def solve_fixed_point(system, g0, a3=0.0, f0=0.0):
    sc = system["M_sc_s"]
    p, q, r = (system[k] for k in ("M_0p_s", "M_4p_s", "M_04_s"))
    eq = np.concatenate((sc, p, q, r)).T
    rhs = system["v_pole_s"] + g0 * system["v_g0_s"] + a3 * system["v_a3_s"] + a3 * a3 * system["v_a3sq_s"] + f0 * system["v_f0_s"]
    n, m = len(sc), len(p)
    dim = n + 3 * m
    row, col, ent = list(range(n)), list(range(n)), [-1.0] * n
    for j in range(m):
        first = n + 3 * j
        row.extend((first, first, first + 1, first + 1, first + 2))
        col.extend((n + j, n + m + j, n + j, n + m + j, n + 2 * m + j))
        ent.extend((-1, -1, -1, 1, -2))
    ineq = coo_matrix((ent, (row, col)), shape=(dim, dim))
    mat = vstack((csc_matrix(eq), ineq), format="csc")
    cones = [clarabel.ZeroConeT(len(rhs)), clarabel.NonnegativeConeT(n)] + [clarabel.SecondOrderConeT(3)] * m
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.max_threads = 2
    sol = clarabel.DefaultSolver(csc_matrix((dim, dim)), np.zeros(dim), mat, np.r_[rhs, np.zeros(dim)], cones, st).solve()
    out = {"status": str(sol.status), "residual_inf": None}
    if str(sol.status) in ("Solved", "AlmostSolved"):
        x = np.array(sol.x)
        out["residual_inf"] = float(np.max(np.abs(eq @ x - rhs)))
    return out, rhs


def load_gate0():
    src = GATE0 / "export_hardened_farkas.py"
    spec = importlib.util.spec_from_file_location("gate0_farkas", src)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod, sha256(src.read_bytes()).hexdigest()


def dual_margin(verifier, system, rhs):
    d = verifier.solve_max_margin_farkas(system, rhs)
    return {k: (float(d[k]) if isinstance(d[k], (int, float, np.floating)) else str(d[k])) for k in ("status", "t_margin", "min_sc", "min_psd")}


def bisect(fun, lo, hi, it):
    flo = fun(lo)
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        if (fun(mid) > 0) == (flo > 0):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def cone(settings_list, quick=False):
    sys.path.insert(0, str(ATTACK))
    import exact_sum_rules_4d as esr
    verifier, vhash = load_gate0()
    g0_tree = float(2 * mp.zeta(3))
    results = []
    for R, n_m2, n_b, jmax in settings_list:
        t0 = time.time()
        ctx = esr.build_context(mode=esr.MODE_COUPLED, R=R, p_max_f=0.995, p_ir_f=0.01, n_m2=n_m2, n_b=n_b, j_max_discrete=jmax)
        system = esr.equilibrate_system(ctx)
        build = time.time() - t0
        entry = {"settings": {"R": R, "n_m2": n_m2, "n_b": n_b, "j_max": jmax, "p_max": 0.995, "p_ir": 0.01},
                 "build_seconds": build}
        fp, rhs = solve_fixed_point(system, g0_tree)
        entry["ftheory_tree_point"] = {"g0": g0_tree, "a3": 0.0, "f0": 0.0, "clarabel": fp,
                                       "gate0_dual": dual_margin(verifier, system, rhs)}
        # g0 threshold where the Gate 0 dual margin crosses zero (infeasibility certificate starts)
        def tmar(g0):
            r = system["v_pole_s"] + g0 * system["v_g0_s"]
            return verifier.solve_max_margin_farkas(system, r)["t_margin"]
        if not quick:
            entry["g0_dual_threshold"] = bisect(tmar, g0_tree, 50.0, 14 if R == 6 else 9)
            # a3 window at g0 = 2 zeta(3): Gate 0 dual margin on each side, exact raw-fraction check at |a3| = 3
            def rhs_a3(a3):
                return system["v_pole_s"] + g0_tree * system["v_g0_s"] + a3 * system["v_a3_s"] + a3 * a3 * system["v_a3sq_s"]
            amar = lambda a3: verifier.solve_max_margin_farkas(system, rhs_a3(a3))["t_margin"]
            entry["a3_dual_margin_probes"] = {str(a): float(amar(a)) for a in (-3.0, -1.0, -0.1, 0.1, 1.0, 3.0)}
            win = {}
            for side, far in (("upper", 3.0), ("lower", -3.0)):
                win[side] = bisect(amar, 0.0, far, 12 if R == 6 else 7) if amar(far) > 0 else None
                d = verifier.solve_max_margin_farkas(system, rhs_a3(far))
                if min(d["t_margin"], d["min_sc"], d["min_psd"]) > 0:
                    integer_dual = [int(round(x / d["y_max_abs"] * 10**12)) for x in d["y"]]
                    chk = verifier._verify_raw_fraction_dual(f"a3_{far}", system["M_sc_s"], system["M_0p_s"],
                                                             system["M_4p_s"], system["M_04_s"], rhs_a3(far), integer_dual)
                    win[f"exact_raw_fraction_check_at_{far}"] = {k: float(v) for k, v in chk.items()}
            entry["a3_window_at_g0_2zeta3"] = win
        entry["total_seconds"] = time.time() - t0
        results.append(entry)
        print(json.dumps(entry)[:600], flush=True)
    return {"attack_kernel_sha256": sha256((ATTACK / "exact_sum_rules_4d.py").read_bytes()).hexdigest(),
            "gate0_verifier_sha256": vhash, "mode": "MODE_COUPLED", "results": results,
            "reading": ("feasible/AlmostSolved = no certificate against the point at this truncation (NOT a proof of "
                        "consistency); positive Gate 0 dual margin = certified infeasible at this truncation")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--wilson-only", action="store_true")
    args = ap.parse_args()
    handoff = json.loads((HERE / "stabilized_moduli_handoff.json").read_text())
    rep, gut = handoff["representative_point"], handoff["gut_on_big_cycle_g_s_0p2"]["solution"]
    ratio = lambda p: (p["m_3/2_GeV"] / p["M_string_GeV"]) ** 2
    wc = wilson_coefficients(ratio(gut))
    wc["a3_estimate_points"] = {"gut_on_big_cycle": wilson_coefficients(ratio(gut))["a3_after_susy_breaking_estimate"],
                                "representative_lvs": wilson_coefficients(ratio(rep))["a3_after_susy_breaking_estimate"]}
    mp_red = 2.435e18
    counts = {"MSSM_helicity_states": 4 * (49 + 12), "U1X_singlets_1_-5": 4 * 315,
              "moduli_chiral_KMW_lower_bound": 4 * (4 + 77 + 1), "gravity": 4}
    n_fields = sum(counts.values())
    species = {"counts": counts, "N_fields": n_fields, "Lambda_fields_GeV": mp_red / n_fields ** 0.5}
    for tag, pnt in (("gut_on_big_cycle", gut), ("representative_lvs", rep)):
        tower = mp_red ** 0.25 * pnt["M_KK_GeV"] ** 0.75          # six KK dimensions: M_P^(2/8) M_KK^(6/8)
        species[tag] = {"M_KK_GeV": pnt["M_KK_GeV"], "M_string_GeV": pnt["M_string_GeV"],
                        "Lambda_KK_tower_GeV": tower, "Lambda_species_GeV": min(tower, species["Lambda_fields_GeV"])}
    wc["species_scale"] = species
    wc["a3_cone_window_reference"] = "cone_membership.json: |a3| < ~1.3 at R = 6, 8 (breaking estimate <= 2e-11)"
    with open(HERE / "wilson_coefficients.json", "w") as f:
        json.dump(wc, f, indent=1, allow_nan=False)
    if args.wilson_only:
        return
    settings = [(6, 6, 8, 8), (8, 24, 36, 20)]
    out = cone(settings, quick=args.quick)
    with open(HERE / "cone_membership.json", "w") as f:
        json.dump(out, f, indent=1, allow_nan=False)


if __name__ == "__main__":
    main()
