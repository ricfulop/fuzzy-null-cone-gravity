"""A3b G1 grade (D41), computed from the frozen G1 pass rule and the stored G1 pieces (D32-D40), never typed in.

Frozen rule: "low-energy side exact, high-energy kernel matrix shown positive semidefinite by construction (generalized
optical theorem), and at least one combination whose low-energy side does not vanish at zero transfer".
  exact low side      : results/a3b_g1_low_side.json + a3b_g1_cut_signs.json (sympy, D33/D34)
  PSD kernel matrix   : results/a3b_g1_kernel_table.json (D38) + a3b_g1_prefactor_check.json (D40)
  zero-transfer combo : K_a = s + a (a constant) gives low side 1/t + 4 a beta^2 (D33 linearity); both cut weights
                        (s + a on the s cut, u + t - a on the u cut) are positive for -M^2 < a < M^2 + t, and at t = 0 the
                        off-diagonal kernels vanish (sin^{|l-l'|}(0) = 0), so the forward kernel matrix is diagonal with
                        nonnegative entries; the beta^2 part 4 a beta^2 survives at t = 0.
Scope (D35): the 1/t graviton pole diverges at t = 0, so this combination binds only after the G2 IR regulator and
smearing; G1 asserts the structure, not a bound.
"""
from __future__ import annotations

import json
import os

import sympy as sp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(HERE, "results")


def _load(name):
    with open(os.path.join(R, name)) as f:
        return json.load(f, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)),
                         object_pairs_hook=_no_dup)


def _no_dup(pairs):
    keys = [k for k, _ in pairs]
    if len(keys) != len(set(keys)):
        raise ValueError("duplicate key")
    return dict(pairs)


def evidence():
    low, cut, ker, pre = (_load(n) for n in ("a3b_g1_low_side.json", "a3b_g1_cut_signs.json",
                                              "a3b_g1_kernel_table.json", "a3b_g1_prefactor_check.json"))
    s, t, a, beta, M2 = sp.symbols("s t a beta M2")
    ns = {"beta": beta, "t": t, "s": s}
    L0 = sp.sympify(low["sum_rules"]["n0"]["low_side_small_arc"], locals=ns)
    L1 = sp.sympify(low["sum_rules"]["n1"]["low_side_small_arc"], locals=ns)
    combo = sp.simplify(L1 + a * L0)
    beta_part_t0 = sp.simplify(sp.limit(combo - L1, t, 0))
    # cut weights of K_a over the whole window (@helix #2096): s' = M2 + X (X >= 0), w = 2 M2 + t > 0,
    # a = -M2 + y w (0 < y < 1); then s' + a = X + y w and s' + t - a = X + (1 - y) w identically
    X, y, wv = sp.symbols("X y w", positive=True)
    sprime, tt = M2 + X, wv - 2 * M2
    aa = -M2 + y * wv
    window_ok = (sp.simplify((sprime + aa) - (X + y * wv)) == 0
                 and sp.simplify((sprime + tt - aa) - (X + (1 - y) * wv)) == 0)
    key = "d_over_half_angle_polynomial_in_cos_J_le_%d" % ker["J_max_checked"]
    offdiag_t0 = all(sp.sin(0) ** r["half_angle_powers_sin_cos"][0] == 0
                     for r in ker["classes"].values() if r["lambda_in_out"][0] != r["lambda_in_out"][1])
    return {
        "low_side_exact": bool(sp.simplify(L0 - 4 * beta ** 2) == 0 and sp.simplify(L1 - 1 / t) == 0
                               and all(cut["toy_cut_formula_checks"].values())),
        "kernels_regular_all_classes": all(r[key] for r in ker["classes"].values()) and len(ker["classes"]) == 6,
        "prefactors_verified": pre["all_pass"] is True,
        "psd_by_construction_control": ker["psd_harness_control_nonneg_real"] is True,
        "zero_transfer_combination": "K_a = s + a",
        "zero_transfer_low_side": str(combo),
        "zero_transfer_beta_part_at_t0": str(beta_part_t0),
        "zero_transfer_beta_part_nonzero": beta_part_t0 != 0,
        "cut_weights_positive_inside_window": bool(window_ok),
        "forward_offdiagonal_kernels_vanish": offdiag_t0,
    }


def grade_from(ev):
    need = ("low_side_exact", "kernels_regular_all_classes", "prefactors_verified", "psd_by_construction_control",
            "zero_transfer_beta_part_nonzero", "cut_weights_positive_inside_window", "forward_offdiagonal_kernels_vanish")
    return "PASS" if all(ev.get(k) is True for k in need) else "FAIL"


if __name__ == "__main__":
    ev = evidence()
    out = {"unit": "A3b G1 grade (frozen pass rule over stored G1 pieces)", "evidence": ev, "G1_grade": grade_from(ev),
           "scope": "tree level; positivity binds only after partial-wave/impact-parameter projection and the G2 IR "
                    "regulator (D35); gate fixed-u = engine fixed t (D31); n = 1 and K_a rules assume A/s^2 -> 0 (D33)"}
    with open(os.path.join(R, "a3b_g1.json"), "w") as f:
        json.dump(out, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(json.dumps(out, indent=1))
