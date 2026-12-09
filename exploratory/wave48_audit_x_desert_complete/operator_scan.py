"""W48-XDESERT Probe 2c: independent signed field-content operator scan (stdlib only).

Fields of SM48 (3 generations, generation-blind field types) plus H and the complex
flavon sigma. Fermions are left-handed Weyl fields; a negative net count denotes the
Hermitian conjugate (a right-handed spinor). Integer charges per field:

    name  6Y  3B  L_tot  SU(2)  spin   2*dim
    Q      1   1   0     2      L      3
    uc    -4  -1   0     1      L      3
    dc     2  -1   0     1      L      3
    L     -3   0   1     2      L      3
    ec     6   0  -1     1      L      3
    nuc    0   0  -1     1      L      3
    H      3   0   0     2      scalar 2
    sig    0   0   2     1      scalar 2

A field content is a nonzero integer vector of net counts. Conditions:
  * U(1)_Y neutrality: sum 6Y = 0;
  * SU(3) triality: sum 3B = 0 mod 3;
  * SU(2): the number of doublet fields (absolute counts) is even;
  * Lorentz: the fermion count is even; under the design-gate parity rule one
    derivative (2*dim += 2) is charged when the left-handed count n_L and the
    right-handed count n_R are both odd ("gate" convention). W47's convention
    (pillar_c2.py lines 267-456) charges no derivative ("w47" convention).

Post-VEV dimension = UV dimension - |n_sig| (sigma -> <sigma>), as in W47.
Selection rules, with integer Delta B = sum(3B)/3 and Delta L_tot (sigma has L = 2):
  U1xZ3 : dB - dL = 0      and dL = 0 mod 3
  Z3    : dL = 0 mod 3
  U1    : dB - dL = 0
  Z6xZ3 : dB - dL = 0 mod 6 and dL = 0 mod 3

Nothing is imported from the W47 lane. Usage:
  python3 -B operator_scan.py          # recompute and write results/operator_scan.json
  python3 -B operator_scan.py --check  # recompute and compare exactly with the JSON
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "results" / "operator_scan.json"

NAMES = ("Q", "uc", "dc", "L", "ec", "nuc", "H", "sig")
Y6 = (1, -4, 2, -3, 6, 0, 3, 0)
B3 = (1, -1, -1, 0, 0, 0, 0, 0)
LT = (0, 0, 0, 1, -1, -1, 0, 2)
DOUBLET = (True, False, False, True, False, False, True, False)
N_FERMION_TYPES = 6
# Grassmann components per fermion type (colour x SU(2) x spin x generation); a
# content with more identical fermions than this vanishes identically (diagnostic).
GRASSMANN_COMPONENTS = (36, 18, 18, 12, 6, 6)

MAX_DIM = 17
REGIMES = ("U1xZ3", "Z3", "U1", "Z6xZ3")


def regime_allowed(regime: str, dB: int, dL: int) -> bool:
    if regime == "U1xZ3":
        return dB - dL == 0 and dL % 3 == 0
    if regime == "Z3":
        return dL % 3 == 0
    if regime == "U1":
        return dB - dL == 0
    if regime == "Z6xZ3":
        return (dB - dL) % 6 == 0 and dL % 3 == 0
    raise ValueError(regime)


def _fermion_vectors(max_abs_sum: int):
    """All integer 6-vectors with sum |n_i| <= max_abs_sum."""
    vec = [0] * N_FERMION_TYPES

    def rec(i: int, rem: int):
        if i == N_FERMION_TYPES:
            yield tuple(vec)
            return
        for k in range(-rem, rem + 1):
            vec[i] = k
            yield from rec(i + 1, rem - abs(k))
        vec[i] = 0

    yield from rec(0, max_abs_sum)


def scan(max_two_dim: int, lorentz_rule: bool):
    """Yield every gauge- and Lorentz-allowed nonzero content with 2*dim_uv <= max_two_dim.

    Each item: (counts8, two_dim_uv, deriv, dB, dL_tot).
    The H count is fixed uniquely by hypercharge neutrality.
    """
    for f in _fermion_vectors(max_two_dim // 3):
        nf = sum(abs(c) for c in f)
        if nf % 2:
            continue
        y = sum(c * w for c, w in zip(f, Y6))
        if y % 3:
            continue
        h = -y // 3
        b3 = sum(c * w for c, w in zip(f, B3))
        if b3 % 3:
            continue
        n_left = sum(c for c in f if c > 0)
        deriv = 1 if (lorentz_rule and n_left % 2 == 1) else 0
        doublets = abs(f[0]) + abs(f[3]) + abs(h)
        if doublets % 2:
            continue
        base = 3 * nf + 2 * abs(h) + 2 * deriv
        if base > max_two_dim:
            continue
        smax = (max_two_dim - base) // 2
        lf = sum(c * w for c, w in zip(f, LT))
        for s in range(-smax, smax + 1):
            counts = f + (h, s)
            if not any(counts):
                continue
            yield counts, base + 2 * abs(s), deriv, b3 // 3, lf + 2 * s


def op_string(counts) -> str:
    parts = []
    for name, c in zip(NAMES, counts):
        if c == 1:
            parts.append(name)
        elif c > 1:
            parts.append(f"{name}^{c}")
        elif c == -1:
            parts.append(f"{name}^dag")
        elif c < -1:
            parts.append(f"{name}^dag^{-c}")
    return " ".join(parts)


def canonical(counts) -> bool:
    """Keep one of {O, O^dag}: first nonzero count positive (order Q..sig)."""
    for c in counts:
        if c:
            return c > 0
    return False


def bose_h_vanishing(counts) -> bool:
    """Non-derivative content whose only doublets are >= 2 identical H (or H^dag).

    epsilon contraction of identical bosonic doublets vanishes, so such a content has
    no non-derivative SU(2) singlet (diagnostic only; not used as a selection cut).
    """
    return counts[0] == 0 and counts[3] == 0 and abs(counts[6]) >= 2


def pauli_vanishing(counts) -> bool:
    return any(abs(counts[i]) > GRASSMANN_COMPONENTS[i] for i in range(N_FERMION_TYPES))


# ---------------------------------------------------------------------------
# W47 dim <= 9 counts, W47 convention and gate convention
# ---------------------------------------------------------------------------
def dim9_counts(lorentz_rule: bool) -> dict:
    tot = 0
    u1z3_db = 0
    z3_db1 = 0
    z3_db1_pv6 = 0
    z3_db1_pv6_by_uv: dict[int, int] = {}
    u1_db1_dim6 = 0
    bose = 0
    for counts, two_dim, deriv, dB, dL in scan(18, lorentz_rule):
        if two_dim % 2:
            continue
        dim = two_dim // 2
        if dim < 4 or dim > 9:
            continue
        if not canonical(counts):
            continue
        n_sig = counts[7]
        dL_sm = dL - 2 * n_sig
        if not (dB != 0 or dL_sm != 0 or n_sig != 0):
            continue
        tot += 1
        if bose_h_vanishing(counts) and deriv == 0:
            bose += 1
        pv = dim - abs(n_sig)
        if regime_allowed("U1xZ3", dB, dL) and dB != 0:
            u1z3_db += 1
        if regime_allowed("Z3", dB, dL) and abs(dB) == 1:
            z3_db1 += 1
            if pv == 6:
                z3_db1_pv6 += 1
                z3_db1_pv6_by_uv[dim] = z3_db1_pv6_by_uv.get(dim, 0) + 1
        if regime_allowed("U1", dB, dL) and abs(dB) == 1 and dim == 6:
            u1_db1_dim6 += 1
    return {
        "total_recorded_dim4_to_9": tot,
        "U1xZ3_dB_nonzero": u1z3_db,
        "Z3_dB_pm1": z3_db1,
        "Z3_dB_pm1_postvev_dim6": z3_db1_pv6,
        "Z3_dB_pm1_postvev_dim6_by_uv_dim": {str(k): v for k, v in sorted(z3_db1_pv6_by_uv.items())},
        "U1_dB_pm1_uv_dim6": u1_db1_dim6,
        "bose_vanishing_H_only_doublet_contents": bose,
    }


# ---------------------------------------------------------------------------
# Full gate-convention scan through UV dim 17
# ---------------------------------------------------------------------------
def full_scan(max_dim: int, lorentz_rule: bool) -> dict:
    two_max = 2 * max_dim
    per_regime = {
        r: {
            "contents_by_uv_dim": {},
            "min_uv_dim_by_abs_dB": {},
            "min_postvev_dim_by_abs_dB": {},
            "count_dB_pm1": 0,
            "count_dB_pm2": 0,
            "count_dB_pm1_or_pm2_postvev_le15": 0,
            "count_dB_pm1_or_pm2_uv_le15": 0,
        }
        for r in REGIMES
    }
    dB3_min_uv_ops = {r: [] for r in REGIMES}
    dB3_min_pv_ops = {r: [] for r in REGIMES}
    z6_only = {"min_uv_dim": None, "min_uv_ops": [], "dB_nonzero_min_uv_dim": None,
               "dB_nonzero_min_uv_ops": [], "dB_nonzero_min_postvev_dim": None,
               "dB_nonzero_min_postvev_ops": []}
    sm_only_u1z3_dB3 = {"min_uv_dim": None, "min_uv_ops": [], "min_postvev_dim": None,
                        "min_postvev_ops": []}
    abs_dB_seen = set()
    total_canonical = 0
    total_integer_dim = 0

    def upd(slot: dict, kdim: str, kops: str, dim: int, op: str) -> None:
        cur = slot[kdim]
        if cur is None or dim < cur:
            slot[kdim] = dim
            slot[kops] = [op]
        elif dim == cur:
            slot[kops].append(op)

    for counts, two_dim, deriv, dB, dL in scan(two_max, lorentz_rule):
        if not canonical(counts):
            continue
        total_canonical += 1
        if two_dim % 2:
            continue  # unreachable: fermion count is even
        total_integer_dim += 1
        dim = two_dim // 2
        n_sig = counts[7]
        pv = dim - abs(n_sig)
        adB = abs(dB)
        abs_dB_seen.add(adB)
        op = op_string(counts) + (" D" if deriv else "")
        for r in REGIMES:
            if not regime_allowed(r, dB, dL):
                continue
            R = per_regime[r]
            R["contents_by_uv_dim"][dim] = R["contents_by_uv_dim"].get(dim, 0) + 1
            k = str(adB)
            if k not in R["min_uv_dim_by_abs_dB"] or dim < R["min_uv_dim_by_abs_dB"][k]:
                R["min_uv_dim_by_abs_dB"][k] = dim
            if k not in R["min_postvev_dim_by_abs_dB"] or pv < R["min_postvev_dim_by_abs_dB"][k]:
                R["min_postvev_dim_by_abs_dB"][k] = pv
            if adB == 1:
                R["count_dB_pm1"] += 1
            if adB == 2:
                R["count_dB_pm2"] += 1
            if adB in (1, 2) and pv <= 15:
                R["count_dB_pm1_or_pm2_postvev_le15"] += 1
            if adB in (1, 2) and dim <= 15:
                R["count_dB_pm1_or_pm2_uv_le15"] += 1
            if adB == 3:
                dB3_min_uv_ops[r].append((dim, op))
                dB3_min_pv_ops[r].append((pv, op))
        if regime_allowed("Z6xZ3", dB, dL) and not regime_allowed("U1xZ3", dB, dL):
            upd(z6_only, "min_uv_dim", "min_uv_ops", dim, op)
            if dB != 0:
                upd(z6_only, "dB_nonzero_min_uv_dim", "dB_nonzero_min_uv_ops", dim, op)
                upd(z6_only, "dB_nonzero_min_postvev_dim", "dB_nonzero_min_postvev_ops", pv, op)
        if regime_allowed("U1xZ3", dB, dL) and adB == 3 and counts[5] == 0:
            upd(sm_only_u1z3_dB3, "min_uv_dim", "min_uv_ops", dim, op)
            upd(sm_only_u1z3_dB3, "min_postvev_dim", "min_postvev_ops", pv, op)

    out_reg = {}
    first_dB3 = {}
    for r in REGIMES:
        R = per_regime[r]
        R["contents_by_uv_dim"] = {str(k): v for k, v in sorted(R["contents_by_uv_dim"].items())}
        R["min_uv_dim_by_abs_dB"] = dict(sorted(R["min_uv_dim_by_abs_dB"].items(), key=lambda kv: int(kv[0])))
        R["min_postvev_dim_by_abs_dB"] = dict(sorted(R["min_postvev_dim_by_abs_dB"].items(), key=lambda kv: int(kv[0])))
        uv_list = dB3_min_uv_ops[r]
        pv_list = dB3_min_pv_ops[r]
        if uv_list:
            mu = min(d for d, _ in uv_list)
            mp = min(d for d, _ in pv_list)
            first_dB3[r] = {
                "uv_dim": mu,
                "postvev_dim": mp,
                "uv_witnesses": sorted(o for d, o in uv_list if d == mu),
                "postvev_witnesses": sorted(o for d, o in pv_list if d == mp),
            }
        else:
            first_dB3[r] = {"uv_dim": None, "postvev_dim": None, "uv_witnesses": [], "postvev_witnesses": []}
        out_reg[r] = R
    for key in ("min_uv_ops", "dB_nonzero_min_uv_ops", "dB_nonzero_min_postvev_ops"):
        z6_only[key] = sorted(z6_only[key])
    for key in ("min_uv_ops", "min_postvev_ops"):
        sm_only_u1z3_dB3[key] = sorted(sm_only_u1z3_dB3[key])
    return {
        "max_uv_dim": max_dim,
        "lorentz_derivative_rule": lorentz_rule,
        "total_canonical_contents": total_canonical,
        "abs_dB_values_seen": sorted(abs_dB_seen),
        "regimes": out_reg,
        "first_dB3": first_dB3,
        "z6_only": z6_only,
        "sm_only_no_nuc_U1xZ3_dB3": sm_only_u1z3_dB3,
    }


# ---------------------------------------------------------------------------
# Witness checks
# ---------------------------------------------------------------------------
def content_checks(counts, stated_uv_dim: int, stated_pv_dim: int) -> dict:
    nf = sum(abs(c) for c in counts[:N_FERMION_TYPES])
    n_left = sum(c for c in counts[:N_FERMION_TYPES] if c > 0)
    n_right = sum(-c for c in counts[:N_FERMION_TYPES] if c < 0)
    y = sum(c * w for c, w in zip(counts, Y6))
    b3 = sum(c * w for c, w in zip(counts, B3))
    dL = sum(c * w for c, w in zip(counts, LT))
    doublets = sum(abs(c) for c, d in zip(counts, DOUBLET) if d)
    two_dim_noderiv = 3 * nf + 2 * sum(abs(c) for c in counts[N_FERMION_TYPES:])
    needs_deriv = (n_left % 2 == 1 and n_right % 2 == 1)
    two_dim_gate = two_dim_noderiv + (2 if needs_deriv else 0)
    dB = b3 // 3 if b3 % 3 == 0 else None
    sel = {}
    for r in REGIMES:
        sel[r] = bool(dB is not None and regime_allowed(r, dB, dL))
    n_sig = abs(counts[7])
    return {
        "op": op_string(counts),
        "hypercharge_6Y": y,
        "triality_3B_mod3": b3 % 3,
        "doublet_count": doublets,
        "fermion_count": nf,
        "n_left": n_left,
        "n_right": n_right,
        "dB": dB,
        "dL_tot": dL,
        "gauge_ok": bool(y == 0 and b3 % 3 == 0 and doublets % 2 == 0),
        "fermion_count_even": nf % 2 == 0,
        "needs_one_derivative_gate_rule": needs_deriv,
        "uv_dim_no_derivative": two_dim_noderiv // 2,
        "uv_dim_gate_rule": two_dim_gate // 2,
        "postvev_dim_gate_rule": two_dim_gate // 2 - n_sig,
        "stated_uv_dim": stated_uv_dim,
        "stated_postvev_dim": stated_pv_dim,
        "lorentz_ok_at_stated_dim": bool(nf % 2 == 0 and not needs_deriv and two_dim_noderiv == 2 * stated_uv_dim),
        "stated_dims_match_gate_rule": bool(two_dim_gate == 2 * stated_uv_dim and two_dim_gate // 2 - n_sig == stated_pv_dim),
        "selection_allowed": sel,
        "selection_ok_U1xZ3_and_Z6xZ3": bool(sel["U1xZ3"] and sel["Z6xZ3"]),
    }


def witnesses() -> dict:
    # sigma^dag (uc dc dc)^3 nuc
    w1 = (0, 3, 6, 0, 0, 1, 0, -1)
    # sigma^dag (uc dc dc)^3 L^dag H^dag
    w2 = (0, 3, 6, -1, 0, 0, -1, -1)
    c1 = content_checks(w1, 16, 15)
    c2 = content_checks(w2, 17, 16)
    for c in (c1, c2):
        c["passes_all_at_stated_dim"] = bool(
            c["gauge_ok"] and c["lorentz_ok_at_stated_dim"] and c["selection_ok_U1xZ3_and_Z6xZ3"]
        )
    return {"w16_sigdag_ucdcdc3_nuc": c1, "w17_sigdag_ucdcdc3_Ldag_Hdag": c2}


def specific_ops() -> dict:
    maj = (0, 0, 0, 0, 0, 2, 0, 1)          # sigma nuc nuc
    wein = (0, 0, 0, 2, 0, 0, 2, -1)        # sigma^dag (L H)^2
    m = content_checks(maj, 4, 3)
    w = content_checks(wein, 6, 5)
    return {"sigma_nuc_nuc": m, "sigdag_L2_H2_weinberg": w}


def build() -> dict:
    w47_conv = dim9_counts(lorentz_rule=False)
    gate_conv9 = dim9_counts(lorentz_rule=True)
    full = full_scan(MAX_DIM, lorentz_rule=True)
    full_w47conv = full_scan(MAX_DIM, lorentz_rule=False)
    wit = witnesses()
    spec = specific_ops()

    targets = {
        "total_recorded_dim4_to_9": 631,
        "U1xZ3_dB_nonzero": 0,
        "Z3_dB_pm1": 86,
        "Z3_dB_pm1_postvev_dim6": 20,
        "U1_dB_pm1_uv_dim6": 6,
    }
    reproduced = {
        k: {"w47_value": v, "w48_value_w47_convention": w47_conv[k],
            "w48_value_gate_convention": gate_conv9[k], "reproduced": w47_conv[k] == v}
        for k, v in targets.items()
    }
    z3_split = w47_conv["Z3_dB_pm1_postvev_dim6_by_uv_dim"]
    reproduced["Z3_dB_pm1_postvev_dim6"]["all_twenty_are_uv_dim7"] = (set(z3_split) == {"7"})

    def no_dB12_le15(r: str) -> bool:
        R = full["regimes"][r]
        return R["count_dB_pm1_or_pm2_postvev_le15"] == 0 and R["count_dB_pm1_or_pm2_uv_le15"] == 0

    u1 = full["regimes"]["U1xZ3"]
    f2 = {
        "N1_no_dB1_U1xZ3_any_dim": bool(u1["count_dB_pm1"] == 0),
        "N2_sigma_nucnuc_dim4_allowed": bool(
            spec["sigma_nuc_nuc"]["gauge_ok"] and spec["sigma_nuc_nuc"]["lorentz_ok_at_stated_dim"]
            and spec["sigma_nuc_nuc"]["selection_ok_U1xZ3_and_Z6xZ3"]),
        "N2_weinberg_postvev_dim5_allowed": bool(
            spec["sigdag_L2_H2_weinberg"]["gauge_ok"] and spec["sigdag_L2_H2_weinberg"]["lorentz_ok_at_stated_dim"]
            and spec["sigdag_L2_H2_weinberg"]["selection_ok_U1xZ3_and_Z6xZ3"]
            and spec["sigdag_L2_H2_weinberg"]["postvev_dim_gate_rule"] == 5),
        "N2_no_dB12_le15_both_regimes": bool(no_dB12_le15("U1xZ3") and no_dB12_le15("Z6xZ3")),
    }
    f2["N1_operator_part_pass"] = f2["N1_no_dB1_U1xZ3_any_dim"]
    f2["N2_operator_part_pass"] = bool(f2["N2_sigma_nucnuc_dim4_allowed"] and f2["N2_weinberg_postvev_dim5_allowed"]
                                       and f2["N2_no_dB12_le15_both_regimes"])

    first_dB3 = {r: {"uv_dim": full["first_dB3"][r]["uv_dim"], "postvev_dim": full["first_dB3"][r]["postvev_dim"]}
                 for r in REGIMES}
    first_dB3_w47conv = {r: {"uv_dim": full_w47conv["first_dB3"][r]["uv_dim"],
                             "postvev_dim": full_w47conv["first_dB3"][r]["postvev_dim"]} for r in REGIMES}

    z6 = full["z6_only"]
    cond_counts = not all(v["reproduced"] for v in reproduced.values())
    cond_witness = not all(w["passes_all_at_stated_dim"] for w in wit.values())
    z6R = full["regimes"]["Z6xZ3"]
    cond_z6 = bool(z6R["count_dB_pm1_or_pm2_postvev_le15"] > 0 or z6R["count_dB_pm1_or_pm2_uv_le15"] > 0)
    a8 = {
        "cond_counts": cond_counts,
        "cond_witness": cond_witness,
        "cond_z6_dB12_le15": cond_z6,
        "fired": bool(cond_counts or cond_witness or cond_z6),
        "fired_by": sorted(k for k, v in (("cond_counts", cond_counts), ("cond_witness", cond_witness),
                                          ("cond_z6_dB12_le15", cond_z6)) if v),
        "cond_witness_detail": (
            "sigma^dag (uc dc dc)^3 L^dag H^dag has n_L = 9 and n_R = 1 (both odd): under the design-gate "
            "Lorentz parity rule it needs one derivative, so its dimensions are UV 18 and post-VEV 17, "
            "not the stated 17 and 16; its gauge and selection checks pass"
            if not wit["w17_sigdag_ucdcdc3_Ldag_Hdag"]["passes_all_at_stated_dim"] else "both witnesses pass"),
    }

    sigma3 = {
        "question": "Does sigma^3 (U(1)_{B-L} -> Z_6^{B-L}) open any Delta B = +/-1 or +/-2 operator at UV or post-VEV dim <= 15?",
        "answer": "NO" if not cond_z6 and z6R["count_dB_pm1"] == 0 and z6R["count_dB_pm2"] == 0 else "YES",
        "proof": (
            "Delta B - Delta L_tot = 0 mod 6 and Delta L_tot = 0 mod 3 give Delta B = 0 mod 3 "
            "(Lean XDesertSelection.t1_z6z3_dB_mod3), so Delta B in {+1,-1,+2,-2} is impossible at every "
            "dimension; the scan confirms zero such contents through UV dim 17 in Z6xZ3."),
        "z6xz3_count_dB_pm1_through_dim17": z6R["count_dB_pm1"],
        "z6xz3_count_dB_pm2_through_dim17": z6R["count_dB_pm2"],
        "what_sigma3_does_open": (
            "Z6-only contents (allowed under Z6xZ3, forbidden under U1xZ3): first at UV dim "
            f"{z6['min_uv_dim']} ({', '.join(z6['min_uv_ops'])}); with Delta B != 0 first at UV dim "
            f"{z6['dB_nonzero_min_uv_dim']} and post-VEV dim {z6['dB_nonzero_min_postvev_dim']}, all with |Delta B| = 3."),
        "scope": ("Perturbative field-content selection only; electroweak sphalerons (Delta B = Delta L_tot = 3) "
                  "satisfy both rules and are not excluded by this argument."),
    }

    return {
        "probe": "P2c_operator_scan",
        "max_uv_dim": MAX_DIM,
        "conventions": {
            "fermions": "left-handed Weyl; negative net count = Hermitian conjugate (right-handed)",
            "derivative_rule_gate": "one derivative charged when n_L and n_R are both odd",
            "derivative_rule_w47": "none (W47 pillar_c2.py lines 300-312 check only an even fermion count)",
            "field_strengths": "omitted (gauge neutral, raise dimension only; same as W47)",
            "postvev_dim": "uv_dim - |n_sig|",
            "w47_recording_filter": "dim 4..9, canonical sign, kept iff dB != 0 or dL_sm != 0 or n_sig != 0",
            "content_level_only": "Bose/Fermi vanishing is not imposed (diagnostics reported)",
        },
        "w47_counts_reproduced": reproduced,
        "dim9_w47_convention": w47_conv,
        "dim9_gate_convention": gate_conv9,
        "witnesses": wit,
        "specific_ops": spec,
        "f2_conditions": f2,
        "first_dB3_dims": first_dB3,
        "first_dB3_dims_w47_convention": first_dB3_w47conv,
        "first_dB3_witnesses": {r: full["first_dB3"][r] for r in REGIMES},
        "z6_only_first_dim": {
            "any_content_uv_dim": z6["min_uv_dim"],
            "any_content_ops": z6["min_uv_ops"],
            "dB_nonzero_uv_dim": z6["dB_nonzero_min_uv_dim"],
            "dB_nonzero_uv_ops": z6["dB_nonzero_min_uv_ops"],
            "dB_nonzero_postvev_dim": z6["dB_nonzero_min_postvev_dim"],
            "dB_nonzero_postvev_ops": z6["dB_nonzero_min_postvev_ops"],
            "w47_convention_dB_nonzero_uv_dim": full_w47conv["z6_only"]["dB_nonzero_min_uv_dim"],
            "w47_convention_dB_nonzero_postvev_dim": full_w47conv["z6_only"]["dB_nonzero_min_postvev_dim"],
        },
        "sm_only_no_nuc_U1xZ3_dB3": full["sm_only_no_nuc_U1xZ3_dB3"],
        "full_scan_gate": {k: full[k] for k in ("total_canonical_contents", "abs_dB_values_seen", "regimes")},
        "full_scan_w47_convention": {k: full_w47conv[k] for k in ("total_canonical_contents", "abs_dB_values_seen",
                                                                  "regimes")},
        "a8": a8,
        "sigma3_answer": sigma3,
    }


def dumps(obj) -> str:
    return json.dumps(obj, sort_keys=True, indent=1, allow_nan=False) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)
    text = dumps(build())
    if args.check:
        if not OUT.is_file():
            print("missing", OUT.name)
            return 1
        with open(OUT, encoding="utf-8") as fh:
            old = fh.read()
        if old != text:
            print("MISMATCH operator_scan.json")
            return 1
        print("operator_scan --check OK")
        return 0
    OUT.parent.mkdir(exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write(text)
    print("wrote results/operator_scan.json")
    return 0


if __name__ == "__main__":
    sys.dont_write_bytecode = True
    raise SystemExit(main())
