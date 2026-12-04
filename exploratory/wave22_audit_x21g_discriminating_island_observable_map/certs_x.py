"""Probe 3: exact rational recheck of the audited 21G nominal certificates.

Reads the byte-identical copies in audited_inputs/certs and recomputes, with
Fractions only, every point classification, both Farkas stress margins, the
positive T6 ray brackets and the explicit T6 witnesses. It also compares the
audited source and g0 column with this audit's independent one-loop numbers
(results/one_loop.json) and with the exact bare columns.
"""
from fractions import Fraction as Q
from math import floor

from x21g_common import LAM, PI_HI, T6, beta_moment, cf3_bare, fstr, read_json, write_json

NAMED = {
    "T6": T6,
    "reverse_T6": tuple(-c for c in T6),
    "negative_g0_eighth": (Q(-1, 8), Q(0), Q(0), Q(0)),
    "negative_g2_only": (Q(0), Q(-17, 16384), Q(0), Q(0)),
    "origin": (Q(0),) * 4,
    "audit_negative_g0": (Q(-10), Q(0), Q(0), Q(0)),
}


def point(name):
    if name in NAMED:
        return NAMED[name]
    k = Q(name.split("_T6")[0])
    return tuple(k * c for c in T6)


def interval(pair):
    lo, hi = Q(pair[0]), Q(pair[1])
    assert lo <= hi
    return lo, hi


def imul(iv, c):
    lo, hi = iv[0] * c, iv[1] * c
    return (min(lo, hi), max(lo, hi))


def target(bracket, c):
    lo, hi = interval(bracket["target_source"])
    for col, ci in zip(bracket["target_columns"], c):
        a, b = imul(interval(col), ci)
        lo, hi = lo + a, hi + b
    return lo, hi


def classify(bracket, c):
    lo, hi = target(bracket, c)
    ins_lo, ins_hi = interval(bracket["inside_interval"])
    sup = Q(bracket["support_upper"])
    if ins_lo <= lo and hi <= ins_hi:
        return "EXACT_INSIDE", lo, hi, None
    if lo > sup:
        return "CERTIFIED_OUTSIDE", lo, hi, lo - sup
    if hi < -sup:
        return "CERTIFIED_OUTSIDE", lo, hi, -sup - hi
    return "OPEN", lo, hi, None


def ray_bracket(bracket):
    """Largest integer k with k*T6 exactly inside, smallest integer k certified outside."""
    s_lo, s_hi = interval(bracket["target_source"])
    v_lo = sum(min(interval(col)[0] * c, interval(col)[1] * c) for col, c in zip(bracket["target_columns"], T6))
    v_hi = sum(max(interval(col)[0] * c, interval(col)[1] * c) for col, c in zip(bracket["target_columns"], T6))
    assert v_lo > 0
    ins_hi = interval(bracket["inside_interval"])[1]
    sup = Q(bracket["support_upper"])
    k_in = floor((ins_hi - s_hi) / v_hi)
    k_out = floor((sup - s_lo) / v_lo) + 1
    # confirm the integer endpoints with the classifier itself
    assert classify(bracket, tuple(k_in * c for c in T6))[0] == "EXACT_INSIDE"
    assert classify(bracket, tuple((k_in + 1) * c for c in T6))[0] != "EXACT_INSIDE"
    assert classify(bracket, tuple(k_out * c for c in T6))[0] == "CERTIFIED_OUTSIDE"
    assert classify(bracket, tuple((k_out - 1) * c for c in T6))[0] != "CERTIFIED_OUTSIDE"
    return [k_in, k_out]


def witness_check(name, w, bracket):
    t_lo, t_hi = target(bracket, T6)
    if "x_interval" in w:
        x0, x1 = (Q(v) for v in w["x_interval"])
        moment = 1 / x0 - 1 / x1                      # int_{x0}^{x1} x^-2 dx (J = 0 equal row)
        cap_lo = Q(2) / (PI_HI * LAM * x1**3)          # density cap 2(2J+1)/(pi lambda x^3), minimal at x1
    else:
        x = Q(w["x"])
        moment = Q(1) / x**2
        cap_lo = Q(2) / (PI_HI * LAM * x**3) * Q(w["dx"])
    wl, wh = t_lo / moment, t_hi / moment
    rec_lo, rec_hi = interval(w["weight_interval"])
    return {
        "moment_matches": moment == Q(w["moment"]),
        "weight_interval_matches": (wl, wh) == (rec_lo, rec_hi),
        "safe_cap_matches": cap_lo == Q(w["safe_cap_lower"]),
        "positive": wl > 0,
        "below_cap": wh <= cap_lo,
        "cap_over_weight": float(cap_lo / wh),
    }


def run():
    certs = read_json("audited_inputs/certs/nominal.json")
    witnesses = read_json("audited_inputs/certs/T6_witness.json")
    handoff = read_json("audited_inputs/wave23_handoff.json")
    one = read_json("results/one_loop.json")
    out = {"brackets": {}, "mismatches": []}
    for name, br in certs.items():
        rows = {}
        for pname, rec in br["points"].items():
            cls, lo, hi, margin = classify(br, point(pname))
            ok = cls == rec["classification"]
            if "target" in rec:
                ok = ok and (lo, hi) == interval(rec["target"])
            if margin is not None and "margin" in rec:
                # 21G stores the sign-flipped lower end for sign -1 (i.e. -hi)
                flipped = lo if rec["sign"] == 1 else -hi
                ok = ok and margin == Q(rec["margin"]) and flipped == Q(rec["target_lo"])
            if not ok:
                out["mismatches"].append(f"{name}:{pname}")
            rows[pname] = {"classification": cls, "matches_audited": ok,
                           "target_float": [float(lo), float(hi)],
                           "margin": fstr(margin) if margin is not None else None}
        ray = ray_bracket(br)
        out["brackets"][name] = {
            "points": rows,
            "T6_ray_tight": ray,
            "T6_ray_audited": br["positive_T6_ray"],
            # 21G uses ceil(.)+1 for the outside end: one integer more conservative than tight
            "T6_ray_inside_end_matches": ray[0] == br["positive_T6_ray"][0],
            "T6_ray_outside_end_audited_minus_tight": br["positive_T6_ray"][1] - ray[1],
            "witness": witness_check(name, witnesses[name], br),
        }
    # Audited source and g0 column versus this audit's independent numbers.
    cont = certs["continuum"]
    s_lo, s_hi = interval(cont["target_source"])
    g0_lo, g0_hi = interval(cont["target_columns"][0])
    bare = cf3_bare()
    implied = []
    for i, col in enumerate(cont["target_columns"]):
        lo, hi = interval(col)
        implied.append(float(((lo + hi) / 2 - bare[i]) / LAM))
    t6 = target(cont, T6)
    controls = {k: target(cont, NAMED[k]) for k in ("reverse_T6", "negative_g0_eighth", "negative_g2_only")}
    out["independent_comparison"] = {
        "source_interval": [float(s_lo), float(s_hi)],
        "source_audit": one["cf3"]["S_nominal"],
        "source_audit_inside_interval": float(s_lo) <= one["cf3"]["S_nominal"] <= float(s_hi),
        "g0_column_interval": [float(g0_lo), float(g0_hi)],
        "g0_column_audit": one["g0_column"],
        "g0_column_audit_inside_interval_to_1e-12": float(g0_lo) - 1e-12 <= one["g0_column"] <= float(g0_hi) + 1e-12,
        "bare_columns": [fstr(v) for v in bare],
        "bare_g2_column_float": float(bare[1]),
        "bare_g4_column_float": float(bare[3]),
        "implied_dressing_per_lambda_g0_g2_g3_g4": implied,
        "dressing_g2_g3_g4_independently_recomputed": False,
        "beta_moments_q1_q2_q4": [float(beta_moment(k)) for k in (1, 2, 4)],
    }
    # Distance of each control from the symmetry centre (target 0) versus T6 (symmetry lemma).
    out["symmetry_centre_distances"] = {
        "T6": [float(t6[0]), float(t6[1])],
        **{k: [float(v[0]), float(v[1])] for k, v in controls.items()},
        "every_control_closer_than_T6": all(max(abs(v[0]), abs(v[1])) < min(abs(t6[0]), abs(t6[1]))
                                            for v in controls.values()),
    }
    out["handoff_brackets"] = {"binned_factor4": handoff["T6_ray_binned_factor4"],
                               "continuum": handoff["T6_ray_continuum"]}
    out["handoff_brackets_match_audited_certs"] = (
        handoff["T6_ray_binned_factor4"] == certs["4"]["positive_T6_ray"]
        and handoff["T6_ray_continuum"] == certs["continuum"]["positive_T6_ray"])
    out["stress_rejections"] = sorted(f"{b}:{p}" for b, v in out["brackets"].items()
                                      for p, r in v["points"].items() if r["classification"] == "CERTIFIED_OUTSIDE")
    return out


if __name__ == "__main__":
    res = run()
    write_json("results/certs.json", res)
    print("mismatches", res["mismatches"])
    for b, v in res["brackets"].items():
        print(b, v["T6_ray_tight"], v["T6_ray_audited"], v["witness"])
    print(res["independent_comparison"])
    print(res["symmetry_centre_distances"])
    print("handoff brackets match", res["handoff_brackets_match_audited_certs"])
