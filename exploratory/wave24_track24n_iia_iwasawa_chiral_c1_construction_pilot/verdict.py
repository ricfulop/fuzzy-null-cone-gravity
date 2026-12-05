"""Frozen verdict code (Task 0, erratum 51): item grades are computed from measured values by the
predicates below; gate grades from item grades; the verdict, recommendation and next step from gate
grades. Nothing here reads a literal grade. Thresholds come from the frozen design_gate.json.
"""
import common

PASS, FAIL, OPEN, NOT_RUN = "PASS", "FAIL", "OPEN", "NOT_RUN"
GATE = common.load_json("design_gate.json")
TH = GATE["thresholds"]

I1_ITEMS = ["P1_iwasawa_10d", "P2_iwasawa_eft", "P3_scaling", "P4_laplacian", "P5_dgkt",
            "N1_closure_rejects", "N2a_jacobi_rejects", "N2b_tadpole_rejects", "N3_cfi_spin2_below_4"]
I2_ITEMS = ["closure", "calibration", "freed_witten", "chiral_index", "tadpole", "h_bianchi", "flux_integrality"]
I3_ITEMS = ["susy_fd", "stueckelberg", "massless_zero", "bf_stable"]
I4_ITEMS = ["kk_lower_bound", "g_s", "volumes", "n_dependence"]


def _b(ok):
    return PASS if ok else FAIL


def _all_true(xs):
    return bool(xs) and all(x is True for x in xs)


# ------------------------------------------------------------------ item predicates
def grade_I1(m):
    if m is None:
        return {k: NOT_RUN for k in I1_ITEMS}
    g = {}
    g["P1_iwasawa_10d"] = _b(_all_true(list(m["P1_iwasawa_10d"]["residual_zero"].values())))
    p2 = m["P2_iwasawa_eft"]
    g["P2_iwasawa_eft"] = _b(p2["fterm_max_abs"] <= TH["fterm_abs_max"]
                             and p2["spectrum_max_dev"] <= TH["spectrum_dev_max"] and p2["n_real_fields"] == 14)
    g["P3_scaling"] = _b(_all_true(list(m["P3_scaling"]["exponent_match"].values())))
    g["P4_laplacian"] = _b(_all_true(list(m["P4_laplacian"]["residual_zero"].values())))
    p5 = m["P5_dgkt"]
    g["P5_dgkt"] = _b(p5["max_dev_from_expected"] <= TH["spectrum_dev_max"] and p5["bf_ok"] is True)
    n1 = m["N1_closure_rejects"]
    g["N1_closure_rejects"] = _b(n1["closed"] is False and n1["fw_nonzero"] is True)
    g["N2a_jacobi_rejects"] = _b(m["N2a_jacobi_rejects"]["jacobi_ok"] is False)
    g["N2b_tadpole_rejects"] = _b(m["N2b_tadpole_rejects"]["tadpole_ok"] is False)
    n3 = m["N3_cfi_spin2_below_4"]
    g["N3_cfi_spin2_below_4"] = _b(n3["m2L2_spin2"] < TH["cfi_spin2_bound"]
                                   and n3["route_agreement"] <= TH["spectrum_dev_max"]
                                   and n3["mu1sq_over_R6"] == "3/10")
    return g


def grade_pair(m):
    if m is None:
        return {k: NOT_RUN for k in I2_ITEMS}
    g = {}
    g["closure"] = _b(_all_true(list(m["closure"].values())))
    g["calibration"] = _b(_all_true([c["J_zero"] and c["ReOmega_zero"] and c["ImOmega_period"] > 0
                                     for c in m["calibration"].values()]))
    g["freed_witten"] = _b(_all_true([all(x == 0 for x in v) for v in m["freed_witten"].values()]))
    ci = m["chiral_index"]
    g["chiral_index"] = _b(ci["integral"] is True and ci["torus_formula_agrees"] is True
                           and (ci["I_ab"] != 0 or ci["I_ab_prime"] != 0))
    t = m["tadpole"]
    g["tadpole"] = _b(t["bianchi_residual_zero"] is True and len(set(t["Q"])) == 1
                      and t["f1_integral"] is True and t["f1"] == t["f1_frozen"]
                      and all(2 * q < 4 * n for q, n in zip(t["Q"], t["n_O6"])))
    g["h_bianchi"] = _b(_all_true(list(m["h_bianchi"].values())))
    g["flux_integrality"] = _b(_all_true(list(m["flux_integrality"].values())))
    return g


def grade_I3(m):
    if m is None:
        return {k: NOT_RUN for k in I3_ITEMS}
    g = {}
    g["susy_fd"] = _b(m["fterm_max_abs"] <= TH["fterm_abs_max"] and m["dterm_max_abs"] <= TH["dterm_abs_max"]
                      and m["saxions_positive"] is True)
    g["stueckelberg"] = _b(m["eater_rank"] == m["n_W_flat_axions"] and m["chi_W_compatible"] is True)
    n = m["closed_massless_after_eating"] + m["open_certified_flat_real"]
    if n > 0:
        g["massless_zero"] = FAIL
    elif m["twisted_moduli_uncomputed"] > 0:
        g["massless_zero"] = OPEN
    else:
        g["massless_zero"] = PASS
    g["bf_stable"] = _b(m["min_physical_m2L2"] >= TH["bf_bound"])
    return g


def grade_I4(m):
    if m is None:
        return {k: NOT_RUN for k in I4_ITEMS}
    g = {}
    lb = m["all_field_lower_bound"]
    if lb is not None and lb >= TH["kk_threshold"]:
        g["kk_lower_bound"] = PASS
    elif m["spin2_m2L2"] < TH["kk_threshold"]:
        g["kk_lower_bound"] = FAIL
    else:
        g["kk_lower_bound"] = OPEN
    g["g_s"] = _b(m["g_s"] <= TH["g_s_max"])
    g["volumes"] = _b(m["min_volume"] >= TH["volume_min_string_units"])
    g["n_dependence"] = _b(_all_true(list(m["exponent_match"].values())))
    return g


# ------------------------------------------------------------------ gates
def gate_of(items):
    vals = list(items.values())
    if any(v == FAIL for v in vals):
        return FAIL
    if vals and all(v == PASS for v in vals):
        return PASS
    if all(v == NOT_RUN for v in vals):
        return NOT_RUN
    return OPEN


def grade_all(measured):
    """measured: {"I1": ..., "I2": {"P1": ..., "P2": ..., "P3": ...}, "I3": ..., "I4": ...}."""
    out = {"I1": {"items": grade_I1(measured.get("I1"))}}
    out["I1"]["gate"] = gate_of(out["I1"]["items"])
    pairs, chosen = {}, None
    for p in [x["id"] for x in GATE["pairs_in_test_order"]]:
        if chosen is not None:
            pairs[p] = {"items": grade_pair(None), "gate": NOT_RUN}
            continue
        it = grade_pair(measured.get("I2", {}).get(p))
        pairs[p] = {"items": it, "gate": gate_of(it)}
        if pairs[p]["gate"] == PASS:
            chosen = p
    gates = [v["gate"] for v in pairs.values()]
    if chosen is not None:
        i2 = PASS
    elif gates and all(x == FAIL for x in gates):
        i2 = FAIL
    elif all(x == NOT_RUN for x in gates):
        i2 = NOT_RUN
    else:
        i2 = OPEN
    out["I2"] = {"pairs": pairs, "gate": i2, "chosen_pair": chosen}
    stage_b = out["I1"]["gate"] == PASS and i2 == PASS
    out["I3"] = {"items": grade_I3(measured.get("I3") if stage_b else None)}
    out["I3"]["gate"] = gate_of(out["I3"]["items"])
    run_i4 = stage_b and out["I3"]["gate"] == PASS          # stop rule
    out["I4"] = {"items": grade_I4(measured.get("I4") if run_i4 else None)}
    out["I4"]["gate"] = gate_of(out["I4"]["items"])
    return out


def _failed(items):
    return [k for k, v in items.items() if v == FAIL]


def _open(items):
    return [k for k, v in items.items() if v in (OPEN, NOT_RUN)]


def verdict(gr):
    g1, g2, g3, g4 = (gr[k]["gate"] for k in ("I1", "I2", "I3", "I4"))
    if g1 == FAIL:
        return "PREREQ-FAIL", "I1:data:" + ",".join(_failed(gr["I1"]["items"]))
    if g1 != PASS:
        return "INCOMPLETE", "I1:" + ",".join(_open(gr["I1"]["items"]))
    if g2 == FAIL:
        return "PREREQ-FAIL", "I2:structural:all pairs failed"
    if g2 != PASS:
        return "INCOMPLETE", "I2"
    if g3 == FAIL:
        return "SEED-PARTIAL", "I3:" + ",".join(_failed(gr["I3"]["items"]))
    if g3 != PASS:
        return "INCOMPLETE", "I3:" + ",".join(_open(gr["I3"]["items"]))
    if g4 == FAIL:
        return "SEED-PARTIAL", "I4:" + ",".join(_failed(gr["I4"]["items"]))
    if g4 != PASS:
        return "INCOMPLETE", "I4:" + ",".join(_open(gr["I4"]["items"]))
    return "IWASAWA-SEED-FOUND", ""


RECOMMENDATION = {
    "IWASAWA-SEED-FOUND": "PASS: recommend the Iwasawa branch as the primary C1 candidate, pending cross-family audit "
                          "(Gate ii is the user's decision)",
    "SEED-PARTIAL": "HOLD: keep the Iwasawa branch as a live C1 route behind its named failure; run the single next "
                    "computation; do not promote it to primary C1 yet (Gate ii is the user's decision)",
    "PREREQ-FAIL:I1": "HOLD: the controls failed; fix the replay before any physics claim",
    "PREREQ-FAIL:I2": "KILL (scoped) recommendation for the frozen pair class; Gate ii is the user's decision",
    "INCOMPLETE": "HOLD: a gate is undecided; complete it before any promotion",
}

NEXT = {
    "I3:massless_zero": ("Rigid fractional-D6 version of the Stage B configuration on the Iwasawa Z2xZ2 orbifold with "
                         "discrete torsion: the exceptional 3-cycles at the theta, theta', theta theta' fixed 2-tori, "
                         "fractional charges, twisted tadpoles and the projected open moduli (central translation, "
                         "Wilson lines), keeping eater rank 3; exact integer arithmetic, <= 1 local core-hour"),
    "I3:stueckelberg": ("Re-freeze the completion stacks so the chi vectors reach rank 3 (closed calibrated cycles of "
                        "types (1,1,0,0), (1,0,0,1), (0,1,1,0)); <= 0.2 local core-hours"),
    "I3:susy_fd": "Re-derive the EFT sign conventions against the 10D solution; <= 0.2 local core-hours",
    "I3:bf_stable": "Full D-term normalisation (Villadoro-Zwirner) and the massive vector multiplet check; <= 0.3 core-hours",
    "I4:kk_lower_bound": ("All-field KK lower bound on the Iwasawa orbifold: Hodge Laplacians on 1-, 2- and 3-forms "
                          "and the Dirac operator with the flux couplings, by Landau-level block bounds; <= 1 core-hour"),
    "I4:g_s": "Move to a larger-p member of the frozen family and re-run Stage B; <= 0.2 core-hours",
    "I4:volumes": "Move to a larger-p member of the frozen family and re-run Stage B; <= 0.2 core-hours",
    "I4:n_dependence": "Recheck the inverse flux map exponents; <= 0.1 core-hours",
    "I2": "Re-freeze the D6 pair class (non-factorisable or fractional cycles); <= 0.5 core-hours",
    "I1": "Repair the failed control replay; <= 0.2 core-hours",
    "NONE": "Cross-family audit of the seed, then the twisted-sector and open-sector completion; <= 1 core-hour",
}


def recommendation(v, reason):
    if v == "PREREQ-FAIL":
        return RECOMMENDATION["PREREQ-FAIL:" + reason.split(":")[0]]
    return RECOMMENDATION[v]


def next_step(v, reason):
    if v == "IWASAWA-SEED-FOUND":
        return NEXT["NONE"]
    head = reason.split(":")
    if head[0] in ("I1", "I2"):
        return NEXT[head[0]]
    first = head[1].split(",")[0] if len(head) > 1 and head[1] else ""
    return NEXT.get(head[0] + ":" + first, NEXT["NONE"])


def evaluate(measured):
    gr = grade_all(measured)
    v, reason = verdict(gr)
    return {"grades": gr, "verdict": v, "reason": reason,
            "recommendation": recommendation(v, reason), "next_computation": next_step(v, reason)}


# ------------------------------------------------------------------ synthetic inputs (erratum 33)
def synthetic_pass():
    """A synthetic input that every frozen predicate classifies as PASS (reachability of SEED-FOUND)."""
    i1 = {"P1_iwasawa_10d": {"residual_zero": {"x": True}},
          "P2_iwasawa_eft": {"fterm_max_abs": 0.0, "spectrum_max_dev": 0.0, "n_real_fields": 14},
          "P3_scaling": {"exponent_match": {"x": True}}, "P4_laplacian": {"residual_zero": {"x": True}},
          "P5_dgkt": {"max_dev_from_expected": 0.0, "bf_ok": True},
          "N1_closure_rejects": {"closed": False, "fw_nonzero": True},
          "N2a_jacobi_rejects": {"jacobi_ok": False}, "N2b_tadpole_rejects": {"tadpole_ok": False},
          "N3_cfi_spin2_below_4": {"m2L2_spin2": 3.9, "route_agreement": 0.0, "mu1sq_over_R6": "3/10"}}
    pair = {"closure": {"a": True}, "calibration": {"a": {"J_zero": True, "ReOmega_zero": True, "ImOmega_period": 1}},
            "freed_witten": {"a": [0, 0, 0, 0]},
            "chiral_index": {"integral": True, "torus_formula_agrees": True, "I_ab": 1, "I_ab_prime": -1},
            "tadpole": {"bianchi_residual_zero": True, "Q": [4, 4, 4, 4], "n_O6": [8, 8, 8, 8], "f1_integral": True,
                        "f1": 12, "f1_frozen": 12},
            "h_bianchi": {"x": True}, "flux_integrality": {"x": True}}
    i3 = {"fterm_max_abs": 0.0, "dterm_max_abs": 0.0, "saxions_positive": True, "eater_rank": 3,
          "n_W_flat_axions": 3, "chi_W_compatible": True, "closed_massless_after_eating": 0,
          "open_certified_flat_real": 0, "twisted_moduli_uncomputed": 0, "min_physical_m2L2": 1.0}
    i4 = {"all_field_lower_bound": 150.0, "spin2_m2L2": 200.0, "g_s": 0.1, "min_volume": 5.0,
          "exponent_match": {"x": True}}
    return {"I1": i1, "I2": {"P1": pair}, "I3": i3, "I4": i4}
