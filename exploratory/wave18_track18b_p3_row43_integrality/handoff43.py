"""Build and check track18b_handoff.json, the headline record of Track 18B (pure Python).

Every field is derived from the stage outputs (geometry43.json, analysis43.json,
rows7.json, hodge43.json, smooth_*.json, surfaces43.json, members43.json,
phases43.json, phase_geometry43.json, parity43.json, nl_escape43.json,
lean_mutations.json, logs/lean_main.log, Track18B.lean).  The verdicts follow
fixed rules stated in verdict_rules below.  check(record) returns the list of
paths at which a record disagrees with a fresh build(); the tests use it to show
that altering any serialized field fails consistency.
"""
import json
import re
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "track18b_handoff.json"
BASE_COMMIT = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
BRANCH = "research/wave18-track18b-p3-row43-integrality-2026-12-03"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def load(name):
    return json.loads((HERE / name).read_text())


def lean_status():
    mut = load("lean_mutations.json")
    log = (HERE / "logs" / "lean_main.log").read_text()
    axioms = set()
    for m in re.finditer(r"depends on axioms: \[([^\]]*)\]", log):
        axioms |= {a.strip() for a in m.group(1).split(",") if a.strip()}
    src = (HERE / "Track18B.lean").read_text()
    code = re.sub(r"--[^\n]*", "", re.sub(r"/-.*?-/", "", src, flags=re.S))
    return {"main_exit": mut["main_exit"], "warnings_or_errors_in_log": bool(re.search(r"warning|error", log)),
            "axioms": sorted(axioms), "axioms_allowed": axioms <= ALLOWED_AXIOMS,
            "sorry_free": "sorry" not in code, "native_decide_free": "native_decide" not in code,
            "n_mutations": len(mut["mutations"]),
            "n_mutations_killed": sum(bool(m["killed"]) for m in mut["mutations"])}


def build():
    geo, ana, r7, hod = load("geometry43.json"), load("analysis43.json"), load("rows7.json"), load("hodge43.json")
    pg, par, mem, nl = load("phase_geometry43.json"), load("parity43.json"), load("members43.json"), load("nl_escape43.json")
    srf, ph = load("surfaces43.json"), load("phases43.json")
    a43, a33 = ana["row43_six_dim"], ana["row33_seven_dim"]
    smooth = {m: {str(p): bool(load(f"smooth_{m}_{p}.json")["all_unit"] and load(f"smooth_{m}_{p}.json")["complete"])
                  for p in (32003, 1000003)} for m in ("gen", "tun", "e1s", "e0y")}
    surf_cert = {k: bool(v["certified"]) for k, v in srf["surfaces"].items()}
    S, R = geo["surfaces"]["E1s_section"], geo["surfaces"]["E1s_residual"]
    nonint = sorted(k for k in a43["certified_surfaces"] if not a43["surfaces"][k]["x_S_integral"])
    fam43 = a43["family_line"]
    fam33 = a33["family_line"]
    h = {k: hod[k] for k in ("h11", "h21", "h31", "h22")}
    row43 = {
        "row": geo["row"], "chi": geo["chi"], "c2_squared": geo["c2_squared"], "todd_check": geo["todd_check"],
        "hodge": h, "b4": 2 + 2 * h["h31"] + h["h22"],
        "rank_L": geo["rank_L_sage"], "smith_L": geo["smith_sage"], "disc_order": a43["disc_order"],
        "discriminant_group_moduli": a43["moduli"], "signature_L": a43["signature"],
        "flux_corrected_3_19": geo["corrected_flux_3_19"],
        "flux_corrected_reproduces_G": geo["corrected_flux_reproduces_G"],
        "flux_printed_reproduces_G": geo["printed_flux_reproduces_G"],
        "flux_conditions_rank": geo["flux_conditions_rank"], "flux_kernel_beyond_L": geo["flux_kernel_beyond_L"],
        "basis_3_19_kernel": geo["basis_3_19_kernel"],
        "G_squared": geo["G_squared"], "N_D3": geo["N_D3"], "x_squared": geo["x_squared"],
        "x_order_mod_L": a43["x_order"], "x_coords_A_L": a43["x_coords"],
        "smooth_members_two_primes": smooth,
        "certified_surfaces": a43["certified_surfaces"],
        "all_certified_surfaces_smooth_in_Y": all(surf_cert[k] for k in a43["certified_surfaces"]),
        "nonintegral_certified_surfaces": nonint,
        "obstruction": {"member": "e1s", "surface": "E1s_section", "generators": ["e1", "L1", "L2", "s"],
                        "line": mem["e1s"]["line"], "coefficients_vanishing_on_line": mem["e1s"]["vanish_on_line"],
                        "G_S": S["G_S"], "c2_S": S["c2_S"], "x_S": S["x_S"], "S_S": S["S_S"],
                        "chi_top_S": S["chi_top"], "K_S_squared": S["K_S_squared"],
                        "residual_x_S": R["x_S"], "coords_A_L": a43["surfaces"]["E1s_section"]["coords"],
                        "S_perp_squared": a43["surfaces"]["E1s_section"]["perp_squared"]},
        "x_primary_parts": a43["x_primary"],
        "glue_K_order": a43["glue_K_order"], "K_perp_order": a43["K_perp_order"], "x_in_K_perp": a43["x_in_K_perp"],
        "family_line": {n: {"N_D3": fam43[n]["N_D3"], "order": fam43[n]["order"],
                            "obstructed": bool(fam43[n]["obstructed_by"])} for n in ("0", "3", "6", "9", "12", "15", "18")},
        "phases": {k: {"G_squared": v["G_squared"], "N_D3": v["N_D3"], "x_S": v["x_S"], "smith": v["smith"],
                       "S_meets_flop_locus": "E1s_section" in v["surfaces_meeting_locus"]} for k, v in pg.items()},
        "n_valid_fibred_flips": sum(p["valid_smooth_complete"] and not p["breaks_fibration"] for p in ph["phases"]),
        "nl_escape_along_S_perp": {"survivors": nl["survivors"], "exact_mssm_escape": nl["exact_mssm_escape_along_S_perp"]},
    }
    r33 = r7["1,3,7,3"]
    row33 = {"row": r33["row"], "chi": r33["chi"], "smith_L": r33["smith_sage"], "G_squared": r33["G_squared"],
             "N_D3": r33["N_D3"], "x_squared": r33["x_squared"], "x_order_mod_L": a33["x_order"],
             "x_coords_A_L": a33["x_coords"], "n_class_level_surfaces": len(a33["surfaces"]),
             "n_certified_surfaces": len(a33["certified_surfaces"]),
             "all_x_S_integral": a33["all_x_S_integral"], "glue_K_order": a33["glue_K_order"],
             "K_perp_order": a33["K_perp_order"], "x_in_K_perp": a33["x_in_K_perp"],
             "x_two_part_equals_pi_of": a33["x_primary"]["2"]["equals_pi_of"],
             "six_family_point": {"N_D3": fam33["6"]["N_D3"], "x_in_L": fam33["6"]["order"] == 1}}
    pc = par["surfaces"]
    parity = {"C_x_c2_S": pc["C_x"]["c2_S"], "formula_holds_on_C_x": pc["C_x"]["equals_s7_s9_plus_n3_mod2"],
              "surfaces_obeying_formula": sorted(k for k, v in pc.items() if v["equals_s7_s9_plus_n3_mod2"]),
              "always_even": sorted(k for k, v in pc.items() if v["always_even"]),
              "adjunction_and_wu_all": all(v["adjunction_identity"] and v["wu_identity_mod2"] for v in pc.values())}
    lean = lean_status()
    certified_ok = (all(all(v.values()) for v in smooth.values()) and row43["all_certified_surfaces_smooth_in_Y"])
    v43 = "OBSTRUCTED" if (nonint and certified_ok) else ("OPEN" if not a43["x_order"] == 1 else "PASS")
    v33 = ("PASS" if a33["x_order"] == 1 else
           "OBSTRUCTED" if a33["obstructing_certified"] else "OPEN")
    verdicts = {
        "task1_explicit_member_and_flux": "VERIFIED_PASS" if certified_ok and geo["corrected_flux_reproduces_G"]
        and geo["flux_kernel_beyond_L"] == 0 and geo["N_D3"] == "43" else "OPEN",
        "task2_row43_integrality": v43,
        "task3_row33": v33,
        "task3_row33_six_family_point": "PASS" if fam33["6"]["order"] == 1 else "OPEN",
        "task4_phase_independence": "VERIFIED_PASS (two fibred toric phases); non-toric chambers OPEN"
        if all(Fr(v["x_S"]).denominator != 1 for v in pg.values()) else "OPEN",
        "task5_parity_formula": "DERIVED for C_x; not universal (counterexamples on other surfaces)"
        if pc["C_x"]["equals_s7_s9_plus_n3_mod2"] else "COUNTEREXAMPLE",
        "p3_rows_hot_backup": "HOLD",
    }
    return {"track": "18B", "branch": BRANCH, "base_commit": BASE_COMMIT,
            "verdict_rules": {
                "OBSTRUCTED": "a surface certified smooth inside a certified smooth member pairs non-integrally with x",
                "PASS": "x lies in L (an integral lattice) or in L_sat by an explicit integral class",
                "OPEN": "neither; the gap is stated in report.md"},
            "verdicts": verdicts, "row43": row43, "row33": row33, "parity": parity, "lean": lean,
            "wave19_most_decisive": ("Row 33 two-primary gap: on certified smooth row-33 members carrying "
                                     "several fibral-section surfaces at once (sec_e1|y with sec_e0|y, sec_f1|y, "
                                     "sec_f2|y), compute their mutual intersection numbers; an integer kernel of "
                                     "the Gram matrix of their L-orthogonal parts gives elements of L_sat/L, "
                                     "deciding whether the order-4 class x (= pi(sec_e1|y) mod L) is integral, "
                                     "or exhibits a non-integral pairing.")}


def leaves(obj, path=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from leaves(v, path + (k,))
    elif isinstance(obj, list) and obj and any(isinstance(v, (dict, list)) for v in obj):
        for i, v in enumerate(obj):
            yield from leaves(v, path + (i,))
    else:
        yield path, obj


def check(record):
    """Paths at which record differs from a fresh build (empty list = consistent)."""
    fresh = dict(leaves(build()))
    got = dict(leaves(record))
    bad = [p for p in fresh if p not in got or got[p] != fresh[p] or type(got[p]) is not type(fresh[p])]
    bad += [p for p in got if p not in fresh]
    return bad


def main():
    rec = build()
    OUT.write_text(json.dumps(rec, indent=1, allow_nan=False) + "\n")
    assert check(json.loads(OUT.read_text())) == []
    print(json.dumps(rec["verdicts"], indent=1))


if __name__ == "__main__":
    main()
