"""Assemble the X24G audit outputs from this folder's own computations.

Usage: python -I build_outputs.py RUN_DIR
  RUN_DIR holds phase_*.json and controls.json written by run_audit.py.
Inputs read besides RUN_DIR:
  * Track 24G's committed stage1_rows.json, through `git show` at its frozen
    commit (none of 24G's code is imported);
  * outputs/replay_24g.json (replay_24g.py) and outputs/lean_status.json
    (lean_audit.py), when present.
Writes outputs/*, Audit.lean's generated blocks, findings.tsv, decisions.tsv,
routes.tsv and wave24_handoff.json. Every verdict is computed from grades by
verdict_x (erratum 51); judgment inputs are labelled as such.
"""

import csv
import hashlib
import json
import shutil
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from audit_rank import sample_marks  # noqa: E402
from run_audit import ALL_LABELS  # noqa: E402
from verdict_x import (exclusion_verdict, finding_tally, generalized_grade, k3a_verdict,  # noqa: E402
                       rank_routes, recommendation, strike_count)

OUT = HERE / "outputs"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
G24_GATE = "a5c44547bd5adfd77059c3a51a09e26f94822b7c"
G24_COMMIT = "dc2a493068a5a5fa620db628c0fcafae6b7e4d27"
G24_DIR = "exploratory/wave24_track24g_k3a_collapse_restriction_pilot"
G24_GATE_FILES = ("design_gate.json", "seeds.tsv", "test_gate.py", "verdict.py")
QUARANTINED = ("c3c4dca", "a0a5f68", "417c8be")
TASK_SHA256 = "c04ae5c045225ecf7618729715fdcada087156dcb13c672b1f1d79013e2d4652"
BRANCH = "research/wave24-audit-x24g-k3a-collapse-restriction-pilot-2026-12-04"


# ----------------------------------------------------------------- helpers
def git(*args, check=True):
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True,
                         text=True, check=True).stdout.strip()
    return subprocess.run(["git", *args], cwd=top, capture_output=True, check=check)


def dump(path, value):
    path.write_text(json.dumps(value, indent=1, allow_nan=False, sort_keys=False) + "\n")


def write_tsv(path, header, rows):
    with path.open("w", newline="") as handle:
        w = csv.writer(handle, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow([str(x) for x in r])


def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


# ------------------------------------------------------------ input stage
def load_run(run_dir):
    phases = {}
    for label in ALL_LABELS:
        phases[label] = json.loads((Path(run_dir) / f"phase_{label.replace('/', '_')}.json").read_text())
    controls = json.loads((Path(run_dir) / "controls.json").read_text())
    return phases, controls


def dedupe(phases):
    """Distinct (record, fan, published support) triples; aliases map to the first label."""
    seen, alias = {}, {}
    for label, ph in phases.items():
        key = (ph["record"], ph["fan"]["sha256"])
        if key in seen:
            alias[label] = seen[key]
        else:
            seen[key] = label
    return [x for x in phases if x not in alias], alias


def g24_rows():
    blob = git("show", f"{G24_COMMIT}:{G24_DIR}/stage1_rows.json").stdout
    return json.loads(blob), hashlib.sha256(blob).hexdigest()


def pairs_24g(entries):
    d = {}
    for i, j, v in entries:
        key = (min(i, j), max(i, j))
        if d.get(key, v) != v:
            raise ValueError("inconsistent 24G pairing")
        d[key] = v
    return d


def pairs_mine(m):
    rays, G = m["gram_rays"], m["gram"]
    return {(min(a, b), max(a, b)): G[x][y] for x, a in enumerate(rays) for y, b in enumerate(rays)
            if G[x][y] and a <= b}


# -------------------------------------------------------------- probe A
def compare(phases, g24):
    out, totals = {}, Counter()
    for ph24 in g24["phases"]:
        label = ph24["slot_phase"]
        mine = {m["ray"]: m for m in phases[label]["marks"]}
        rec = Counter()
        bad = []
        for m24 in ph24["marks"]:
            m = mine.get(m24["ray"])
            rec["marks"] += 1
            if m is None:
                bad.append({"ray": m24["ray"], "issue": "missing"})
                continue
            checks = {
                "gram": pairs_mine(m) == pairs_24g(m24["restriction"]["integral_pairing"]),
                "rank": m["rank"] == m24["restriction"]["gram_rank"],
                "S3": m["S3"] == m24["restriction"]["S_cubed"],
                "split": m["split_components"] == m24["split_components"],
                "d_pub": m["d_pub"] == m24["stabilization"]["rank_upper_bound"],
                "d_all": m["d_all"] == m24["stabilization"]["all_disjoint_prime_class_rank"],
            }
            for k, ok in checks.items():
                rec[k] += ok
            if not all(checks.values()):
                bad.append({"ray": m24["ray"], "failed": sorted(k for k, ok in checks.items() if not ok)})
        hist_mine = Counter(str(m["rank"]) for m in phases[label]["marks"])
        out[label] = {**rec, "extra_marks_mine": len(mine) - rec["marks"],
                      "rank_histogram_equal": dict(hist_mine) == {k: v for k, v in ph24["rank_histogram"].items()},
                      "mismatches": bad[:20], "mismatch_count": len(bad)}
        totals.update(rec)
        totals["mismatch_count"] += len(bad)
        totals["histograms_equal"] += out[label]["rank_histogram_equal"]
    return {"per_phase": out, "totals": dict(totals)}


def margin(ph):
    return Fraction(ph["L_budget"]) - Fraction(ph["Q_flux"])


def phase_summary(phases, labels, alias):
    rows = []
    for label in ALL_LABELS:
        ph = phases[label]
        marks = ph["marks"]
        irr = [m for m in marks if m["split_components"] == 1]
        lef = ph.get("lefschetz")
        rows.append({
            "label": label, "slot": ph["slot"], "alias_of": alias.get(label, ""),
            "h11": ph["h11"], "h21": ph["h21"], "hodge_recomputed": ph["hodge_recomputed"],
            "hodge_match": ph["hodge_match"], "favorable": ph["favorable"], "split_rays": ph["split_rays"],
            "cones": ph["fan"]["cones"], "walls": ph["fan"]["walls"], "fan_sha256": ph["fan"]["sha256"],
            "nonintegral_rays": ph["nonintegral_rays"], "chi_vs_braun_mismatch": len(ph["chi_vs_braun_mismatch"]),
            "prime_marks": len(marks), "irreducible_marks": len(irr),
            "rank_min": min(m["rank"] for m in marks), "rank_ge2": sum(m["rank"] >= 2 for m in marks),
            "inertia_violations": sum(1 for m in marks if m["inertia"][0] != 1
                                      or m["inertia"][0] + m["inertia"][1] != m["rank"]),
            "kernel_violations": sum(1 for m in marks if m["d_all"] > m["kernel_dim_toric"]
                                     or m["d_pub"] > m["d_all"]),
            "min_deficit_strict": min(m["deficit_strict"] for m in marks),
            "min_deficit_generalized": min(m["deficit_generalized"] for m in marks),
            "zero_generalized_deficit": [m["ray"] for m in marks if m["deficit_generalized"] <= 0],
            "weak_dP": [m["ray"] for m in marks if m["weak_dP_filter"]],
            "certified_contractions": [m["ray"] for m in marks
                                       if m["contraction"] and m["contraction"]["status"] == "CERTIFIED"],
            "L_budget": ph["L_budget"], "Q_flux": ph["Q_flux"], "margin": str(margin(ph)),
            "lefschetz_N_O3_implied": lef["N_O3_implied"] if lef else None,
            "lefschetz_N_O3_published_list": lef["N_O3_published_list"] if lef else None,
            "lefschetz_sum_chi_O7": lef["sum_chi_top_O7"] if lef else None,
            "p2_two_face_points": len(ph["p2_phase_screen"]),
            "p2_triangles": sum(len(x["p2_triangles"]) for x in ph["p2_phase_screen"]),
            "p2_strict_ready": sum(t["strict_ready"] for x in ph["p2_phase_screen"] for t in x["p2_triangles"]),
            "split_divisibility_ok": all(ph["split_component_divisibility"].values()),
        })
    return rows


def det_ok(minor):
    a, b, c, d = minor["entries"]
    return a * d - b * c == minor["det"] != 0


def sample(phases, labels, g24):
    rows = [phases[x] for x in labels]
    chosen = {}
    for label, ray in sample_marks(rows, k=100, seed=24):
        chosen.setdefault((label, ray), set()).add("random")
    all_marks = [(ph["label"], m) for ph in rows for m in ph["marks"]]
    rmin = min(m["rank"] for _, m in all_marks)
    for ph in rows:
        dmin = min(m["deficit_strict"] for m in ph["marks"])
        for m in ph["marks"]:
            key = (ph["label"], m["ray"])
            if m["rank"] == rmin:
                chosen.setdefault(key, set()).add("min_rank")
            if m["deficit_strict"] == dmin:
                chosen.setdefault(key, set()).add("min_published_deficit")
            if m["split_components"] > 1:
                chosen.setdefault(key, set()).add("split")
    chosen.setdefault(("5-113-4627-main/corrected", 1), set()).add("24G_example")
    ref = {(p["slot_phase"], m["ray"]): m for p in g24["phases"] for m in p["marks"]}
    out = []
    for (label, ray), why in sorted(chosen.items()):
        m = next(x for x in phases[label]["marks"] if x["ray"] == ray)
        m24 = ref[(label, ray)]
        mi = m["minor"]
        out.append({"label": label, "ray": ray, "reasons": "+".join(sorted(why)), "rank": m["rank"],
                    "rank_24g": m24["restriction"]["gram_rank"],
                    "gram_equal_24g": pairs_mine(m) == pairs_24g(m24["restriction"]["integral_pairing"]),
                    "minor_rows": mi["rows"] if mi else None, "minor_cols": mi["cols"] if mi else None,
                    "minor_entries": mi["entries"] if mi else None, "minor_det": mi["det"] if mi else None,
                    "minor_det_rechecked": bool(mi) and det_ok(mi), "split_components": m["split_components"],
                    "inertia": m["inertia"], "d_pub": m["d_pub"], "h11": phases[label]["h11"],
                    "deficit_strict": m["deficit_strict"], "deficit_generalized": m["deficit_generalized"]})
    return out, rmin


def generalized_rows(phases, labels, probe):
    rows = []
    probed = {(r["label"], r["ray"]): r for r in probe}
    for label in labels:
        ph = phases[label]
        ok = margin(ph) >= 0
        for m in ph["marks"]:
            if m["deficit_generalized"] <= 0 or m["weak_dP_filter"]:
                c = m["contraction"]["status"] if m["contraction"] else "NOT_RUN"
                pr = probed.get((label, m["ray"]))
                forced_c = pr["forced_curves_outside_S_exact"] if pr else None
                forced_s = len(pr["forced_surfaces_exact"]) if pr else None
                rows.append({"label": label, "slot": ph["slot"], "ray": m["ray"], "rank": m["rank"],
                             "S3": m["S3"], "braun": m["braun"], "split_components": m["split_components"],
                             "h11": ph["h11"], "d_pub": m["d_pub"], "d_rigid": m["d_rigid"],
                             "deficit_strict": m["deficit_strict"], "deficit_generalized": m["deficit_generalized"],
                             "deficit_generalized_rigid": m["deficit_generalized_rigid"],
                             "weak_dP": m["weak_dP_filter"], "dP": m["dP_filter"], "contraction": c,
                             "margin": str(margin(ph)), "margin_ok": ok, "probed": pr is not None,
                             "ambient_J_killed_surfaces": len(pr["killed_surfaces"]) if pr else None,
                             "forced_curves_outside_S_exact": forced_c, "forced_surfaces_exact": forced_s,
                             "isolated_obstructed": bool(pr) and (forced_c > 0 or forced_s > 0)})
    return rows


def p2_rows(phases, labels):
    rows = []
    for label in labels:
        ok = margin(phases[label]) >= 0
        for x in phases[label]["p2_phase_screen"]:
            for t in x["p2_triangles"]:
                rows.append({"label": label, "ray": x["ray"], "components": x["components"], **t,
                             "margin": str(margin(phases[label])), "margin_ok": ok})
    return rows


# ------------------------------------------------------------ probe 5
def gate_checks():
    files_at_gate = sorted(git("ls-tree", "-r", "--name-only", G24_GATE, "--", G24_DIR).stdout.decode().split())
    unchanged = git("diff", "--quiet", G24_GATE, G24_COMMIT, "--",
                    *[f"{G24_DIR}/{f}" for f in G24_GATE_FILES], check=False).returncode == 0
    t_gate = int(git("log", "-1", "--format=%ct", G24_GATE).stdout)
    t_final = int(git("log", "-1", "--format=%ct", G24_COMMIT).stdout)
    anc = git("merge-base", "--is-ancestor", BASE, G24_GATE, check=False).returncode == 0
    parent_chain = git("merge-base", "--is-ancestor", G24_GATE, G24_COMMIT, check=False).returncode == 0
    quarantined = {q: git("merge-base", "--is-ancestor", q, G24_COMMIT, check=False).returncode == 0
                   for q in QUARANTINED}
    gate = json.loads(git("show", f"{G24_GATE}:{G24_DIR}/design_gate.json").stdout)
    return {"gate_commit_files": [f.rsplit("/", 1)[1] for f in files_at_gate],
            "gate_only_gate_files": [f.rsplit("/", 1)[1] for f in files_at_gate] == sorted(G24_GATE_FILES),
            "gate_files_unchanged_to_final": unchanged, "gate_before_final": t_gate < t_final,
            "minutes_between": round((t_final - t_gate) / 60, 2), "base_is_ancestor": anc,
            "gate_is_ancestor_of_final": parent_chain, "quarantined_ancestors": quarantined,
            "catalog_cap_this_pilot": gate["catalog_expansion"]["cap_this_pilot"],
            "frozen_restriction_rule_mentions_rank2_minor": "rank >= 2 minor" in gate["stage1"]["restriction"]}


# ----------------------------------------------------------- Lean blocks
def lean_blocks(samples, phases):
    picks = [s for s in samples if s["minor_entries"]]
    first = next(s for s in picks if s["reasons"].endswith("24G_example") or "24G_example" in s["reasons"])
    others = [s for s in picks if s is not first]
    step = max(1, len(others) // 5)
    chosen = [first] + others[::step][:5]
    lines = ["-- AUDIT_MINORS begin (generated by build_outputs.py from this audit's recomputation)"]
    for k, s in enumerate(chosen, 1):
        a, b, c, d = s["minor_entries"]
        lines.append(f"/-- {s['label']} ray {s['ray']}: rows {s['minor_rows']} cols {s['minor_cols']} -/")
        lines.append(f"theorem audit_minor_{k} : det2 ({a}) ({b}) ({c}) ({d}) = {s['minor_det']} := by decide")
    lines.append("theorem audit_minors_nonzero : " + " ∧ ".join(
        f"det2 ({s['minor_entries'][0]}) ({s['minor_entries'][1]}) ({s['minor_entries'][2]}) "
        f"({s['minor_entries'][3]}) ≠ 0" for s in chosen) + " := by decide")
    lines.append("-- AUDIT_MINORS end")
    main = phases["5-113-4627-main/corrected"]["lefschetz"]
    alt = phases["5-113-4627-alternative/corrected"]["lefschetz"]
    lef = ["-- AUDIT_LEFSCHETZ begin (generated by build_outputs.py from this audit's triple intersections)",
           f"/-- DKMMR 6.1 main: sum of chi(O7) over {len(main['o7_rays'])} O7 rays; target 2(2+113+5) -/",
           f"theorem lefschetz_main : ({main['sum_chi_top_O7']} : Int) + {main['N_O3_implied']} = 2 * (2 + 113 + 5) := by decide",
           f"theorem lefschetz_main_vs_quoted_48 : ({main['sum_chi_top_O7']} : Int) + 48 ≠ 2 * (2 + 113 + 5) := by decide",
           f"/-- DKMMR 6.1 alternative: sum of chi(O7) over {len(alt['o7_rays'])} O7 rays -/",
           f"theorem lefschetz_alt : ({alt['sum_chi_top_O7']} : Int) + {alt['N_O3_implied']} = 2 * (2 + 113 + 5) := by decide"]
    mmns_names = []
    for label in ALL_LABELS:
        lf, ph = phases[label].get("lefschetz"), phases[label]
        if not lf or lf["N_O3_published_list"] is None or lf["N_O3_published_list"] == lf["N_O3_implied"]:
            continue
        name = "lefschetz_" + label.replace("/", "_").replace("-", "_")
        mmns_names.append(name)
        tgt = f"2 * (2 + {ph['h11']} + {ph['h21']})"
        lef += [f"/-- {label}: chamber Lefschetz count versus the record-level O3 list ({lf['N_O3_published_list']}) -/",
                f"theorem {name} : ({lf['sum_chi_top_O7']} : Int) + {lf['N_O3_implied']} = {tgt} ∧ "
                f"({lf['sum_chi_top_O7']} : Int) + {lf['N_O3_published_list']} ≠ {tgt} := by decide"]
    lef.append("-- AUDIT_LEFSCHETZ end")
    path = HERE / "Audit.lean"
    text = path.read_text()
    for tag, block in (("AUDIT_MINORS", lines), ("AUDIT_LEFSCHETZ", lef)):
        start = text.index(f"-- {tag}")
        end_marker = f"-- {tag} end"
        stop = text.index(end_marker) + len(end_marker) if end_marker in text else text.index("\n", start)
        text = text[:start] + "\n".join(block) + text[stop:]
    names = [f"audit_minor_{k}" for k in range(1, len(chosen) + 1)] + [
        "audit_minors_nonzero", "lefschetz_main", "lefschetz_main_vs_quoted_48", "lefschetz_alt", *mmns_names]
    head = text[:text.index("#print axioms")]
    tail = "\n".join(f"#print axioms {n}" for n in
                     ["indep_of_minor", "strict_excluded", "strict_needs_rank_one", "generalized_gap",
                      "budgets", *names]) + "\n"
    path.write_text(head + tail)
    return [{"theorem": f"audit_minor_{k}", "label": s["label"], "ray": s["ray"], "entries": s["minor_entries"],
             "det": s["minor_det"]} for k, s in enumerate(chosen, 1)]


# -------------------------------------------------------------- grades
def p2_grade(p2):
    """PASS: a strict-ready P2 chamber on a phase whose literal margin L - Q >= 0.
    OPEN: strict-ready chambers exist only where the literal margin is negative
    (K2 binds the literal fluxes; the chamber is a scoped variant). FAIL: none."""
    ready = [r for r in p2 if r["strict_ready"]]
    if any(r["margin_ok"] for r in ready):
        return "PASS"
    return "OPEN" if ready else "FAIL"


def grades_and_verdicts(phases, labels, summary, comparison, gen, p2, controls):
    marks = [m for x in labels for m in phases[x]["marks"]]
    g_excl = {
        "rank_recompute": "PASS" if all(m["rank"] >= 2 for m in marks) else "FAIL",
        "explicit_minors": "PASS" if all(m["minor"] and det_ok(m["minor"]) for m in marks) else "FAIL",
        "kernel_lemma": "PASS" if all(r["kernel_violations"] == 0 for r in summary) else "FAIL",
        "scope_limits": "PRESENT",
    }
    excl = exclusion_verdict(g_excl)
    gen_facts = [{"deficit_generalized": r["deficit_generalized"], "weak_dP": r["weak_dP"],
                  "contraction": r["contraction"], "margin_ok": r["margin_ok"],
                  "isolated_obstructed": r["isolated_obstructed"]} for r in gen]
    g_k3a = {"exclusion": excl, "generalized_variant": generalized_grade(gen_facts),
             "other_phase_p2": p2_grade(p2)}
    k3a = k3a_verdict(g_k3a)
    strikes_in = [{"track": "24A/X24A K1", "outcome": "NARROWED"},
                  {"track": "24A/X24A K2", "outcome": "LITERAL_FLUX_SPECIFIC"},
                  {"track": "24G", "outcome": "CERTIFIED_STRUCTURAL" if excl.startswith("CONFIRMED") else "OPEN"}]
    s = strike_count(strikes_in)
    ctrl = {"quintic": controls["quintic"], "P11169": controls["P11169"]}
    q = ctrl["quintic"]["marks"][0]
    p_marks = {m["S3"]: m for m in ctrl["P11169"]["marks"]}
    controls_ok = {
        "quintic_hodge": ctrl["quintic"]["hodge_recomputed"] == [1, 101],
        "quintic_kappa_5_c2_50": q["S3"] == 5 and q["c2S"] == 50,
        "P11169_hodge": ctrl["P11169"]["hodge_recomputed"] == [2, 272],
        "P11169_P2_rank1_S3_9": 9 in p_marks and p_marks[9]["rank"] == 1 and p_marks[9]["chi_O"] == "1",
        "P11169_P2_contraction_certified": 9 in p_marks and (p_marks[9]["contraction"] or {}).get("status") == "CERTIFIED",
        "P11169_fibre_not_weak_dP": all(not m["weak_dP_filter"] for m in ctrl["P11169"]["marks"] if m["S3"] == 0),
        "P11169_p2_screen_hit": any(t["barycentre"] for x in ctrl["P11169"]["p2_phase_screen"] for t in x["p2_triangles"]),
    }
    open_ok = [f"{r['label']} ray {r['ray']}" for r in gen if r["deficit_generalized"] <= 0 and r["weak_dP"]
               and r["margin_ok"] and not r["isolated_obstructed"]]
    obstructed = [f"{r['label']} ray {r['ray']}" for r in gen if r["isolated_obstructed"]]
    cert_blocked = [f"{r['label']} ray {r['ray']}" for r in gen if r["deficit_generalized"] <= 0 and r["weak_dP"]
                    and r["contraction"] == "CERTIFIED" and not r["margin_ok"] and not r["isolated_obstructed"]]
    return {"generalized_open_margin_ok": open_ok, "generalized_isolated_obstructed": obstructed,
            "generalized_certified_margin_blocked": cert_blocked,
            "p2_strict_ready_margin_ok": sum(1 for r in p2 if r["strict_ready"] and r["margin_ok"]),
            "exclusion_grades": g_excl, "exclusion_verdict": excl, "k3a_grades": g_k3a,
            "k3a_verdict": k3a[0], "k3a_variant": k3a[1], "strike_inputs": strikes_in,
            "strikes_strict": s[0], "strikes_inclusive": s[1], "stop_strict": s[2], "stop_inclusive": s[3],
            "controls": controls_ok, "controls_pass": all(controls_ok.values()),
            "agreement_with_24g": comparison["totals"]["mismatch_count"] == 0}


# --------------------------------------------------------------- routes
def routes(state):
    """C1 routes. cost, p_kill and reach are labelled judgment inputs."""
    gv = state["k3a_grades"]["generalized_variant"]
    cert = state["generalized_certified_margin_blocked"]
    base = [
        {"id": "a1", "name": "K3a relaxed: intersecting neutral E3 operators on the DKMMR/MMNS seeds",
         "cost_core_h": 1.0, "p_kill": 0.9, "reach": 1, "blocked": False,
         "first_computation": "Ext/charge table of every published condenser meeting a marked S against the fractional-brane U(1)s",
         "gate": "none", "status": "OPEN"},
        {"id": "a2", "name": "K3a-rho=r: r quiver D-terms with h11 - r published condensers disjoint from S; "
                             "geometry certified, literal flux margin to repair",
         "cost_core_h": 1.5, "p_kill": 0.65, "reach": 2, "blocked": False,
         "first_computation": (
             "perturbative PFV enumeration at the published orientifold for flux pairs with Q <= L, on the record "
             f"carrying the certified margin-blocked marks ({', '.join(cert) or 'none'}); keep those marks off the "
             "condenser list; then quiver D-terms and fractional-brane charges. Secondary: certify an isolated "
             f"contraction on X for {', '.join(state['generalized_open_margin_ok']) or 'none'}"),
         "gate": "none for the perturbative stage; Gate i only if the GV / small-W0 stage needs remote compute",
         "status": "OPEN" if gv != "FAIL" else "KILLED_BY_AUDIT_SCREEN"},
        {"id": "b", "name": "K3a catalog: 2-face-interior P2 point walls in a frozen Kreuzer-Skarke slice, then strict-ready support, then PFV",
         "cost_core_h": 2.0, "p_kill": 0.7, "reach": 2, "blocked": False,
         "first_computation": "polytope-level P2 triangle screen plus strict-ready class rank over a frozen favorable small-h21 slice (no triangulation needed)",
         "gate": "Gate i only if the later PFV/GV stage needs remote compute; a slice above 24G's 200-row optional cap needs a new freeze",
         "status": "OPEN"},
        {"id": "c", "name": "A2: CFI section 6.2 chiral metric-flux SUSY AdS (hep-th/0506066) - spectrum, KK, axion",
         "cost_core_h": 1.5, "p_kill": 0.7, "reach": 2, "blocked": False,
         "first_computation": "exact rederivation of the 6.2 minimum: tadpoles, metric-flux Bianchi, flux quantization in units of 8, full closed+open mass matrix with Stueckelberg mixing (the one physical massless RR axion of erratum 58 must be lifted for C1), KK versus AdS scale versus h0",
         "gate": "Gate ii if adopted as the primary C1 branch in place of IIB K3a", "status": "OPEN"},
        {"id": "d", "name": "Z4R orbifold C1 with T/U-dependent couplings (1012.4574)",
         "cost_core_h": 3.0, "p_kill": 0.5, "reach": 2, "blocked": True,
         "first_computation": "waits on 24F/X24F F-flatness", "gate": "user decides model status if 24F certifies no F- and D-flat point (erratum 57)",
         "status": "BLOCKED"},
        {"id": "e", "name": "Heterotic H1 Pfaffians on 22B", "cost_core_h": 2.0, "p_kill": 0.5, "reach": 1, "blocked": False,
         "first_computation": "Pfaffian superpotential on 22B's H1 curves", "gate": "none; cannot fix the M02 m3/2 floor (MJ4)",
         "status": "OPEN"},
        {"id": "f", "name": "Structurally distinct alternative judged stronger: none found beyond a2 and c (rigid DGKT A1 UPHELD; diagonal LVS closed by D2)",
         "cost_core_h": 1.0, "p_kill": 1.0, "reach": 0, "blocked": False, "first_computation": "none",
         "gate": "none", "status": "NONE_STRONGER"},
    ]
    ranked = rank_routes([r for r in base if r["status"] in ("OPEN", "BLOCKED")])
    return base, ranked


# ------------------------------------------------------------- findings
def findings(state, summary, comparison, replay, gate, gen, p2, samples):
    tot = comparison["totals"]
    dk_main = next(r for r in summary if r["label"] == "5-113-4627-main/corrected")
    dk_alt = next(r for r in summary if r["label"] == "5-113-4627-alternative/corrected")
    ok_rep = replay is not None
    F = []

    def add(fid, item, sev, basis, evidence):
        F.append({"id": fid, "item": item, "severity": sev, "basis": basis, "evidence": evidence})

    add("X24G-01", "24G design gate frozen before screening (a5c4454 then dc2a493)",
        "VERIFIED_PASS" if gate["gate_only_gate_files"] and gate["gate_files_unchanged_to_final"]
        and gate["gate_before_final"] and gate["base_is_ancestor"] and not any(gate["quarantined_ancestors"].values())
        else "MAJOR", "git", f"gate commit holds only {gate['gate_commit_files']}; unchanged to final; "
        f"{gate['minutes_between']} min earlier; quarantined ancestors {gate['quarantined_ancestors']}")
    add("X24G-02", "Inventory: 14 fans, 1,804 prime marks, every G rank >= 2 (24G Task 1)",
        "VERIFIED_PASS" if state["agreement_with_24g"] and state["exclusion_grades"]["rank_recompute"] == "PASS"
        else ("MAJOR" if state["exclusion_grades"]["rank_recompute"] == "PASS" else "CRITICAL"), "computed",
        f"independent engine on all {tot['marks']} marks: G equal {tot['gram']}, rank {tot['rank']}, "
        f"S3 {tot['S3']}, d_pub {tot['d_pub']}, d_all {tot['d_all']}, split {tot['split']}; "
        f"rank histograms equal in {tot['histograms_equal']} of 14 phases")
    add("X24G-03", "Explicit minors certify rank >= 2 (24G example D1: diag(-2,-2), det 4)",
        "VERIFIED_PASS" if state["exclusion_grades"]["explicit_minors"] == "PASS" else "MAJOR", "computed",
        f"nonzero 2x2 minor rechecked on every mark; sample of {len(samples)} marks (100 random + extremal) in outputs/sample_marks.tsv; 6 in Audit.lean")
    inertia = sum(r["inertia_violations"] for r in summary)
    add("X24G-04", "Hodge-index scope: rank G = toric restriction rank; lower bound on non-favorable phases",
        "VERIFIED_PASS" if inertia == 0 else "MAJOR", "computed+argument",
        f"inertia (1, r-1, .) on every mark ({inertia} violations); the lower bound itself is elementary "
        "(Gram rank <= dimension of the restricted span); equality needs an ample class in the span (ambient ample), "
        "so on K1 it bounds only the toric part")
    add("X24G-05", "X24A rank lemma and the strict stencil as the right object",
        "VERIFIED_PASS" if state["exclusion_grades"]["kernel_lemma"] == "PASS" else "MAJOR", "computed+argument",
        "d_all <= (toric dim - r) and d_pub <= d_all on every mark; the lemma holds for any condenser classes "
        "(toric or not) because disjoint classes restrict to zero; the strict stencil is the r = 1 case and is "
        "stricter than K3a needs: r quiver D-terms need only h11 - r condensers (1110.3333, 1706.06128)")
    split_ok = all(r["split_divisibility_ok"] for r in summary)
    add("X24G-06", "24G: the three split K1 marks are OPEN at component level ('does not follow from the sum')",
        "MINOR" if split_ok else "OPEN", "argument+computed",
        "for a 2-face-interior split ray the g+1 components are translates of one toric surface (level sets of a "
        "dual-edge character), so every component pairing is kappa/(g+1); all entries divisible "
        f"({split_ok}); component rank = rank G >= 2, closing the three marks; 24G's OPEN is over-conservative")
    add("X24G-07", "Rank-one wall proof J = H + tS (24G)", "VERIFIED_PASS", "argument",
        "J|S = 0 by rank one, J.C >= H.C > 0 off S, J nef and big; basepoint-free theorem contracts exactly S")
    add("X24G-08", "24G controls (compact dP0 1206.5237, projective bundle, K1 D51 split)",
        "VERIFIED_PASS" if ok_rep and replay["pytest"]["failed"] == 0 and state["controls_pass"] else "OPEN",
        "replay+computed", "24G tests replayed; independent controls here: quintic (kappa 5, c2.H 50) and "
        "P(1,1,1,6,9) (P2 S3 9, rank 1, contraction LP certified, polytope P2 screen hit)")
    add("X24G-09", "Curvature budgets 60, 30, 44, 110, 50, 50, 80", "VERIFIED_PASS", "computed+Lean",
        "L = (2 + h11 + h21)/2 from recomputed Hodge numbers; Lean `budgets`")
    lef_ok = dk_main["lefschetz_N_O3_implied"] != 48 and dk_alt["lefschetz_N_O3_implied"] == 48
    add("X24G-10", "MINOR: DKMMR 6.1 quotes 48 O3 points, main corrected lift has 59",
        "MINOR" if lef_ok else "OPEN", "computed+Lean",
        f"Lefschetz on this audit's O7 set: main N_O3 = {dk_main['lefschetz_N_O3_implied']}, "
        f"alternative {dk_alt['lefschetz_N_O3_implied']}; budget-neutral (sum = 240 both)")
    add("X24G-11", "OPEN: curvature sums are not a fractional-brane charge interval", "OPEN", "agree",
        "projected local fractional and flavor charges are not computed by 24G or here")
    add("X24G-12", "PFV algebra replay (det N = 107648, |W0| = 6.459e-62)",
        "VERIFIED_PASS" if ok_rep and replay["reproduce"]["outputs"]["results.json"]["json_equal"] else "OPEN",
        "replay", "24G reproduce.py rerun from the pinned sources gives identical results.json; not an independent rederivation")
    add("X24G-13", "OPEN: mirror Kaehler-cone membership of the DKMMR benchmark p", "OPEN", "agree",
        "not attempted here")
    add("X24G-14", "aule mass calibration m3/2 = 7.887e10 GeV", "VERIFIED_PASS" if ok_rep else "OPEN", "replay",
        "replayed; units check only")
    add("X24G-15", "CPU ledger ~0.009 core-hours",
        "VERIFIED_PASS" if ok_rep and replay["ledger_24g"]["max_load"] <= 16 else "MINOR", "replay",
        f"24G ledger: {replay['ledger_24g'] if ok_rep else 'not replayed'}")
    add("X24G-16", "pytest 29 and Lean 8 theorems / 4 mutations",
        "VERIFIED_PASS" if ok_rep and replay["pytest"]["passed"] == 29 and replay["pytest"]["failed"] == 0
        and replay["lean"]["theorems"] == 8 and len(replay["lean"]["mutations_rejected"] or []) == 4 else "OPEN",
        "replay", f"{replay['pytest']['summary'] if ok_rep else 'not replayed'}")
    add("X24G-17", "Figure Arial-only, 300 dpi",
        "VERIFIED_PASS" if ok_rep and replay["figure"]["arial_only"] and replay["figure"]["png_dpi"] == [300, 300]
        else "MINOR", "replay", f"{replay['figure'] if ok_rep else 'not replayed'}")
    add("X24G-18", "24G Stage-1 label INCOMPLETE versus certified obstruction", "MINOR", "rubric",
        "every toric mark is STRUCTURAL-OBSTRUCTION; INCOMPLETE comes only from the frozen coverage rule "
        "(non-toric marks unexplored). For strike accounting the result is a certified structural obstruction "
        "scoped to toric marks of the 14 phases; the headline label understates this")
    zg = [r for r in gen if r["deficit_generalized"] <= 0]
    add("X24G-19", "New: generalized rho = r stencil screen on the same inventory",
        {"PASS": "MINOR", "OPEN": "OPEN", "FAIL": "VERIFIED_PASS"}[state["k3a_grades"]["generalized_variant"]],
        "computed", f"{len(zg)} zero-deficit marks; {sum(r['weak_dP'] for r in zg)} pass the weak-dP filter; "
        f"{sum(r['contraction'] == 'CERTIFIED' for r in zg)} certified toric point contractions; "
        f"{len([r for r in zg if r['weak_dP'] and r['margin_ok']])} weak-dP candidates on margin >= 0 phases, of which "
        f"isolated collapse is certified impossible for {state['generalized_isolated_obstructed']} and open for "
        f"{state['generalized_open_margin_ok']}; certified point contractions blocked only by the literal margin: "
        f"{state['generalized_certified_margin_blocked']}; grade {state['k3a_grades']['generalized_variant']}")
    add("X24G-20", "New: phase-independent P2 screen at 2-face-interior points (other chambers)",
        {"PASS": "MAJOR", "OPEN": "MINOR", "FAIL": "VERIFIED_PASS"}[state["k3a_grades"]["other_phase_p2"]],
        "computed", f"{len(p2)} P2 triangles in the seed 2-faces; {sum(r['strict_ready'] for r in p2)} strict-ready, "
        f"{state['p2_strict_ready_margin_ok']} of them on a phase with literal margin >= 0; grade "
        f"{state['k3a_grades']['other_phase_p2']}. The 24G exclusion is chamber-specific: in other fine "
        "triangulations of the MMNS 2-faces the strict stencil is geometrically allowed, but the budget "
        "L = (2 + h11 + h21)/2 is chamber-independent, so the literal margin -1 (K2) still binds there")
    lef_bad = [r["label"] for r in summary if r["lefschetz_N_O3_published_list"] is not None
               and r["lefschetz_N_O3_implied"] != r["lefschetz_N_O3_published_list"]]
    add("X24G-22", "New: MMNS lists one O3 set per record, but N_O3 is chamber-dependent",
        "MINOR" if lef_bad else "VERIFIED_PASS", "computed",
        f"Lefschetz N_O3 = 2(2 + h11 + h21) - sum chi(O7) differs from the record's O3 list on {lef_bad}; "
        "sum chi(O7) moves by one across the AdS/dS flop; the budget L is unchanged, so no margin moves")
    add("X24G-21", "New: single intersecting E3s on a prime meeting S are charged under the quiver U(1)s", "OPEN",
        "argument", "D_k meeting projective S has D_k|S != 0; if fractional-brane fluxes span NS(S) the instanton "
        "is charged, leaving only matter-dressed terms that vanish at zero VEV; spanning is not checked here")
    gv = state["k3a_grades"]["generalized_variant"]
    live = state["generalized_certified_margin_blocked"] + state["generalized_open_margin_ok"]
    add("X24G-23", "24G recommendation: zero further core-hours on these marks",
        "MAJOR" if gv == "PASS" else ("MINOR" if live else "VERIFIED_PASS"), "computed",
        "right for the strict one-D-term stencil; for the rho = r stencil the same inventory holds "
        f"{len(state['generalized_certified_margin_blocked'])} certified point-contractible zero-deficit marks blocked "
        f"only by the literal margin and {len(state['generalized_open_margin_ok'])} open margin-ok candidate(s), so "
        "'these marks' should read 'these marks under the strict stencil'")
    return sorted(F, key=lambda f: f["id"])


# -------------------------------------------------------------- decisions
DECISIONS = [
    ("D01", "Recompute every prime mark of all 15 phase records, not only a sample", "The engine is cheap enough; full coverage removes sampling risk; the required >=100 random + extremal sample is reported separately"),
    ("D02", "Own exact engine: Batyrev Hodge, star triangulation from published heights with exact lifting certificates, ambient recursion for triple numbers", "Independent of 24G's dual-edge method; read 24G only through git show"),
    ("D03", "Fan identity by SHA-256 of sorted maximal cones; alias = same record and same fan", "Detects aule AdS/dS alias without trusting 24G's dedup"),
    ("D04", "Toric class rank via rank([e_J; 4 linear relations]) - 4", "Exact over Q; equals the dimension of the span of the chosen divisor classes"),
    ("D05", "Weak-dP necessary filter (h=(1,0,0), irreducible, S3>0, chi(O)=1, kappa_ssj<=0) before the contraction LP", "Point-contractible smooth surfaces in a CY3 are generalized del Pezzo; filter only gates LP effort"),
    ("D06", "Toric point-contraction certificate: ambient-nef J with J|S = 0 from an LP over all walls, rationalized, rechecked exactly with an orbit-finiteness test; INFEASIBLE / NOT_BIG = inconclusive", "Ambient morphism certificates are sufficient, not necessary: X's Kaehler cone can exceed the ambient nef cone"),
    ("D07", "P2 other-phase screen over lattice triangles of each 2-face with s as only non-vertex point", "Fine 2-face triangulations are unimodular; certifies the negative for every fine triangulation"),
    ("D08", "Generalized variant passes only with zero rho=r deficit, weak-dP, certified contraction and nonnegative literal margin", "Keeps K2's literal margin ruling (O113) binding on the variant"),
    ("D09", "Strike accounting: strict count = certified structural only; inclusive adds literal flux-specific outcomes", "Erratum 36 rule 3 speaks of certified structural obstructions"),
    ("D10", "Route scores (1 - p_kill) * reach / cost with labelled judgment inputs; blocked routes last", "Transparent, flip-testable ordering"),
    ("D11", "Light-load guard 16 (stricter than section D's 24), one job at a time, RLIMIT_CPU 30 core-minutes per job", "Task light-load rules"),
    ("D12", "No figure", "All headline results are exact counts already tabulated; no figure is needed to read them"),
    ("D13", "Source data read from sha-pinned caches outside the repo; nothing from the arXiv or MMNS archives is committed", "Licences: arXiv non-exclusive, Apache-2.0 not redistributed"),
    ("D14", "Facet lower hulls tried in a fixed order of floating strategies; a facet is accepted only with exact lifting, volume and pairing certificates", "tulkas/AdS heights (~6.5e7) defeat the plain float hull on one facet; the certified answer is strategy-independent"),
    ("D15", "2-face orbit rule in the contraction test: X n O(sigma) is a union of ker(chi^m_e) translates when sigma lies in a 2-face", "Exact and needs no genericity of the flux-fixed complex structure; per-mark counts are in the phase outputs"),
    ("D16", "Probe the margin-ok zero-deficit candidates: curves outside S whose classes lie in the span of S's curve classes", "Exact obstruction to any Kaehler-cone face that shrinks S alone (favorable phases: toric divisors span H11)"),
]


# ----------------------------------------------------------------- handoff
def expected_handoff(out_dir=OUT, root=HERE, ledger_rows=None):
    """Recompute every handoff field from the serialized outputs (used by tests).

    The ledger is append-only and later guarded jobs (the build itself, Lean,
    pytest) add rows, so the handoff pins its CPU total to a ledger prefix:
    cpu_core_hours sums the first cpu_ledger_rows rows (all rows when None).
    """
    st = json.loads((out_dir / "verdicts.json").read_text())
    cmp_ = json.loads((out_dir / "comparison_24g.json").read_text())
    summ = json.loads((out_dir / "phase_summary.json").read_text())
    gen = json.loads((out_dir / "generalized_stencil.json").read_text())
    p2 = json.loads((out_dir / "p2_screen.json").read_text())
    rk = read_tsv(root / "routes.tsv")
    fnd = read_tsv(root / "findings.tsv")
    led = read_tsv(root / "compute_ledger.tsv")
    lean = json.loads((out_dir / "lean_status.json").read_text()) if (out_dir / "lean_status.json").exists() else {}
    rep = json.loads((out_dir / "replay_24g.json").read_text()) if (out_dir / "replay_24g.json").exists() else {}
    ranked = [r for r in rk if r["rank"] != "-"]
    top = min(ranked, key=lambda r: int(r["rank"]))
    tally = finding_tally(fnd)
    distinct = [r for r in summ if not r["alias_of"]]
    n = len(led) if ledger_rows is None else ledger_rows
    cpu = sum(float(r["cpu_s"]) for r in led[:n])
    return {
        "track": "X24G", "audited_track": "24G", "audited_commit": G24_COMMIT, "audited_gate_commit": G24_GATE,
        "base": BASE, "task_sha256": TASK_SHA256, "branch": BRANCH,
        "phase_records_rebuilt": len(summ), "distinct_fans": len(distinct),
        "aliases": {r["label"]: r["alias_of"] for r in summ if r["alias_of"]},
        "hodge_all_match": all(r["hodge_match"] for r in summ),
        "marks_recomputed": cmp_["totals"]["marks"], "marks_agree_with_24g": cmp_["totals"]["marks"] - cmp_["totals"]["mismatch_count"],
        "rank_min": min(r["rank_min"] for r in distinct),
        "inertia_violations": sum(r["inertia_violations"] for r in distinct),
        "kernel_lemma_violations": sum(r["kernel_violations"] for r in distinct),
        "split_marks_closed": sum(len(r["split_rays"]) for r in distinct if r["split_divisibility_ok"]),
        "zero_generalized_deficit_marks": sum(1 for r in gen if r["deficit_generalized"] <= 0),
        "weak_dP_zero_deficit_marks": sum(1 for r in gen if r["deficit_generalized"] <= 0 and r["weak_dP"]),
        "certified_point_contractions": sum(1 for r in gen if r["contraction"] == "CERTIFIED"),
        "p2_triangles": len(p2), "p2_strict_ready": sum(1 for r in p2 if r["strict_ready"]),
        "exclusion_verdict": st["exclusion_verdict"], "k3a_verdict": st["k3a_verdict"], "k3a_variant": st["k3a_variant"],
        "strikes_strict": st["strikes_strict"], "strikes_inclusive": st["strikes_inclusive"],
        "two_strike_stop_strict": st["stop_strict"], "two_strike_stop_inclusive": st["stop_inclusive"],
        "severity_tally": tally, "top_route": top["id"], "next_computation": top["first_computation"],
        "next_computation_core_hours": float(top["cost_core_h"]),
        "recommendation": recommendation((st["k3a_verdict"], st["k3a_variant"]), st["exclusion_verdict"], top["id"]),
        "replay_24g_pytest_passed": rep.get("pytest", {}).get("passed"),
        "replay_24g_lean_theorems": rep.get("lean", {}).get("theorems"),
        "lean_theorems": lean.get("theorems"), "lean_mutations_rejected": lean.get("mutations_rejected"),
        "C1_grade": "OPEN", "C2_grade": "OPEN", "M02_grade": "OPEN", "strict_tier_A_grade": "OPEN",
        "cpu_core_hours": round(cpu / 3600, 4), "cpu_ledger_rows": n, "remote_spend_usd": 0,
    }


def validate_handoff(candidate, out_dir=OUT, root=HERE):
    if type(candidate) is not dict or "cpu_ledger_rows" not in candidate:
        raise ValueError("handoff fields differ")
    n = candidate["cpu_ledger_rows"]
    total = len(read_tsv(root / "compute_ledger.tsv"))
    if type(n) is not int or not 0 < n <= total:
        raise ValueError(f"handoff field cpu_ledger_rows ({n!r}) is not a prefix of the {total}-row ledger")
    expected = expected_handoff(out_dir, root, ledger_rows=n)
    if set(candidate) != set(expected):
        raise ValueError("handoff fields differ")
    for key, value in expected.items():
        if candidate[key] != value or type(candidate[key]) is not type(value):
            note = " over the first cpu_ledger_rows ledger rows" if key == "cpu_core_hours" else ""
            raise ValueError(f"handoff field {key} disagrees{note}")


# -------------------------------------------------------------------- main
def merge_ledger(run_dir):
    """Append the runner's ledger rows to this folder's ledger (idempotent)."""
    led, src = HERE / "compute_ledger.tsv", Path(run_dir) / "compute_ledger.tsv"
    rows = src.read_text().splitlines()
    have = led.read_text().splitlines() if led.exists() else [rows[0]]
    new = [r for r in rows[1:] if r not in have]
    led.write_text("\n".join(have + new) + "\n")


def main(run_dir):
    OUT.mkdir(exist_ok=True)
    merge_ledger(run_dir)
    phases, controls = load_run(run_dir)
    labels, alias = dedupe(phases)
    g24, g24_sha = g24_rows()
    comparison = compare(phases, g24)
    comparison["stage1_rows_sha256"] = g24_sha
    summary = phase_summary(phases, labels, alias)
    samples, rmin = sample(phases, labels, g24)
    probe = json.loads((Path(run_dir) / "contraction_probe.json").read_text())
    gen = generalized_rows(phases, labels, probe)
    p2 = p2_rows(phases, labels)
    gate = gate_checks()
    state = grades_and_verdicts(phases, labels, summary, comparison, gen, p2, controls)
    state["distinct_labels"] = labels
    state["rank_min"] = rmin
    lean_minors = lean_blocks(samples, phases)
    (OUT / "phases").mkdir(exist_ok=True)
    for label in ALL_LABELS:
        name = f"phase_{label.replace('/', '_')}.json"
        shutil.copyfile(Path(run_dir) / name, OUT / "phases" / name)
    shutil.copyfile(Path(run_dir) / "controls.json", OUT / "controls.json")
    dump(OUT / "contraction_probe.json", probe)
    dump(OUT / "comparison_24g.json", comparison)
    dump(OUT / "phase_summary.json", summary)
    write_tsv(OUT / "phase_summary.tsv", list(summary[0]), [r.values() for r in summary])
    write_tsv(OUT / "sample_marks.tsv", list(samples[0]), [r.values() for r in samples])
    dump(OUT / "generalized_stencil.json", gen)
    dump(OUT / "p2_screen.json", p2)
    dump(OUT / "design_gate_checks.json", gate)
    dump(OUT / "lean_minors.json", lean_minors)
    dump(OUT / "verdicts.json", state)
    base, ranked = routes(state)
    order = {r["id"]: k for k, r in enumerate(ranked, 1)}
    score = {r["id"]: r["score"] for r in ranked}
    write_tsv(HERE / "routes.tsv", ["rank", "id", "name", "status", "cost_core_h", "p_kill_judgment", "reach",
                                    "blocked", "score", "first_computation", "gate"],
              [[order.get(r["id"], "-"), r["id"], r["name"], r["status"], r["cost_core_h"], r["p_kill"], r["reach"],
                r["blocked"], score.get(r["id"], "-"), r["first_computation"], r["gate"]]
               for r in sorted(base, key=lambda r: (order.get(r["id"], 99), r["id"]))])
    replay = json.loads((OUT / "replay_24g.json").read_text()) if (OUT / "replay_24g.json").exists() else None
    F = findings(state, summary, comparison, replay, gate, gen, p2, samples)
    write_tsv(HERE / "findings.tsv", ["id", "item", "severity", "basis", "evidence"],
              [[f["id"], f["item"], f["severity"], f["basis"], f["evidence"]] for f in F])
    write_tsv(HERE / "decisions.tsv", ["id", "decision", "reason"], DECISIONS)
    dump(HERE / "wave24_handoff.json", expected_handoff())
    print(json.dumps({k: v for k, v in expected_handoff().items() if k not in ("aliases",)}, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
