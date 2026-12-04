"""Audit X19F tasks 1, 4 and 5: blinding/freeze integrity, inventory spot checks, echo-freeze data checks.

Reads git objects of the audited and source commits (read-only), the GWOSC event metadata in inputs/, and
this audit's release-status check (release_status_audit.json, written by tools/release_titles.py).
Writes blinding_audit.json, inventory_audit.json and echo_audit.json.
"""
import csv
import hashlib
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPO = Path(subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=ROOT, capture_output=True, text=True,
                           check=True).stdout.strip())
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
FREEZE = "32bc5ed9e914aef5ce9a6117e986ad224ed83d60"
TIP = "567343196e6643a46c98015ede4d27d5ce97ee2d"
QUARANTINE = ("c3c4dca", "a0a5f68", "417c8be")
DIR19F = "exploratory/wave19_track19f_dr3_bao_and_derived_falsifiers"


def git(*args, check=True):
    return subprocess.run(["git", *args], cwd=REPO, capture_output=True, check=check)


def show(commit, path):
    return git("show", f"{commit}:{path}").stdout


def sha(data):
    return hashlib.sha256(data).hexdigest()


def is_ancestor(a, b):
    return git("merge-base", "--is-ancestor", a, b, check=False).returncode == 0


# ----------------------------------------------------------------------------- task 1
def blinding_audit():
    names = git("diff", "--name-status", FREEZE, TIP).stdout.decode().split("\n")
    changes = [ln.split("\t") for ln in names if ln.strip()]
    freeze_files = git("ls-tree", "-r", "--name-only", FREEZE, "--", DIR19F).stdout.decode().split()
    identical = {Path(f).name: sha(show(FREEZE, f)) == sha(show(TIP, f)) for f in freeze_files}
    prereg = json.loads(show(FREEZE, f"{DIR19F}/dr3_preregistration.json"))
    protocol = json.loads(show(FREEZE, f"{DIR19F}/protocol.json"))
    text = json.dumps(prereg) + json.dumps(protocol)
    # rule completeness: every element the brief names must be present in the freeze commit itself
    route_a, route_b = prereg["routes"]["A"], prereg["routes"]["B"]
    obs = protocol["observable"]
    present = {
        "observable_tracer_bin_zeff": (obs["redshift_open_interval"] == [0.8, 1.1] and obs["target_z_eff"] == 0.934
                                       and "LRG3+ELG1" in obs["tracer"]),
        "routes_A_B": set(prereg["routes"]) == {"A", "B"},
        "references_4": set(prereg["references"]) == {"LCDM", "DES-SN5YR", "Pantheon+", "Union3"},
        "covariance_scenarios": all("scenarios" in r for r in (route_a, route_b)),
        "threshold": abs(prereg["critical_local_two_sided_sigma"] - 3.584693) < 5e-7,
        "slot_count_8": "alpha by 8 (2 routes times 4 references)" in text,
        "outcome_labels": all(lab in text for lab in ("NEITHER_REJECTED", "LCDM_ONLY_REJECTED",
                                                       "UNION3_C4_ONLY_REJECTED", "BOTH_REJECTED",
                                                       "HOLD_INELIGIBLE")),
    }
    # no DR3-or-later measured values in the 19F folder (tip): look for DR3 vectors / keys with numbers
    tip_files = git("ls-tree", "-r", "--name-only", TIP, "--", DIR19F).stdout.decode().split()
    suspicious = []
    for f in tip_files:
        blob = show(TIP, f)
        if f.endswith((".png", ".pdf", ".zip")):
            continue
        for m in re.finditer(rb"(?i)(DR3|DR4|DR5|Y3|Y5)[^\n]{0,60}?(D_?M|D_?H|D_?V|alpha)[^\n]{0,40}?=\s*-?\d", blob):
            suspicious.append({"file": Path(f).name, "match": m.group(0).decode("utf-8", "replace")[:120]})
    release = json.loads((ROOT / "release_status_audit.json").read_text())
    return {
        "schema": "x19f_blinding_audit_v1",
        "freeze_to_tip_changes": [{"status": c[0], "path": Path(c[1]).name} for c in changes],
        "tip_only_adds_files": all(c[0] == "A" for c in changes),
        "freeze_files_byte_identical_at_tip": identical,
        "rule_elements_present_in_freeze": present,
        "dr3_value_pattern_matches_in_19F_folder": suspicious,
        "ancestry": {"base_is_ancestor_of_freeze": is_ancestor(BASE, FREEZE),
                     "freeze_is_ancestor_of_tip": is_ancestor(FREEZE, TIP),
                     **{f"{q}_in_19F_ancestry": is_ancestor(q, TIP) for q in QUARANTINE}},
        "freeze_commit_dates": git("log", "-1", "--format=%aI %cI", FREEZE).stdout.decode().strip(),
        "external_timestamp_of_freeze": None,
        "independent_release_check": {
            "access_utc": release["access_utc"],
            "desi_index_url": release["desi_index"]["url"],
            "desi_index_release_labels": release["desi_index"]["release_labels_seen"],
            "desi_index_labels_attached_to_DESI": release["desi_index"]["labels_attached_to_DESI"],
            "arxiv_query_urls": [v["url"] for v in release["arxiv"].values()],
            "arxiv_entries_scanned": sum(v["n_entries"] for v in release["arxiv"].values()),
            "desi_release_labels_in_titles": release["desi_release_labels_seen_in_titles"],
            "desi_dr3_or_later_title_hits": release["desi_dr3_or_later_title_hits"],
            "data_opened": False,
        },
    }


# ----------------------------------------------------------------------------- task 4
SPOT_CHECKS = [
    # (19F inventory id, claim string as printed by 19F, source commit, path, literal that must occur)
    ("c5", "tree g0 = 0.0375643 at M_gap/M_s = 0.5", "33bf4aa",
     "exploratory/wave16_audit_x16c_one_loop_island/report.md", "0.0375643 at r = 0.5"),
    ("c5", "X16C: witnesses VALIDATED_FINITE_ONLY, outside endpoints refuted", "33bf4aa",
     "exploratory/wave16_audit_x16c_one_loop_island/report.md", "VALIDATED_FINITE_ONLY"),
    ("ikkt_polarized", "SU(3) Omega=4.2: 2.36040006537", "8cdf148",
     "exploratory/wave17_audit_x17d_ikkt_polarized_localization/report.md", "2.36040006537"),
    ("ikkt_polarized", "SU(3) Omega=8: 17.9999999852", "8cdf148",
     "exploratory/wave17_audit_x17d_ikkt_polarized_localization/report.md", "17.9999999852"),
    ("ikkt_polarized", "SU(4) Omega=4.2: 10.7867059753", "8cdf148",
     "exploratory/wave17_audit_x17d_ikkt_polarized_localization/report.md", "10.7867059753"),
    ("ikkt_polarized", "SU(3) Omega=2: -8.46128485904", "8cdf148",
     "exploratory/wave17_audit_x17d_ikkt_polarized_localization/results/comparison.json", "-8.461284859041"),
    ("echo_derived", "pair-triple edge 2.74 at B_ext=104", "d6ece4d",
     "exploratory/wave18_audit_x18e_paper2_sigma_p_kerr_bridge/audit_results.json", "2.7397263496"),
    ("echo_derived", "pair-triple edge 2.14 at B_ext=112", "d6ece4d",
     "exploratory/wave18_audit_x18e_paper2_sigma_p_kerr_bridge/audit_results.json", "2.1409256685"),
    ("echo_derived", "lossless wall fails gain screen 6/6", "785bef6",
     "exploratory/wave18_track18e_paper2_sigma_p_kerr_bridge/report.md", "gain screen in 6/6"),
    ("proton_plain", "pion |lambda' lambda''| < 3.506e-25 at 2 TeV (2.87-4.51e-25)", "dd4807d",
     "exploratory/wave16_audit_x16b_ftheory_p39_moduli/report.md", "3.506 × 10⁻²⁵ at 2 TeV (W₀ 1σ band 2.87–4.51"),
    ("proton_plain", "kaon < 2.43e-24", "8b739c2",
     "exploratory/wave16_track16b_ftheory_p39_moduli/gauge_and_proton.json", "2.430032570132854e-24"),
    ("proton_parity", "gauge-exchange benchmark 8.40e35 yr (M_X assumed)", "2d9ff53",
     "exploratory/wave15_audit_x15d_ftheory/audit_results.json", "8.403283801104542e+35"),
    ("proton_parity", "Y31 tree ratio >= 11/5", "3dd2915",
     "exploratory/wave18_audit_x18a_matter_parity_sage410/Audit.lean", "(11/5) alpha2^-1"),
    ("cosmo", "1 + w >= 0 holds by construction of the relaxation ansatz (X15E)", "47eb843",
     "exploratory/wave15_audit_x15e_ikkt_cosmo_diamond/report.md", "1 + w ≥ 0 by construction"),
    ("echo (m2)", "X17F primary rank GW150914 0.870623", "ef74368",
     "exploratory/wave17_audit_x17f_calibrated_echo_cosmo/report.md", "**0.870623**"),
    ("echo (m2)", "X17F primary rank GW190519_153544 0.987885", "ef74368",
     "exploratory/wave17_audit_x17f_calibrated_echo_cosmo/report.md", "**0.987885**"),
]

C4_EXPECTED = {"Union3": (-0.695719, -0.930219, 1.121018), "DES-SN5YR": (-0.770348, -0.736233, 1.122533),
               "Pantheon+": (-0.852737, -0.506074, 1.125083)}


def line_of(text, literal):
    for k, ln in enumerate(text.splitlines(), 1):
        if literal in ln:
            return k
    return None


def inventory_audit():
    with (ROOT / "inputs/x19f_inventory_5673431.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    checks = []
    for rid, claim, commit, path, literal in SPOT_CHECKS:
        text = show(commit, path).decode("utf-8")
        ln = line_of(text, literal)
        checks.append({"inventory_id": rid, "claim": claim, "commit": commit, "path": path,
                       "literal": literal, "line": ln, "found": ln is not None})
    fits = json.loads((ROOT / "inputs/wave17f_cosmo_fit_results.json").read_text())
    for sn, (w0, wa, al) in C4_EXPECTED.items():
        e = fits[f"C4|{sn}|AL_free=True"]["CPL"]
        slow = e["slow"] if isinstance(e["slow"], list) else list(e["slow"].values())
        got = (e["w0_wa"][0], e["w0_wa"][1], slow[6])
        checks.append({"inventory_id": "cosmo", "claim": f"C4 {sn} (w0, wa, A_L) = {w0, wa, al}",
                       "commit": "7623682", "path": "exploratory/wave17_track17f_calibrated_echo_cosmo/"
                                                   "cosmo_fit_results.json (copied to inputs/)",
                       "literal": json.dumps(got), "line": None,
                       "found": all(abs(a - b) < 5e-7 for a, b in zip(got, (w0, wa, al)))})
    classes = sorted({r["class"] for r in rows})
    return {
        "schema": "x19f_inventory_audit_v1",
        "n_rows": len(rows), "n_ready": sum(r["ready"] == "yes" for r in rows),
        "row_ids": [r["id"] for r in rows], "n_distinct_class_labels": len(classes),
        "criteria_19F": ("A distinctive theory-derived physical observable, with normalized physical scale, defensible "
                         "total error, a specified external dataset, and a predeclared discrimination threshold."),
        "spot_checks": checks,
        "spot_checks_found": sum(c["found"] for c in checks), "spot_checks_total": len(checks),
        "verdict": "NONE-READY CONFIRMED",
        "closest_to_ready": {
            "id": "cosmo",
            "why": ("It is the only class that already has a frozen statistic (17F A_L-free CPL comparison, Q), public "
                    "data (DESI DR2, SN samples, Planck) and a sign-level discriminant: the 15A/15E relaxation ansatz "
                    "has 1 + w >= 0 by construction, so a verified phantom epoch of a non-interacting component would "
                    "falsify it (X15E report line cited above)."),
            "missing": ("Not a cheap computation. The sign is a property of an ansatz, not a derived identity: the "
                        "derivation that Paper I/II dark entropy is the dark-energy component, that it is "
                        "non-interacting, and that its real-time law is monotone is open (19F row 'cosmo'). With that "
                        "derivation in hand, the existing 17F A_L-free test would become a theory-derived falsifier."),
            "wording_issue": ("19F's row calls this a 'Conditional identity'; X15E's source wording is 'by "
                              "construction' of the relaxation ansatz. MINOR."),
            "cheap_computation_that_would_make_any_entry_ready": None,
        },
    }


# ----------------------------------------------------------------------------- task 5
def echo_audit():
    echo = json.loads((ROOT / "inputs/x19f_echo_preregistration_5673431.json").read_text())
    ev = json.loads((ROOT / "inputs/gwosc_eventapi_GWTC-5.0_GW250114_082203_v2.json").read_text())
    api = json.loads((ROOT / "inputs/gwosc_api_v2_events_GW250114_082203.json").read_text())
    (key, e), = ev["events"].items()
    pipelines, pe = {}, {}
    for name, p in e["parameters"].items():
        if p.get("pipeline_type") == "search":
            pipelines[name.split("_")[1]] = p.get("network_matched_filter_snr")
        else:
            pe[p["waveform_family"]] = {"is_preferred": p["is_preferred"],
                                        "final_mass_source": p.get("final_mass_source"),
                                        "total_mass_source": p.get("total_mass_source")}
    strain = [{"detector": s["detector"], "rate": s["sampling_rate"], "duration": s["duration"],
               "format": s["format"], "url": s["url"]} for s in e["strain"]]
    urls19 = echo["strain_urls"]
    pins = echo["source_pins"]
    dossier_path = "exploratory/wave17_track17f_calibrated_echo_cosmo/falsifier_dossier_v2.json"
    cls_path = "exploratory/wave17_track17e_wall_principle/wall_principle_handoff.json"
    hashes = {
        "bank_catalog": {"pinned": pins["bank_catalog_sha256"],
                         "recomputed": sha(show(pins["bank_catalog_commit"], pins["bank_catalog_path"]))},
        "classification": {"pinned": pins["classification_sha256"],
                           "recomputed": sha(show(pins["classification_commit"], cls_path))},
        "dossier_v2_at_7623682": {"pinned": pins["dossier_v2_sha256"],
                                  "recomputed": sha(show(pins["track17f"], dossier_path))},
    }
    for h in hashes.values():
        h["match"] = h["pinned"] == h["recomputed"]
    cls = json.loads(show(pins["classification_commit"], cls_path))
    per_event = cls_counts(cls)
    preferred = [w for w, v in pe.items() if v["is_preferred"]]
    xpnr = pe.get("C00:IMRPhenomXPNR", {})
    pref_mass = pe[preferred[0]]["final_mass_source"] if preferred else None
    return {
        "schema": "x19f_echo_audit_v1",
        "event": key, "catalog": e["catalog.shortName"], "gps": e["GPS"],
        "versions_listed": [v["catalog"] for v in api["versions"]],
        "headline_network_snr": e["network_matched_filter_snr"],
        "search_pipeline_snr": pipelines,
        "headline_snr_pipeline": [k for k, v in pipelines.items() if v == e["network_matched_filter_snr"]],
        "x19f_network_snr": echo["network_snr"], "x19f_snr_source": echo["snr_source"],
        "x19f_snr_matches_gstlal": pipelines.get("gstlal") == echo["network_snr"],
        "pe_runs": pe, "preferred_pe": preferred,
        "x19f_operand_text": echo["operands"][:120],
        "x19f_calls_xpnr_default": "default C00:IMRPhenomXPNR" in echo["operands"],
        "xpnr_is_preferred": bool(xpnr.get("is_preferred")),
        "final_mass_source_preferred_vs_xpnr": [pref_mass, xpnr.get("final_mass_source")],
        "final_mass_rel_diff": (pref_mass / xpnr["final_mass_source"] - 1.0) if xpnr else None,
        "strain_products": strain,
        "x19f_strain_urls_listed": {d: any(s["url"] == u for s in strain) for d, u in urls19.items()},
        "x19f_strain_4khz_4096s_hdf5": all(("4KHZ" in u and "-4096.hdf5" in u) for u in urls19.values()),
        "pinned_hashes": hashes,
        "bank_family_19F": echo["family"],
        "classification_counts_by_event": per_event,
        "family_equals_GW150914_branch": per_event.get("GW150914") == [
            echo["family"]["primary_conditional"], echo["family"]["separate_thermal"],
            echo["family"]["null_controls"], echo["family"]["gain_flagged_excluded"]],
        "erratum21_totals": [sum(v[i] for v in per_event.values()) for i in range(4)],
        "preflight_binding": {
            "verdict": echo["verdict"],
            "data_or_echo_statistic_access": echo["data_or_echo_statistic_access"],
            "inherited_rule_text": echo["inherited_rule"][:200],
        },
    }


def cls_counts(cls):
    """Per-event counts (conditional_injection, separate_threshold_sensitive, null_control, exclude_gain_flagged)."""
    order = ("conditional_injection", "separate_threshold_sensitive", "null_control", "exclude_gain_flagged")
    out = {}

    def walk(x):
        if isinstance(x, dict):
            if "event" in x and "use" in x:
                lab = x["use"]
                if lab in order:
                    out.setdefault(x["event"], [0, 0, 0, 0])[order.index(lab)] += 1
            for v in x.values():
                walk(v)
        elif isinstance(x, list):
            for v in x:
                walk(v)
    walk(cls)
    return out


def main():
    out = {"blinding_audit.json": blinding_audit(), "inventory_audit.json": inventory_audit(),
           "echo_audit.json": echo_audit()}
    for name, data in out.items():
        (ROOT / name).write_text(json.dumps(data, indent=1, ensure_ascii=False, allow_nan=False) + "\n")
    b, i, e = out["blinding_audit.json"], out["inventory_audit.json"], out["echo_audit.json"]
    print("tip only adds:", b["tip_only_adds_files"], "| rule elements:", b["rule_elements_present_in_freeze"])
    print("freeze identical:", b["freeze_files_byte_identical_at_tip"], "| dr3 matches:", b["dr3_value_pattern_matches_in_19F_folder"])
    print("ancestry:", b["ancestry"])
    print("inventory rows", i["n_rows"], "ready", i["n_ready"], "spot", i["spot_checks_found"], "/", i["spot_checks_total"])
    for c in i["spot_checks"]:
        if not c["found"]:
            print("  MISSING", c)
    print("echo:", {k: e[k] for k in ("headline_network_snr", "search_pipeline_snr", "headline_snr_pipeline",
                                      "x19f_snr_matches_gstlal", "preferred_pe", "x19f_calls_xpnr_default",
                                      "final_mass_source_preferred_vs_xpnr", "final_mass_rel_diff",
                                      "x19f_strain_urls_listed", "classification_counts_by_event",
                                      "family_equals_GW150914_branch", "erratum21_totals")})
    print("hashes:", {k: v["match"] for k, v in e["pinned_hashes"].items()})


if __name__ == "__main__":
    main()
