"""Rebuild the documentation claims from the pinned archive and check delivery bytes."""
import argparse
from functools import lru_cache
from hashlib import sha256
from html import escape
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
BASE = "eea387767d2f5a73bf1229915cc41fff4e499398"
ROOT = Path(subprocess.check_output(
    ["git", "rev-parse", "--show-toplevel"], cwd=HERE, text=True).strip())
SYNTHESIS = "toe-master-synthesis-waves1-51-2026-12-10.md"
MAP = "campaign_visual_map_v16.html"
V15 = "presentations/mit-2026-12-01/campaign_visual_map_v15.html"
W48 = "artifacts/toe-master-synthesis-waves1-48-2026-12-09.md"
W50 = "artifacts/toe-master-synthesis-waves1-50-2026-12-09.md"
LANE = "exploratory/wave52_paper5_and_map_v16"
MIRROR = "artifacts/wave52-paper5-and-map-v16-2026-12-10"
R5 = "wave51_unified_desert_cosmo_r5"
XR5 = "wave51_audit_x_unified_desert_cosmo_r5"
H3 = "wave51_horizon_page_5pt_r3"
XH3 = "wave51_audit_x_horizon_page_5pt_r3"
XCINF = "wave50_audit_x_cinf_eikonal_3pm"
FORBIDDEN = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
    "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
)
FIGURES = {
    "mirror-gap-and-ward.pdf": "wave43_audit_x_inv1_instanton_safe_smg",
    "cavity_page.pdf": XH3,
    "regge_prescriptions.pdf": XH3,
    "fig2_regulator_dependence.pdf": XCINF,
    "spark_coupled_grid.pdf": XR5,
    "collision_kernels.pdf": XR5,
}

# Paths are relative to each pinned suite. A PR may contain several certificates.
CERTIFICATES = {
    86: [("wave49_desert_r2_clean_c1a_n1", "lean_status", "theorems"),
         ("wave49_audit_x_cosmo_dm_inflation_cc", "lean_status", "theorems_total"),
         ("wave49_cinf_eikonal_3pm_bridge", "lean", "theorem_count")],
    87: [("wave50_unified_desert_cosmo_z2fix", "lean", "theorems"),
         ("wave50_horizon_page_5pt_bridge", "lean", "theorems")],
    88: [("wave49_moonshot_cc_dynamical_p3d", "lean", "theorems")],
    89: [("wave51_audit_x_horizon_page_5pt", "lean", "theorems")],
    90: [(XCINF, "lean_check", "theorems")],
    91: [("wave51_horizon_page_5pt_r2", "lean", "theorems")],
    92: [("wave51_unified_desert_cosmo_r2", "lean_audit", "theorems")],
    93: [("wave51_audit_x_unified_desert_cosmo_r2", "lean_audit", "theorems")],
    94: [("wave51_unified_desert_cosmo_r3", "lean_audit", "theorems")],
    95: [("wave51_audit_x_unified_desert_cosmo_r3", "lean_audit", "theorems")],
    96: [(H3, "lean", "theorems")],
    97: [("wave51_unified_desert_cosmo_r4", "lean_audit", "theorems")],
    98: [(XH3, "lean", "theorems")],
    99: [("wave51_audit_x_unified_desert_cosmo_r4", "lean_audit",
          "measurements.I_lean_theorems")],
    100: [(R5, "lean_audit", "theorems")],
    101: [(XR5, "lean", "theorems")],
}


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


@lru_cache(maxsize=None)
def blob(path, commit=BASE):
    return git("show", f"{commit}:{path}")


@lru_cache(maxsize=None)
def result(suite, name, commit=BASE):
    return json.loads(blob(f"exploratory/{suite}/results/{name}.json", commit))


def report(suite):
    return blob(f"exploratory/{suite}/report.md").decode()


@lru_cache(maxsize=1)
def pull_requests():
    merged = {}
    for row in git("log", "--first-parent", "--format=%H%x09%s", BASE).decode().splitlines():
        sha, title = row.split("\t", 1)
        match = re.search(r"^Merge pull request #(\d+)\b|\(#(\d+)\)$", title)
        if match:
            number = int(match.group(1) or match.group(2))
            merged[number] = {"pr": number, "sha": sha, "title": title}
    require(set(range(1, 102)) - merged.keys() == {69, 78}, "PR inventory changed")
    return [
        merged.get(number, {"pr": number, "sha": "", "title": "Absent from pinned first-parent history"})
        for number in range(1, 102)
    ]


@lru_cache(maxsize=1)
def theorem_ledger():
    archive = blob(W48).decode()
    block = archive.split("## 3. Cumulative Audit & Formal Verification Ledger", 1)[1]
    baseline = [int(s.replace(",", "")) for s in re.findall(r"\*\*\x60([\d,]+)\x60\*\* theorems", block)][:10]
    require(len(baseline) == 10 and sum(baseline) == 8288, "W48 historical subtotals")
    deltas = []
    private = 0
    for pr, certificates in CERTIFICATES.items():
        sha = pull_requests()[pr - 1]["sha"]
        delta = 0
        for suite, name, key in certificates:
            document = result(suite, name, sha)
            for component in key.split("."):
                document = document[component]
            if isinstance(document, list):
                document = len(document)
            directory = f"exploratory/{suite}/lean"
            lean_paths = git("ls-tree", "-r", "--name-only", sha, directory).decode().splitlines()
            sources = "\n".join(blob(path, sha).decode() for path in lean_paths if path.endswith(".lean"))
            require(len(re.findall(r"^theorem\s", sources, re.M)) == document, f"PR {pr} {suite} count: {len(sources)} bytes, expected {document}")
            private += len(re.findall(r"^private theorem\s", sources, re.M))
            delta += document
        deltas.append(delta)
    require(f"**\x60{sum(baseline) + sum(deltas[:2]):,}\x60**" in blob(W50).decode(), "PR 87 subtotal")
    return baseline, deltas, private


def sci(number, places):
    mantissa, exponent = f"{number:.{places}e}".split("e")
    return f"{mantissa}e{int(exponent)}"


@lru_cache(maxsize=1)
def facts():
    card = result(R5, "toe_parameter_card")
    xr = result(XR5, "phase2_repair_sets")
    grid = result(XR5, "spark_coupled")
    stability = card["unification_and_stability"]
    mass = card["mass_spectrum_GeV"]
    horizon = result(H3, "spark_payload")
    xfour = result(XH3, "four")
    xeft = result(XH3, "eft")
    xpage = result(XH3, "page")
    xregge = result(XH3, "regge")
    counts = theorem_ledger()
    xp = xr["kinetic_diagnostics"]["F123"]
    contact = card["thermal_dirac_leptogenesis_4way"]
    inflation = result(XR5, "covariant_inflation")["baseline"]
    af = card["falsifiable_predictions"]
    decay = result(XR5, "decay")
    d3 = result(R5, "verdict")
    horizon_card = card["cross_pillar_continuity"]["horizon_page_5pt_pillar"]
    for tag, pr in [("primary", 96), ("cross_family_audit", 98)]:
        require(horizon_card[f"{tag}_pr"] == pr, "horizon card PR")
        require(pull_requests()[pr-1]["sha"].startswith(horizon_card[f"{tag}_commit"]), "card commit")
    require(xr["baseline"] == pull_requests()[99]["sha"], "X-R5 target SHA")
    encoded_card = json.dumps(card["canonical_parameters"], sort_keys=True,
                              separators=(",", ":"), allow_nan=False).encode()
    require(sha256(encoded_card).hexdigest() == card["parameter_sha256"] ==
            result(R5, "evidence")["parameter_sha256"], "card SHA")
    require(sha256(blob("exploratory/wave43_w26_1r2_uv_gate_patch/results/gate_bounds.json"))
            .hexdigest() == card["amd_bounds_sha256"], "AMD-01 bounds SHA")
    require(all(d3["pillars"].values()), "R5 reducer")
    require(all(result(H3, "verdict")["flags"].values()), "R3 reducer")
    require(result(XH3, "verdict")["verdict"] == result(XR5, "verdict")["verdict"] == "AMENDED",
            "amended audit verdicts")
    require(all(row["n_stable_Q"] == decay["n_stable_D"] == 0 for row in decay["rotations"].values()),
            "audit VL stability")
    for field in ("D", "Q"):
        require(stability[f"rank2_VL_n_stable_{field}"] == 0 and
                stability[f"rank2_VL_{field.lower()}_yukawa_rank"] == 2, "primary VL rank")

    def passes(rows):
        return sum(1.11e16 < row["M_U"] < card["species_ceilings_GeV"]["tight_ceiling_GeV"]
                   and row["min_lambda_H"] > 0 and row["min_unit_sphere_V4_lower_bound"] > 0
                   and row["inverse_alpha_residual"] < 1e-10 for row in rows)

    boxes = []
    for box in (3, 2):
        rows = grid["grids"][str(box)]
        passed = passes(rows)
        require(passed == stability[f"box_{box}sigma_pass"] == stability[f"box_{box}sigma_total"] == len(rows),
                f"cross-family grid {box}")
        boxes.append(f"{passed}/{len(rows)}")
    degenerate = grid["degenerate"]
    require(passes(degenerate) == d3["degenerate_rQD1_pass_count"] == 0, "degenerate control")
    archived_h3 = result("wave50_horizon_page_5pt_bridge", "h3")
    require(horizon["scale"]["W"] == card["uv_spectrum"]["W"] == 411, "species card continuity")
    require(horizon["scale"]["canonical"] == mass["Lambda_sp_W48"], "R3 canonical scale")
    require(horizon["scale"]["prior"] == mass["Lambda_sp_W49_CINF"], "R3 inherited scale")
    require(all(min(v["step7_delta"] for v in row["rotated"]) < 0 <
                max(v["step7_delta"] for v in row["rotated"]) for row in xpage), "Page sign witness")
    require(xeft["ceiling_gev"] == horizon["scale"]["high_alpha_ceiling"], "A13 root")
    require("+1/72" in report(XH3) and "366 real coordinates" in report(XR5), "archive prose anchors")

    eft = xr["eft_on_spark_anchors"]
    def admitted(rows):
        return sum(row["status"] == "ADMISSIBLE" for row in rows)

    scores = eft["live_scores"] + eft["live_scores_2x"]
    live = card["live_amd01_summary"]
    primary_scores = live["admissible_count_1x"] + live["admissible_count_2x"]
    require(admitted(scores) == len(scores) == primary_scores, "AMD-01 scores")
    control_status = {"g_3": "EXCLUDED", "coupled_wall": "EXCLUDED",
                      "M_eff": "INVALID", "missing_coefficient": "INVALID"}
    require(all(row["status"] == control_status[row["control"]] for row in eft["controls"])
            and len(eft["controls"]) == live["controls_passed"], "AMD-01 negative controls")
    require(horizon_card["primary_spark_run_id"] == result(H3, "spark_ledger")["runId"], "R3 run")
    require(horizon_card["cross_family_audit_spark_run_id"] == result(XH3, "spark_ledger")["run"], "X-R3 run")
    direct_slopes = [v for row in xregge["rows"] for v in row["slopes"]]
    regge = max(direct_slopes)
    require(f"{regge:.5f}" in report(XH3), "production Regge maximum")
    return {
        "base": BASE, "card": card["parameter_sha256"], "gate": card["amd_bounds_sha256"],
        "lean_total": f"{sum(counts[0]) + sum(counts[1]):,}",
        "lean_added": str(sum(counts[1])), "lean_helpers": str(counts[2]),
        "species": str(card["uv_spectrum"]["W"]), "gstar": f'{card["uv_spectrum"]["gstar_UV"]:.0f}',
        "str": str(card["uv_spectrum"]["supertrace_UV"]),
        "box3": boxes[0], "box2": boxes[1], "degenerate": f"0/{len(degenerate)}",
        "unification": sci(stability["central_M_U_GeV"], 6),
        "knots": f'{stability["total_certified_knots"]:,}',
        "audit_knots": f'{sum(row["knots_evaluated"] for row in grid["grids"]["3"] + degenerate):,}',
        "higgs_min": f'{min(row["min_lambda_H"] for row in grid["grids"]["3"]):.8f}',
        "vl_max_tau": sci(decay["max_tau_3sigma_s_at_archived_masses"], 3),
        "charm": sci(decay["charm"]["x12_total_ratio"], 5),
        "phi1": sci(mass["M_Phi1"], 1), "phi2": sci(mass["M_Phi2"], 1),
        "mass_s": sci(mass["M_S"], 1), "mass_q": sci(mass["M_Q"], 6), "mass_d": sci(mass["M_D"], 6),
        "reheat": sci(card["cosmology_and_reheating"]["T_reh_min_all_9_regimes_GeV"], 3),
        "wall": f'{card["cosmology_and_reheating"]["T_ann_over_T_dom_physical_gstar"]:.2f}',
        "contact": f'{contact["canonical_sin_delta"]:.6f}',
        "contact_dec": sci(contact["T_dec_nuR_GeV"], 3),
        "contact_neff": f'{contact["Delta_N_eff_3gen_full_FD_Tdec"]:.6f}',
        "phase": f'{xp["sin_delta_fit"]:.6f}',
        "dec": sci(xp["three_gen"]["T_dec_GeV"], 3),
        "neff": f'{xp["three_gen"]["Delta_N_eff_FD"]:.6f}',
        "neff_one": f'{xp["one_gen"]["Delta_N_eff_FD"]:.5f}',
        "ns": f'{inflation["n_s"]:.6f}', "r": f'{inflation["r"]:.6f}',
        "as": sci(inflation["A_s"], 5), "iso": sci(af["isocurvature_fraction_beta_iso"], 3),
        "fa": sci(card["dark_matter_axion"]["f_a_GeV"], 4),
        "ax": f'{af["axion_mass_microeV"]:.2f}', "axg": sci(af["axion_photon_coupling_GeV_inv"], 3),
        "axomega": f'{card["dark_matter_axion"]["Omega_a_h2"]:.6f}',
        "gw": sci(af["domain_wall_PTA_Omega_GW_h2"], 3),
        "proton": sci(af["proton_lifetime_proxy_central_yr"], 3),
        "proton_min": sci(af["proton_lifetime_proxy_3sigma_min_yr"], 3),
        "amd": f"{admitted(scores)}/{len(scores)}", "controls": f'{live["controls_passed"]}/{len(eft["controls"])}',
        "shift": sci(result(XR5, "spurion_flow")["relative_shifts"]["M_U"], 2),
        "level3": f'{sum(bool(re.fullmatch(r"F\d\d", item)) for item in result(XR5, "verdict")["amendments"])}/10',
        "prior_area": sci(archived_h3["ledgers"]["W_411"]["A_min_planck"], 3),
        "canon_area": sci(horizon["scale"]["A_min"]["411"], 3),
        "canon_mass": sci(horizon["scale"]["canonical"], 6), "prior_mass": sci(horizon["scale"]["prior"], 6),
        "a13_alpha": str(horizon["scale"]["alpha"]), "a13_mp": f'{xeft["ceiling_gev"]/2.43536e18:.5f}',
        "a13_phase": f'{xeft["a13"][0]["phase_at_horizon_energy"]:.5f}',
        "edge": f'{horizon["h1"]["theorem_a"]["uv_edge_norm_high"]:.2f}',
        "page_rotations": str(sum(len(row["rotated"]) for row in xpage)),
        "page_signal": f'{next(row["lapack"]["signal"] for row in xpage if row["W"]==411 and row["level_k"]!=4):.5f}',
        "matched": sci(max(row["max_error"] for row in result(XH3, "spark_ledger")["rows"]), 4),
        "cross_driver": sci(max(row["max_error"] for row in result(XH3, "spark_cross_solver")["rows"]), 4),
        "blocks": str(sum(len(row["blocks"]) for row in xfour["fixed"])),
        "klt": f'+{xfour["klt_det_n1_J3"][0]}/{xfour["klt_det_n1_J3"][1]}',
        "regge": f"{regge:.5f}",
    }


def spark_runs():
    ledgers = [
        ("R5", result(R5, "spark_ledger"), "run_id", "snapshot", "paid_usd"),
        ("Horizon R3", result(H3, "spark_ledger"), "runId", "commit", "paid_usd"),
        ("X-Horizon R3 matched driver", result(XH3, "spark_ledger"), "run", "commit", "spend_usd"),
        ("X-Horizon R3 mixed drivers", result(XH3, "spark_cross_solver"), "run", "commit", "spend_usd"),
    ]
    for index, row in enumerate(result(XR5, "spark_coupled")["shards"], 1):
        ledgers.append((f"X-R5 coupled stripe {index}", row, "run_id", "snapshot", "paid_usd"))
    eikonal = result(XCINF, "spark_ledger")["ledger"]
    ledgers.append(("X-CINF", eikonal, "runId", "commit", "paid_usd"))
    output = []
    for label, row, run, sha, cost in ledgers:
        require(row[cost] == 0, f"paid spend: {label}")
        require(re.fullmatch(r"[0-9a-f-]{36}", row[run]) and re.fullmatch(r"[0-9a-f]{40}", row[sha]),
                f"run custody: {label}")
        output.append([label, row[run], row[sha], row[cost]])
    return output


@lru_cache(maxsize=1)
def evidence_index():
    """Inventory the per-lane reports and reducer JSON at their merge snapshots."""
    records = []
    for pr in pull_requests()[75:]:
        sha = pr["sha"]
        if not sha:
            continue
        paths = git("diff", "--name-only", "--diff-filter=A", f"{sha}^", sha).decode().splitlines()
        for path in paths:
            if not re.fullmatch(r"exploratory/wave(?:4[2-9]|5[01])[^/]*/report\.md", path):
                continue
            suite = path.split("/")[1]
            directory = f"exploratory/{suite}/results"
            parent = f"exploratory/{suite}"
            payloads = set(git("ls-tree", "-r", "--name-only", sha, parent).decode().splitlines())
            candidates = [directory + f"/{name}.json" for name in
                          ("verdict", "final_verdict", "audit_verdict", "audit_summary", "summary", "results")]
            candidates += [parent + "/evidence/verdict.json", parent + "/results.json"]
            outcome_file = next((name for name in candidates if name in payloads), None)
            record = {"pr": pr["pr"], "merge": sha, "report": path,
                      "report_sha256": sha256(blob(path, sha)).hexdigest()}
            if outcome_file:
                outcome = json.loads(blob(outcome_file, sha))
                label = outcome.get("verdict", outcome.get("overall"))
                if isinstance(label, str):
                    record["verdict"] = label
                record["outcome"] = outcome_file
                record["outcome_sha256"] = sha256(blob(outcome_file, sha)).hexdigest()
            records.append(record)
    return records


def fill(template, values):
    return re.sub(r"@@([a-z_0-9]+)@@", lambda match: str(values[match.group(1)]), template)


@lru_cache(maxsize=1)
def expected_files():
    values = facts()
    baseline, deltas, _ = theorem_ledger()
    pr_rows = pull_requests()
    md_prs = "\n".join(f'| #{p["pr"]} | {p["sha"] or "—"} | {p["title"]} |' for p in pr_rows)
    md_runs = "\n".join(f"| {name} | \x60{run}\x60 | \x60{sha}\x60 | ${cost} |"
                        for name, run, sha, cost in spark_runs())
    md_lean = "\n".join(f"| #{pr} | {delta} | {sum(baseline) + sum(deltas[:pr-85]):,} |"
                        for pr, delta in zip(CERTIFICATES, deltas))
    md = fill((HERE / "synthesis.in").read_text(), dict(values, prs=md_prs, runs=md_runs, deltas=md_lean))
    tex = fill((HERE / "paper5/preprint.in").read_text(), values)
    old = blob(V15).decode()
    inherited = old.split("<script>\n", 1)[1].split("\n</script>", 1)[0]
    # Preserve the historical nodes and their archived text as one replayed block.
    # The current dashboard is built from the archive values above.
    inherited = inherited.replace('selectNode("w48_xdes", false);', "")
    inherited = inherited.replace('class:"node-card", "data-id":n.id', 'class:"node-card", role:"button", tabindex:"0", "aria-label":n.title, "data-id":n.id')
    inherited = inherited.replace('  nodeEls.push({ el:g, data:n });', '''  g.addEventListener("keydown", event => {
    if (event.key === "Enter" || event.key === " ") {
      event.preventDefault();
      selectNode(n.id, true);
    }
  });
  nodeEls.push({ el:g, data:n });''')
    inherited = inherited.replace('const svg = document.getElementById("mapSvg");',
                                  (HERE / "late_map.js").read_text())
    historical_css = old.split("<style>\n", 1)[1].split("</style>", 1)[0]
    filters = old.split('<div class="filters">', 1)[1].split("</div>", 1)[0]
    filters = filters.replace("Filter Map:", "Filter historical map").replace("All Nodes (236)", "All nodes")
    filters = filters.replace('<button class="chip" data-filter="wave48">',
        '<button class="chip" data-filter="wave49_51">Waves 49–51</button>'
        '<button class="chip" data-filter="wave48">')
    late = [dict(p, evidence=[row for row in evidence_index() if row["pr"] == p["pr"]])
            for p in pr_rows[85:]]
    dashboard = fill((HERE / "map.in").read_text(), dict(
        {key: escape(str(value)) for key, value in values.items()},
        inherited=inherited, historical_css=historical_css, filters=filters,
        prs=json.dumps(pr_rows).replace("<", r"\u003c"),
        runs=json.dumps(spark_runs()).replace("<", r"\u003c"),
        late=json.dumps(late).replace("<", r"\u003c"),
    ))
    lean_def = ["namespace Wave52DocsLedger",
                f"def baseline : List Nat := {baseline}",
                f"def increments : List Nat := {deltas}",
                "def total : Nat := baseline.foldl (· + ·) 0 + increments.foldl (· + ·) 0",
                "theorem baseline_total : baseline.foldl (· + ·) 0 = 8288 := by decide",
                "theorem pr_count : increments.length = 16 := by decide",
                f"theorem increments_total : increments.foldl (· + ·) 0 = {sum(deltas)} := by decide",
                f"theorem campaign_total : total = {sum(baseline) + sum(deltas)} := by decide"]
    for index, pr in enumerate(CERTIFICATES):
        subtotal = sum(baseline) + sum(deltas[:index+1])
        lean_def.append(f"theorem through_pr_{pr} : baseline.foldl (· + ·) 0 + "
                        f"(increments.take {index+1}).foldl (· + ·) 0 = {subtotal} := by decide")
    lean_def.append("end Wave52DocsLedger")
    files = {SYNTHESIS: md.encode(), MAP: dashboard.encode(), "paper5/paper5_preprint.tex": tex.encode(),
             "evidence_index.json": (json.dumps(evidence_index(), indent=2) + "\n").encode(),
             "lean/Wave52DocsLedger.lean": ("\n".join(lean_def) + "\n").encode()}
    for name, suite in FIGURES.items():
        files[f"paper5/figures/{name}"] = blob(f"exploratory/{suite}/figures/{name}")
    return files


class DocumentParser(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=False)
        self.scripts = []
        self.script = None
        self.ids = set()

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            require(attrs["id"] not in self.ids, f'duplicate id {attrs["id"]}')
            self.ids.add(attrs["id"])
        if tag == "script":
            require(self.script is None and "src" not in attrs, "inline script expected")
            self.script = []

    def handle_data(self, data):
        if self.script is not None:
            self.script.append(data)

    def handle_endtag(self, tag):
        if tag == "script":
            require(self.script is not None, "unbalanced script")
            self.scripts.append("".join(self.script))
            self.script = None


def banned_pattern():
    return re.compile(r"anti" + r"gravity|open" + r"research|/Us" + r"ers/|\b" + "o" + "rx" + r"\b", re.I)


def check():
    for sha in FORBIDDEN:
        status = subprocess.run(["git", "merge-base", "--is-ancestor", sha, "HEAD"], cwd=ROOT).returncode
        require(status == 1, f"excluded ancestry {sha}: {status}")
    for path, content in expected_files().items():
        require((HERE / path).read_bytes() == content, f"document drift: {path}")
    for path, target in [(SYNTHESIS, "artifacts"), (MAP, "presentations/mit-2026-12-01")]:
        require((HERE / path).read_bytes() == (ROOT / target / path).read_bytes(), f"public copy drift: {path}")
    parser = DocumentParser()
    parser.feed((HERE / MAP).read_text())
    parser.close()
    require(parser.script is None and len(parser.scripts) == 1, "script structure")
    with TemporaryDirectory() as folder:
        script = Path(folder) / "map.js"
        script.write_text(parser.scripts[0])
        subprocess.run(["node", "--check", script], check=True)
    for p in HERE.rglob("*"):
        if p.is_file() and p.suffix in {".py", ".lean", ".md", ".html", ".json", ".in", ".tex", ".bib", ".js"}:
            require(not banned_pattern().search(p.read_text()), f"hygiene failure: {p.name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate deliverables from pinned sources")
    args = parser.parse_args()
    if args.write:
        for file, data in expected_files().items():
            (HERE / file).write_bytes(data)
    else:
        check()
        print(f'Pinned documentation verified. Archived campaign theorem tally {facts()["lean_total"]}.')
