"""Frozen Task-0 Schema v5 hardening verifier and Wave 53 Track 1 verdict reducer."""
from __future__ import annotations

import argparse
from base64 import b64decode
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import re
import subprocess
import zlib

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "design_gate.json").read_bytes())
SCHEMA_PASS = DESIGN["schema_v5_pass"]
SCHEMA_REJECT = DESIGN["schema_v5_reject"]
ALLOWED_VERDICTS = tuple(DESIGN["allowed_verdicts"])
HEX64_RE = re.compile(r"^[a-f0-9]{64}$")
HEX40_RE = re.compile(r"^[a-f0-9]{40}$")
MP_GEV = 2.43536e18


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def finite_tree(value, *, no_null: bool = False) -> None:
    if isinstance(value, dict):
        for item in value.values():
            finite_tree(item, no_null=no_null)
    elif isinstance(value, list):
        for item in value:
            finite_tree(item, no_null=no_null)
    elif isinstance(value, float):
        require(math.isfinite(value), "nonfinite value")
    elif value is None:
        require(not no_null, "null value")


def _unique_pairs(pairs):
    out = {}
    for key, value in pairs:
        require(key not in out, f"duplicate JSON key: {key}")
        out[key] = value
    return out


def parse(blob: bytes | str):
    value = json.loads(blob, object_pairs_hook=_unique_pairs)
    finite_tree(value)
    return value


def canonical(value) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def digest(blob: bytes) -> str:
    return sha256(blob).hexdigest()


def close(archived, fresh, label: str, *, rel: float = 2e-8, absolute: float = 0.0) -> None:
    require(
        type(archived) in (float, int)
        and type(fresh) in (float, int)
        and math.isclose(archived, fresh, rel_tol=rel, abs_tol=absolute),
        label,
    )


def hygiene(root: Path) -> None:
    forbidden = [bytes(codes) for codes in DESIGN["forbidden_byte_sequences"]]
    for path in sorted(Path(root).rglob("*")):
        if path.is_file() and path.suffix.lower() not in {".png", ".pdf"}:
            raw = path.read_bytes().lower()
            require(not any(token in raw for token in forbidden), f"forbidden content in {path.name}")


def read_sources(repo: Path) -> dict:
    sources = {}
    for name, item in DESIGN["sources"].items():
        raw = subprocess.check_output(["git", "show", f"{item['commit']}:{item['path']}"], cwd=repo)
        require(digest(raw) == item["sha256"], f"pinned bytes: {name}")
        sources[name] = parse(raw)
    return sources


def verify_gigalean_payload(gigalean: dict, *, expected_roles: set[str] | None = None) -> dict:
    """Strictly verify read-only GigaLean declaration pins (closes PR #104 G02)."""
    require(isinstance(gigalean, dict), "gigalean payload must be a dict")
    finite_tree(gigalean, no_null=True)
    require(gigalean.get("endpoint") == "https://api.gigalean.org/api/v1/decls", "gigalean endpoint mismatch")
    require(gigalean.get("mode", "read_only_get_only") == "read_only_get_only", "gigalean mode must be read_only_get_only")
    require(gigalean.get("vbm_writes_performed", 0) == 0, "gigalean VBM writes must be zero")

    records = gigalean.get("records")
    require(isinstance(records, list) and len(records) > 0, "gigalean records missing")

    pins = [
        pin for pin in DESIGN["gigalean_pins"]
        if expected_roles is None or pin["role"] in expected_roles
    ]
    require(len(records) == len(pins), f"gigalean record count mismatch: {len(records)} != {len(pins)}")

    by_key = {(r["repo"], r["path"]): r for r in records}
    require(len(by_key) == len(pins), "duplicate gigalean record key")

    total_decls = 0
    for pin in pins:
        key = (pin["repo"], pin["path"])
        require(key in by_key, f"missing gigalean pin: {key}")
        row = by_key[key]
        head_sha = row.get("sha") or row.get("head_sha")
        require(head_sha == pin["head_sha"], f"gigalean head_sha mismatch for {pin['path']}")
        expected_url = f"https://github.com/{pin['repo']}/blob/{pin['head_sha']}/{pin['path']}"
        require(row.get("url") == expected_url, f"gigalean url mismatch for {pin['path']}")
        require(row.get("module") == pin["module"], f"gigalean module mismatch for {pin['path']}")
        require(row.get("sorry_count") == 0, f"gigalean nonzero sorry_count for {pin['path']}")
        require(row.get("axiom_count") == 0, f"gigalean nonzero axiom_count for {pin['path']}")
        custom_ax = row.get("custom_axioms", [])
        require(isinstance(custom_ax, list) and len(custom_ax) == 0, f"gigalean custom axioms for {pin['path']}")

        decls = row.get("declarations")
        require(isinstance(decls, list) and len(decls) == pin["declaration_count"],
                f"gigalean declaration_count mismatch for {pin['path']}")
        normalized = []
        for d in decls:
            require(isinstance(d, dict), f"malformed declaration in {pin['path']}")
            name = d.get("name")
            kind = d.get("kind")
            sig_sha = d.get("signature_sha256")
            require(isinstance(name, str) and bool(name.strip()), f"empty declaration name in {pin['path']}")
            require(isinstance(kind, str) and bool(kind.strip()), f"empty declaration kind in {pin['path']}")
            require(isinstance(sig_sha, str) and bool(HEX64_RE.fullmatch(sig_sha)),
                    f"invalid signature_sha256 in {pin['path']}")
            normalized.append({"kind": kind, "name": name, "signature_sha256": sig_sha})

        actual_decls_sha = digest(canonical(normalized))
        require(actual_decls_sha == pin["declarations_sha256"],
                f"gigalean declarations_sha256 mismatch for {pin['path']}")
        if "declarations_sha256" in row:
            require(row["declarations_sha256"] == pin["declarations_sha256"],
                    f"gigalean stored declarations_sha256 mismatch for {pin['path']}")

        expected_thms = [d["name"] for d in normalized if d["kind"] in ("lemma", "theorem")]
        require(row.get("theorem_names") == expected_thms, f"gigalean theorem_names mismatch for {pin['path']}")
        require(len(expected_thms) == pin["theorem_count"], f"gigalean theorem_count mismatch for {pin['path']}")
        total_decls += len(normalized)

    return {
        "verified_records": len(pins),
        "total_declarations": total_decls,
        "entropy_pins": sum(1 for p in pins if p["role"] == "b4b_entropy_pin"),
        "pr103_pins": sum(1 for p in pins if p["role"] == "pr103_pin"),
    }


def verify_rank_v5(evidence: dict, fresh_rank: dict | None) -> None:
    """Verify rank-2 VL widths with reconciled RGE-vs-VL tolerance coupling (closes PR #104 Amendment 4)."""
    tol = DESIGN["tolerances"]
    fixed_tol = tol["vl_fixed_mass_rel"]
    rge_tol = tol["rge_mass_rel"]
    coupled_tol = tol["vl_coupled_rge_rel"]

    decay = evidence["rge"]["decay"]
    mix = evidence["parameters"]["y_mix"]
    close(decay["y_mix"], mix, "VL mixing", rel=fixed_tol)

    for species in ("q", "d"):
        singular = decay[species + "_singular_values"]
        require(len(singular) == 2 and all(s > 0 for s in singular), "VL rank")
        widths = decay[species + "_width_matrix_eigenvalues_GeV"]
        require(len(widths) == 2 and all(w > 0 for w in widths), "VL widths")
        fixed_mass = decay[f"fixed_M_{species.upper()}_GeV"]
        denom = 32.0 * math.pi if species == "q" else 16.0 * math.pi

        for s, width in zip(singular, widths, strict=True):
            close(s, abs(mix), "VL singular values vs texture", rel=fixed_tol)
            close(width, fixed_mass * s * s / denom, "VL widths vs singular values", rel=fixed_tol)

        close(decay[f"tau_{species.upper()}_s"], 6.582119569e-25 / min(widths), "VL lifetime", rel=fixed_tol)
        require(decay[f"n_stable_{species.upper()}"] == 0, "VL stable state")

        if fresh_rank is not None:
            fresh_widths = fresh_rank[species + "_width_matrix_eigenvalues_GeV"]
            require(len(fresh_widths) == 2 and all(w > 0 for w in fresh_widths), "fresh VL widths")
            mass_key = f"coupled_M_{species.upper()}_GeV"
            if mass_key in fresh_rank:
                # Reconciled coupled-RGE mode: fresh RGE mass within rge_mass_rel (5e-7),
                # fresh widths match exact width formula at coupled mass within 2e-8,
                # and fresh widths stay within coupled_tol (5e-7) of archived fixed-mass widths.
                coupled_mass = fresh_rank[mass_key]
                close(fixed_mass, coupled_mass, f"coupled RGE {mass_key} tolerance", rel=rge_tol)
                for s, arch_w, fr_w in zip(singular, widths, fresh_widths, strict=True):
                    close(fr_w, coupled_mass * s * s / denom,
                          f"coupled VL width formula consistency ({species})", rel=fixed_tol)
                    close(arch_w, fr_w, f"coupled VL width RGE envelope ({species})", rel=coupled_tol)
            else:
                # Fixed-mass mode (e.g., independent mass-basis decay_audit.py at pinned fixed_M_D/Q)
                for arch_w, fr_w in zip(widths, fresh_widths, strict=True):
                    close(arch_w, fr_w, "VL fixed-mass width replay", rel=fixed_tol)


def verify_reheat_v5(evidence: dict, fresh_reheat: dict | None) -> None:
    rh = evidence["cosmology"]["reheating"]
    quad = rh["quadrature_verification"]
    for key, ceiling in DESIGN["quadrature_errors"].items():
        require(0 < quad[key] <= ceiling, f"quadrature error: {key}")
        if fresh_reheat is not None:
            close(quad[key], fresh_reheat["quadrature"][key], f"quadrature replay: {key}",
                  rel=0.05, absolute=5e-14)

    stress = rh["tfrag_2to2_sensitivity"]
    rows = stress["rows"]
    control = stress["no_2to2_control"]
    expected = set(product(
        (0.25, 0.5, 1.0, 2.0),
        ("none", "sqrt_one_minus_mH_over_ES_squared", "one_minus_mH_over_ES_squared"),
        ("bose", "maxwell_boltzmann"),
    ))
    actual = {(r["rate_normalization"], r["phase_space"], r["statistics"]) for r in rows}
    require(len(rows) == 24 and actual == expected, "T_frag stress grid")
    m_phi = evidence["parameters"]["M_Phi1"]
    for row in (*rows, control):
        require(row["solved"] is True and row["T_frag_GeV"] > m_phi, "T_frag thermal floor")
        close(row["T_over_MPhi1"], row["T_frag_GeV"] / m_phi, "T_frag ratio")
        if row is not control:
            close(row["rel_to_baseline"], row["T_frag_GeV"] / rh["T_frag_GeV"] - 1.0, "T_frag baseline ratio")
    temps = [row["T_frag_GeV"] for row in (*rows, control)]
    for key, exp_val in (
        ("T_frag_min_GeV", min(temps)),
        ("T_frag_max_GeV", max(temps)),
        ("T_frag_over_MPhi1_min", min(temps) / m_phi),
        ("rel_spread", max(temps) / min(temps) - 1.0),
    ):
        close(stress[key], exp_val, "T_frag " + key)

    if fresh_reheat is not None:
        for row, replay in zip((*rows, control), fresh_reheat["stress"], strict=True):
            for key in ("T_frag_GeV", "T_max_GeV"):
                close(row[key], replay[key], "T_frag solver replay", rel=1e-6)
            if row is not control:
                close(row["G_22_eq_GeV"], replay["G_22_eq_GeV"], "T_frag scattering replay",
                      rel=1e-5, absolute=1e-10)

    wall = evidence["cosmology"]["wall"]
    t_ann = max(wall["T_ann"], wall["physical_gstar"]["T_ann_GeV"])
    tc = wall["T_c_unbiased"]
    close(tc, rh["T_c_Z2_GeV"], "wall T_c cross-bind")
    for key, bath in (("coherent", rh["T_reh_GeV"]), ("fragmented", rh["T_frag_GeV"])):
        row = wall["histories"][key]
        t_form = tc if bath > tc else rh["fragmented_switch_point"]["T_GeV"]
        close(row["T_form_GeV"], t_form, "wall T_form")
        close(row["T_form_over_T_ann"], t_form / t_ann, "wall T_form/T_ann")
        require(row["forms_before_annihilation"] is True and t_form > t_ann, "wall ordering")
    if fresh_reheat is not None:
        wall_replay = fresh_reheat["wall"]
        for key in ("T_c_unbiased", "T_ann"):
            close(wall[key], wall_replay[key], "wall solver replay")
        close(wall["physical_gstar"]["T_ann_GeV"], wall_replay["physical_gstar"]["T_ann_GeV"],
              "wall physical T_ann replay")
        for key in wall["histories"]:
            close(wall["histories"][key]["T_form_GeV"], wall_replay["histories"][key]["T_form_GeV"],
                  "wall formation replay")


def verify_kinetics_v5(evidence: dict, fresh_kinetics: dict | None) -> None:
    kinetics = evidence["kinetics"]
    names = [
        f"{history}_{initial}_Phi1"
        for history in ("coherent", "fragmented")
        for initial in ("empty", "equilibrium")
    ]
    phase = kinetics["canonical_sin_delta"]
    for name in names:
        close(kinetics[name]["sin_delta"], phase, "shared solver phase")
    etas = [kinetics[name]["Radau"]["eta_B"] for name in names]
    spread = 2.0 * (max(etas) - min(etas)) / (max(etas) + min(etas))
    close(kinetics["four_way_relative_spread"], spread, "four-history spread", rel=0.0, absolute=1e-12)
    if fresh_kinetics is not None:
        close(kinetics["four_way_relative_spread"], fresh_kinetics["four_way_relative_spread"],
              "four-history fresh unit-phase spread", rel=0.0, absolute=1e-11)


def verify_horizon_v5(packet: dict, ledger: dict, transport: bytes) -> None:
    expected = DESIGN["horizon_transport"]
    lines = transport.splitlines()
    require(len(lines) >= 3 and lines[0].startswith(b"R3_ADMITTED ") and lines[-1].startswith(b"R3_LEDGER "),
            "Horizon transport framing")
    start, end = (parse(line.split(b" ", 1)[1]) for line in (lines[0], lines[-1]))
    for key in ("runId", "commit", "runner_exp_ref"):
        require(start[key] == end[key] == ledger[key] == expected[key], f"Horizon Spark identity {key}")
    require(ledger["expId"] == expected["expId"], "Horizon Spark experiment identity")

    chunks = []
    for index, line in enumerate(lines[1:-1]):
        marker, ordinal, chunk = line.split(b" ", 2)
        require(marker == b"R3_DATA" and ordinal == str(index).encode(), "Horizon chunk order")
        chunks.append(chunk)
    raw = zlib.decompress(b64decode(b"".join(chunks), validate=True))
    require(
        len(chunks) == ledger["chunks"] == end["chunks"]
        and len(raw) == ledger["bytes"] == end["bytes"]
        and digest(raw) == ledger["sha256"] == end["sha256"]
        and digest(transport) == ledger["transport_sha256"],
        "Horizon chunk ledger",
    )
    require(canonical(parse(raw)) == canonical(packet), "Horizon transport payload")

    # Physical/structural checks directly on Horizon packet (catches H01..H05 structurally)
    rot_rows = packet["h1"]["rotation"]
    require(len(rot_rows) == 15, "Horizon H1 15 area rungs")
    for row in rot_rows:
        x_val = math.pi / (row["A"] // 4 + 2)
        expected_closed = 2.0 * (math.cosh(x_val) - math.cos(x_val))
        close(row["closed_form_defect"], expected_closed, "Horizon H1 closed_form_defect analytic", rel=1e-4)
        ratio_comm = row["comm_defect"] / row["closed_form_defect"]
        ratio_adapt = row["adapted_intertwiner_defect"] / row["comm_defect"]
        require(0.20 < ratio_comm < 0.25, "Horizon H1 comm/closed_form physical ratio")
        require(0.70 < ratio_adapt < 0.72, "Horizon H1 adapted/comm 1/sqrt(2) ratio")

    block = packet["h2"]["four"]["fixed"][0]["blocks"][2]
    matrix = [[Fraction(entry) for entry in row] for row in block["exact"]]
    a, b = matrix[0]
    c, d = matrix[1]
    require(b == c and b != 0, "Horizon KLT n=1 J=3 off-diagonal nonzero symmetry")
    det = a * d - b * c
    scaled_det = float(det) * math.prod(scale ** 2 for scale in block["scale"])
    require(
        math.isclose(scaled_det, 1.0 / 72.0, rel_tol=1e-14)
        and packet["h2"]["four"]["klt_det_n1_J3"] == [1, 72],
        "Horizon KLT determinant",
    )

    regge_rows = packet["h2"]["regge"]["rows"]
    require(len(regge_rows) == 24, "Horizon Regge 24 production rows")
    for row in regge_rows:
        slopes = row["local_slopes"]
        require(len(slopes) > 0 and all(0.0 < s < 2.0 for s in slopes), "Horizon Regge interior slope bounds")

    h3_wilson = packet["h3"]["wilson"]["values"]
    require(0.5 < float(h3_wilson["c_R2F2"]) < 0.6, "Horizon H3 Wilson c_R2F2 physical value")
    h3_rungs = packet["h3"]["gate"]["rungs"]
    require(len(h3_rungs) >= 3, "Horizon H3 gate rungs")
    for rung in h3_rungs[:3]:
        for unit in rung["units"].values():
            require(unit["status"] == "ADMISSIBLE" and unit["min_margin"] > 0
                    and len(unit.get("failed_bounds", [])) == 0,
                    "Horizon H3 in-scope rung admission")


def verify_sources_physical(sources: dict, transport: bytes) -> None:
    """Enforce physical and structural cross-checks across all 18 pinned sources before hash locks."""
    evidence = sources["desert"]
    old_card = sources["desert_card"]
    rge = evidence["rge"]
    eft = evidence["eft"]
    species = old_card["uv_spectrum"]
    w48 = species["Lambda_sp_W48"]

    # Desert RGE boxes & degenerate control
    def rge_ok(row):
        return (
            1.11e16 < row["M_U"] < w48
            and row["min_lambda_H"] > 0
            and row["min_unit_sphere_V4_lower_bound"] > 0
            and row["max_yukawa_squared"] < 4.0 * math.pi
        )

    for sigma, total in (("2", 125), ("3", 343)):
        rows = sources["desert_boxes"][sigma]
        require(len(rows) == total and all(rge_ok(r) for r in rows), f"Desert {sigma}-sigma RGE box closure")
    controls = rge["controls"]["degenerate_rQD1_cube"]
    require(len(controls) == 27 and all(r["r_QD"] == 1 and r["M_U"] < 1.11e16 for r in controls),
            "Desert degenerate r_QD=1 control")
    require(
        eft["bounds_sha256"] == sources["horizon"]["h3"]["gate"]["bounds_sha256"]
        == sources["cinf_eft"]["sha256"] == DESIGN["amd_bounds_sha256"],
        "shared AMD-01 bounds SHA",
    )
    require(eft["c_hh"] == 0 and eft["c_R2"] == 0, "Desert protected Wilson channels")
    require(
        len(eft["live_scores"]) + len(eft["live_scores_2x"]) == 72
        and all(r["status"] == "ADMISSIBLE" for r in eft["live_scores"] + eft["live_scores_2x"])
        and len(eft["controls"]) == 8
        and all(r["status"] in ("EXCLUDED", "INVALID") for r in eft["controls"]),
        "Desert AMD-01 live scores and controls",
    )
    verify_horizon_v5(sources["horizon"], sources["horizon_ledger"], transport)


def verify_card_v5(sources: dict, card: dict, fresh: dict | None = None) -> None:
    """Close ALL card-level PR #104 Level-4 vectors (G01, G03, G04, G05, G06, G07, G08) + full pillars 1..6."""
    finite_tree(card, no_null=True)
    r5 = sources["desert"]
    r5_card = sources["desert_card"]
    horizon = sources["horizon"]
    h1, h2, h3, scale = (horizon[k] for k in ("h1", "h2", "h3", "scale"))
    species = r5_card["uv_spectrum"]
    w48, cinf = species["Lambda_sp_W48"], species["Lambda_sp_Cinf"]

    # Full canonical_parameters equality + parameter_sha256
    require(card["canonical_parameters"] == r5["parameters"], "full canonical_parameters mismatch")
    require(card["parameter_sha256"] == r5["parameter_sha256"], "parameter_sha256 mismatch")
    require(card["uv_spectrum"] == species, "uv_spectrum mismatch")
    require(card["model"] == r5_card["model"] and card["model_type"] == "pure Dirac", "model identity mismatch")

    # Regulator separation check
    regs = card["regulators"]
    require(
        set(regs) == {"Paper I", "Paper II", "RG k", "cavity k(A)", "relation"}
        and regs["Paper I"] != regs["Paper II"]
        and regs["RG k"] != regs["cavity k(A)"]
        and "no regulator identification" in regs["relation"],
        "regulator separation violated",
    )

    # G01: Quarantine check
    q = card["quarantine"]
    moon = sources["moonshot"]
    w4 = moon["mechanisms"]["w4"]["traps_fired"]
    require(q["moonshot"] == moon["labels"] and q["moonshot"]["w1"] == "OBSTRUCTED"
            and q["moonshot"]["w2"] == "OBSTRUCTED", "G01: moonshot quarantine")
    require(q["W4_structural_walls"] == w4
            and all(q["W4_structural_walls"][k] is True for k in ("graviton_loop", "eternal_inflation", "non_circularity")),
            "G01: W4 structural walls quarantine")
    close(q["Theorem_A_finite_shell_UV_edge"], h1["theorem_a"]["uv_edge_norm_high"],
          "G01: Theorem A finite-shell UV edge")
    require(q["Theorem_A_finite_shell_UV_edge"] > 193.0, "G01: Theorem A UV edge floor")

    # G06: Full provenance commit check across ALL PRs in card["provenance"]
    prov = card["provenance"]
    required_prs = set(DESIGN["prs"]) if card.get("schema", 4) >= 5 else {"86", "88", "90", "96", "98", "100", "101"}
    require(required_prs <= set(prov), f"G06: missing provenance PRs {required_prs - set(prov)}")
    for pr_key, entry in prov.items():
        require(pr_key in DESIGN["prs"], f"G06: unknown provenance PR {pr_key}")
        require(entry["commit"] == DESIGN["prs"][pr_key], f"G06: provenance commit mismatch for PR {pr_key}")
        require(entry["pr"] == int(pr_key), f"G06: provenance PR int mismatch for {pr_key}")

    # G07: Calibration scaling check
    cal = card["calibration"]
    close(cal["MP_GeV"], MP_GEV, "G07: MP_GeV")
    require(cal["SM48_W"] == 292 and cal["unified_W"] == 411, "G07: species counts")
    close(cal["W48_W411_GeV"], w48, "G07: W48_W411_GeV")
    close(cal["Cinf_W411_GeV"], cinf, "G07: Cinf_W411_GeV")
    close(cal["W48_W292_GeV"], w48 * math.sqrt(411.0 / 292.0), "G07: W48_W292 scaling")
    close(cal["Cinf_W292_GeV"], cinf * math.sqrt(411.0 / 292.0), "G07: Cinf_W292 scaling")

    # Pillars 1..6 complete checks
    pillars = card["pillars"]
    require(set(pillars) >= {
        "1_INV1", "2_Horizon_Page", "3_Scattering", "4_Eikonal_3PM", "5_Desert_Cosmo", "6_Coupled_Audit"
    }, "missing pillar keys")

    # Pillar 1
    p1 = pillars["1_INV1"]
    require(p1["delta_B_nonzero_overlaps"] == 0 and p1["m_beta_beta"] == 0
            and p1["exact_proton"]["Weyl_components"] == 48
            and p1["exact_proton"]["tensor_count"] == 4608, "Pillar 1 INV1 check")

    # Pillar 2
    p2 = pillars["2_Horizon_Page"]
    count = next(row for row in h1["counting"] if row["W"] == 411)
    require(p2["W"] == 411 and p2["inherited_A_min_ellP2"] == 1163623
            and p2["first_counting_area_ellP2"] == 2**21
            and p2["rotated_Page_signal_count"] == 128
            and p2["min_rotated_Page_signal"] > 1e-6, "Pillar 2 Horizon/Page check")
    close(p2["recalibrated_W48_A_min_ellP2"], scale["A_min"]["411"], "Pillar 2 A_min")
    close(p2["c_log"], count["c_log"], "Pillar 2 c_log")

    # G08 + Amendment 5: Pillar 3 Scattering
    p3 = pillars["3_Scattering"]
    require(p3["c_hh"] == 0 and p3["c_R2"] == 0, "G08: protected c_hh / c_R2 must be zero")
    require(p3["KLT_det"] == "1/72" and p3["exact_PSD_blocks"] == 50, "Pillar 3 KLT block/det")
    require(p3["Cinf_4pt_partial_wave_entries"] == 72846
            and p3["Cinf_4pt_resolved_linear_negatives"] == 0, "Pillar 3 Cinf 4pt")
    require(p3["AMD01_bounds_sha256"] == DESIGN["amd_bounds_sha256"], "Pillar 3 AMD-01 bounds SHA")
    primary_regge = max(max(r["local_slopes"]) for r in h2["regge"]["rows"])
    audit_regge_max = max(max(r["slopes"]) for r in sources["horizon_audit_regge"]["rows"])
    close(p3["double_Regge_max_local_slope"], primary_regge, "Pillar 3 primary Regge slope")
    require(p3["double_Regge_max_local_slope"] < DESIGN["tolerances"]["regge_ceiling"],
            "Pillar 3 primary Regge ceiling")
    if card.get("schema", 4) >= 5:
        close(p3["double_Regge_max_local_slope_audit"], audit_regge_max, "Amendment 5 audit Regge slope")
        require(p3["double_Regge_max_local_slope_audit"] < DESIGN["tolerances"]["regge_ceiling"],
                "Amendment 5 audit Regge ceiling")

    # G03: Pillar 4 Eikonal & 3PM
    p4 = pillars["4_Eikonal_3PM"]
    trans = sources["cinf_delay"]["transplanckian_sub_ceiling"]
    eik_audit = sources["eikonal_audit"]["p2"]
    box = eik_audit["box"]
    variants = eik_audit["regulator"]["variants"]
    close(p4["registered_energy_max_over_MP"], trans["energy_max"], "G03: energy_max")
    close(p4["registered_positive_delay_over_MP_inverse"], trans["min_delay_minus_fd_error"], "G03: pos delay")
    close(p4["A3"]["subtracted_box_anchor_delay_upper"], box["w48_anchor_min_delay_iter_sub_plus_err"], "G03: A3")
    require(p4["A3"]["subtracted_box_anchor_delay_upper"] < 0, "G03: A3 sign")
    close(p4["A4"]["box_remainder_over_2PM_max_relative"], box["remainder_vs_2pm_rel_max"], "G03: A4")
    require(p4["A4"]["box_remainder_over_2PM_max_relative"] > 0.5, "G03: A4 lower bound")
    close(p4["A5"]["scaled_absorptive_remainder_max"], box["im_remainder_scaled_max"], "G03: A5")
    require(p4["A5"]["scaled_absorptive_remainder_max"] > 1e-9, "G03: A5 lower bound")
    close(p4["A7"]["negative_without_universal_Shapiro"], variants["nonuniversal"]["min_delay_plus_err"], "G03: A7 nonuniv")
    close(p4["A7"]["negative_for_IR_variant"], variants["ir_mu2_1e-4"]["min_delay_plus_err"], "G03: A7 IR")
    require(p4["A7"]["negative_without_universal_Shapiro"] < 0 and p4["A7"]["negative_for_IR_variant"] < 0, "G03: A7 signs")

    horizons = {float(a): row["root_gev_250"] for a, row in sources["e1"]["species"]["horizons"].items()}
    horizons.update({row["result"]["alpha"]: row["result"]["roots"][-1]["root"]
                     for row in sources["species_roots"]["rows"]})
    expected_last_alpha, expected_last_m = sorted(horizons.items())[-1]
    a13_root = p4["A13"]["root_at_1000p5"]
    close(a13_root["alpha"], expected_last_alpha, "G03: A13 alpha")
    close(a13_root["mass_GeV"], expected_last_m, "G03: A13 mass_GeV")
    close(a13_root["mass_over_MP"], expected_last_m / MP_GEV, "G03: A13 mass_over_MP")
    require(len(p4["W292_finite_horizon_roots"]) == len(horizons) == 11, "G03: W292 root count")

    # Pillar 5 Desert/Cosmo
    p5 = pillars["5_Desert_Cosmo"]
    require(p5["grids"]["2"] == {"passes": 125, "total": 125}
            and p5["grids"]["3"] == {"passes": 343, "total": 343}
            and p5["degenerate"] == {"passes": 0, "total": 27}
            and p5["rank2_VL_n_stable"] == 0
            and p5["AMD01_admitted"] == 72 and p5["AMD01_negative_rejected"] == 8,
            "Pillar 5 Desert/Cosmo counts")
    close(p5["M_U_GeV"], r5["rge"]["M_U"], "Pillar 5 M_U_GeV")

    # Pillar 6 Coupled Audit
    p6 = pillars["6_Coupled_Audit"]
    off = sources["audit_kinetics"]["RIS_crossed_CP_normalized"]
    inf = sources["audit_inflation"]["baseline"]
    sp = sources["audit_spurion"]
    require(p6["repair_sets"] == ["F0", "F1", "F2", "F3", "F123"], "Pillar 6 repair sets")
    close(p6["CP_normalized_off_shell_Phi2"]["sin_delta"], off["sin_delta_fit"], "Pillar 6 sin_delta")
    close(p6["CP_normalized_off_shell_Phi2"]["Delta_N_eff_FD"], off["three_gen"]["Delta_N_eff_FD"], "Pillar 6 Delta_N_eff")
    for k in ("n_s", "r", "A_s"):
        close(p6["covariant_two_field_inflation"][k], inf[k], f"Pillar 6 inflation {k}")
    close(p6["spurion_relative_M_U_shift"], sp["relative_shifts"]["M_U"], "Pillar 6 spurion shift")

    # G04 + G05 + Amendment 3: spark_replay_summary & LSODA attribution
    srs = card.get("spark_replay_summary")
    require(isinstance(srs, dict), "G04: spark_replay_summary missing")
    require(srs["points"] == 18 and srs["AMD01_total"] == 98 and srs["horizon_roots"] == 11,
            "G04: spark_replay_summary counts")
    require(sorted(srs["stages"]) == ["amd", "desert", "horizon", "offshell", "reheating", "species"],
            "G04: spark_replay_summary stages")
    # PR #103's recorded BDF-to-LSODA fallback count is strictly 6 (catches G05 when zeroed in card+fresh!)
    require(srs["no_2to2_LSODA_fallback_calls"] == 6,
            "G05: PR #103 no_2to2_LSODA_fallback_calls must equal 6")
    if fresh is not None and "reheat" in fresh and "no_2to2_LSODA_fallback_calls" in fresh["reheat"]:
        require(fresh["reheat"]["no_2to2_LSODA_fallback_calls"] == srs["no_2to2_LSODA_fallback_calls"] == 6,
                "G05: fresh vs card no_2to2_LSODA_fallback_calls mismatch")

    if card.get("schema", 4) >= 5:
        attr = card.get("lsoda_attribution")
        require(isinstance(attr, dict), "Amendment 3: lsoda_attribution missing")
        require(attr["no_2to2_fortran_lsoda_warnings"] == 0, "Amendment 3: no_2to2 must emit 0 Fortran lines")
        require(attr["kinetic_fortran_lsoda_warnings"] == 8, "Amendment 3: kinetic.py emits 8 Fortran lines")
        expected_x0 = math.log(r5["parameters"]["M_Phi1"] / r5["cosmology"]["reheating"]["T_frag_GeV"])
        close(attr["kinetic_x0_frag_ln_z"], expected_x0, "Amendment 3: kinetic x0", rel=1e-4)
        require(0 < attr["five_solver_max_rel_spread"] <= DESIGN["tolerances"]["no2to2_5solver_spread_rel"],
                "Amendment 3: 5-solver spread")


def verify_lean_audit_v5(lean_audit: dict, *, min_theorems: int | None = None) -> None:
    """Strictly verify Lean 4.36.0 zero-axiom audit summary (closes PR #104 G09)."""
    require(isinstance(lean_audit, dict), "G09: lean_audit must be a dict")
    finite_tree(lean_audit, no_null=True)
    require(lean_audit.get("version") == DESIGN["lean"]["version"], "G09: Lean version mismatch")
    require(lean_audit.get("sorry") == 0, "G09: Lean sorry count nonzero")
    require(lean_audit.get("external_imports") == 0, "G09: Lean external imports nonzero")
    require(lean_audit.get("warnings") == 0, "G09: Lean warnings nonzero")
    axioms = lean_audit.get("axioms")
    require(isinstance(axioms, list) and len(axioms) == 0, f"G09: Lean axioms non-empty: {axioms}")
    thms = lean_audit.get("theorems")
    killed = lean_audit.get("semantic_mutations_killed")
    floor = DESIGN["lean"]["min_theorems"] if min_theorems is None else min_theorems
    require(isinstance(thms, int) and thms >= floor, f"G09: Lean theorem count below {floor}")
    require(killed == thms, "G09: Lean live mutations killed != theorem count")
    src_sha = lean_audit.get("source_sha256", "")
    require(isinstance(src_sha, str) and bool(HEX64_RE.fullmatch(src_sha)), "G09: invalid Lean source_sha256")


def verify_figure_data_v5(sources: dict, card: dict, figure_data: dict) -> None:
    """Strictly cross-bind figure_data numerical anchors against verified card/sources (closes PR #104 G10)."""
    require(isinstance(figure_data, dict) and len(figure_data) > 0, "G10: figure_data missing")
    finite_tree(figure_data, no_null=True)

    r5 = sources["desert"]
    expected_a13_mp = card["pillars"]["4_Eikonal_3PM"]["A13"]["root_at_1000p5"]["mass_over_MP"]
    expected_ctrl_ratio = r5["cosmology"]["reheating"]["tfrag_2to2_sensitivity"]["no_2to2_control"]["T_over_MPhi1"]

    # Case 1: PR #103 figure_data schema (direct G10 attack surface)
    if "04_desert_grid" in figure_data or "01_scale_and_species" in figure_data or "05_reheating_and_walls" in figure_data:
        require(
            {"01_scale_and_species", "04_desert_grid", "05_reheating_and_walls"} <= set(figure_data),
            "G10: incomplete PR #103 figure_data sections",
        )
        close(figure_data["04_desert_grid"]["proton_floor_GeV"], 1.11e16, "G10: proton_floor_GeV")
        roots = figure_data["01_scale_and_species"]["W292_roots"]
        require(isinstance(roots, list) and len(roots) == 11, "G10: W292_roots length")
        close(roots[-1]["mass_over_MP"], expected_a13_mp, "G10: W292 last root mass_over_MP")
        close(figure_data["05_reheating_and_walls"]["control_ratio"], expected_ctrl_ratio, "G10: control_ratio")
        return

    # Case 2: Wave 53 Schema v5 figure_data schema
    require("pr103_anchors" in figure_data, "G10: Wave 53 figure_data missing pr103_anchors")
    anc = figure_data["pr103_anchors"]
    close(anc["proton_floor_GeV"], 1.11e16, "G10: Wave 53 proton_floor_GeV")
    close(anc["a13_root_mass_over_MP"], expected_a13_mp, "G10: Wave 53 a13_root_mass_over_MP")
    close(anc["no_2to2_control_ratio"], expected_ctrl_ratio, "G10: Wave 53 control_ratio")
    close(anc["regge_primary_max"], card["pillars"]["3_Scattering"]["double_Regge_max_local_slope"],
          "G10: Wave 53 regge_primary_max")
    if "double_Regge_max_local_slope_audit" in card["pillars"]["3_Scattering"]:
        close(anc["regge_audit_max"], card["pillars"]["3_Scattering"]["double_Regge_max_local_slope_audit"],
              "G10: Wave 53 regge_audit_max")


def validate_schema_v5(
    sources: dict,
    transport: bytes,
    *,
    card: dict,
    fresh: dict | None = None,
    gigalean: dict | None = None,
    lean_audit: dict | None = None,
    figure_data: dict | None = None,
    check_source_hashes: bool = True,
    gigalean_roles: set[str] | None = None,
    min_lean_theorems: int | None = None,
) -> None:
    """Full Schema v5 hardened verification closing ALL 10/10 PR #104 Level-4 vectors."""
    finite_tree(sources)
    finite_tree(card, no_null=True)
    if fresh is not None:
        finite_tree(fresh, no_null=True)
    require(set(sources) == set(DESIGN["sources"]), "source coverage")

    evidence = sources["desert"]
    old_card = sources["desert_card"]
    for key in ("y_u_Phi", "y_nu_Phi", "y_mix", "r_QD"):
        require(old_card["canonical_parameters"][key] == evidence["parameters"][key], f"legacy card/evidence {key}")

    # Physical & structural checks run FIRST (before pinned source hash locks)
    verify_sources_physical(sources, transport)
    horizon_cont = old_card["cross_pillar_continuity"]["horizon_page_5pt_pillar"]
    for label, pr in (("primary", "96"), ("cross_family_audit", "98")):
        require(horizon_cont[label + "_commit"] == DESIGN["prs"][pr][:8], "Horizon card commit")
    require(
        horizon_cont["primary_spark_run_id"] == DESIGN["horizon_transport"]["runId"]
        and horizon_cont["primary_spark_payload_sha256"] == sources["horizon_ledger"]["sha256"]
        and horizon_cont["cross_family_audit_spark_run_id"] == sources["horizon_audit_ledger"]["run"],
        "Horizon card/ledger metadata",
    )

    verify_rank_v5(evidence, fresh.get("rank") if fresh is not None else None)
    verify_reheat_v5(evidence, fresh.get("reheat") if fresh is not None else None)
    verify_kinetics_v5(evidence, fresh.get("kinetics") if fresh is not None else None)
    verify_card_v5(sources, card, fresh)

    if gigalean is not None:
        verify_gigalean_payload(gigalean, expected_roles=gigalean_roles)
    if lean_audit is not None:
        verify_lean_audit_v5(lean_audit, min_theorems=min_lean_theorems)
    if figure_data is not None:
        verify_figure_data_v5(sources, card, figure_data)

    if check_source_hashes:
        for key, item in DESIGN["sources"].items():
            require(digest(canonical(sources[key])) == item["semantic_sha256"], f"pinned content: {key}")
        require(digest(transport) == DESIGN["horizon_transport"]["transport_sha256"], "pinned Horizon transport")


def evaluate_schema_v5(sources: dict, transport: bytes, **kwargs) -> dict:
    try:
        validate_schema_v5(sources, transport, **kwargs)
    except (KeyError, IndexError, TypeError, AttributeError, ValueError, OverflowError,
            ZeroDivisionError, zlib.error) as exc:
        return {"verdict": SCHEMA_REJECT, "reason": str(exc)}
    return {"verdict": SCHEMA_PASS}


def reduce_wave53(record: dict) -> dict:
    """Deterministically compute honest Wave 53 Track 1 verdict from measured outputs."""
    require(isinstance(record, dict), "record must be a dict")
    finite_tree(record)
    tol = DESIGN["tolerances"]
    sp_lim = DESIGN["spark"]

    obstructions: list[str] = []
    incomplete: list[str] = []
    checks: dict[str, bool] = {}

    # --- Pillar H: Schema v5 Hardening ---
    ph = record.get("pillar_H", {})
    if not isinstance(ph, dict) or not ph.get("completed"):
        incomplete.append("pillar_H:incomplete")
        checks["pillar_H"] = False
    else:
        if ph.get("schema_v5_baseline_verdict") != SCHEMA_PASS:
            obstructions.append(f"pillar_H:baseline_failed:{ph.get('schema_v5_baseline_verdict')}")
        h_ok = (
            ph.get("schema_v5_baseline_verdict") == SCHEMA_PASS
            and ph.get("level4_rejected_count") == 10
            and ph.get("g02_pin_verifier_rejected") is True
            and ph.get("pr103_tampers_rejected_count") == 38
            and ph.get("rge_vl_coupled_pass") is True
            and ph.get("rge_vl_corrupt_rejected") is True
            and ph.get("lsoda_no2to2_warnings") == 0
            and ph.get("lsoda_kinetic_warnings") == 8
            and ph.get("regge_primary_recorded") is True
            and ph.get("regge_audit_recorded") is True
            and ph.get("single_branch_portable") is True
            and ph.get("gigalean_pins_verified") == 12
            and ph.get("gigalean_vbm_writes") == 0
            and set(ph.get("amendments_closed", [])) == set(DESIGN["pr104_amendments"])
        )
        checks["pillar_H"] = bool(h_ok)
        if not h_ok and not obstructions:
            incomplete.append("pillar_H:hardening_criteria_unmet")

    # --- Pillar B4a: Multiprecision / Canonical SVD BLAS Unification ---
    b4a = record.get("pillar_B4a", {})
    if not isinstance(b4a, dict) or not b4a.get("completed"):
        incomplete.append("pillar_B4a:incomplete")
        checks["pillar_B4a"] = False
    else:
        raw_cross = b4a.get("raw_max_evr_vs_evd", 0.0)
        uni_cross = b4a.get("unified_max_evr_vs_evd", float("inf"))
        uni_mp60_rel = b4a.get("unified_max_rel_vs_mp60", float("inf"))
        dress_mp60 = b4a.get("dressing_max_abs_vs_mp60", float("inf"))
        svd_unit = b4a.get("max_svd_unitarity_defect", float("inf"))
        mp60_res = b4a.get("mp60_max_eigen_residual", float("inf"))

        if uni_cross >= tol["b4a_unified_cross_driver_max"]:
            obstructions.append(f"pillar_B4a:unified_cross_driver={uni_cross:.3e}>=1e-15")
        if uni_mp60_rel >= tol["b4a_unified_vs_mp60_rel_max"]:
            obstructions.append(f"pillar_B4a:unified_vs_mp60_rel={uni_mp60_rel:.3e}>=1e-15")
        if dress_mp60 >= tol["b4a_dressing_vs_mp60_abs_max"]:
            obstructions.append(f"pillar_B4a:dressing_vs_mp60={dress_mp60:.3e}>=1e-15")

        a_ok = (
            b4a.get("areas_checked") == DESIGN["b4a_spec"]["areas"]
            and b4a.get("dims_checked") == DESIGN["b4a_spec"]["dims"]
            and b4a.get("matrices_compared") == 24
            and b4a.get("skipped") == 0
            and b4a.get("mpmath_dps") == 60
            and raw_cross >= tol["b4a_raw_cross_driver_min"]
            and uni_cross < tol["b4a_unified_cross_driver_max"]
            and uni_mp60_rel < tol["b4a_unified_vs_mp60_rel_max"]
            and dress_mp60 < tol["b4a_dressing_vs_mp60_abs_max"]
            and svd_unit < tol["b4a_svd_unitarity_max"]
            and mp60_res < tol["b4a_mp60_eigen_residual_max"]
        )
        checks["pillar_B4a"] = bool(a_ok)
        if not a_ok and not any(o.startswith("pillar_B4a:") for o in obstructions):
            incomplete.append("pillar_B4a:spec_unmet")

    # --- Pillar B4b: Basis-Invariant Page-Curve Observables ---
    b4b = record.get("pillar_B4b", {})
    if not isinstance(b4b, dict) or not b4b.get("completed"):
        incomplete.append("pillar_B4b:incomplete")
        checks["pillar_B4b"] = False
    else:
        spreads = b4b.get("max_spreads", {})
        for obs in ("spectrum", "renyi2", "mutual_info", "trace_distance"):
            val = spreads.get(obs, float("inf"))
            if val >= tol["b4b_invariant_max_spread"]:
                obstructions.append(f"pillar_B4b:spread_{obs}={val:.3e}>=1e-13")
        min_td = b4b.get("min_trace_distance_ablation", 0.0)
        min_r2 = b4b.get("min_renyi2_ablation", 0.0)
        min_mi = b4b.get("min_mutual_info_ablation", 0.0)
        if min(min_td, min_r2, min_mi) <= 0.0:
            obstructions.append("pillar_B4b:nonpositive_ablation_signal")

        b_ok = (
            b4b.get("configs_checked") == tol["b4b_configs_count"]
            and b4b.get("rotations_per_config", 0) >= tol["b4b_rotations_min"]
            and b4b.get("raw_step7_all_flip_sign") is True
            and all(spreads.get(k, float("inf")) < tol["b4b_invariant_max_spread"]
                    for k in ("spectrum", "renyi2", "mutual_info", "trace_distance"))
            and min_td >= tol["b4b_ablation_signal_min"]
            and min_r2 >= tol["b4b_ablation_signal_min"]
            and min_mi >= tol["b4b_ablation_signal_min"]
            and b4b.get("gigalean_entropy_pins_verified", 0) >= tol["b4b_gigalean_entropy_pins_min"]
        )
        checks["pillar_B4b"] = bool(b_ok)
        if not b_ok and not any(o.startswith("pillar_B4b:") for o in obstructions):
            incomplete.append("pillar_B4b:spec_unmet")

    # --- Pillar B4c: 6-Point KLT / Double-Soft / Collinear / Multi-Regge ---
    b4c = record.get("pillar_B4c", {})
    if not isinstance(b4c, dict) or not b4c.get("completed"):
        incomplete.append("pillar_B4c:incomplete")
        checks["pillar_B4c"] = False
    else:
        res_checks = [
            ("ward_diffeo_max", tol["b4c_ward_max"]),
            ("ward_u1_max", tol["b4c_ward_max"]),
            ("klt_basis_max", tol["b4c_klt_basis_max"]),
            ("soft_weinberg_max", tol["b4c_single_soft_weinberg_max"]),
            ("soft_cs_max", tol["b4c_single_soft_cs_max"]),
            ("soft_low_max", tol["b4c_single_soft_low_max"]),
            ("double_soft_simul_pp_max", tol["b4c_double_soft_simultaneous_max"]),
            ("double_soft_simul_mp_max", tol["b4c_double_soft_simultaneous_max"]),
            ("double_soft_consec_pp_max", tol["b4c_double_soft_consecutive_max"]),
            ("double_soft_consec_mp_max", tol["b4c_double_soft_consecutive_max"]),
            ("collinear_2to1_max", tol["b4c_collinear_2to1_max"]),
            ("collinear_3to2_max", tol["b4c_collinear_3to2_max"]),
            ("pole_3particle_max", tol["b4c_pole_3particle_max"]),
        ]
        all_res_ok = True
        for key, ceiling in res_checks:
            val = b4c.get(key, float("inf"))
            if not (isinstance(val, (int, float)) and val <= ceiling):
                all_res_ok = False
                obstructions.append(f"pillar_B4c:{key}={val}>{ceiling}")

        mr_max = b4c.get("multi_regge_max_slope", float("inf"))
        if not (isinstance(mr_max, (int, float)) and mr_max < tol["b4c_multi_regge_slope_ceiling"]):
            obstructions.append(f"pillar_B4c:multi_regge_max_slope={mr_max}>=2.0")

        c_ok = (
            set(b4c.get("sectors", [])) == set(tol["b4c_sectors"])
            and b4c.get("kinematic_points", 0) >= tol["b4c_min_kinematic_points"]
            and b4c.get("exact_momentum_conservation_and_onshell") is True
            and b4c.get("multi_regge_rows", 0) >= tol["b4c_multi_regge_min_rows"]
            and all_res_ok
            and mr_max < tol["b4c_multi_regge_slope_ceiling"]
        )
        checks["pillar_B4c"] = bool(c_ok)
        if not c_ok and not any(o.startswith("pillar_B4c:") for o in obstructions):
            incomplete.append("pillar_B4c:spec_unmet")

    # --- Spark Custody ---
    sp = record.get("spark_custody", {})
    sp_ok = (
        isinstance(sp, dict)
        and sp.get("host") == sp_lim["host"]
        and sp.get("architecture") == sp_lim["architecture"]
        and sp.get("paid_usd") == sp_lim["paid_usd"]
        and 0 < sp.get("archive_gzip_bytes", sp_lim["max_archive_gzip_bytes_exclusive"]) < sp_lim["max_archive_gzip_bytes_exclusive"]
        and 1 <= sp.get("workers", 99) <= sp_lim["max_workers"]
        and sp.get("openblas_num_threads") == sp_lim["openblas_num_threads"]
        and sp.get("omp_num_threads") == sp_lim["omp_num_threads"]
        and sp.get("mem_available_kib", 0) >= sp_lim["min_mem_available_kib"]
        and 0 < sp.get("rss_peak_bytes", sp_lim["max_rss_bytes"] + 1) <= sp_lim["max_rss_bytes"]
        and sp.get("transport_verified") is True
    )
    checks["spark_custody"] = bool(sp_ok)
    if not sp_ok:
        incomplete.append("spark_custody:unmet")

    # --- Lean 4.36.0 Certificate ---
    ln = record.get("lean_certificate", {})
    ln_ok = False
    if isinstance(ln, dict):
        try:
            verify_lean_audit_v5(ln, min_theorems=DESIGN["lean"]["min_theorems"])
            ln_ok = True
        except ValueError:
            ln_ok = False
    checks["lean_certificate"] = ln_ok
    if not ln_ok:
        incomplete.append("lean_certificate:unmet")

    # --- Figures ---
    fg = record.get("figures", {})
    fg_ok = (
        isinstance(fg, dict)
        and fg.get("count", 0) >= DESIGN["figures"]["min_count"]
        and fg.get("all_arial_only") is True
        and fg.get("all_300_dpi") is True
        and fg.get("zero_banned_pdf_tokens") is True
        and fg.get("visually_inspected") is True
    )
    checks["figures"] = bool(fg_ok)
    if not fg_ok:
        incomplete.append("figures:unmet")

    if obstructions:
        verdict = "OBSTRUCTED"
    elif all(checks.values()):
        verdict = "BOUNDARY4_CLOSED_AND_HARDENED"
    else:
        verdict = "PARTIAL_BOUNDARY4"

    return {
        "track": DESIGN["track"],
        "schema": DESIGN["schema"],
        "verdict": verdict,
        "checks": checks,
        "obstructions": obstructions,
        "incomplete": incomplete,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    args = parser.parse_args()
    print(json.dumps(reduce_wave53(parse(args.record.read_bytes())), indent=2, sort_keys=True))
