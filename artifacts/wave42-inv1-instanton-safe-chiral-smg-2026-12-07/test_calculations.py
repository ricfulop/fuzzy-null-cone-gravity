"""Physics regressions, custody, tamper probes and artifact hygiene for W42-INV1.

Run from this folder: python -B -m pytest -p no:cacheprovider -W error
"""

import copy
import json
import subprocess
from pathlib import Path

import numpy as np
import pytest
from PIL import Image

import algebra as A
import custody
import evidence
import mirror1a
import slab1b
import verify_lean
from reproduce import COMPUTED, OPEN_LIMITS, manifest
from verdict import CONSTRUCTIVE, NOGO, ONLY_1A, ONLY_1B, IntegrityFailure, decide

HERE = Path(__file__).resolve().parent
SLUG = "wave42-inv1-instanton-safe-chiral-smg-2026-12-07"
HOST_MARKERS = ["/" + "Users/", "/" + "home/", "/" + "private/", "/" + "tmp/", "/var/" + "folders/"]
BANNED = bytes([111, 114, 120])


def strict_json(path):
    def reject(token):
        raise ValueError(token)
    with path.open() as handle:
        return json.loads(handle.read(), parse_constant=reject)


@pytest.fixture(scope="module")
def records():
    return {name: strict_json(HERE / name) for name in COMPUTED if name.endswith(".json")}


def assemble(a, b, lean, record=None):
    archived, flags = custody.archived_w35c1()
    return json.loads(json.dumps(evidence.assemble(record or custody.custody(), a, b, lean,
                                                   custody.archived_w34c(), archived, flags)))


# ------------------------------------------------------------------ custody and verdict

def test_custody_record_is_live_and_clean(records):
    live = custody.custody()
    assert live == records["results/custody.json"]
    assert custody.custody_ok(live) and custody.quarantine_ok(live)
    assert live["task0_commit"].startswith("010e038a")


def test_verdict_recomputes_from_pinned_records(records):
    a, b, lean = (records[f"results/{n}.json"] for n in ("mechanism_1a", "mechanism_1b", "lean"))
    decision = assemble(a, b, lean)
    assert decision == records["results/verdict.json"]
    assert decide(decision["evidence"]) == decision["verdict"] == records["w42inv1_interface.json"]["verdict"]
    assert records["w42inv1_interface.json"]["evidence"] == decision["evidence"]
    assert records["w42inv1_interface.json"]["remote_cloud_spend_usd"] == 0
    assert records["w42inv1_interface.json"]["open_limits"] == OPEN_LIMITS


def expected(pass_1a, pass_1b):
    return {(True, True): CONSTRUCTIVE, (True, False): ONLY_1A, (False, True): ONLY_1B,
            (False, False): NOGO}[(pass_1a, pass_1b)]


def test_coherent_tamper_probes_flip_the_right_mechanism(records):
    a, b, lean = (records[f"results/{n}.json"] for n in ("mechanism_1a", "mechanism_1b", "lean"))
    base = decide(records["results/verdict.json"]["evidence"])
    pass_1a = base in (CONSTRUCTIVE, ONLY_1A)
    pass_1b = base in (CONSTRUCTIVE, ONLY_1B)
    probes_1b = []
    for edit in ("gap", "unitarity", "left", "threshold"):
        t = copy.deepcopy(b)
        row = t["designs"]["stabilized"][-1]
        if edit == "gap":
            row["neutral_gap"] = 0.49
        elif edit == "unitarity":
            row["unitarity_entry_max"] = t["mrrr_solver_diagnostic"][-1]["unitarity_entry_max"]
        elif edit == "left":
            row["left_chiral_occupation"] = 2e-8
        else:
            row["charged"]["threshold"] = 0.05
        probes_1b.append(t)
    for t in probes_1b:
        assert assemble(a, t, lean)["verdict"] == expected(pass_1a, False)
    for key, value in (("instanton_vertex_expectation", 0.0), ("commutator_H_L_on_ground_norm", 0.0),
                       ("certified_gap_lower_bound", 0.0)):
        t = copy.deepcopy(a)
        t["spectra"][2][key] = value
        assert assemble(t, b, lean)["verdict"] == expected(False, pass_1b)
    t = copy.deepcopy(a)
    t["selection_rules"]["T"]["delta_L_values"] = [1]
    assert assemble(t, b, lean)["verdict"] == expected(False, pass_1b)
    forged = copy.deepcopy(records["results/custody.json"])
    forged["task0_diff_bytes"] = 1
    with pytest.raises(IntegrityFailure):
        decide(assemble(a, b, lean, forged)["evidence"])


# ------------------------------------------------------------------ mechanism 1A

def test_dodecic_vertex_is_the_three_family_t_hooft_structure():
    t = A.t_hooft_vertex()
    assert len(t) == 576 and sorted({abs(v) for v in t.values()}) == [8, 24, 72]
    report = A.invariance_report(t)
    assert not any(report["nonzero_commutator_terms"].values())
    assert report["charges"] == [{"2T3": 0, "3B": 9, "6Y": 0, "L": 3, "colour_weight": (3, 3, 3)}]
    for poly in (A.quark_quartic(), A.lepton_quartic()):
        quartic = A.invariance_report(poly, families=1)
        assert not any(quartic["nonzero_commutator_terms"].values())
        assert [c["L"] for c in quartic["charges"]] == [0]


def test_exact_single_family_replay_norms_and_order(records):
    a = records["results/mechanism_1a.json"]
    replay = mirror1a.single_family_replay()
    pinned = a["single_family_replay"]
    assert {k: v for k, v in replay.items() if not isinstance(v, float)} == {
        k: v for k, v in pinned.items() if not isinstance(v, float)}
    assert abs(replay["quark_ground_energy"] - pinned["quark_ground_energy"]) < 1e-12
    norms = mirror1a.norm_certificate()
    assert all(norms[k]["certified"] and norms[k]["negative_pivots"] == 0 for k in ("V00", "V01", "V11"))
    assert norms["N_T_inequality"] == a["norm_certificate"]["N_T_inequality"]
    assert mirror1a.minimal_order_enumeration() == a["minimal_order_enumeration"] == {
        "Z3_parity_integerB": 6, "Z3_parity_integerB_hypercharge": 6,
        "plus_B_minus_L": 12, "plus_B_minus_L_hypercharge": 12}
    bilinears, proton = mirror1a.label_shift_report()
    assert bilinears == a["bilinear_label_shifts"] and proton == a["proton_operator_sector_test"]


def test_ground_sector_spectrum_at_quarter_kappa(records):
    a = records["results/mechanism_1a.json"]
    pinned = {r["kappa"]: r for r in a["spectra"]}["1/4"]
    sector = mirror1a.Sector()
    assert sector.dim == a["sector_dimension"] and sector.t.nnz == a["dodecic_nonzeros_in_sector"]
    occ = mirror1a.mode_occupations(sector.basis_family_states())
    lepton, baryon3, _ = mirror1a.charges(occ)
    row = mirror1a.analyse(sector, mirror1a.KAPPA_CERTIFIED[0], occ, lepton, baryon3, 4210)
    assert abs(row["ground_energy"] - pinned["ground_energy"]) < 1e-10
    assert abs(row["sector_gap"] - pinned["sector_gap"]) < 1e-8
    assert abs(row["instanton_vertex_expectation"] - pinned["instanton_vertex_expectation"]) < 1e-10
    assert abs(row["commutator_H_L_on_ground_norm"] - pinned["commutator_H_L_on_ground_norm"]) < 1e-10
    assert row["max_abs_centered_density"] < 1e-10
    assert mirror1a.selection_rules(sector, lepton, baryon3) == a["selection_rules"]


def test_lanczos_free_gap_bound_is_exact(records):
    a = records["results/mechanism_1a.json"]
    for row in a["spectra"]:
        if row["certified"]:
            assert row["rigorous_gap_lower_bound"] == str(1 - mirror1a.Fraction(row["kappa"]))
            assert row["sector_gap"] >= float(mirror1a.Fraction(row["rigorous_gap_lower_bound"]))
            assert row["variational_margin"] >= -1e-10


# ------------------------------------------------------------------ mechanism 1B

@pytest.mark.parametrize("width", [2, 3])
@pytest.mark.parametrize("profile", slab1b.PROFILES)
def test_small_width_slab_replays_pinned_records(records, width, profile):
    pinned = {r["width"]: r for r in records["results/mechanism_1b.json"]["designs"][profile]}[width]
    rec = slab1b.neutral_full(width, profile)
    assert rec["dimension"] == rec["gauss_dimension_formula"] == pinned["dimension"]
    assert rec["hermitian_skew_nonzeros"] == 0
    assert abs(rec["neutral_gap"] - pinned["neutral_gap"]) < 1e-10
    assert rec["unitarity_entry_max"] < 1e-13
    assert abs(rec["left_chiral_occupation"] - pinned["left_chiral_occupation"]) <= 1e-8 * pinned["left_chiral_occupation"]
    charged = slab1b.charged_threshold(width, profile, rec["e0"])
    assert abs(charged["threshold"] - pinned["charged"]["threshold"]) < 1e-9


def test_dense_check_replays_w35c1_archive():
    archived, _ = custody.archived_w35c1()
    for profile in ("w35c1_uniform", "w35c1_tapered"):
        replay = slab1b.dense_check_replay(profile)
        dense = archived[profile]["dense_check"]
        assert abs(replay["minimum_transfer_eigenvalue"] - dense["minimum_transfer_eigenvalue"]) < 1e-12
        assert replay["unitarity_entrywise_error"] < 1e-13
        assert abs(replay["lowest_two"][1] - replay["lowest_two"][0] - archived[profile]["neutral_gap"][2]) < 1e-10


@pytest.mark.parametrize("width", [2, 3, 4, 5])
@pytest.mark.parametrize("profile", slab1b.PROFILES)
def test_pure_gauge_floor_matches_brute_force_chain(width, profile):
    c = slab1b.design(profile, width)
    dim = 1 << width
    h = np.zeros((dim, dim))
    for f in range(dim):
        h[f, f] = sum(c["loop"][s] for s in range(width) if (f >> s) & 1)
        for s in range(width - 1):
            h[f ^ (0b11 << s), f] -= c["plaquette"][s]
    values = np.linalg.eigvalsh(h)
    floor = slab1b.pure_gauge_floor(width, profile)
    assert abs((values[1] - values[0]) - floor["pure_gauge_gap"]) < 1e-12
    if profile == "stabilized":
        assert floor["pure_gauge_gap"] >= 26 / 25


# ------------------------------------------------------------------ Lean

def test_lean_certificate_and_live_mutations(records):
    assert verify_lean.verify() == records["results/lean.json"]


# ------------------------------------------------------------------ hygiene

def every_file():
    return sorted(p for p in HERE.rglob("*") if p.is_file())


def test_no_banned_token_or_host_paths():
    for path in every_file():
        relative = path.relative_to(HERE).as_posix()
        assert BANNED.decode() not in relative.lower(), relative
        with path.open("rb") as handle:
            data = handle.read()
        assert BANNED not in data.lower(), relative
        if path.suffix in {".json", ".md", ".py", ".lean", ""}:
            text = data.decode()
            assert not any(marker in text for marker in HOST_MARKERS), relative


def test_json_is_strict_and_figures_are_arial_300_dpi():
    for path in every_file():
        if path.suffix == ".json":
            strict_json(path)
    for stem in ("mechanism_1a", "mechanism_1b"):
        with Image.open(HERE / "figures" / f"{stem}.png") as image:
            assert all(abs(d - 300) < 0.01 for d in image.info["dpi"])
            assert image.size[0] >= 2000 and image.size[1] >= 800
        table = subprocess.check_output(["pdffonts", str(HERE / "figures" / f"{stem}.pdf")], text=True)
        rows = [line.split() for line in table.splitlines()[2:] if line.strip()]
        assert {r[0].split("+")[-1] for r in rows} == {"ArialMT", "Arial-BoldMT"}
        assert all(r[-5] == "yes" for r in rows)


def test_manifest_and_report_contract(records):
    with (HERE / "SHA256SUMS").open() as handle:
        assert handle.read() == manifest(HERE)
    with (HERE / "report.md").open() as handle:
        report = handle.read()
    assert "## Honest Open Limits" in report
    assert f"`{records['results/verdict.json']['verdict']}`" in report
    assert "010e038ae835447b7594fe9efb8137da15f15f8f" in report
    assert "not equated" in report and "full 4D" in report
    assert "ab0ae252" not in report


def test_mirror_is_byte_identical():
    root = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE, text=True).strip())
    lane, mirror = root / custody.LANE, root / "artifacts" / SLUG
    assert HERE in (lane, mirror)
    for path in sorted(p.relative_to(lane) for p in lane.rglob("*") if p.is_file()):
        with (lane / path).open("rb") as left, (mirror / path).open("rb") as right:
            assert left.read() == right.read(), path
    assert {p.relative_to(lane) for p in lane.rglob("*") if p.is_file()} == {
        p.relative_to(mirror) for p in mirror.rglob("*") if p.is_file()}
