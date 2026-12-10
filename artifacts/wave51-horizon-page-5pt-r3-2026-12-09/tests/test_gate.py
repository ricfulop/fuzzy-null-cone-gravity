"""Freeze adversarial controls with an explicitly synthetic evidence packet."""
import base64
from copy import deepcopy
from fractions import Fraction
import json
import math
from pathlib import Path
import subprocess
import sys
import zlib

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verdict import DESIGN, INVALID, OBSTRUCTED, PARTIAL, VERIFIED, digest, evaluate, twice_cosh_minus_cos

LANE = Path(__file__).resolve().parents[1]
CARD = "artifacts/wave50-unified-desert-cosmo-z2fix-2026-12-09/results/toe_parameter_card.json"
SPECIES = "exploratory/wave50_audit_x_cinf_eikonal_3pm/results/spark/species.json"
LAMBDA = 3.9890272957338536e16
PRIOR = 4.012193641151325e16
MP = DESIGN["scale"]["MP_GeV"]


def pinned(name, path):
    bundled = LANE / "inputs" / name
    if bundled.is_file():
        return bundled.read_bytes()
    return subprocess.check_output(["git", "show", DESIGN["baseline"] + ":" + path], cwd=LANE)


@pytest.fixture(scope="module")
def card():
    return pinned("toe_parameter_card.json", CARD)


@pytest.fixture(scope="module")
def species():
    return pinned("species.json", SPECIES)


def rotation_rows():
    control = DESIGN["h1"]["k4_control"]
    ref = dict(zip(control["areas"], zip(control["comm"], control["intertwiner"])))
    rows = []
    for e in DESIGN["h1"]["rotation_exponents"]:
        a = 2 ** e
        p = a // 4 + 2
        x = math.pi / p
        k4c, k4i = ref.get(a, (2 - math.sqrt(3) - 4.4 / p ** 2, 0.1054578 - 1.0 / p ** 2))
        rows.append({"A": a, "p": p, "dps": 60, "comm_defect": 4.4 / p ** 2,
                     "adapted_intertwiner_defect": 3.1 / p ** 2, "cg_intertwiner_defect": 0.617 / p,
                     "leakage": 3.0 / p, "closed_form_defect": twice_cosh_minus_cos(x),
                     "k4_comm_defect": k4c, "k4_cg_intertwiner_defect": k4i,
                     "k4_adapted_intertwiner_defect": 0.1894687,
                     "k4_closed_form_defect": 2 * math.cosh(x) - math.sqrt(3)})
    return rows


def page_rows():
    h1 = DESIGN["h1"]
    rows = []
    for w in (292, 411):
        cell = h1["cell_area"][str(w)]
        for variant in ("area_scaled", "fixed_k4"):
            if variant == "fixed_k4":
                ref = h1["r2_page"][str(w)]
                full, control, level = list(ref["full"]), list(ref["control"]), 4
            else:
                full = [0, .6, 1.2, 1.8, 2.1, 1.8, 1.3, .6, 0]
                control = [0, .5, 1.1, 1.7, 2.0, 1.9, 1.3, .65, 0]
                level = max(h1["page_p_floor"], int(cell // 4) + 2) - 2
            rows.append({"W": w, "variant": variant, "level_k": level, "full": full, "control": control,
                         "norm_error": 1e-14, "hamiltonian_delta": .1})
    return rows


def states(j):
    return [s for s in DESIGN["h2"]["states"] if DESIGN["h2"]["helicity_weight"][s] <= j]


def exact_block(j, zero=False):
    st = states(j)
    n = len(st)
    if j == 3 and not zero:
        q = [[Fraction(1, 4), Fraction(1, 12)], [Fraction(1, 12), Fraction(1, 20)]]
        scale = [1.0, math.sqrt(2.5)]
    else:
        q = [[Fraction(0) if zero else (Fraction(2, j) if i == k else Fraction(1, 3 * j)) for k in range(n)]
             for i in range(n)]
        scale = [1.0 + 0.5 * i for i in range(n)]
    m = [[scale[i] * scale[k] * float(q[i][k]) for k in range(n)] for i in range(n)]
    return {"J": j, "states": st, "matrix": m, "exact": [[f"{v.numerator}/{v.denominator}" for v in r] for r in q],
            "scale": scale}


def float_block(j, zero=False):
    st = states(j)
    n = len(st)
    m = [[0.0 if zero else (1.0 / j if i == k else 0.1 / j) for k in range(n)] for i in range(n)]
    return {"J": j, "states": st, "matrix": m}


def four_point():
    d = DESIGN["h2"]
    fixed = [{"n": n, "blocks": [exact_block(j, zero=j > 2 * n + 2) for j in range(1, 2 * n + 5)]}
             for n in d["levels"]]
    smeared = []
    for s in d["smeared_s"]:
        levels = [n for n in range(1, 1000) if 1.0 < s / n < 2.5]
        top = 2 * levels[-1] + 2
        smeared.append({"s": s, "levels": levels,
                        "blocks": [float_block(j, zero=j > top) for j in range(1, top + 3)]})
    return {"fixed": fixed, "smeared": smeared, "klt_det_n1_J3": [1, 72], "gram_defect": 1e-14,
            "contour": [1e-12] * 10,
            "legacy": {"det_n1_J3": [-1, 90], "minima": deepcopy(d["legacy_minima"])}}


def five_point():
    fd = DESIGN["h2"]["five"]
    checks = {}
    for name, sectors in fd["coverage"].items():
        value = 1e-14 if fd["tolerance"][name] < 1e-9 else 1e-8
        checks[name] = {s: {f: [value] * fd["min_points"] for f in fd["forms"]} for s in sectors}
    return {"points": fd["min_points"], "checks": checks}


def regge():
    d = DESIGN["h2"]["regge"]
    rows = []
    validation = {}
    for sector in d["sectors"]:
        validation[sector] = {}
        for form in d["forms"]:
            tm = d["T_max"][form]
            for t1, t2 in ((-.4, -.3), (-.1, -.075), (-.02, -.015), (-.002, -.0015)):
                pred = 2 + (t1 + t2) / tm
                alpha = pred if form == "fixed" else pred - .005
                rows.append({"sector": sector, "form": form, "T_max": tm, "t": [t1, t2], "kappa": 1.0,
                             "s_grid": [1e3, 1e4, 1e5, 1e6], "local_slopes": [alpha] * 3, "alpha": alpha,
                             "predicted": pred, "graviton_exchange": True})
            validation[sector][form] = [{"s": 10.0, "rel_dev": 1e-3}, {"s": 100.0, "rel_dev": 1e-4},
                                        {"s": 1000.0, "rel_dev": 1e-5}]
    return {"method": "klt_five_point", "rows": rows, "validation": validation}


def h3(species_bytes):
    d = DESIGN["h3"]
    roots = {r["result"]["alpha"]: r["result"]["roots"][-1]["root"] for r in json.loads(species_bytes)["rows"]}
    lam = LAMBDA / MP
    rungs = []
    for label, mass in d["rungs"]:
        status = d["rejected_status"] if label in d["rejected_rungs"] else "ADMISSIBLE"
        rungs.append({"label": label, "mass_gev": mass, "units": {u: {"status": status} for u in d["units"]}})
    eik_rows = [{"alpha": a, "energy_over_mp": lam * math.sqrt(a), "two_delta": t}
                for a, t in ((100.0, .01), (1000.0, .2), (3000.0, .7), (5000.0, 1.2))]
    return {
        "wilson": {"values": {"g_2": "2", "f_2": "0", "g_3": "0", "beta": "0", "c_R2": "0", "c_hpsi": "0.54",
                              "c_R2F2": "0", "c_hh": "0", "c_4psi": "1"},
                   "klt": {"g0": "0.54", "g2": "0.2", "g3": "0.19", "c_eh": "1.9", "c_4psi": "0.96"}},
        "gate": {"gate_sha256": d["gate_sha256"], "bounds_sha256": d["bounds_sha256"], "acceptance": "AMD-01",
                 "rungs": rungs},
        "a13": {"horizons": [{"alpha": a, "root_gev": roots[a], "energy_over_mp": roots[a] * math.sqrt(a) / MP}
                             for a in d["a13_horizons"]],
                "ceiling_gev": d["a13_ceiling_gev"], "lambda_sp_over_mp": lam,
                "eikonal": {"J": 2, "mass_over_mp": lam, "rows": eik_rows, "boundary_alpha": 4000.0,
                            "boundary_energy_over_mp": lam * math.sqrt(4000.0)},
                "classification": "perturbative_species_bound"},
    }


def packet(species_bytes):
    h1 = DESIGN["h1"]
    areas = h1["areas"]
    return {
        "h1": {
            "rotation": rotation_rows(),
            "dense": [{"A": a, "compared": 12, "skipped": 0, "errors": [1e-15] * 12,
                       "matrix_dims": [16] * 12, "max_error": 1e-15} for a in h1["dense_areas"]],
            "counting": [{"W": w, "c_log": -1.5, "rows": [
                {"A": a, "actual": a, "uv_edge": 10., "staircase_abs": .1} for a in areas
            ]} for w in (292, 411)],
            "page": page_rows(),
            "cavity": {"gsl": .2, "ssa": .03, "relative_entropy": .2, "kms_error": 1e-14},
            "theorem_a": {"uv_edge": 193.4},
        },
        "h2": {"four": four_point(), "five": five_point(), "regge": regge()},
        "h3": h3(species_bytes),
        "scale": {"M_SMG": 3.29e15, "W": 411, "g_uv": 186, "canonical": LAMBDA, "prior": PRIOR,
                  "shift_relative": (PRIOR - LAMBDA) / LAMBDA, "alpha": 1000.5,
                  "high_alpha_ceiling": DESIGN["h3"]["a13_ceiling_gev"],
                  "cell_area": {k: v for k, v in h1["cell_area"].items()},
                  "A_min": {str(w): 4 * math.pi * 8 * math.pi * (MP / LAMBDA) ** 2 * w / 411 for w in (292, 411)}},
    }


def encode(data):
    payload = json.dumps(data, allow_nan=False, sort_keys=True).encode()
    admission = {"host": "spark-0808", "arch": "aarch64", "mem_available_KiB": 8 * 1024 ** 2,
                 "workers": 3, "paid_usd": 0, "openblas_num_threads": 2, "omp_num_threads": 2,
                 "runId": "aaaaaaaa-aaaa-aaaa-aaaa-aaaaaaaaaaaa", "commit": "a" * 40,
                 "runner_exp_ref": "synthetic"}
    completion = dict(admission, rss_peak_KiB=1000, wall_s=1., chunks=1, bytes=len(payload),
                      sha256=digest(payload))
    transport = b"\n".join((b"R3_ADMITTED " + json.dumps(admission).encode(),
                            b"R3_DATA 0 " + base64.b64encode(zlib.compress(payload)),
                            b"R3_LEDGER " + json.dumps(completion).encode())) + b"\n"
    ledger = dict(completion, transport_sha256=digest(transport), archive_gzip_bytes=70_000,
                  expId="bbbbbbbb-bbbb-bbbb-bbbb-bbbbbbbbbbbb")
    return payload, ledger, transport


def run(data, card, species):
    return evaluate(*encode(data), card, species)


def walk(data, path):
    at = data
    for key in path[:-1]:
        at = at[key]
    return at, path[-1]


def test_complete_synthetic_fixture(card, species):
    decision = run(packet(species), card, species)
    assert decision["verdict"] == VERIFIED, decision
    assert decision["obstructions"] == []


@pytest.mark.parametrize("path", [
    ("h1", "rotation", 3),
    ("h1", "dense", 1),
    ("h1", "page", 2),
    ("h2", "four", "fixed", 2, "blocks", 4),
    ("h2", "four", "fixed", 4),
    ("h2", "four", "smeared", 3),
    ("h2", "four", "smeared", 6, "blocks", 0),
    ("h2", "five", "checks", "bms_double_soft"),
    ("h2", "five", "checks", "soft_low", "hh_g_psipsi"),
    ("h2", "five", "checks", "ward_u1", "hhh_gg", "smeared"),
    ("h2", "regge", "rows", 5),
    ("h2", "regge", "validation", "hhh_gg"),
    ("h3", "gate", "rungs", 1, "units", "physical_GeV"),
    ("h3", "a13", "horizons", 2),
    ("h3", "wilson", "values", "c_R2"),
])
def test_skipped_checks_fail_closed(card, species, path):
    data = packet(species)
    at, key = walk(data, path)
    del at[key]
    assert run(data, card, species)["verdict"] == INVALID


@pytest.mark.parametrize(("path", "value"), [
    (("h1", "dense", 0, "skipped"), 1),
    (("h1", "dense", 1, "errors"), [0.0] * 12),
    (("h1", "rotation", 4, "dps"), 15),
    (("h1", "rotation", 4, "p"), 1),
    (("h2", "five", "checks", "collinear", "hhhhh", "fixed"), [1e-14] * 3),
    (("h2", "five", "points"), 4),
    (("h2", "regge", "rows", 0, "local_slopes"), [1.3, 1.3]),
    (("h2", "regge", "rows", 3, "t"), [-0.01, -0.0015]),
    (("h2", "four", "contour"), [1e-12] * 4),
])
def test_incomplete_measurements_fail_closed(card, species, path, value):
    data = packet(species)
    at, key = walk(data, path)
    at[key] = value
    assert run(data, card, species)["verdict"] == INVALID


@pytest.mark.parametrize("mutation", ["payload", "transport", "sha256", "transport_sha256", "card", "species",
                                      "skip_chunk", "duplicate_key", "nan", "host", "rss"])
def test_unverified_checksums_fail_closed(card, species, mutation):
    payload, ledger, transport = encode(packet(species))
    if mutation == "payload":
        payload += b" "
    elif mutation == "transport":
        transport += b" "
    elif mutation in ("sha256", "transport_sha256"):
        del ledger[mutation]
    elif mutation == "skip_chunk":
        transport = b"\n".join(line for line in transport.splitlines() if not line.startswith(b"R3_DATA"))
        ledger["transport_sha256"] = digest(transport)
    elif mutation == "card":
        card += b" "
    elif mutation == "species":
        species += b" "
    elif mutation == "host":
        ledger["host"] = "spark-5da5"
    elif mutation == "rss":
        ledger["rss_peak_KiB"] = 2_500_000_000 // 1024
    else:
        text = payload.decode()
        bad = text.replace('"gram_defect": 1e-14', '"gram_defect": 1e-14, "gram_defect": 0.0') \
            if mutation == "duplicate_key" else text.replace('"gram_defect": 1e-14', '"gram_defect": NaN')
        assert bad != text
        payload, ledger, transport = rebuild(bad.encode())
    assert evaluate(payload, ledger, transport, card, species)["verdict"] == INVALID


def rebuild(payload):
    admission = {"host": "spark-0808", "arch": "aarch64", "mem_available_KiB": 8 * 1024 ** 2,
                 "workers": 3, "paid_usd": 0, "openblas_num_threads": 2, "omp_num_threads": 2,
                 "runId": "aaaaaaaa-aaaa-aaaa-aaaa-aaaaaaaaaaaa", "commit": "a" * 40, "runner_exp_ref": "synthetic"}
    completion = dict(admission, rss_peak_KiB=1000, wall_s=1., chunks=1, bytes=len(payload), sha256=digest(payload))
    transport = b"\n".join((b"R3_ADMITTED " + json.dumps(admission).encode(),
                            b"R3_DATA 0 " + base64.b64encode(zlib.compress(payload)),
                            b"R3_LEDGER " + json.dumps(completion).encode())) + b"\n"
    ledger = dict(completion, transport_sha256=digest(transport), archive_gzip_bytes=70_000,
                  expId="bbbbbbbb-bbbb-bbbb-bbbb-bbbbbbbbbbbb")
    return payload, ledger, transport


def negative_exact(block):
    q = [[Fraction(1, 4), Fraction(1, 2)], [Fraction(1, 2), Fraction(1, 20)]]
    block["exact"] = [[f"{v.numerator}/{v.denominator}" for v in r] for r in q]
    block["matrix"] = [[block["scale"][i] * block["scale"][k] * float(q[i][k]) for k in range(2)] for i in range(2)]


def test_negative_coupled_block_is_obstructed(card, species):
    data = packet(species)
    negative_exact(data["h2"]["four"]["fixed"][2]["blocks"][1])
    decision = run(data, card, species)
    assert decision["verdict"] == OBSTRUCTED and "coupled_fixed" in decision["obstructions"]


def test_negative_float_block_without_certificate_is_invalid(card, species):
    data = packet(species)
    block = data["h2"]["four"]["fixed"][3]["blocks"][5]
    block["matrix"][0][1] = block["matrix"][1][0] = 10.0
    assert run(data, card, species)["verdict"] == INVALID


def test_negative_smeared_block_is_obstructed(card, species):
    data = packet(species)
    block = data["h2"]["four"]["smeared"][4]["blocks"][5]
    block["matrix"][0][1] = block["matrix"][1][0] = 5.0
    decision = run(data, card, species)
    assert decision["verdict"] == OBSTRUCTED and "coupled_smeared" in decision["obstructions"]


def test_klt_determinant_must_match_certificate(card, species):
    data = packet(species)
    data["h2"]["four"]["klt_det_n1_J3"] = [1, 90]
    assert run(data, card, species)["verdict"] == INVALID


def test_support_beyond_leading_spin_is_invalid(card, species):
    data = packet(species)
    block = data["h2"]["four"]["fixed"][0]["blocks"][4]
    block["exact"][0][0] = "1/1000"
    block["matrix"][0][0] = 1e-3
    assert run(data, card, species)["verdict"] == INVALID


@pytest.mark.parametrize("index", [0, 3, 12])
def test_unresummable_regge_overshoot_is_obstructed(card, species, index):
    data = packet(species)
    row = data["h2"]["regge"]["rows"][index]
    row["local_slopes"] = [1.9, 2.0, 2.01]
    row["alpha"] = 2.01
    decision = run(data, card, species)
    assert decision["verdict"] == OBSTRUCTED and "regge_no_overshoot" in decision["obstructions"]


@pytest.mark.parametrize(("key", "value"), [("alpha", 1.5), ("predicted", 1.9), ("T_max", 1.0), ("method", "tachyon")])
def test_inconsistent_regge_record_is_invalid(card, species, key, value):
    data = packet(species)
    target = data["h2"]["regge"] if key == "method" else data["h2"]["regge"]["rows"][6]
    target[key] = value
    assert run(data, card, species)["verdict"] == INVALID


def test_regge_without_forward_approach_is_partial(card, species):
    data = packet(species)
    for row in data["h2"]["regge"]["rows"]:
        if row["sector"] == "hhhhh" and row["form"] == "fixed" and row["t"][0] == -.002:
            row["local_slopes"] = [1.985] * 3
            row["alpha"] = 1.985
    decision = run(data, card, species)
    assert decision["verdict"] == PARTIAL and decision["flags"]["regge"] is False


@pytest.mark.parametrize("value", [1e-6, 1e20, -1e-15])
def test_contour_mismatch_is_invalid(card, species, value):
    data = packet(species)
    data["h2"]["four"]["contour"][3] = value
    assert run(data, card, species)["verdict"] == INVALID


@pytest.mark.parametrize("path", [
    ("scale", "canonical"), ("scale", "A_min"), ("scale", "M_SMG"), ("scale", "cell_area"), ("scale", "prior"),
    ("scale", "high_alpha_ceiling"), ("h3", "a13", "ceiling_gev"), ("h3", "a13", "lambda_sp_over_mp"),
    ("h3", "gate", "gate_sha256"),
])
def test_deleted_scale_anchor_is_invalid(card, species, path):
    data = packet(species)
    at, key = walk(data, path)
    del at[key]
    assert run(data, card, species)["verdict"] == INVALID


@pytest.mark.parametrize(("path", "value"), [
    (("scale", "canonical"), 4.012193641e16),
    (("scale", "prior"), LAMBDA),
    (("scale", "high_alpha_ceiling"), 1.0492224e16),
    (("h3", "a13", "horizons", 6, "root_gev"), 1.0492224237219271e16),
    (("h3", "a13", "classification"), "eikonal_artifact"),
    (("h3", "gate", "bounds_sha256"), "0" * 64),
    (("h3", "gate", "rungs", 3, "units", "dimensionless_M", "status"), "ADMISSIBLE"),
    (("h1", "page", 1, "level_k"), 5),
    (("h1", "page", 0, "level_k"), 4),
])
def test_moved_anchor_is_invalid(card, species, path, value):
    data = packet(species)
    at, key = walk(data, path)
    at[key] = value
    assert run(data, card, species)["verdict"] == INVALID


@pytest.mark.parametrize("profile", ["constant", "order_one", "slow"])
@pytest.mark.parametrize("key", ["adapted_intertwiner_defect", "comm_defect"])
def test_non_convergent_defects_are_obstructed(card, species, profile, key):
    data = packet(species)
    for row in data["h1"]["rotation"]:
        p = row["p"]
        row[key] = {"constant": 0.1894687, "order_one": 0.617 / p, "slow": 3.1 / p ** 1.5}[profile]
    decision = run(data, card, species)
    flag = "h1_intertwiner" if key.startswith("adapted") else "h1_commutator"
    assert decision["verdict"] == OBSTRUCTED and flag in decision["obstructions"]


def test_area_scaled_defect_must_beat_fixed_level_control(card, species):
    data = packet(species)
    data["h1"]["rotation"][-1]["adapted_intertwiner_defect"] = 1e-9
    data["h1"]["rotation"][-2]["adapted_intertwiner_defect"] = 4e-9
    assert run(data, card, species)["verdict"] == OBSTRUCTED


@pytest.mark.parametrize(("path", "value", "flag"), [
    (("h1", "rotation", 13, "k4_comm_defect"), 0.267949194, "h1_k4_control"),
    (("h1", "rotation", 0, "k4_adapted_intertwiner_defect"), 0.05, "h1_k4_control"),
    (("h1", "rotation", 7, "cg_intertwiner_defect"), 1.0, "h1_cg_and_leakage"),
    (("h1", "page", 3, "full", 4), 2.1, "page_control"),
    (("h1", "dense", 0, "max_error"), 1e-14, None),
    (("h2", "four", "legacy", "det_n1_J3"), [1, 72], "legacy_control"),
    (("h2", "four", "legacy", "minima", 1, 1), 0.01, "legacy_control"),
    (("h2", "four", "gram_defect"), 1e-6, "factorization"),
    (("h2", "five", "checks", "ward_diffeo", "hh_g_psipsi", "smeared", 2), 1e-9, "ward_diffeo"),
    (("h2", "five", "checks", "soft_low", "hhh_gg", "fixed", 0), 1e-3, "soft_low"),
    (("h2", "five", "checks", "bms_double_soft", "hhhhh", "fixed", 7), 1e-3, "bms_double_soft"),
    (("h3", "wilson", "values", "c_hh"), "0.12", "wilson"),
    (("h3", "gate", "rungs", 1, "units", "physical_GeV", "status"), "REJECT_COUPLED_SDP", "amd01"),
])
def test_failed_secondary_measurement_is_partial(card, species, path, value, flag):
    data = packet(species)
    at, key = walk(data, path)
    if path == ("h1", "dense", 0, "max_error"):
        data["h1"]["dense"][0]["errors"][0] = value
    at[key] = value
    decision = run(data, card, species)
    assert decision["verdict"] == PARTIAL, decision
    assert decision["flags"][flag or "dense"] is False


def test_amd01_rejection_in_both_units_is_partial(card, species):
    data = packet(species)
    for unit in DESIGN["h3"]["units"]:
        data["h3"]["gate"]["rungs"][1]["units"][unit]["status"] = "REJECT_SINGLE_CHANNEL"
    decision = run(data, card, species)
    assert decision["verdict"] == PARTIAL and decision["flags"]["amd01"] is False


def test_unbracketed_eikonal_boundary_is_partial(card, species):
    data = packet(species)
    eik = data["h3"]["a13"]["eikonal"]
    eik["rows"][-1]["two_delta"] = 0.9
    eik["boundary_alpha"] = None
    eik["boundary_energy_over_mp"] = None
    data["h3"]["a13"]["classification"] = "unbracketed"
    decision = run(data, card, species)
    assert decision["verdict"] == PARTIAL and decision["flags"]["a13"] is False


def test_threshold_above_ceiling_energy_is_partial(card, species):
    data = packet(species)
    eik = data["h3"]["a13"]["eikonal"]
    eik["rows"] = [{"alpha": a, "energy_over_mp": eik["mass_over_mp"] * math.sqrt(a), "two_delta": t}
                   for a, t in ((.05, .2), (.1, .5), (.2, .8), (.4, 1.5))]
    eik["boundary_alpha"] = .3
    eik["boundary_energy_over_mp"] = eik["mass_over_mp"] * math.sqrt(.3)
    data["h3"]["a13"]["classification"] = "eikonal_artifact"
    decision = run(data, card, species)
    assert decision["verdict"] == PARTIAL and decision["flags"]["a13"] is False


def test_labels_are_frozen():
    assert DESIGN["labels"] == ["HORIZON_5PT_R3_VERIFIED", "PARTIAL_HORIZON_5PT_R3",
                                "OBSTRUCTED_HORIZON_5PT_R3", "INVALID_FAIL_CLOSED"]
