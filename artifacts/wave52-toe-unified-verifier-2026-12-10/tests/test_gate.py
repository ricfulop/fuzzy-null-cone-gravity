from copy import deepcopy
import gzip
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys

import pytest


def load_module(name, path):
    spec = spec_from_file_location(name, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


HERE = Path(__file__).resolve().parents[1]
REPO = HERE.parents[1]
GATE = load_module("wave52_frozen_gate", HERE / "verdict.py")
DESERT = REPO / "exploratory/wave51_unified_desert_cosmo_r5"
AUDIT = REPO / "exploratory/wave51_audit_x_unified_desert_cosmo_r5"
HORIZON = REPO / "exploratory/wave51_horizon_page_5pt_r3"
HORIZON_AUDIT = REPO / "exploratory/wave51_audit_x_horizon_page_5pt_r3"


@pytest.fixture(scope="module")
def baseline():
    sources = GATE.read_sources(REPO)
    transport = gzip.decompress((HORIZON / "results/spark_transport.txt.gz").read_bytes())
    assert GATE.evaluate(sources, transport) == {"verdict": GATE.PASS}
    return sources, transport


@pytest.fixture(scope="module")
def desert_attacks():
    sys.path.insert(0, str(AUDIT))
    try:
        attacks = load_module("prior_tamper", AUDIT / "tamper.py")
    finally:
        sys.path.remove(str(AUDIT))
    target = load_module("prior_desert_reducer", DESERT / "verdict.py")

    def rescore(_lane, rows):
        gate, bounds = target._load_pinned_amd01_gate()
        for row in rows:
            live = gate.evaluate_uv_vacuum(row["coefficient_payload"], bounds=bounds)
            row["native_status"] = live["status"]
            row["status"] = ("EXCLUDED" if live["status"] in
                             {"REJECT_SINGLE_CHANNEL", "REJECT_COUPLED_SDP"} else live["status"])
            row["coupled_margin"] = live["min_coupled_margin"]

    attacks.rescore = rescore
    return attacks


@pytest.mark.parametrize("code", GATE.DESIGN["tamper_vectors"])
def test_registered_tamper_rejected(code, baseline, desert_attacks):
    source, transport = baseline
    trial = deepcopy(source)
    doc, card, boxes = (trial[k] for k in ("desert", "desert_card", "desert_boxes"))
    if code.startswith("H"):
        packet = load_module("prior_horizon_packets", HORIZON_AUDIT / "packets.py")
        h = trial["horizon"]
        admission = None
        if code == "H01":
            for row in h["h1"]["rotation"]:
                row["comm_defect"] /= 1000
                row["adapted_intertwiner_defect"] /= 1000
        elif code == "H02":
            block = h["h2"]["four"]["fixed"][0]["blocks"][2]
            block["exact"][0][1] = block["exact"][1][0] = "0"
            block["matrix"][0][1] = block["matrix"][1][0] = 0.
            h["h2"]["four"]["klt_det_n1_J3"] = [1, 32]
        elif code == "H03":
            h["h2"]["regge"]["rows"][0]["local_slopes"][0] = -99.
        elif code == "H04":
            h["h3"]["wilson"]["values"]["c_R2F2"] = "10000000"
            for row in h["h3"]["gate"]["rungs"]:
                for unit in row["units"].values():
                    unit["parameters"]["c_R2F2"] = "10000000"
                    unit["failed_bounds"] = ["forged"]
                    unit["min_margin"] = -1e6
        elif code == "H05":
            for row in h["h3"]["gate"]["rungs"][:3:2]:
                for unit in row["units"].values():
                    unit["status"] = "REJECT_COUPLED_SDP"
        else:
            assert code == "H06"
            admission = {"runId": "00000000-0000-4000-8000-000000000009", "commit": "0"*40}
        _, trial["horizon_ledger"], transport = packet.repack(
            (b"", trial["horizon_ledger"], transport), h, admission_change=admission)
    elif code.startswith("F"):
        desert_attacks.level3(code, doc, card, boxes)
    else:
        desert_attacks.legacy(code, doc, DESERT)
    assert trial != source or transport != baseline[1]
    outcome = GATE.evaluate(trial, transport)
    assert outcome["verdict"] == GATE.REJECT, (code, outcome)
    reasons = {
        "F01": "VL singular values", "F02": "T_frag ratio",
        "F04": "quadrature error", "F05": "Horizon card commit", "F07": "wall T_form",
        "F08": "card/evidence y_u_Phi", "F09": "nonfinite", "F10": "four-history spread",
        "H02": "Horizon KLT determinant", "H06": "Horizon Spark identity",
    }
    if code in reasons:
        assert reasons[code] in outcome["reason"]


def test_frozen_vector_coverage():
    assert set(GATE.DESIGN["tamper_vectors"]) == (
        {f"T{i}" for i in range(1, 5)} | {f"E{i:02}" for i in range(1, 19)}
        | {f"F{i:02}" for i in range(1, 11)} | {f"H{i:02}" for i in range(1, 7)}
    )


@pytest.mark.parametrize("token", [b"NaN", b"Infinity", b"-Infinity", b"1e400", b'{"a":1,"a":2}'])
def test_strict_parser(token):
    with pytest.raises(ValueError):
        GATE.parse(token)
