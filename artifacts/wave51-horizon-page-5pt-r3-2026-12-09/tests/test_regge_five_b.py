"""Independent reference and reducer checks for the Regge daughter measurement."""
import json
import math
from pathlib import Path
import sys

import pytest

LANE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(LANE))

import regge_five_b as regge
from verdict import DESIGN, regge_flags


def test_daughters_approach_exact_klt():
    checks, _ = regge.validation_point(200., *regge.TRANSFERS[0], ((1, 1),), kind="beam")
    for sector, point in checks.items():
        assert point["rel_dev"] < 1e-3, sector
        errors = point["rel_dev_by_order"]
        assert errors[2] < errors[0], sector
        assert errors[4] < errors[2], sector
        assert errors[6] < errors[4], sector


def test_reducer_accepts_record_structure():
    path = LANE / "results" / "spark_payload.json"
    if not path.exists():
        pytest.skip("results/spark_payload.json not harvested yet")
    raw = path.read_text()
    payload = json.loads(raw)
    assert raw == json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    evidence = payload["h2"]["regge"]
    assert set(evidence) == {"method", "rows", "validation", "diagnostics"}
    flags = regge_flags(evidence)
    assert set(flags) == {"regge_no_overshoot", "regge"}
    assert all(type(flag) is bool for flag in flags.values())
    design = DESIGN["h2"]["regge"]
    assert len(evidence["rows"]) == len(design["sectors"])*len(design["forms"])*4
    for row in evidence["rows"]:
        assert row["graviton_exchange"] is True
        assert row["alpha"] == row["local_slopes"][-1]
        assert math.isclose(math.log10(row["s_grid"][-1]/row["s_grid"][0]), 2.0)
        entries = evidence["validation"][row["sector"]][row["form"]]
        assert all(set(point) == {"s", "rel_dev"} for point in entries)
    # The production-width repeat of each prescription row is the production measurement itself.
    checks = evidence["diagnostics"]["prescription_checks"]
    alphas = {(r["form"], tuple(r["t"]), r["sector"]): r["alpha"] for r in evidence["rows"]}
    repeats = [c for c in checks["final_slopes"] if c["width"] == checks["production_width"]]
    assert len(repeats) == 4
    for c in repeats:
        for sector, value in c["alpha"].items():
            assert value == alphas[(c["form"], tuple(c["t"]), sector)]


def test_point_replay_is_deterministic():
    t1, t2 = regge.TRANSFERS[-1]
    S = regge.production_grid(t1, t2, "smeared")[-1]
    tensions = regge.rule(8, "upper")
    first = regge.series(S, t1, t2, tensions)
    second = regge.series(S, t1, t2, tensions)
    assert first == second
    all_high_precision = regge.series(S, t1, t2, tensions, precise=True)
    for sector in regge.SECTORS:
        mixed = sum(first[sector])
        reference = sum(all_high_precision[sector])
        assert abs(mixed/reference - 1) < 1e-10
