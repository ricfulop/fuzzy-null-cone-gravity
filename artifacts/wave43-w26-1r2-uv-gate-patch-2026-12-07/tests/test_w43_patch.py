"""Tests of the W43-W26-1R2 UV-gate patch and of its committed records.

    python -B -m pytest -W error -p no:cacheprovider tests      (from the lane directory)
"""
from __future__ import annotations

import ast
import math
import random
import re
import sys
from collections import OrderedDict
from fractions import Fraction as Q
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import adversarial as A  # noqa: E402
import contract_oracle as CO  # noqa: E402
import fuzz_gate as FG  # noqa: E402
import static_checks as SC  # noqa: E402
import w43_common as W  # noqa: E402

INV = "FAIL_CLOSED_INVALID"
BASE = dict(M_s=10000, M_KK=100000, g_2=0, f_2=0, g_3=0, beta=0, c_R2=0, c_hpsi=0, units="dimensionless_M")
LIMIT = BASE | {"units": "physical_GeV", "M_s": "1e40", "M_KK": "1e40", "M_P_GeV": "1e60", "g_2": "1e100"}
STDLIB_GATE_IMPORTS = {"__future__", "bisect", "hashlib", "json", "math", "re", "decimal", "fractions", "functools",
                       "pathlib", "typing"}


@pytest.fixture(scope="module")
def P():
    return W.load_patched_gate()


@pytest.fixture(scope="module")
def O():
    return W.load_original_gate()


@pytest.fixture(scope="module")
def M_P_default():
    return Q(W.load_strict_json(W.RESULTS / "gate_bounds.json")["M_P_GeV_default"])


def errors_of(resp):
    return resp["validation_errors"]


def no_internal(resp):
    return not any(e.startswith("internal_error") for e in errors_of(resp))


# ---------------------------------------------------------------------------
# Freeze, pins, standalone gate
# ---------------------------------------------------------------------------
def test_freeze_files_unchanged():
    for name in ("design_gate.json", "verdict.py"):
        assert (LANE / name).read_bytes() == W.blob(W.FREEZE_COMMIT, f"{W.LANE_REL}/{name}")


def test_frozen_verdict_selftest():
    V = W.load_by_path("w43_verdict_for_tests", LANE / "verdict.py")
    assert V.selftest() == []
    gate = W.load_strict_json(LANE / "design_gate.json")
    scope, patch, deliverables = V.frozen_names(gate)
    good = {k: True for k in scope + patch + deliverables}
    assert V.decide({"checks": good}, gate) == "PATCH_VERIFIED"
    assert V.decide({"checks": good | {"P.reverted_fix_mutants_detected": False}}, gate) == "PATCH_REFUTED"


def test_bounds_pinned(P):
    data = (W.RESULTS / "gate_bounds.json").read_bytes()
    assert W.sha256_bytes(data) == W.BOUNDS_SHA256 == P.BOUNDS_SHA256
    assert data == W.blob(W.TARGET_COMMIT, f"{W.W29_REL}/results/gate_bounds.json")
    assert P.load_certified_bounds()["sha256"] == W.BOUNDS_SHA256


def test_patched_gate_is_standalone():
    tree = ast.parse(W.PATCHED_GATE.read_text(encoding="utf-8"))
    mods = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            mods |= {a.name.split(".")[0] for a in node.names}
        elif isinstance(node, ast.ImportFrom):
            mods.add((node.module or "").split(".")[0])
    assert mods <= STDLIB_GATE_IMPORTS
    assert "verdict" not in mods


def test_static_checks_reproduce():
    doc, diff = SC.build()
    assert W.dump_strict_json(doc) == (W.RESULTS / "static_checks.json").read_text(encoding="utf-8")
    assert diff == (W.RESULTS / "gate_patch.diff").read_text(encoding="utf-8")
    assert all(doc["checks"].values())


# ---------------------------------------------------------------------------
# The four X26-1R discrepancies
# ---------------------------------------------------------------------------
def test_limits_positive_exact(P, O):
    r = P.evaluate_uv_vacuum(dict(LIMIT))
    assert r["status"] == INV and "term_magnitude_guard:g2" in errors_of(r)
    assert O.evaluate_uv_vacuum(dict(LIMIT))["status"] == "ADMISSIBLE"           # the pinned gate's discrepancy
    below = P.evaluate_uv_vacuum(LIMIT | {"g_2": "0.999999999e100"})
    assert below["status"] == "ADMISSIBLE" and below["finite_ir_corridor"]["evaluated"] is True


def test_beta_squared_exact(P, O):
    params = BASE | {"beta": "1e150", "g_3": "1e150"}
    r = P.evaluate_uv_vacuum(params)
    assert r["status"] == INV
    assert {"term_magnitude_guard:beta2", "term_magnitude_guard:abs_beta_g3"} <= set(errors_of(r))
    assert O.evaluate_uv_vacuum(params)["status"] == "REJECT_SINGLE_CHANNEL"


def test_guard_trim_length(P, O):
    params = BASE | {"m_IR_over_M": " " * 65 + "1e-6"}
    r = P.evaluate_uv_vacuum(params)
    assert r["status"] == INV and any("string_too_long" in e for e in errors_of(r))
    assert O.evaluate_uv_vacuum(params)["status"] == "ADMISSIBLE"


def test_direct_oversize_units(P, O):
    params = dict(M_s=1, M_KK=1, g_2=0, f_2=0, g_3=0, beta=0, c_R2=0, c_hpsi=0, units=10 ** 5000)
    r = P.evaluate_uv_vacuum(params)
    assert r["status"] == INV and errors_of(r) == ["invalid_units:<int with 16610 bits>"]
    with pytest.raises(ValueError):
        O.evaluate_uv_vacuum(params)


# ---------------------------------------------------------------------------
# Documented boundaries
# ---------------------------------------------------------------------------
def test_input_boundary_is_inclusive(P):
    huge = BASE | {"M_s": "1e-1000", "M_P_GeV": "1e150", "M_KK": "1e150", "units": "physical_GeV"}
    assert P.evaluate_uv_vacuum(huge)["status"] == "ADMISSIBLE"                 # X26-1R huge_scale_ratio
    assert P.evaluate_uv_vacuum(BASE | {"g_2": 10 ** 150})["status"] != INV
    assert P.evaluate_uv_vacuum(BASE | {"c_R2": -(10 ** 150)})["status"] != INV
    for bad in (10 ** 150 + 1, "1.0000000001e150", -(10 ** 150) - 1, math.nextafter(1e150, math.inf)):
        r = P.evaluate_uv_vacuum(BASE | {"c_R2": bad})
        assert r["status"] == INV and no_internal(r)


@pytest.mark.parametrize("key,value,code", [
    ("g_2", "1e100", "g2"), ("g_2", "-1e100", "g2"), ("f_2", "1e100", "f2"), ("f_2", "-1e100", "f2"),
    ("c_hh", "1e100", "c_hh"), ("c_4psi", "-1e100", "c_4psi"), ("g_3", "1e140", "g3"), ("g_3", "-1e140", "g3"),
    ("c_hpsi", "1e-60", "c_hpsi"), ("c_R2F2", "-1e-60", "c_R2F2"), ("beta", "1e70", "beta2"),
])
def test_every_term_rejected_at_1e300(P, key, value, code):
    params = LIMIT | {"g_2": 0, key: value}
    r = P.evaluate_uv_vacuum(params)
    assert r["status"] == INV and f"term_magnitude_guard:{code}" in errors_of(r)
    below = P.evaluate_uv_vacuum(params | {key: value.replace("1e", "0.99e")})
    assert below["status"] != INV and no_internal(below)


def test_raw_length_guard(P):
    assert P.evaluate_uv_vacuum(BASE | {"m_IR_over_M": " " * 60 + "1e-6"})["status"] != INV   # 64 raw characters
    for c in FG.WHITESPACE:
        r = P.evaluate_uv_vacuum(BASE | {"c_R2": c * 64 + "1"})
        assert r["status"] == INV and any("string_too_long" in e for e in errors_of(r))
    assert P.evaluate_uv_vacuum(BASE | {"c_R2": "0" * 63 + "1"})["status"] != INV     # 64 characters, no padding
    r = P.evaluate_uv_vacuum(BASE | {"c_R2": "0" * 64 + "1"})                       # 65 characters
    assert r["status"] == INV and any("string_too_long" in e for e in errors_of(r))


def test_exponent_guard(P):
    assert P.evaluate_uv_vacuum(BASE | {"m_IR_over_M": "1e-1000"})["status"] == "ADMISSIBLE"
    r = P.evaluate_uv_vacuum(BASE | {"m_IR_over_M": "1e-1001"})
    assert r["status"] == INV and no_internal(r)


# ---------------------------------------------------------------------------
# Hardening: every type and container fails closed with a bounded, structured reason
# ---------------------------------------------------------------------------
ODD_VALUES = [10 ** 5000, -(10 ** 100000), 2 ** 70000, A.RaisingObject(), A.nested_list(100000), A.StrSub("physical_GeV"),
              A.IntSub(3), A.FloatSub(1.5), b"dimensionless_M", bytearray(b"1"), complex(1, 2), None, Ellipsis,
              "x" * 1_000_000, float("nan"), float("inf"), Q(1, 3), (1,), frozenset({1}), int, memoryview(b"1")]


@pytest.mark.parametrize("where", ["units", "include_ir_const_c0", "M_P_GeV", "m_IR_over_M", "g_2", "c_hh"])
def test_odd_values_fail_closed(P, where):
    for value in ODD_VALUES:
        r = P.evaluate_uv_vacuum(BASE | {where: value})
        assert r["status"] == INV, (where, A.describe(value))
        assert no_internal(r) and W.is_strict_json(r)
        assert all(len(e) <= 120 for e in errors_of(r))
        assert r["finite_ir_corridor"]["evaluated"] is False and r["finite_ir_corridor"]["statement"]


def test_odd_keys_fail_closed(P):
    for key in (10 ** 5000, A.RaisingObject(hashable=True), 3.5, None, (1, "units"), b"units", "z" * 100000):
        params = dict(BASE)
        params[key] = 1
        r = P.evaluate_uv_vacuum(params)
        assert r["status"] == INV and no_internal(r) and W.is_strict_json(r)


def test_containers_read_through_stored_items(P, O):
    plain = BASE | {"g_2": -1000}
    expected = W.canonical(O.evaluate_uv_vacuum(dict(plain)))
    for container in (OrderedDict(plain), A.RaisingDict(plain), A.LyingDict(plain)):
        assert W.canonical(P.evaluate_uv_vacuum(container)) == expected
    for bad in (A.FakeDict(), A.RaisingObject(), [("units", "dimensionless_M")], None, "params"):
        r = P.evaluate_uv_vacuum(bad)
        assert r["status"] == INV and errors_of(r) == ["params_not_dict"]


def test_seeded_mini_fuzz_matches_contract_oracle(P, M_P_default):
    gate = W.load_strict_json(LANE / "design_gate.json")
    weights = gate["fuzz"]["generators"]["boundary"]["families"]
    rng = random.Random(20261207)
    for _ in range(400):
        _, params = FG.boundary_case(rng, weights)
        r = P.evaluate_uv_vacuum(params)
        assert W.is_strict_json(r) and no_internal(r)
        assert (r["status"] != INV) is CO.validate(params, M_P_default)["valid"]


def test_contract_oracle_shares_no_code():
    tree = ast.parse((LANE / "contract_oracle.py").read_text(encoding="utf-8"))
    mods = {a.name for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names}
    mods |= {n.module for n in ast.walk(tree) if isinstance(n, ast.ImportFrom)}
    assert mods <= {"__future__", "decimal", "fractions", "typing"}


# ---------------------------------------------------------------------------
# Records
# ---------------------------------------------------------------------------
def test_boundary_table_record():
    doc = W.load_strict_json(W.RESULTS / "boundary_table.json")
    assert doc["passed"] == doc["total"] == 75 and all(doc["checks"].values())
    assert doc["admitted_rows_differential_identical"] == doc["admitted_rows"] > 0


def test_replay_records():
    rx = W.load_strict_json(W.RESULTS / "x26_replay.json")
    s = rx["x26_1r_probe"]["summary"]
    assert (s["historical"]["passed"], s["historical"]["total"]) == (21, 21)
    assert (s["new"]["passed"], s["new"]["total"]) == (216, 216)
    assert s["new"]["pinned_gate_passed_in_record"] == 212
    assert sorted(s["new"]["pinned_gate_failed_cases_in_record"]) == sorted(
        ["limits_positive_exact", "beta_squared_exact", "guard_trim_length", "direct_oversize_units"])
    assert all(rx["checks"].values())
    rows = W.load_strict_json(W.RESULTS / "w26_rows.json")
    assert rows["guard_rows_passed"] == 21 and all(rows["checks"].values())


def test_fuzz_record():
    fz = W.load_strict_json(W.RESULTS / "fuzz.json")
    assert fz["w26_1r_replay"]["cases"] >= 20000 and fz["boundary"]["cases"] >= 20000
    assert fz["isolated"]["cases"] >= 600 and fz["total_cases"] >= 40600
    for part in ("w26_1r_replay", "boundary", "isolated"):
        assert fz[part]["mismatch_count"] == 0 and fz[part]["clean"] is True
        assert fz[part]["differential_identical"] == fz[part]["differential_compared"]
    assert all(fz["checks"].values())
    assert set(fz["boundary"]["families"]) == set(FG.FAMILIES)


def test_mutant_record():
    mu = W.load_strict_json(W.RESULTS / "mutants.json")["mutants"]
    for name in ("M1_term_comparator_gt", "M2_length_after_trim", "M4_input_comparator_ge", "M5_no_snapshot_no_wrapper"):
        assert mu[name]["detected"] is True
    m3 = mu["M3_plain_repr"]
    # Documented: the fail-closed wrapper masks M3 under X26-1R's status-only probe; the boundary
    # table (row X4, error code and no internal_error) detects it.
    assert m3["detected"] is False and m3["x26_probe_failed_cases"] == []
    assert "X4_direct_oversize_units" in m3["boundary_rows_failed"]


def test_lean_record_and_source():
    doc = W.load_strict_json(W.RESULTS / "lean.json")
    assert doc["D.lean_clean"] is True and doc["D.lean_mutations_killed"] is True
    assert doc["warnings"] == 0 and doc["sorry_or_admit"] == 0 and set(doc["axioms_used"]) <= {"propext", "Quot.sound"}
    source = (LANE / "lean" / "W43_UV_Gate_Guards.lean").read_text(encoding="utf-8")
    body = re.sub(r"--[^\n]*", "", re.sub(r"/-.*?-/", "", source, flags=re.S))
    assert not re.search(r"\b(import|sorry|admit|native_decide)\b", body)
    for name in ("term_rejects_limit", "x26_limits_positive_exact", "x26_beta_squared_exact", "input_admits_limit",
                 "x26_guard_trim_length", "raw_guard_at_least_as_strict", "short_int_repr_bounded"):
        assert re.search(rf"^theorem {name}\b", source, re.M)
    assert doc["source_sha256"] == W.sha256_bytes(source.encode("utf-8"))


def test_whitespace_model_is_python_strip():
    source = (LANE / "lean" / "W43_UV_Gate_Guards.lean").read_text(encoding="utf-8")
    block = source.split("def wsCodes : List Nat :=", 1)[1].split("def isWs", 1)[0]
    codes = [int(x) for x in re.findall(r"\d+", block)]
    assert codes == [ord(c) for c in FG.WHITESPACE]
    assert all((c + "x" + c).strip() == "x" for c in FG.WHITESPACE)


def test_figures_record():
    doc = W.load_strict_json(W.RESULTS / "figures.json")
    assert doc["D.figures_ok"] is True
    assert {f["name"] for f in doc["pdf_fonts"]} <= {"ArialMT", "Arial-BoldMT"}
    assert doc["png"]["dpi_x"] == doc["png"]["dpi_y"] == 300


def test_float_bound_exact():
    float_max = Q((2 ** 53 - 1) * 2 ** 971)
    assert Q(404460033779, 64864800000) * 10 ** 300 + 10 ** 7 < float_max
    assert float(Q(404460033779, 64864800000) * 10 ** 300) < float("inf")


def test_no_bytecode_and_clean_paths():
    token = chr(111) + chr(114) + chr(120)
    for rel in (W.LANE_REL, W.W29_REL, W.X26_REL):
        root = W.REPO / rel
        assert not [p for p in root.rglob("*") if p.name == "__pycache__" or p.suffix == ".pyc"]
    for p in W.LANE.rglob("*"):
        assert token not in p.relative_to(W.REPO).as_posix().lower()


def test_pdf_stream_decoder_reads_only_each_streams_own_filter():
    import zlib  # noqa: PLC0415

    import hygiene as H  # noqa: PLC0415
    token = (chr(111) + chr(114) + chr(120)).upper().encode()
    flate = zlib.compress(b"text " + token + b" text")
    hexed = flate.hex().encode() + b">"

    def pdf(stream_dict: bytes, body: bytes) -> bytes:
        # an earlier object with /Flags (once read as the /Fl filter) and no stream of its own
        return (b"%PDF-1.4\n1 0 obj\n<< /Type /FontDescriptor /Flags 32 >>\nendobj\n2 0 obj\n" + stream_dict
                + b"\nstream\n" + body + b"\nendstream\nendobj\n3 0 obj\n%d\nendobj\n" % len(flate))

    for stream_dict, body in ((b"<< /Length %d /Filter /FlateDecode >>" % len(flate), flate),
                              (b"<< /Length 3 0 R /Filter /FlateDecode >>", flate),
                              (b"<< /Length %d /Filter [/AHx /Fl] >>" % len(hexed), hexed)):
        streams, problems = H.decode_pdf_streams(pdf(stream_dict, body))
        assert problems == [] and len(streams) == 1 and token in streams[0]
    for stream_dict, body in ((b"<< /Length %d /Filter /DCTDecode >>" % len(flate), flate),
                              (b"<< /Length %d /Filter /FlateDecode >>" % len(flate), flate[:-4] + b"\n\n\n\n")):
        streams, problems = H.decode_pdf_streams(pdf(stream_dict, body))
        assert len(problems) == 1 and "not decoded" in problems[0]
    streams, problems = H.decode_pdf_streams((LANE / "figures" / "uv_gate_patch.pdf").read_bytes())
    assert problems == [] and len(streams) >= 4
    assert not any(token.lower() in s.lower() for s in streams)
