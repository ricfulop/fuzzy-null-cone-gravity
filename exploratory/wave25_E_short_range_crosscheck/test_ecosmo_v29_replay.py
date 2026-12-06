"""Pins for the E-cosmo v2.9 parity replay that swift-voxel #3327 cites (116/116), at the AMD-08 ship (9e75dfed).

The gates are design_gate_v2_8.json and design_gate_v2_9.json at 445f7f7e. The replay is reproduce's
_replay_ecosmo_v2_parity at 9e75dfed, loaded through this lane's probe module, so the probe pinned to 2b51d60f is not
changed. The file pins the gate bytes, the 116/116 count, v2.8/v2.9 output equality, the seven gate sections the replay
reads, the radicand lemma for the three T33 edges, and the 41-place neighbours of those edges. One strict xfail records
the gap that the replay reads no v2.9 boundary entry. Read-only; no runs, no spend.
"""

from __future__ import annotations

import ast
import decimal
import hashlib
import importlib.util
import subprocess
import sys
import types
from decimal import ROUND_FLOOR, Decimal
from fractions import Fraction
from math import isqrt
from pathlib import Path

import pytest

LANE = Path(__file__).resolve().parent
PROBE_PATH = LANE / "verify_amd07_d29_b2_intake.py"
SHIP = "9e75dfed"
MATRIX_DIR = "exploratory/wave25_E_link4_inverse_filter_matrix"
GATE_COMMIT = "445f7f7e"
GATE_DIR = "exploratory/wave25_E_cosmo_numass"
V28_GATE = "design_gate_v2_8.json"
V29_GATE = "design_gate_v2_9.json"
GATE_SHA256 = {
    V28_GATE: "befaacb76bb10dc9447afd39eb4b95f696d9d2ae6241f85c35604986b3556d27",
    V29_GATE: "b0451d7e6d19b637c3ad623e7aff8e8bd3e7d59be6cafd5bc76bf18dcabbb730",
}
V28_BLOB_AT_2E34D2BF = "bd04a44dcdfe27c09abd8afd2cdc2913e90a8150"
REPLAY_SECTIONS = {
    "thresholds", "sources", "derived_expected", "rows",
    "box_fixtures", "interval_fixtures", "subregion_probes",
}
T33_IDS = ["S_min(IO, 0.0225)", "S_max(NO, 0.022)", "S_max(IO, 0.0225)"]
# Each T33 edge's 41-place neighbours (floor, and floor + 1e-41), with the verdict the ship's evaluator gives below and
# above the edge.
T33_NEIGHBOURS = {
    "S_min(IO, 0.0225)": (
        "0.12995900992914688563471527454828623050804",
        "0.12995900992914688563471527454828623050805",
        "FAIL_OSC",
        "SURVIVES_OSC_LCDM",
    ),
    "S_max(NO, 0.022)": (
        "0.10109455007006113415229860384593750575124",
        "0.10109455007006113415229860384593750575125",
        "UNRESOLVED_CONVENTION",
        "FAIL_OSC",
    ),
    "S_max(IO, 0.0225)": (
        "0.13238268015977133671650829569276814529922",
        "0.13238268015977133671650829569276814529923",
        "SURVIVES_OSC_LCDM",
        "FAIL_OSC",
    ),
}


def git_show(commit: str, path: str) -> bytes:
    return subprocess.check_output(["git", "-C", str(LANE), "show", f"{commit}:{path}"])


def gate_bytes(name: str) -> bytes:
    return git_show(GATE_COMMIT, f"{GATE_DIR}/{name}")


def is_rational_square(q: Fraction) -> bool:
    n, d = q.numerator, q.denominator
    return isqrt(n) ** 2 == n and isqrt(d) ** 2 == d


def sign_root_sum_minus(p: Fraction, q: Fraction, t: Fraction) -> int:
    """Exact sign of sqrt(p) + sqrt(q) - t, for rationals p, q >= 0 and t."""
    if t < 0:
        return 1
    r = t * t - p - q
    if r < 0:
        return 1
    lhs, rhs = 4 * p * q, r * r
    return (lhs > rhs) - (lhs < rhs)


def replay_reads(commit: str = SHIP) -> tuple[set, int]:
    """Gate keys that _replay_ecosmo_v2_parity subscripts, and bare uses of the gate that are not a subscript."""
    tree = ast.parse(git_show(commit, f"{MATRIX_DIR}/reproduce.py").decode("utf-8"))
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "_replay_ecosmo_v2_parity")
    gate_names = [n for n in ast.walk(fn) if isinstance(n, ast.Name) and n.id == "ecosmo_gate"]
    gate_subs = [
        n for n in ast.walk(fn)
        if isinstance(n, ast.Subscript) and isinstance(n.value, ast.Name) and n.value.id == "ecosmo_gate"
    ]
    keys = {getattr(sub.slice, "value", None) for sub in gate_subs}
    return keys, len(gate_names) - len(gate_subs)


@pytest.fixture(scope="module")
def ship():
    spec = importlib.util.spec_from_file_location("probe_ecosmo_v29_pins", PROBE_PATH)
    probe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(probe)
    probe.MATRIX_COMMIT = SHIP
    sys.modules.setdefault("lean_check", types.ModuleType("lean_check"))
    clf = probe.load_source("classifier", "classifier.py")
    rep = probe.load_source("reproduce", "reproduce.py")
    return clf, rep


@pytest.fixture(scope="module")
def gates(ship):
    clf, _ = ship
    return {name: clf.loads_strict_json_decimal(gate_bytes(name).decode("utf-8")) for name in GATE_SHA256}


@pytest.fixture(scope="module")
def replays(ship, gates):
    _, rep = ship
    return {name: rep._replay_ecosmo_v2_parity(gates[name]) for name in GATE_SHA256}


def test_gate_bytes_match_the_pinned_hashes():
    for name, digest in GATE_SHA256.items():
        assert hashlib.sha256(gate_bytes(name)).hexdigest() == digest, name


def test_v28_gate_blob_id_is_the_same_at_2e34d2bf_and_445f7f7e():
    for commit in ("2e34d2bf", GATE_COMMIT):
        blob = subprocess.check_output(
            ["git", "-C", str(LANE), "rev-parse", f"{commit}:{GATE_DIR}/{V28_GATE}"], text=True
        ).strip()
        assert blob == V28_BLOB_AT_2E34D2BF, commit


def test_v29_gate_replays_to_116_of_116_at_the_ship(replays):
    out = replays[V29_GATE]
    assert out["all_v2_8_expectations_passed"] == out["all_v2_8_expectations_total"] == 116
    assert (out["rows_passed"], out["rows_total"]) == (29, 29)
    assert (out["box_fixtures_passed"], out["box_fixtures_total"]) == (30, 30)
    assert (out["interval_fixtures_passed"], out["interval_fixtures_total"]) == (43, 43)
    assert (out["subregion_probes_passed"], out["subregion_probes_total"]) == (14, 14)
    assert out["thresholds_exact_match"] is True
    assert (out["sum_only_floors_passed"], out["sum_only_floors_total"]) == (4, 4)
    assert (out["box_roots_passed"], out["box_roots_total"]) == (2, 2)
    assert (out["values_decimal_passed"], out["values_decimal_total"]) == (6, 6)
    assert (out["flags_passed"], out["flags_total"]) == (203, 203)


def test_v29_replay_output_equals_v28_replay_output(replays):
    assert replays[V29_GATE] == replays[V28_GATE]


def test_replay_reads_only_the_seven_v28_sections():
    keys, bare_uses = replay_reads()
    assert keys == REPLAY_SECTIONS
    assert bare_uses == 0


def test_v29_t33_edges_are_irrational_by_the_radicand_lemma(gates):
    # sqrt(p) + sqrt(q) is rational only if sqrt(p) and sqrt(q) both are, so one non-square radicand makes the edge
    # ml + sqrt(p) + sqrt(q) irrational. All six radicands here are non-squares.
    v28_ids = {e["id"] for e in gates[V28_GATE]["boundary_references"]}
    new = [e for e in gates[V29_GATE]["boundary_references"] if e["id"] not in v28_ids]
    assert [e["id"] for e in new] == T33_IDS
    for entry in new:
        lightest = Fraction(entry["lightest_eV"])
        roots = [Fraction(text) for text in entry["radicands_with_x2"]]
        assert not any(is_rational_square(r) for r in roots), entry["id"]
        offsets = sorted(r - lightest * lightest for r in roots)
        splittings = sorted(Fraction(text.split("=")[-1].strip()) for text in entry["splittings"].values())
        assert offsets == splittings, entry["id"]


def test_v29_t33_neighbours_at_41_places_take_the_gate_stated_sides(ship, gates):
    clf, _ = ship
    by_id = {e["id"]: e for e in gates[V29_GATE]["boundary_references"]}
    ulp = Decimal("1E-41")
    for edge_id, (lo_text, hi_text, below, above) in T33_NEIGHBOURS.items():
        entry = by_id[edge_id]
        ml = Decimal(entry["lightest_eV"])
        p, q = (Fraction(text) for text in entry["radicands_with_x2"])
        with decimal.localcontext() as ctx:
            ctx.prec = 90
            edge = ml + (Decimal(p.numerator) / Decimal(p.denominator)).sqrt()
            edge += (Decimal(q.numerator) / Decimal(q.denominator)).sqrt()
            lo = edge.quantize(ulp, rounding=ROUND_FLOOR)
            hi = lo + ulp
        assert (str(lo), str(hi)) == (lo_text, hi_text), edge_id
        assert sign_root_sum_minus(p, q, Fraction(lo) - Fraction(ml)) > 0, edge_id
        assert sign_root_sum_minus(p, q, Fraction(hi) - Fraction(ml)) < 0, edge_id
        below_out = clf.evaluate_ecosmo_v2_point(entry["ordering"], lo, lightest_eV=ml)
        above_out = clf.evaluate_ecosmo_v2_point(entry["ordering"], hi, lightest_eV=ml)
        assert below_out["raw_ecosmo_v2_status"] == below, edge_id
        assert above_out["raw_ecosmo_v2_status"] == above, edge_id


@pytest.mark.xfail(
    strict=True,
    reason="GAP (#3327): the ship's replay reads no v2.9 boundary entry, so 116/116 does not check the three T33 edges",
)
def test_gap_replay_reads_the_v29_boundary_entries():
    keys, _ = replay_reads()
    assert "boundary_references" in keys
