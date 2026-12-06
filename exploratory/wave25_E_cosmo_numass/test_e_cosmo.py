"""Tests T1-T7 and mutations M1-M5 for the E-cosmo Day-0 neutrino-mass corridor.

Run from this folder, writing no bytecode and no pytest cache:

    PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -q test_e_cosmo.py

The physics is typed out again here on purpose. The tests never import reproduce.py,
which writes its outputs when imported, so regeneration runs in a temporary copy.
The formulas are not shared with reproduce.py, so these tests catch drift and
tampering; they cannot catch a formula error common to both.
"""
import copy
import json
import math
import os
import pathlib
import shutil
import subprocess
import sys

import pytest

HERE = pathlib.Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"
RESULTS_PATH = HERE / "results" / "e_cosmo_numass_results.json"
HANDOFF_PATH = HERE / "handoff.json"
BANNED = "o" + "r" + "x"  # assembled here so that this file never contains the token


def _reject_constant(name):
    raise ValueError("non-finite JSON constant not allowed: " + name)


def load_strict(path):
    text = pathlib.Path(path).read_text(encoding="utf-8")
    return json.loads(text, parse_constant=_reject_constant)


GATE = load_strict(GATE_PATH)
RESULTS = load_strict(RESULTS_PATH)
HANDOFF = load_strict(HANDOFF_PATH)
H = RESULTS["headline"]
RANGES = GATE["expected_headline_ranges_pre_registered"]
NU = GATE["sources"]["nufit6"]
IC24 = NU["IC24_SKatm"]
IC19 = NU["IC19_noSKatm"]
DSR = GATE["sources"]["desi_dr2"]
EUCLID = GATE["sources"]["euclid_2024"]
LCDM = DSR["lcdm_bayesian_95_sum_mnu_eV"]
W0WA = DSR["w0wa_95_sum_mnu_eV"]
FC = DSR["lcdm_frequentist_feldman_cousins_95_sum_mnu_eV"]
SIG_EP = EUCLID["sigma_sum_mnu_eV_euclid_plus_planck"]
DM21 = NU["dm2_21_e5_eV2"]
DM31 = IC24["NO_dm2_31_e3_eV2"]
DM32 = IC24["IO_dm2_32_e3_eV2"]
D21 = DM21["best"] * 1e-5
D31 = DM31["best"] * 1e-3
D32 = abs(DM32["best"]) * 1e-3
D31_IC19 = IC19["NO_dm2_31_e3_eV2"]["best"] * 1e-3
D32_IC19 = abs(IC19["IO_dm2_32_e3_eV2"]["best"]) * 1e-3


def sum_no(m1, d21, d31):
    return m1 + math.sqrt(m1 * m1 + d21) + math.sqrt(m1 * m1 + d31)


def sum_io(m3, d21, d32):
    return m3 + math.sqrt(m3 * m3 + d32) + math.sqrt(m3 * m3 + d32 - d21)


def largest_below(fn, bound, top=1.0, tol=1e-13):
    if fn(0.0) > bound:
        return None
    lo, hi = 0.0, top
    for _ in range(400):
        mid = 0.5 * (lo + hi)
        if fn(mid) <= bound:
            lo = mid
        else:
            hi = mid
        if hi - lo < tol:
            break
    return lo


def disposition(ordering, total, floors, lcdm=LCDM, w0wa=W0WA, fc=FC):
    flag = total > fc
    if total < floors[ordering]:
        return "FAIL_OSC", flag
    if total <= lcdm:
        return "SURVIVES_LCDM", flag
    if total <= w0wa:
        return "SURVIVES_ONLY_W0WA", flag
    return "KILLED_95", flag


FLOORS = {"NO": sum_no(0.0, D21, D31), "IO": sum_io(0.0, D21, D32)}
HEADLINE_KEYS = (
    "sum_min_NO_eV",
    "sum_min_IO_eV",
    "m1_max_NO_LCDM_eV",
    "m1_max_NO_w0wa_eV",
    "m3_max_IO_w0wa_eV",
)


def recomputed_headline(lcdm=LCDM, d21=D21, d31=D31, d32=D32):
    return {
        "sum_min_NO_eV": sum_no(0.0, d21, d31),
        "sum_min_IO_eV": sum_io(0.0, d21, d32),
        "m1_max_NO_LCDM_eV": largest_below(lambda m: sum_no(m, d21, d31), lcdm),
        "m1_max_NO_w0wa_eV": largest_below(lambda m: sum_no(m, d21, d31), W0WA),
        "m3_max_IO_w0wa_eV": largest_below(lambda m: sum_io(m, d21, d32), W0WA),
    }


def headline_mismatches(candidate):
    bad = []
    for key in HEADLINE_KEYS:
        a, b = candidate[key], H[key]
        if (a is None) != (b is None) or (a is not None and abs(a - b) > 1e-12):
            bad.append(key)
    return bad


EXAMPLE_INPUTS = {
    "NO_m1_0": ("NO", "lightest", 0.0),
    "NO_m1_4meV": ("NO", "lightest", 0.004),
    "NO_m1_5meV": ("NO", "lightest", 0.005),
    "IO_m3_0": ("IO", "lightest", 0.0),
    "IO_m3_50meV": ("IO", "lightest", 0.05),
    "NO_stated_sum_0p0500": ("NO", "stated_sum", 0.05),
    "NO_stated_sum_0p0600": ("NO", "stated_sum", 0.06),
}


def example_total(example_id):
    ordering, kind, value = EXAMPLE_INPUTS[example_id]
    if kind == "stated_sum":
        return value
    if ordering == "NO":
        return sum_no(value, D21, D31)
    return sum_io(value, D21, D32)


# ---------------------------------------------------------------- T1 to T7


def test_T1_headline_inside_pre_registered_ranges():
    checks = (
        ("sum_min_NO_eV", RANGES["sum_mnu_min_NO_eV"]),
        ("sum_min_IO_eV", RANGES["sum_mnu_min_IO_eV"]),
        ("m1_max_NO_LCDM_eV", RANGES["m1_max_NO_LCDM_eV"]),
        ("m1_max_NO_w0wa_eV", RANGES["m1_max_NO_w0wa_eV"]),
        ("m3_max_IO_w0wa_eV", RANGES["m3_max_IO_w0wa_eV"]),
        ("NO_floor_over_euclid_plus_planck_sigma", RANGES["euclid_plus_planck_significance_of_NO_floor"]),
    )
    for key, (lo, hi) in checks:
        assert lo <= H[key] <= hi, key
    assert H["m3_max_IO_LCDM_eV"] is None
    assert sum_io(0.0, D21, D32) > LCDM  # IO is empty under LCDM
    assert abs(H["NO_floor_over_euclid_plus_planck_sigma"] - sum_no(0.0, D21, D31) / SIG_EP) <= 1e-12
    assert RESULTS["all_pre_registered_pass"] is True


def test_T2a_committed_headline_is_rederived_from_the_gate():
    assert headline_mismatches(recomputed_headline()) == []


def _regenerate(parent):
    dst = parent / "lane"
    shutil.copytree(HERE, dst, ignore=shutil.ignore_patterns("test_e_cosmo.py", "__pycache__"))
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="2")
    subprocess.run(
        [sys.executable, "-I", "-B", "reproduce.py"],
        cwd=dst,
        env=env,
        check=True,
        capture_output=True,
        text=True,
    )
    return dst


def test_T2b_regeneration_is_byte_identical(tmp_path):
    dst = _regenerate(tmp_path)
    assert (dst / "handoff.json").read_bytes() == HANDOFF_PATH.read_bytes()
    assert (dst / "results" / "e_cosmo_numass_results.json").read_bytes() == RESULTS_PATH.read_bytes()


def _leaves(obj, path=()):
    if isinstance(obj, dict):
        for key in sorted(obj):
            yield from _leaves(obj[key], path + (key,))
    elif isinstance(obj, list):
        for i, item in enumerate(obj):
            yield from _leaves(item, path + (i,))
    else:
        yield path, obj


def _edit(obj, path, value):
    out = copy.deepcopy(obj)
    node = out
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    return out


def _perturb(value):
    if value is None:
        return 0.0
    if isinstance(value, bool):
        return not value
    if isinstance(value, (int, float)):
        return value + 1.0
    if isinstance(value, str):
        return value + "_edited"
    raise TypeError(type(value).__name__)


def test_T2c_any_single_handoff_field_edit_fails_the_regeneration_check(tmp_path):
    regenerated = load_strict(_regenerate(tmp_path) / "handoff.json")
    assert regenerated == HANDOFF
    leaves = list(_leaves(HANDOFF))
    assert leaves
    for path, value in leaves:
        edited = _edit(HANDOFF, path, _perturb(value))
        assert edited != regenerated, path


def test_T2d_handoff_headline_equals_results_headline():
    for key, value in HANDOFF["headline"].items():
        assert value == H[key], key


def test_T3_json_is_strict_rfc8259_and_canonical():
    for path in (GATE_PATH, RESULTS_PATH, HANDOFF_PATH):
        load_strict(path)  # rejects NaN and Infinity
    for path, obj in ((RESULTS_PATH, RESULTS), (HANDOFF_PATH, HANDOFF)):
        text = path.read_text(encoding="utf-8")
        assert text == json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def test_T4_banned_token_absent_from_folder_names_and_contents():
    hits = []
    for root, dirs, files in os.walk(HERE):
        for name in dirs + files:
            if BANNED in name.lower():
                hits.append(name)
        for name in files:
            data = pathlib.Path(root, name).read_bytes().lower()
            if BANNED.encode() in data:
                hits.append(str(pathlib.Path(root, name)))
    assert hits == []


def test_T5_bisection_endpoints_bracket_each_bound():
    m1 = H["m1_max_NO_LCDM_eV"]
    assert sum_no(m1, D21, D31) <= LCDM < sum_no(m1 + 1e-6, D21, D31)
    m1w = H["m1_max_NO_w0wa_eV"]
    assert sum_no(m1w, D21, D31) <= W0WA < sum_no(m1w + 1e-6, D21, D31)
    m3 = H["m3_max_IO_w0wa_eV"]
    assert sum_io(m3, D21, D32) <= W0WA < sum_io(m3 + 1e-6, D21, D32)


def _grid(lo, hi, n=9):
    return [lo] + [lo + (hi - lo) * i / (n - 1) for i in range(1, n - 1)] + [hi]


def _boxes(level):
    if level == "1sigma":
        d21 = (DM21["best"] - DM21["sigma1_minus"], DM21["best"] + DM21["sigma1_plus"])
        d31 = (DM31["best"] - DM31["sigma1_minus"], DM31["best"] + DM31["sigma1_plus"])
        a = DM32["best"] - DM32["sigma1_minus"]
        b = DM32["best"] + DM32["sigma1_plus"]
    else:
        d21 = (DM21["sigma3_min"], DM21["sigma3_max"])
        d31 = (DM31["sigma3_min"], DM31["sigma3_max"])
        a, b = DM32["sigma3_min"], DM32["sigma3_max"]
    d32 = (min(abs(a), abs(b)), max(abs(a), abs(b)))
    return {
        "d21": tuple(1e-5 * x for x in d21),
        "d31": tuple(1e-3 * x for x in d31),
        "d32": tuple(1e-3 * x for x in d32),
    }


@pytest.mark.parametrize("level", ["1sigma", "3sigma"])
def test_T6_floors_are_monotone_with_the_correct_sign_in_each_splitting(level):
    box = _boxes(level)
    d21s, d31s, d32s = (_grid(*box[k]) for k in ("d21", "d31", "d32"))
    # NO floor rises with d21 and with d31. IO floor rises with |d32| and falls with d21.
    for d31 in d31s:
        for x, y in zip(d21s, d21s[1:]):
            assert sum_no(0.0, y, d31) > sum_no(0.0, x, d31)
    for d21 in d21s:
        for x, y in zip(d31s, d31s[1:]):
            assert sum_no(0.0, d21, y) > sum_no(0.0, d21, x)
    for d21 in d21s:
        for x, y in zip(d32s, d32s[1:]):
            assert sum_io(0.0, d21, y) > sum_io(0.0, d21, x)
    for d32 in d32s:
        for x, y in zip(d21s, d21s[1:]):
            assert sum_io(0.0, y, d32) < sum_io(0.0, x, d32)
    no_grid = [sum_no(0.0, a, c) for a in d21s for c in d31s]
    no_corners = [sum_no(0.0, a, c) for a in box["d21"] for c in box["d31"]]
    io_grid = [sum_io(0.0, a, c) for a in d21s for c in d32s]
    io_corners = [sum_io(0.0, a, c) for a in box["d21"] for c in box["d32"]]
    assert (min(no_grid), max(no_grid)) == (min(no_corners), max(no_corners))
    assert (min(io_grid), max(io_grid)) == (min(io_corners), max(io_corners))


@pytest.mark.parametrize("row", RESULTS["disposition_examples"], ids=lambda row: row["example_id"])
def test_T7_disposition_rows_follow_the_frozen_criteria(row):
    ordering = EXAMPLE_INPUTS[row["example_id"]][0]
    assert row["ordering"] == ordering
    total = example_total(row["example_id"])
    assert abs(row["sum_mnu_eV"] - total) <= 1e-12
    assert disposition(ordering, total, FLOORS) == (row["disposition"], row["fc_flag"])


# ---------------------------------------------------------------- M1 to M5


def test_M1_looser_lcdm_bound_is_caught_by_T1_and_T2a():
    mutant = recomputed_headline(lcdm=0.0700)
    assert abs(mutant["sum_min_NO_eV"] - H["sum_min_NO_eV"]) <= 1e-12  # the floor does not move
    assert mutant["m1_max_NO_LCDM_eV"] > H["m1_max_NO_LCDM_eV"]  # the ceiling rises
    lo, hi = RANGES["m1_max_NO_LCDM_eV"]
    assert not (lo <= mutant["m1_max_NO_LCDM_eV"] <= hi)  # T1 detects it
    assert "m1_max_NO_LCDM_eV" in headline_mismatches(mutant)  # T2a detects it


def test_M2_swapped_ordering_labels_change_the_dispositions():
    swap = {"NO": "IO", "IO": "NO"}
    mutant = [
        disposition(swap[row["ordering"]], row["sum_mnu_eV"], FLOORS)[0]
        for row in RESULTS["disposition_examples"]
    ]
    committed = [row["disposition"] for row in RESULTS["disposition_examples"]]
    assert mutant != committed  # T7 detects it


def test_M3_ic19_as_primary_changes_the_headline():
    mutant = recomputed_headline(d31=D31_IC19, d32=D32_IC19)
    assert "sum_min_NO_eV" in headline_mismatches(mutant)  # T2a detects it


def test_M4_dropping_the_square_roots_is_caught_by_T1():
    mutant_floor = D21 + D31  # the NO minimum with no square roots
    lo, hi = RANGES["sum_mnu_min_NO_eV"]
    assert not (lo <= mutant_floor <= hi)  # T1 detects it
    mutant = dict(recomputed_headline(), sum_min_NO_eV=mutant_floor)
    assert "sum_min_NO_eV" in headline_mismatches(mutant)


def test_M5_moving_the_fc_threshold_changes_the_flag_set():
    committed = {row["example_id"]: row["fc_flag"] for row in RESULTS["disposition_examples"]}
    mutant = {row["example_id"]: row["sum_mnu_eV"] > 0.0588 for row in RESULTS["disposition_examples"]}
    assert mutant != committed  # T7 detects it
