#!/usr/bin/env python3
"""E-cosmo Day-0 neutrino-mass corridor.

Reproduces every headline number from the frozen inputs in design_gate.json.
Stdlib only, local CPU, $0 remote spend, no sweeps.

Run from this folder:
    PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 python3 -I reproduce.py

Writes:
    results/e_cosmo_numass_results.json   (strict RFC-8259, allow_nan=False)
    handoff.json                          (Day-0 filter for the E-Schema and Link 3 lanes)
"""
import hashlib
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
GATE_PATH = os.path.join(HERE, "design_gate.json")
RESULTS_PATH = os.path.join(HERE, "results", "e_cosmo_numass_results.json")
HANDOFF_PATH = os.path.join(HERE, "handoff.json")


def _reject_constant(name):
    raise ValueError("non-finite JSON constant not allowed: " + name)


def load_strict(path):
    with open(path, "r", encoding="utf-8") as fh:
        return json.loads(fh.read(), parse_constant=_reject_constant)


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        digest.update(fh.read())
    return digest.hexdigest()


def write_strict(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    text = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)


# ---------------------------------------------------------------- physics
# Masses in eV. Splittings in eV^2. Lightest mass is the free parameter.

def sum_no(m1, d21, d31):
    """NO spectrum: m2 = sqrt(m1^2 + d21), m3 = sqrt(m1^2 + d31)."""
    return m1 + math.sqrt(m1 * m1 + d21) + math.sqrt(m1 * m1 + d31)


def sum_io(m3, d21, d32abs):
    """IO spectrum: m2 = sqrt(m3^2 + |d32|), m1 = sqrt(m3^2 + |d32| - d21)."""
    return m3 + math.sqrt(m3 * m3 + d32abs) + math.sqrt(m3 * m3 + d32abs - d21)


def largest_below(fn, bound, top=1.0, tol=1e-13):
    """Largest x >= 0 with fn(x) <= bound, for fn increasing. None if fn(0) > bound."""
    if fn(0.0) > bound:
        return None
    if fn(top) <= bound:
        raise ValueError("bracket too small: fn(top) <= bound")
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


def disposition(ordering, total, floors, bounds):
    """Frozen dispositions and the FC flag, from design_gate.json."""
    fc_flag = total > bounds["fc_95"]
    if total < floors[ordering]:
        return "FAIL_OSC", fc_flag
    if total <= bounds["lcdm_95"]:
        return "SURVIVES_LCDM", fc_flag
    if total <= bounds["w0wa_95"]:
        return "SURVIVES_ONLY_W0WA", fc_flag
    return "KILLED_95", fc_flag


def box_extrema(fn, ax, ay, n=33):
    """Grid extrema over a rectangle, compared with the corner extrema."""
    grid = []
    for i in range(n):
        x = ax[0] + (ax[1] - ax[0]) * i / (n - 1)
        for j in range(n):
            y = ay[0] + (ay[1] - ay[0]) * j / (n - 1)
            grid.append(fn(x, y))
    corners = [fn(x, y) for x in ax for y in ay]
    return {
        "grid_min": min(grid), "grid_max": max(grid),
        "corner_min": min(corners), "corner_max": max(corners),
        "monotone_box_ok": min(grid) == min(corners) and max(grid) == max(corners),
    }


def check_range(value, rng):
    if rng is None:
        return value is None
    if value is None:
        return False
    return rng[0] <= value <= rng[1]


# ---------------------------------------------------------------- inputs

gate = load_strict(GATE_PATH)
gate_sha = sha256_file(GATE_PATH)
nu = gate["sources"]["nufit6"]
ic24 = nu["IC24_SKatm"]
ic19 = nu["IC19_noSKatm"]
dsr = gate["sources"]["desi_dr2"]
eu = gate["sources"]["euclid_2024"]
rng_pre = gate["expected_headline_ranges_pre_registered"]

bounds = {
    "lcdm_95": dsr["lcdm_bayesian_95_sum_mnu_eV"],
    "w0wa_95": dsr["w0wa_95_sum_mnu_eV"],
    "fc_95": dsr["lcdm_frequentist_feldman_cousins_95_sum_mnu_eV"],
}
sig_ep = eu["sigma_sum_mnu_eV_euclid_plus_planck"]
sig_alone = eu["sigma_sum_mnu_eV_euclid_primary_alone"]

# Central values (NuFIT 6.0, IC24 with SK-atm, primary).
d21_c = nu["dm2_21_e5_eV2"]["best"] * 1e-5
d31_c = ic24["NO_dm2_31_e3_eV2"]["best"] * 1e-3
d32_c = abs(ic24["IO_dm2_32_e3_eV2"]["best"]) * 1e-3

# 1-sigma and 3-sigma boxes. Signed IO endpoints are converted to |d32|.
d21_1s = (
    (nu["dm2_21_e5_eV2"]["best"] - nu["dm2_21_e5_eV2"]["sigma1_minus"]) * 1e-5,
    (nu["dm2_21_e5_eV2"]["best"] + nu["dm2_21_e5_eV2"]["sigma1_plus"]) * 1e-5,
)
d21_3s = (nu["dm2_21_e5_eV2"]["sigma3_min"] * 1e-5, nu["dm2_21_e5_eV2"]["sigma3_max"] * 1e-5)
d31_1s = (
    (ic24["NO_dm2_31_e3_eV2"]["best"] - ic24["NO_dm2_31_e3_eV2"]["sigma1_minus"]) * 1e-3,
    (ic24["NO_dm2_31_e3_eV2"]["best"] + ic24["NO_dm2_31_e3_eV2"]["sigma1_plus"]) * 1e-3,
)
d31_3s = (ic24["NO_dm2_31_e3_eV2"]["sigma3_min"] * 1e-3, ic24["NO_dm2_31_e3_eV2"]["sigma3_max"] * 1e-3)
io = ic24["IO_dm2_32_e3_eV2"]
d32_1s_signed = (io["best"] - io["sigma1_minus"], io["best"] + io["sigma1_plus"])
d32_3s_signed = (io["sigma3_min"], io["sigma3_max"])
d32_1s = (min(abs(x) for x in d32_1s_signed) * 1e-3, max(abs(x) for x in d32_1s_signed) * 1e-3)
d32_3s = (min(abs(x) for x in d32_3s_signed) * 1e-3, max(abs(x) for x in d32_3s_signed) * 1e-3)

# Sensitivity variant IC19 without SK-atm (A5).
d31_ic19 = ic19["NO_dm2_31_e3_eV2"]["best"] * 1e-3
d32_ic19 = abs(ic19["IO_dm2_32_e3_eV2"]["best"]) * 1e-3

# ---------------------------------------------------------------- headline

sum_min_no = sum_no(0.0, d21_c, d31_c)
sum_min_io = sum_io(0.0, d21_c, d32_c)
floors = {"NO": sum_min_no, "IO": sum_min_io}

no_1s = box_extrema(lambda a, b: sum_no(0.0, a, b), d21_1s, d31_1s)
no_3s = box_extrema(lambda a, b: sum_no(0.0, a, b), d21_3s, d31_3s)
io_1s = box_extrema(lambda a, b: sum_io(0.0, a, b), d21_1s, d32_1s)
io_3s = box_extrema(lambda a, b: sum_io(0.0, a, b), d21_3s, d32_3s)

m1_max_lcdm = largest_below(lambda m: sum_no(m, d21_c, d31_c), bounds["lcdm_95"])
m1_max_w0wa = largest_below(lambda m: sum_no(m, d21_c, d31_c), bounds["w0wa_95"])
m3_max_io_lcdm = largest_below(lambda m: sum_io(m, d21_c, d32_c), bounds["lcdm_95"])
m3_max_io_w0wa = largest_below(lambda m: sum_io(m, d21_c, d32_c), bounds["w0wa_95"])

# Bisection endpoint checks (T5): the value at the endpoint meets the bound, and a step above it does not.
def endpoint_ok(fn, x, bound, step=1e-9):
    if x is None:
        return True
    return fn(x) <= bound and fn(x + step) > bound

endpoint_checks = {
    "m1_max_NO_LCDM": endpoint_ok(lambda m: sum_no(m, d21_c, d31_c), m1_max_lcdm, bounds["lcdm_95"]),
    "m1_max_NO_w0wa": endpoint_ok(lambda m: sum_no(m, d21_c, d31_c), m1_max_w0wa, bounds["w0wa_95"]),
    "m3_max_IO_w0wa": endpoint_ok(lambda m: sum_io(m, d21_c, d32_c), m3_max_io_w0wa, bounds["w0wa_95"]),
}

# IC19 sensitivity row.
sum_min_no_ic19 = sum_no(0.0, d21_c, d31_ic19)
sum_min_io_ic19 = sum_io(0.0, d21_c, d32_ic19)
m1_max_lcdm_ic19 = largest_below(lambda m: sum_no(m, d21_c, d31_ic19), bounds["lcdm_95"])

# ---------------------------------------------------------------- dispositions (illustrative rows)

examples = [
    {"example_id": "NO_m1_0", "ordering": "NO", "lightest_eV": 0.0},
    {"example_id": "NO_m1_4meV", "ordering": "NO", "lightest_eV": 0.004},
    {"example_id": "NO_m1_5meV", "ordering": "NO", "lightest_eV": 0.005},
    {"example_id": "IO_m3_0", "ordering": "IO", "lightest_eV": 0.0},
    {"example_id": "IO_m3_50meV", "ordering": "IO", "lightest_eV": 0.05},
    {"example_id": "NO_stated_sum_0p0500", "ordering": "NO", "stated_sum_eV": 0.05},
    {"example_id": "NO_stated_sum_0p0600", "ordering": "NO", "stated_sum_eV": 0.06},
]
example_rows = []
for ex in examples:
    if "stated_sum_eV" in ex:
        total = ex["stated_sum_eV"]
    elif ex["ordering"] == "NO":
        total = sum_no(ex["lightest_eV"], d21_c, d31_c)
    else:
        total = sum_io(ex["lightest_eV"], d21_c, d32_c)
    disp, fc = disposition(ex["ordering"], total, floors, bounds)
    example_rows.append({
        "example_id": ex["example_id"],
        "ordering": ex["ordering"],
        "sum_mnu_eV": total,
        "disposition": disp,
        "fc_flag": fc,
    })

# ---------------------------------------------------------------- pre-registered checks

checks = {
    "sum_min_NO_eV": (sum_min_no, rng_pre["sum_mnu_min_NO_eV"]),
    "sum_min_IO_eV": (sum_min_io, rng_pre["sum_mnu_min_IO_eV"]),
    "m1_max_NO_LCDM_eV": (m1_max_lcdm, rng_pre["m1_max_NO_LCDM_eV"]),
    "m1_max_NO_w0wa_eV": (m1_max_w0wa, rng_pre["m1_max_NO_w0wa_eV"]),
    "m3_max_IO_w0wa_eV": (m3_max_io_w0wa, rng_pre["m3_max_IO_w0wa_eV"]),
    "m3_max_IO_LCDM": (m3_max_io_lcdm, None),
    "euclid_plus_planck_significance_of_NO_floor": (sum_min_no / sig_ep, rng_pre["euclid_plus_planck_significance_of_NO_floor"]),
}
pre_reg = {}
for name, (value, rng) in checks.items():
    pre_reg[name] = {
        "value": value,
        "expected_range": rng if rng is not None else ("empty set" if name == "m3_max_IO_LCDM" else None),
        "pass": check_range(value, rng) if name != "m3_max_IO_LCDM" else (value is None and sum_min_io > bounds["lcdm_95"]),
    }

headline = {
    "sum_min_NO_eV": sum_min_no,
    "sum_min_IO_eV": sum_min_io,
    "sum_min_NO_1sigma_box_eV": [no_1s["corner_min"], no_1s["corner_max"]],
    "sum_min_IO_1sigma_box_eV": [io_1s["corner_min"], io_1s["corner_max"]],
    "sum_min_NO_3sigma_box_eV": [no_3s["corner_min"], no_3s["corner_max"]],
    "sum_min_IO_3sigma_box_eV": [io_3s["corner_min"], io_3s["corner_max"]],
    "m1_max_NO_LCDM_eV": m1_max_lcdm,
    "m1_max_NO_w0wa_eV": m1_max_w0wa,
    "m3_max_IO_LCDM_eV": m3_max_io_lcdm,
    "m3_max_IO_w0wa_eV": m3_max_io_w0wa,
    "window_width_NO_LCDM_eV": bounds["lcdm_95"] - sum_min_no,
    "fc_minus_NO_floor_eV": bounds["fc_95"] - sum_min_no,
    "NO_floor_over_euclid_plus_planck_sigma": sum_min_no / sig_ep,
    "NO_floor_over_euclid_alone_sigma": sum_min_no / sig_alone,
    "bounds_eV": bounds,
}

sensitivity_ic19 = {
    "sum_min_NO_eV": sum_min_no_ic19,
    "sum_min_IO_eV": sum_min_io_ic19,
    "m1_max_NO_LCDM_eV": m1_max_lcdm_ic19,
}

monotone_ok = all(b["monotone_box_ok"] for b in (no_1s, no_3s, io_1s, io_3s))

results = {
    "lane": "E-cosmo",
    "gate_sha256": gate_sha,
    "gate_path": "design_gate.json",
    "headline": headline,
    "pre_registered_checks": pre_reg,
    "all_pre_registered_pass": all(v["pass"] for v in pre_reg.values()),
    "box_monotonicity": {
        "NO_1sigma": no_1s, "NO_3sigma": no_3s, "IO_1sigma": io_1s, "IO_3sigma": io_3s,
        "all_monotone_box_ok": monotone_ok,
    },
    "endpoint_checks": endpoint_checks,
    "all_endpoint_checks_pass": all(endpoint_checks.values()),
    "sensitivity_IC19": sensitivity_ic19,
    "disposition_examples": example_rows,
    "fc_flag_note": "The Feldman-Cousins bound lies below the NO floor, so the frequentist reading flags every NO spectrum. This is a flag, not a kill.",
    "compute": {"remote_spend_usd": 0, "remote_jobs": 0, "stdlib_only": True},
}

write_strict(RESULTS_PATH, results)

# ---------------------------------------------------------------- handoff (Day-0 filter)

filters = [
    {
        "filter_id": "E-cosmo.LCDM_bayes_95.sum_mnu",
        "observable": "sum_mnu_eV",
        "direction": "upper",
        "bound_eV": bounds["lcdm_95"],
        "confidence": 0.95,
        "background": "LCDM",
        "statistic": "Bayesian",
        "source": "arXiv:2503.14744 (DESI DR2 BAO plus CMB, quoted; CMB release not pinned)",
        "role": "default Day-0 kill rule",
    },
    {
        "filter_id": "E-cosmo.w0wa_95.sum_mnu",
        "observable": "sum_mnu_eV",
        "direction": "upper",
        "bound_eV": bounds["w0wa_95"],
        "confidence": 0.95,
        "background": "w0waCDM",
        "statistic": "Bayesian",
        "source": "arXiv:2503.14744",
        "role": "sensitivity; applies only if the vacuum has dynamical dark energy",
    },
    {
        "filter_id": "E-cosmo.FC_95.sum_mnu",
        "observable": "sum_mnu_eV",
        "direction": "upper",
        "bound_eV": bounds["fc_95"],
        "confidence": 0.95,
        "background": "LCDM",
        "statistic": "frequentist Feldman-Cousins with physical boundary",
        "source": "arXiv:2503.14744",
        "role": "FLAG only; does not kill",
    },
    {
        "filter_id": "E-cosmo.osc_floor.NO.sum_mnu",
        "observable": "sum_mnu_eV",
        "direction": "lower",
        "value_eV": sum_min_no,
        "ordering": "NO",
        "source": "arXiv:2410.05380 Table 1, IC24 with SK-atm, central values",
        "role": "oscillation floor (FAIL_OSC below this)",
    },
    {
        "filter_id": "E-cosmo.osc_floor.IO.sum_mnu",
        "observable": "sum_mnu_eV",
        "direction": "lower",
        "value_eV": sum_min_io,
        "ordering": "IO",
        "source": "arXiv:2410.05380 Table 1, IC24 with SK-atm, central values",
        "role": "oscillation floor (FAIL_OSC below this)",
    },
    {
        "filter_id": "E-cosmo.m1_max.NO.LCDM",
        "observable": "m_lightest_eV",
        "ordering": "NO",
        "direction": "upper",
        "value_eV": m1_max_lcdm,
        "source": "derived from the LCDM bound and the NO spectrum",
        "role": "lightest-state ceiling for NO under LCDM",
    },
    {
        "filter_id": "E-cosmo.m1_max.NO.w0wa",
        "observable": "m_lightest_eV",
        "ordering": "NO",
        "direction": "upper",
        "value_eV": m1_max_w0wa,
        "source": "derived from the w0waCDM bound and the NO spectrum",
        "role": "lightest-state ceiling for NO under w0waCDM",
    },
    {
        "filter_id": "E-cosmo.m3_max.IO.w0wa",
        "observable": "m_lightest_eV",
        "ordering": "IO",
        "direction": "upper",
        "value_eV": m3_max_io_w0wa,
        "source": "derived from the w0waCDM bound and the IO spectrum",
        "role": "lightest-state ceiling for IO under w0waCDM",
    },
    {
        "filter_id": "E-cosmo.m3_max.IO.LCDM",
        "observable": "m_lightest_eV",
        "ordering": "IO",
        "direction": "upper",
        "value_eV": m3_max_io_lcdm,
        "source": "derived from the LCDM bound and the IO spectrum",
        "role": "empty set: IO is excluded under LCDM for every lightest mass",
    },
]

handoff = {
    "handoff_id": "wave25_E_cosmo_numass_handoff_v1",
    "lane": "E-cosmo",
    "owner": "@lattice",
    "gate_sha256": gate_sha,
    "status": "COMPUTED_PENDING_CROSS_CHECK",
    "vacuum_applications": 0,
    "vacuum_applications_note": "No Link 3 vacuum has a computed neutrino sector (design_gate.json open_limits OL4).",
    "default_background": "LCDM (assumption A1)",
    "disposition_rule": {
        "FAIL_OSC": "sum_mnu below sum_mnu_min for the stated ordering",
        "SURVIVES_LCDM": "passes the floor and sum_mnu <= LCDM bound",
        "SURVIVES_ONLY_W0WA": "fails the LCDM bound and passes the w0waCDM bound",
        "KILLED_95": "fails the w0waCDM bound",
        "FC_FLAG": "sum_mnu > FC bound (flag only)",
    },
    "filters": filters,
    "headline": {
        "sum_min_NO_eV": sum_min_no,
        "sum_min_IO_eV": sum_min_io,
        "m1_max_NO_LCDM_eV": m1_max_lcdm,
        "m1_max_NO_w0wa_eV": m1_max_w0wa,
        "m3_max_IO_w0wa_eV": m3_max_io_w0wa,
        "m3_max_IO_LCDM_eV": m3_max_io_lcdm,
    },
    "results_file": "results/e_cosmo_numass_results.json",
    "open_limits_ref": "design_gate.json:open_limits",
}

write_strict(HANDOFF_PATH, handoff)

print("gate_sha256", gate_sha)
print("sum_min_NO_eV", round(sum_min_no, 6))
print("sum_min_IO_eV", round(sum_min_io, 6))
print("m1_max_NO_LCDM_eV", round(m1_max_lcdm, 6))
print("m1_max_NO_w0wa_eV", round(m1_max_w0wa, 6))
print("m3_max_IO_w0wa_eV", round(m3_max_io_w0wa, 6))
print("m3_max_IO_LCDM", m3_max_io_lcdm)
print("all_pre_registered_pass", results["all_pre_registered_pass"])
print("all_endpoint_checks_pass", results["all_endpoint_checks_pass"])
print("all_monotone_box_ok", monotone_ok)
print("sensitivity_IC19_m1_max_NO_LCDM_eV", round(m1_max_lcdm_ic19, 6))
