"""Analysis for the Wave 25 D1 SU(5) two-start pilot. Pure numpy: no sampling, no kernel import.

Definitions follow Track 24I (stats.py: Geyer tau, block size, delete-one blocked jackknife;
analysis.py: SNR bands and traversal count) and the frozen pilot gate in pilot/design_gate.json
(commit bedd0ae), with pilot/amendment_1.json and pilot/amendment_2.json.
"""
import math

import numpy as np

BURN = 600
MIN_BLOCK = 50
QUALIFY_MULTIPLE = 8
TAU_LOW_ROWS = 1000
WARD_TARGET_N5 = 432.0
WARD_LIMIT_SE = 3.0
AGREEMENT_LIMIT_SE = 3.0
SNR_NO_GO = 2.0
SNR_PASS = 5.0
FAILURE_LIMIT = 0.01
ACCEPT_LIMIT = 0.5
MIN_CROSSINGS = 2
SE_FLOOR = 1e-14

VERDICTS = ("PILOT-QUALIFIES", "PILOT-MARGINAL", "PILOT-NO-GO", "PILOT-BLOCKED-MIXING", "INCOMPLETE")


def geyer_tau(series):
    """Geyer initial-positive monotone estimate of half the integrated autocorrelation time.

    Same arithmetic as Track 24I stats.tau: a constant series returns 0.5.
    """
    v = np.asarray(series, float)
    if not np.all(np.isfinite(v)):
        return math.nan        # undefined: a NaN must not reach the max below, where it would read as 0.5
    v = v - v.mean()
    if np.max(np.abs(v)) < 1e-12:
        return 0.5
    size = 1 << (2 * len(v) - 1).bit_length()
    f = np.fft.rfft(v, n=size)
    acf = np.fft.irfft(f * f.conj(), n=size)[: len(v)]
    acf /= acf[0]
    pairs = acf[: len(v) // 2 * 2].reshape(-1, 2).sum(axis=1)
    pairs = pairs[: next((i for i, val in enumerate(pairs) if val <= 0), len(pairs))]
    return max(0.5, float(np.minimum.accumulate(pairs).sum() - 0.5))


def post_columns(post):
    """Columns that enter tau: phase real, phase imaginary, S_B before refresh, radius."""
    return {
        "phase_real": post[:, 0],
        "phase_imag": post[:, 1],
        "S_B": post[:, 6] / 4.0,
        "R": post[:, 8],
    }


def tau_table(columns):
    return {name: geyer_tau(values) for name, values in columns.items()}


def block_size(taus):
    """B = max(50, ceil(20 tau_max)), the 24I rule over the frozen columns."""
    return max(MIN_BLOCK, math.ceil(20.0 * max(taus)))


def qualifies(n_post, size):
    return n_post >= QUALIFY_MULTIPLE * size


def tau_star(n_post_projection):
    """Largest tau_max that still qualifies on blocks: floor(n_post / 8) / 20."""
    return math.floor(n_post_projection / QUALIFY_MULTIPLE) / 20.0


def projected_post_rows(budget_cpu_s, cpu_per_sweep, burn=BURN):
    """n_post_projection = floor(budget / c_meas) - burn, as frozen in the gate checkpoint."""
    return math.floor(budget_cpu_s / cpu_per_sweep) - burn


def jack_error(values):
    """Delete-one jackknife error of a one-dimensional real array (24I jack_error)."""
    values = np.asarray(values, float)
    centered = values - values.mean()
    return float(np.sqrt((len(values) - 1) * np.mean(centered**2)))


def blocked(phase, ward, size):
    """Blocked estimates of the complex phase mean and the Ward mean, with delete-one errors.

    Blocks are contiguous and the tail that does not fill a block is dropped, as in 24I
    stats.blocks. Returns None when fewer than four blocks exist.
    """
    phase = np.asarray(phase, complex)
    ward = np.asarray(ward, float)
    count = len(phase) // size
    if count < 4:
        return None
    used = count * size
    phase = phase[:used]
    ward = ward[:used]
    block_phase = phase.reshape(count, size).sum(axis=1)
    block_ward = ward.reshape(count, size).sum(axis=1)
    rest = used - size
    delete_phase = (phase.sum() - block_phase) / rest
    delete_ward = (ward.sum() - block_ward) / rest
    phase_re_se = jack_error(delete_phase.real)
    phase_im_se = jack_error(delete_phase.imag)
    mean = phase.sum() / used
    return {
        "size": int(size),
        "count": int(count),
        "used": int(used),
        "phase": [float(mean.real), float(mean.imag)],
        "phase_re_se": phase_re_se,
        "phase_im_se": phase_im_se,
        "phase_se": math.hypot(phase_re_se, phase_im_se),
        "ward": float(ward.sum() / used),
        "ward_se": jack_error(delete_ward),
    }


def snr(estimate):
    """|complex phase mean| / SE with SE = sqrt(var_re + var_im) over blocks (24I definition).

    Undefined (None) when the SE is below the floor or any input is not finite."""
    if estimate is None or not math.isfinite(estimate["phase_se"]) or estimate["phase_se"] < SE_FLOOR:
        return None
    modulus = math.hypot(*estimate["phase"])
    if not math.isfinite(modulus):
        return None
    return modulus / estimate["phase_se"]


def ward_z(estimate, target=WARD_TARGET_N5):
    if estimate is None:
        return None
    if not (math.isfinite(estimate["ward"]) and math.isfinite(estimate["ward_se"])):
        return None
    gap = abs(estimate["ward"] - target)
    if estimate["ward_se"] < SE_FLOOR:
        return 0.0 if gap < 1e-12 else None
    return gap / estimate["ward_se"]


def agreement(first, second):
    """Both components of the two start means lie within 3 combined blocked SEs."""
    out = {}
    passed = True
    for label, index, key in (("re", 0, "phase_re_se"), ("im", 1, "phase_im_se")):
        gap = abs(first["phase"][index] - second["phase"][index])
        limit = AGREEMENT_LIMIT_SE * math.sqrt(first[key] ** 2 + second[key] ** 2)
        ok = bool(gap <= limit)
        passed = passed and ok
        out[label] = {"gap": gap, "limit": limit, "pass": ok}
    out["pass"] = bool(passed)
    return out


def traversals(values, thresholds):
    """Low-to-high or high-to-low crossings between the two radial bands (24I traversals)."""
    low, high = thresholds
    state = 0
    crossings = 0
    for value in values:
        label = -1 if value <= low else 1 if value >= high else 0
        if label:
            crossings += int(label == -state)
            state = label
    return crossings


REQUIRED_STARTS = ("spread", "near_commuting")
START_FLAGS = ("qualifies", "ward_pass", "numerical_pass", "mobility_pass")


def finite_number(value):
    """A finite real number that is not a bool. Anything else leaves an SNR undefined (#847 P1-F1)."""
    if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)):
        return False
    return math.isfinite(float(value))


def valid_snr(value):
    """An SNR is |mean| / sd, so it is a finite real number >= 0. Anything else is undefined (amendment 4, I10)."""
    return finite_number(value) and float(value) >= 0.0


def malformed_starts(starts):
    """The reason the start records cannot be read as the frozen types, or None."""
    if not isinstance(starts, dict) or set(starts) != set(REQUIRED_STARTS):
        return "starts must name exactly " + " and ".join(REQUIRED_STARTS)
    for name in REQUIRED_STARTS:
        record = starts[name]
        if not isinstance(record, dict) or not isinstance(record.get("status"), str):
            return f"{name}: the record or its status is not usable"
        for flag in START_FLAGS:
            if type(record.get(flag)) is not bool:
                return f"{name}: {flag} is not a strict bool"
    return None


def decide(*, preflight_pass, regression_pass, starts, agree_pass):
    """Frozen verdict rules with the precedence fixed in amendment 2.

    starts maps each of REQUIRED_STARTS to: status, qualifies, snr_min, ward_pass, numerical_pass,
    mobility_pass. Malformed input is INCOMPLETE, never a verdict. Returns (verdict, reasons).
    """
    for label, flag in (("preflight_pass", preflight_pass), ("regression_pass", regression_pass),
                        ("agree_pass", agree_pass)):
        if type(flag) is not bool:
            return "INCOMPLETE", [f"{label} is not a strict bool, so no verdict is read from it"]
    if not preflight_pass:
        return "INCOMPLETE", ["N = 5 pre-flight FAIL is a blocker: fix the driver and re-freeze"]
    if not regression_pass:
        return "INCOMPLETE", ["N = 4 regression FAIL is a driver bug and blocks the SU(5) starts"]
    problem = malformed_starts(starts)
    if problem is not None:
        return "INCOMPLETE", ["start records are malformed: " + problem]
    for name in REQUIRED_STARTS:
        record = starts[name]
        if record["status"] == "BLOCKED-MIXING" or (record["status"] == "COMPLETE" and not record["qualifies"]):
            return "PILOT-BLOCKED-MIXING", [f"{name}: fails the block rule at the checkpoint or the end"]
    unfinished = [f"{name}: stopped with status {starts[name]['status']}" for name in REQUIRED_STARTS
                  if starts[name]["status"] != "COMPLETE"]
    if unfinished:
        return "INCOMPLETE", unfinished
    diagnostics = []
    for name in REQUIRED_STARTS:
        record = starts[name]
        if not valid_snr(record["snr_min"]):
            diagnostics.append(f"{name}: SNR undefined or outside [0, inf) at the measured precision")
        if not record["ward_pass"]:
            diagnostics.append(f"{name}: Ward identity outside 3 SE of {WARD_TARGET_N5:g}")
        if not record["numerical_pass"]:
            diagnostics.append(f"{name}: numerical gate failed")
        if not record["mobility_pass"]:
            diagnostics.append(f"{name}: radial mobility gate failed")
    if diagnostics:
        return "INCOMPLETE", diagnostics
    if not agree_pass:
        return "PILOT-NO-GO", ["the two starts disagree after mobility PASS"]
    weakest = min(float(starts[name]["snr_min"]) for name in REQUIRED_STARTS)
    if weakest < SNR_NO_GO:
        return "PILOT-NO-GO", [f"a qualified start has SNR {weakest:.3f} < {SNR_NO_GO:g}"]
    if weakest < SNR_PASS:
        return "PILOT-MARGINAL", [f"weakest SNR {weakest:.3f} lies in [{SNR_NO_GO:g}, {SNR_PASS:g})"]
    return "PILOT-QUALIFIES", [f"all SNR >= {SNR_PASS:g} (weakest {weakest:.3f})"]
