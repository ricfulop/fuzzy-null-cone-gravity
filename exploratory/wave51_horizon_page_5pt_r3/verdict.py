"""Frozen fail-closed reducer for W51-HORIZON-5PT-R3 (Task-0).

The reducer checks the transport bytes, the pinned inputs and the shape of every
mandatory measurement before it reads any scientific flag. Missing, skipped,
malformed or internally inconsistent evidence returns INVALID_FAIL_CLOSED.
Measured failures of the two R2 obstructions (area-scaled cavity convergence and
KLT coupled residue positivity) or a Regge exponent at or above 2 return
OBSTRUCTED_HORIZON_5PT_R3. Any other failed flag returns PARTIAL_HORIZON_5PT_R3.
"""
import base64
from decimal import Decimal
from fractions import Fraction
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import re
import uuid
import zlib

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "design_gate.json").read_text())
VERIFIED, PARTIAL, OBSTRUCTED, INVALID = DESIGN["labels"]
CORE = ("h1_commutator", "h1_intertwiner", "coupled_fixed", "coupled_smeared", "regge_no_overshoot")
RATIONAL = re.compile(r"-?[0-9]+(/[0-9]+)?")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def parse(raw):
    def unique(pairs):
        obj = dict(pairs)
        require(len(obj) == len(pairs), "duplicate JSON key")
        return obj

    def bad_constant(value):
        raise ValueError(f"invalid JSON number {value}")

    return json.loads(raw, object_pairs_hook=unique, parse_constant=bad_constant)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def number(value):
    require(type(value) in (int, float) and math.isfinite(value), "expected finite number")
    return value


def residual(value):
    require(number(value) >= 0, "negative residual")
    return value


def positive(value):
    require(number(value) > 0, "expected positive number")
    return value


def integer(value):
    require(type(value) is int, "expected integer")
    return value


def agrees(x, y, relative=1e-12):
    return math.isclose(number(x), number(y), rel_tol=relative, abs_tol=0.0)


def rational(text):
    require(type(text) is str and len(text) <= 400 and RATIONAL.fullmatch(text), "malformed rational")
    num, _, den = text.partition("/")
    den = int(den) if den else 1
    require(den > 0, "zero denominator")
    return Fraction(int(num), den)


def decimal(text):
    require(type(text) is str and 0 < len(text) <= 80, "malformed decimal")
    value = Decimal(text)
    require(value.is_finite(), "non-finite decimal")
    return value


def matrix(rows, size):
    require(type(rows) is list and len(rows) == size, "matrix size")
    for row in rows:
        require(type(row) is list and len(row) == size, "matrix size")
    return [[number(v) for v in row] for row in rows]


def eigenvalues(m):
    """Cyclic Jacobi eigenvalues of a small real symmetric matrix."""
    a = [row[:] for row in m]
    n = len(a)
    for _ in range(100):
        off = math.fsum(a[i][j] ** 2 for i in range(n) for j in range(n) if i != j)
        diag = math.fsum(a[i][i] ** 2 for i in range(n))
        if off <= 1e-34 * max(diag, 1e-300):
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                if a[p][q] == 0.0:
                    continue
                theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q])
                t = math.copysign(1.0, theta) / (abs(theta) + math.hypot(theta, 1.0))
                c = 1.0 / math.hypot(t, 1.0)
                s = t * c
                for k in range(n):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p], a[k][q] = c * akp - s * akq, s * akp + c * akq
                for k in range(n):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k], a[q][k] = c * apk - s * aqk, s * apk + c * aqk
    return sorted(a[i][i] for i in range(n))


def determinant(q):
    n = len(q)
    if n == 1:
        return q[0][0]
    return sum((-1) ** j * q[0][j] * determinant([row[:j] + row[j + 1:] for row in q[1:]]) for j in range(n))


def principal_minors(q):
    n = len(q)
    return [determinant([[q[i][j] for j in sub] for i in sub])
            for k in range(1, n + 1) for sub in combinations(range(n), k)]


def verify_transport(payload, ledger, transport):
    chunks, admissions, completions = {}, [], []
    for line in transport.splitlines():
        tag, rest = line.split(b" ", 1)
        if tag == b"R3_DATA":
            index, part = rest.split(b" ", 1)
            index = int(index)
            require(index not in chunks, "duplicate chunk")
            chunks[index] = part
        elif tag == b"R3_ADMITTED":
            admissions.append(parse(rest))
        elif tag == b"R3_LEDGER":
            completions.append(parse(rest))
        else:
            raise ValueError("unexpected transport record")
    observed, = completions
    admission, = admissions
    for key in ("host", "arch", "mem_available_KiB", "workers", "paid_usd",
                "openblas_num_threads", "omp_num_threads", "runId", "commit", "runner_exp_ref"):
        require(admission[key] == observed[key] == ledger[key], f"transport disagrees on {key}")
    for key, value in observed.items():
        require(ledger[key] == value, f"transport disagrees on {key}")
    for key in ("expId", "runId"):
        require(str(uuid.UUID(ledger[key])) == ledger[key], f"invalid {key}")
    require(ledger["host"] == "spark-0808" and ledger["arch"] == "aarch64", "wrong host")
    require(type(ledger["workers"]) is int and 1 <= ledger["workers"] <= 3, "worker limit")
    require(ledger["openblas_num_threads"] == ledger["omp_num_threads"] == 2, "thread limit")
    require(number(ledger["mem_available_KiB"]) >= 4 * 1024 ** 2, "memory admission")
    require(0 < number(ledger["rss_peak_KiB"]) < 2_500_000_000 // 1024, "RSS limit")
    require(0 < number(ledger["archive_gzip_bytes"]) < 2_500_000, "archive limit")
    require(number(ledger["wall_s"]) > 0 and number(ledger["paid_usd"]) == 0, "runtime or spend")
    require(len(chunks) == ledger["chunks"] and sorted(chunks) == list(range(len(chunks))), "missing chunks")
    compressed = base64.b64decode(b"".join(chunks[i] for i in range(len(chunks))), validate=True)
    decoder = zlib.decompressobj()
    decoded = decoder.decompress(compressed, 64_000_001)
    require(decoder.eof and not decoder.unused_data and len(decoded) <= 64_000_000, "bad compressed frame")
    require(decoded == payload and ledger["bytes"] == len(payload), "payload bytes disagree")
    require(ledger["sha256"] == digest(payload), "payload checksum")
    require(ledger["transport_sha256"] == digest(transport), "transport checksum")


def twice_cosh_minus_cos(x):
    """2 (cosh x - cos x) = 4 sum_k x^(4k+2) / (4k+2)!, free of cancellation."""
    return 4.0 * math.fsum(x ** (4 * k + 2) / math.factorial(4 * k + 2) for k in range(10))


def log2_slopes(rows, key):
    return [math.log2(b[key] / a[key]) for a, b in zip(rows, rows[1:])]


def h1_flags(h1, scale):
    d = DESIGN["h1"]
    rows = h1["rotation"]
    require([r["A"] for r in rows] == [2 ** e for e in d["rotation_exponents"]], "rotation rung missing or skipped")
    keys = ("comm_defect", "adapted_intertwiner_defect", "cg_intertwiner_defect", "leakage", "closed_form_defect",
            "k4_comm_defect", "k4_cg_intertwiner_defect", "k4_adapted_intertwiner_defect", "k4_closed_form_defect")
    for r in rows:
        require(integer(r["p"]) == r["A"] // 4 + 2, "wrong cavity level")
        require(integer(r["dps"]) >= d["precision_digits"], "insufficient working precision")
        for key in keys:
            positive(r[key])
        x = math.pi / r["p"]
        require(agrees(r["closed_form_defect"], twice_cosh_minus_cos(x), d["closed_form_relative"]),
                "area-scaled closed form does not close")
        require(agrees(r["k4_closed_form_defect"], 2 * math.cosh(x) - math.sqrt(3), d["closed_form_relative"]),
                "fixed-level closed form does not close")
    lo, hi = d["slope_window_A2"]

    def order_two(key):
        return all(lo <= s <= hi for s in log2_slopes(rows, key))

    last = rows[-1]
    control = d["k4_control"]
    by_area = {r["A"]: r for r in rows}
    k4_match = all(abs(by_area[a]["k4_comm_defect"] - c) <= control["tolerance"] and
                   abs(by_area[a]["k4_cg_intertwiner_defect"] - i) <= control["tolerance"]
                   for a, c, i in zip(control["areas"], control["comm"], control["intertwiner"]))
    k4_floor = all(min(r["k4_comm_defect"], r["k4_cg_intertwiner_defect"],
                       r["k4_adapted_intertwiner_defect"]) >= control["floor"] for r in rows)
    flags = {
        "h1_commutator": order_two("comm_defect") and
                         last["comm_defect"] <= d["final_over_control_max"] * last["k4_comm_defect"],
        "h1_intertwiner": order_two("adapted_intertwiner_defect") and
                          last["adapted_intertwiner_defect"] <= d["final_over_control_max"] * last["k4_cg_intertwiner_defect"],
        "h1_cg_and_leakage": all(s <= d["slope_max_A1"] for key in ("cg_intertwiner_defect", "leakage")
                                 for s in log2_slopes(rows, key)),
        "h1_closed_form": order_two("closed_form_defect"),
        "h1_k4_control": k4_match and k4_floor,
    }

    dense = h1["dense"]
    require([row["A"] for row in dense] == d["dense_areas"], "dense rung missing or skipped")
    for row in dense:
        require(row["compared"] == 12 and row["skipped"] == 0, "dense comparison skipped")
        require(len(row["errors"]) == 12 and len(row["matrix_dims"]) == 12 and
                all(type(v) is int and v > 0 for v in row["matrix_dims"]), "missing dense measurements")
        require(max(map(residual, row["errors"])) > 0, "all-zero dense placeholder")
        require(agrees(row["max_error"], max(row["errors"])), "inconsistent dense maximum")
    flags["dense"] = all(r["max_error"] <= d["dense_tolerance"] for r in dense)

    counting = h1["counting"]
    require([row["W"] for row in counting] == [292, 411], "missing counting sector")
    mins = scale["A_min"]
    for row in counting:
        require([r["A"] for r in row["rows"]] == d["areas"], "counting grid mismatch")
        floor = max(*d["audit_area_min"], number(mins[str(row["W"])]))
        require(all(number(r["actual"]) > floor for r in row["rows"]), "area below species minimum")
        require(all(positive(r["uv_edge"]) and positive(r["staircase_abs"]) for r in row["rows"]),
                "missing UV/staircase diagnostic")
    flags["counting"] = all(abs(number(r["c_log"]) + 1.5) <= d["clog_tolerance"] for r in counting)

    page = h1["page"]
    require([(row["W"], row["variant"]) for row in page] ==
            [(292, "area_scaled"), (292, "fixed_k4"), (411, "area_scaled"), (411, "fixed_k4")], "missing Page branch")
    page_ok, page_control = True, True
    for row in page:
        w = str(row["W"])
        require(agrees(scale["cell_area"][w], d["cell_area"][w]), "cell area anchor moved")
        expected_k = 4 if row["variant"] == "fixed_k4" else max(d["page_p_floor"], int(d["cell_area"][w] // 4) + 2) - 2
        require(integer(row["level_k"]) == expected_k, "wrong cavity level in Page branch")
        full, ctrl = row["full"], row["control"]
        require(len(full) == len(ctrl) == 9, "incomplete Page trajectory")
        for branch in (full, ctrl):
            for i, v in enumerate(branch):
                require(0 <= number(v) <= min(i, 8 - i) * math.log(2) + d["entropy_tolerance"],
                        "Page entropy outside independent rank bound")
        positive(row["hamiltonian_delta"])
        ablation = max(abs(x - y) for x, y in zip(full[1:-1], ctrl[1:-1]))
        page_ok &= ablation >= d["ablation_signal_floor"] and residual(row["norm_error"]) <= d["entropy_tolerance"]
        if row["variant"] == "fixed_k4":
            ref = d["r2_page"][w]
            page_control &= all(abs(x - y) <= d["page_control_tolerance"]
                                for x, y in zip(full + ctrl, ref["full"] + ref["control"]))
    flags["page"] = page_ok
    flags["page_control"] = page_control

    cavity = h1["cavity"]
    flags["cavity"] = (number(cavity["gsl"]) > 0 and number(cavity["ssa"]) >= 0 and
                       abs(number(cavity["gsl"]) - number(cavity["relative_entropy"])) <= d["entropy_tolerance"]
                       and residual(cavity["kms_error"]) <= d["entropy_tolerance"])
    require(type(h1["theorem_a"]) is dict and len(h1["theorem_a"]) > 0, "missing Theorem A report")
    return flags


def states_for(j):
    d = DESIGN["h2"]
    return [s for s in d["states"] if d["helicity_weight"][s] <= j]


def check_block(block, j, exact_required):
    d = DESIGN["h2"]
    require(block["J"] == j and block["states"] == states_for(j), "block spin or states mismatch")
    n = len(block["states"])
    m = matrix(block["matrix"], n)
    size = max(abs(v) for row in m for v in row)
    require(all(abs(m[i][k] - m[k][i]) <= d["consistency_relative"] * size for i in range(n) for k in range(n)),
            "residue block not symmetric")
    low = eigenvalues(m)[0]
    if not exact_required:
        return low >= -d["psd_relative"] * size, low, size
    q = [[rational(v) for v in row] for row in matrix_shape(block["exact"], n)]
    require(all(q[i][k] == q[k][i] for i in range(n) for k in range(n)), "exact block not symmetric")
    scale = [positive(v) for v in block["scale"]]
    require(len(scale) == n, "scale size")
    require(all(abs(m[i][k] - scale[i] * scale[k] * float(q[i][k])) <=
                d["consistency_relative"] * max(size, 1e-300) for i in range(n) for k in range(n)),
            "float block disagrees with exact certificate")
    psd = all(minor >= 0 for minor in principal_minors(q))
    # A certified-PSD block whose float spectrum is clearly negative is inconsistent evidence.
    require(not psd or low >= -d["psd_relative"] * max(size, 1e-300), "exact and float spectra disagree")
    return psd, low, size


def matrix_shape(rows, size):
    require(type(rows) is list and len(rows) == size and all(type(r) is list and len(r) == size for r in rows),
            "matrix size")
    return rows


def h2_flags(h2):
    d = DESIGN["h2"]
    four = h2["four"]
    fixed = four["fixed"]
    require([row["n"] for row in fixed] == d["levels"], "residue level missing or skipped")
    coupled_fixed = True
    for row in fixed:
        n = row["n"]
        blocks = row["blocks"]
        require([b["J"] for b in blocks] == list(range(1, 2 * n + 5)), "residue spin missing or skipped")
        level_size, trace = 0.0, 0.0
        for b in blocks:
            psd, _, size = check_block(b, b["J"], True)
            if b["J"] <= 2 * n + 2:
                coupled_fixed &= psd
                level_size = max(level_size, size)
                trace += sum(b["matrix"][i][i] for i in range(len(b["states"])))
        require(trace > 0, "all-zero residue placeholder")
        for b in blocks[2 * n + 2:]:
            require(all(rational(v) == 0 for r in b["exact"] for v in r) and
                    all(abs(v) <= d["beyond_relative"] * level_size for r in b["matrix"] for v in r),
                    "support beyond the leading spin")
    smeared = four["smeared"]
    require([row["s"] for row in smeared] == d["smeared_s"], "smeared energy missing or skipped")
    lo_t, hi_t = d["smearing_interval"]
    coupled_smeared = True
    for row in smeared:
        s = row["s"]
        levels = [n for n in range(1, 1000) if lo_t < s / n < hi_t]
        require(row["levels"] == levels, "smeared level window mismatch")
        top = 2 * levels[-1] + 2
        blocks = row["blocks"]
        require([b["J"] for b in blocks] == list(range(1, top + 3)), "smeared spin missing or skipped")
        level_size = 0.0
        for b in blocks:
            psd, _, size = check_block(b, b["J"], False)
            if b["J"] <= top:
                coupled_smeared &= psd
                level_size = max(level_size, size)
        require(level_size > 0, "all-zero smeared placeholder")
        for b in blocks[top:]:
            require(all(abs(number(v)) <= d["beyond_relative"] * level_size for r in b["matrix"] for v in r),
                    "smeared support beyond the leading spin")

    legacy = four["legacy"]
    legacy_ok = [integer(v) for v in legacy["det_n1_J3"]] == d["legacy_det_n1_J3"]
    minima = legacy["minima"]
    require(len(minima) == 3 and all(len(r) == 2 for r in minima), "legacy control missing")
    legacy_ok &= all(abs(number(x) - y) <= d["legacy_tolerance"]
                     for r, ref in zip(minima, d["legacy_minima"]) for x, y in zip(r, ref))

    det = [integer(v) for v in four["klt_det_n1_J3"]]
    require(len(det) == 2 and det[1] > 0, "missing KLT determinant")
    block = fixed[0]["blocks"][2]
    q = [[rational(v) for v in r] for r in block["exact"]]
    scaled = float(determinant(q)) * math.prod(v * v for v in block["scale"])
    require(math.isclose(det[0] / det[1], scaled, rel_tol=1e-9, abs_tol=1e-300), "KLT determinant inconsistent")

    contour = four["contour"]
    require(len(contour) >= d["contour_min"], "contour evidence missing")
    require(max(map(residual, contour)) <= d["contour_tolerance"], "contour mismatch")

    flags = {
        "coupled_fixed": coupled_fixed,
        "coupled_smeared": coupled_smeared,
        "legacy_control": legacy_ok,
        "factorization": residual(four["gram_defect"]) <= d["gram_tolerance"] and det[0] > 0,
    }

    five = h2["five"]
    fd = d["five"]
    points = integer(five["points"])
    require(points >= fd["min_points"], "too few random kinematic points")
    checks = five["checks"]
    require(sorted(checks) == sorted(fd["coverage"]), "five-point check missing or unrecognized")
    for name, sectors in fd["coverage"].items():
        entry = checks[name]
        require(sorted(entry) == sorted(sectors), "five-point sector coverage")
        worst = 0.0
        for sector in sectors:
            require(sorted(entry[sector]) == sorted(fd["forms"]), "five-point form coverage")
            for form in fd["forms"]:
                values = entry[sector][form]
                require(type(values) is list and len(values) >= points, "five-point check skipped")
                worst = max(worst, max(map(residual, values)))
        flags[name] = worst <= fd["tolerance"][name]

    flags.update(regge_flags(h2["regge"]))
    return flags


def regge_flags(rg):
    d = DESIGN["h2"]["regge"]
    require(rg["method"] == "klt_five_point", "rejected Regge method")
    rows = rg["rows"]
    known = DESIGN["h2"]["five"]["sectors"]
    overshoot, ok = False, True
    for r in rows:
        require(r["sector"] in known and r["form"] in d["forms"], "unrecognized Regge row")
        slopes = [number(v) for v in r["local_slopes"]]
        s = [positive(v) for v in r["s_grid"]]
        require(len(s) >= d["min_s_points"] and all(a < b for a, b in zip(s, s[1:])), "Regge energy grid")
        require(math.log10(s[-1] / s[0]) >= d["min_s_decades"], "Regge energy span")
        require(len(slopes) == len(s) - 1 and r["alpha"] == slopes[-1], "Regge exponent not the last local slope")
        t1, t2 = map(number, r["t"])
        require(t1 < 0 and t2 < 0, "Regge transfer not spacelike")
        require(number(r["T_max"]) == d["T_max"][r["form"]], "Regge tension window")
        require(agrees(r["predicted"], 2 + (t1 + t2) / r["T_max"]), "Regge prediction inconsistent")
        overshoot |= any(v >= d["upper"] for v in slopes)
    for sector in d["sectors"]:
        for form in d["forms"]:
            group = [r for r in rows if r["sector"] == sector and r["form"] == form]
            require(len(group) >= d["min_rows"], "Regge rows missing")
            for a, b in zip(group, group[1:]):
                require(a["t"][0] < b["t"][0] < 0 and a["t"][1] < b["t"][1] < 0, "Regge transfers not ordered toward 0")
            require(max(abs(v) for v in group[-1]["t"]) <= d["last_t_max_abs"], "Regge forward approach missing")
            for r in group:
                slopes = r["local_slopes"]
                alpha, (t1, t2) = r["alpha"], r["t"]
                ok &= abs(slopes[-1] - slopes[-2]) <= d["converged"]
                if form == "fixed":
                    ok &= abs(alpha - r["predicted"]) <= d["trajectory_tolerance"]
                else:
                    ok &= 2 + t1 + t2 - d["trajectory_tolerance"] <= alpha <= r["predicted"] + d["trajectory_tolerance"]
            ok &= group[-1]["alpha"] > d["approach_floor"]
            checks = rg["validation"][sector][form]
            require(len(checks) >= d["min_validation"], "Regge validation missing")
            grid = [positive(c["s"]) for c in checks]
            require(all(a < b for a, b in zip(grid, grid[1:])), "Regge validation grid")
            ok &= residual(checks[-1]["rel_dev"]) <= d["validation_max"]
            for c in checks:
                residual(c["rel_dev"])
    return {"regge_no_overshoot": not overshoot, "regge": ok and not overshoot}


def h3_flags(h3, scale, species):
    d = DESIGN["h3"]
    mp = DESIGN["scale"]["MP_GeV"]
    values = h3["wilson"]["values"]
    require(sorted(values) == sorted(d["keys"]), "Wilson key set")
    parsed = {k: decimal(v) for k, v in values.items()}
    klt = h3["wilson"]["klt"]
    for key in ("g0", "g2", "g3", "c_eh", "c_4psi"):
        decimal(klt[key])
    flags = {"wilson": parsed["c_hh"] == 0 and parsed["c_R2"] == 0}

    gate = h3["gate"]
    require(gate["gate_sha256"] == d["gate_sha256"] and gate["bounds_sha256"] == d["bounds_sha256"] and
            gate["acceptance"] == "AMD-01", "unpinned live gate")
    rungs = gate["rungs"]
    require([[r["label"], r["mass_gev"]] for r in rungs] == d["rungs"], "gate rung missing or moved")
    covariant = True
    status = {}
    for r in rungs:
        units = r["units"]
        require(sorted(units) == sorted(d["units"]), "gate unit convention missing")
        for unit in d["units"]:
            require(units[unit]["status"] in d["statuses"], "unknown gate status")
        if r["label"] in d["rejected_rungs"]:
            require(all(units[u]["status"] == d["rejected_status"] for u in d["units"]),
                    "out-of-scope rung not fail-closed")
        else:
            covariant &= len({units[u]["status"] for u in d["units"]}) == 1
        status[r["label"]] = [units[u]["status"] for u in d["units"]]
    flags["amd01"] = covariant and status["Lambda_sp_411"] == ["ADMISSIBLE", "ADMISSIBLE"]

    a = h3["a13"]
    roots = {row["result"]["alpha"]: row["result"]["roots"][-1]["root"] for row in species["rows"]}
    horizons = a["horizons"]
    require([h["alpha"] for h in horizons] == d["a13_horizons"], "A13 horizon missing")
    energies = []
    for h in horizons:
        require(h["root_gev"] == roots[h["alpha"]], "A13 root differs from pinned species record")
        require(agrees(h["energy_over_mp"], h["root_gev"] * math.sqrt(h["alpha"]) / mp), "A13 energy does not close")
        energies.append(h["energy_over_mp"])
    require(a["ceiling_gev"] == d["a13_ceiling_gev"] == roots[d["a13_alpha"]], "A13 ceiling anchor")
    lam = scale["canonical"] / mp
    require(agrees(a["lambda_sp_over_mp"], lam), "A13 threshold anchor")
    eik = a["eikonal"]
    require(eik["J"] == d["eikonal_J"] and agrees(eik["mass_over_mp"], lam), "eikonal probe definition")
    rows = eik["rows"]
    require(len(rows) >= 4, "eikonal rows missing")
    for r in rows:
        require(agrees(r["energy_over_mp"], lam * math.sqrt(positive(r["alpha"]))), "eikonal energy does not close")
        residual(r["two_delta"])
    require(all(x["alpha"] < y["alpha"] for x, y in zip(rows, rows[1:])), "eikonal grid order")
    brackets = [(x, y) for x, y in zip(rows, rows[1:])
                if x["two_delta"] < d["eikonal_threshold"] <= y["two_delta"]]
    if brackets:
        x, y = brackets[0]
        boundary = positive(eik["boundary_alpha"])
        require(x["alpha"] <= boundary <= y["alpha"], "eikonal boundary outside its bracket")
        e_eik = eik["boundary_energy_over_mp"]
        require(agrees(e_eik, lam * math.sqrt(boundary)), "eikonal boundary energy does not close")
        expected = "eikonal_artifact" if e_eik <= energies[-1] else "perturbative_species_bound"
        require(a["classification"] == expected, "A13 classification inconsistent")
        flags["a13"] = lam < min(energies) and lam < e_eik
    else:
        require(eik["boundary_alpha"] is None and a["classification"] == "unbracketed", "unbracketed boundary")
        flags["a13"] = False
    return flags


def scale_flags(scale, card):
    mp = DESIGN["scale"]["MP_GeV"]
    require(scale["W"] == card["W"] == 411 and scale["g_uv"] == card["g*_UV"] == 186, "wrong species card")
    require(agrees(scale["canonical"], card["Lambda_sp"]) and agrees(scale["M_SMG"], DESIGN["scale"]["M_SMG"]),
            "missing or inconsistent ledger reference")
    require(agrees(scale["prior"], DESIGN["scale"]["prior"], 2e-10), "wrong prior calibration")
    require(agrees(scale["shift_relative"], (scale["prior"] - scale["canonical"]) / scale["canonical"]),
            "calibration shift does not close")
    require(number(scale["alpha"]) == DESIGN["scale"]["alpha"] and
            scale["high_alpha_ceiling"] == DESIGN["h3"]["a13_ceiling_gev"], "missing high-alpha ceiling")
    require(all(agrees(scale["A_min"][str(w)], 4 * math.pi * 8 * math.pi * (mp / scale["canonical"]) ** 2 * w / 411)
                for w in (292, 411)), "canonical areas inconsistent")
    return {"scale": True}


def evaluate(payload, ledger, transport, card_bytes, species_bytes):
    """Check bytes and mandatory measurements before selecting a scientific verdict."""
    try:
        verify_transport(payload, ledger, transport)
        require(digest(card_bytes) == DESIGN["card_sha256"], "unpinned parameter card")
        require(digest(species_bytes) == DESIGN["species_sha256"], "unpinned species record")
        evidence = parse(payload)
        require(sorted(evidence) == ["h1", "h2", "h3", "scale"], "evidence sections")
        card, species = parse(card_bytes), parse(species_bytes)
        outcome = scale_flags(evidence["scale"], card)
        outcome.update(h1_flags(evidence["h1"], evidence["scale"]))
        outcome.update(h2_flags(evidence["h2"]))
        outcome.update(h3_flags(evidence["h3"], evidence["scale"], species))
        require(all(type(v) is bool for v in outcome.values()), "non-boolean flag")
    except (KeyError, IndexError, ValueError, TypeError, AttributeError, OverflowError, ArithmeticError,
            RecursionError, zlib.error) as exc:
        return {"verdict": INVALID, "error": str(exc), "flags": {}, "obstructions": []}
    obstructions = [k for k in CORE if not outcome[k]]
    if all(outcome.values()):
        label = VERIFIED
    elif obstructions:
        label = OBSTRUCTED
    else:
        label = PARTIAL
    return {"verdict": label, "flags": outcome, "obstructions": obstructions}
