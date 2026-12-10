"""Frozen reducer for authenticated-shape numerical evidence and measured gates."""
import base64
import hashlib
import json
import math
from pathlib import Path
import uuid
import zlib

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "design_gate.json").read_text())
VERIFIED, PARTIAL, OBSTRUCTED, INVALID = DESIGN["labels"]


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


def agrees(x, y, relative=1e-12):
    return math.isclose(number(x), number(y), rel_tol=relative, abs_tol=0.0)


def verify_transport(payload, ledger, transport):
    chunks, admissions, completions = {}, [], []
    for line in transport.splitlines():
        tag, rest = line.split(b" ", 1)
        if tag == b"R2_DATA":
            index, part = rest.split(b" ", 1)
            index = int(index)
            require(index not in chunks, "duplicate chunk")
            chunks[index] = part
        elif tag == b"R2_ADMITTED":
            admissions.append(parse(rest))
        elif tag == b"R2_LEDGER":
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
    require(number(ledger["mem_available_KiB"]) >= 4 * 1024**2, "memory admission")
    require(0 < number(ledger["rss_peak_KiB"]) < 2_400_000_000 // 1024, "RSS limit")
    require(0 < number(ledger["archive_gzip_bytes"]) < 2_500_000, "archive limit")
    require(number(ledger["wall_s"]) > 0 and number(ledger["paid_usd"]) == 0, "runtime or spend")
    require(len(chunks) == ledger["chunks"] and sorted(chunks) == list(range(len(chunks))), "missing chunks")
    compressed = base64.b64decode(b"".join(chunks[i] for i in range(len(chunks))), validate=True)
    decoder = zlib.decompressobj()
    decoded = decoder.decompress(compressed, 16_000_001)
    require(decoder.eof and not decoder.unused_data and len(decoded) <= 16_000_000, "bad compressed frame")
    require(decoded == payload and ledger["bytes"] == len(payload), "payload bytes disagree")
    require(ledger["sha256"] == digest(payload), "payload checksum")
    require(ledger["transport_sha256"] == digest(transport), "transport checksum")


def flags(evidence, card):
    h = evidence["horizon"]
    a, b = DESIGN["areas"][:2]
    dense = h["dense"]
    require([row["A"] for row in dense] == [a, b], "dense rung missing or skipped")
    for row in dense:
        require(row["compared"] == 12 and row["skipped"] == 0, "dense comparison skipped")
        require(len(row["errors"]) == 12 and all(type(v) is int and v > 0 for v in row["matrix_dims"])
                and len(row["matrix_dims"]) == 12, "missing dense measurements")
        require(max(map(residual, row["errors"])) > 0, "all-zero dense placeholder")
        require(agrees(row["max_error"], max(row["errors"])), "inconsistent dense maximum")
    counting = h["counting"]
    require([row["W"] for row in counting] == [292, 411], "missing counting sector")
    mins = evidence["scale"]["A_min"]
    for row in counting:
        require([r["A"] for r in row["rows"]] == DESIGN["areas"], "counting grid mismatch")
        floor = max(*DESIGN["audit_area_min"], number(mins[str(row["W"])]))
        require(all(number(r["actual"]) > floor for r in row["rows"]), "area below species minimum")
        require(all(number(r["uv_edge"]) > 0 and residual(r["staircase_abs"]) > 0
                    for r in row["rows"]), "missing UV/staircase diagnostic")
    rotation = h["rotation"]
    require([r["A"] for r in rotation] == DESIGN["areas"], "missing rotation rung")
    for row in rotation:
        require(residual(row["native_comm_defect"]) > 0, "missing native rotation defect")
    page = h["page"]
    require([row["W"] for row in page] == [292, 411], "missing Page sector")
    ablation = []
    for row in page:
        full, control = row["full"], row["control"]
        require(len(full) == len(control) == 9, "incomplete Page trajectory")
        for branch in (full, control):
            for i, v in enumerate(branch):
                require(0 <= number(v) <= min(i, 8-i)*math.log(2)+DESIGN["entropy_tolerance"],
                        "Page entropy outside independent rank bound")
        ablation.append(max(abs(x-y) for x, y in zip(full[1:-1], control[1:-1])))
        require(residual(row["hamiltonian_delta"]) > 0, "ablation changed no cross term")
    cavity = h["cavity"]

    s = evidence["scattering"]
    require(len(s["tree_soft"]) >= 24 and len(s["collinear"]) >= 24 and len(s["double_soft"]) >= 4,
            "incomplete randomized scattering evidence")
    require(len(s["contour"]) == 5, "contour evidence missing")
    contacts = s["contacts"]
    require(contacts["box_scope"] == "eikonal", "box included as contact")
    contact_values = [number(contacts[k]) for k in ("photon", "fermion")]
    require(all(x > 0 for x in contact_values), "vanishing contact")
    require(all(abs(actual-target) < DESIGN["contact_tolerance"]
                for actual,target in zip(contact_values,DESIGN["contact_targets"])), "wrong contact normalization")
    require(len(contacts["soft_residuals"]) >= 12, "contact radiation evidence missing")
    elastic = s["elastic"]
    require([r["n"] for r in elastic] == [1, 2, 3, 4, 5], "elastic levels missing")
    require(all(len(r["active"]) == 2*r["n"]-1 for r in elastic), "elastic spins missing")
    coupled = s["coupled"]
    require([r["n"] for r in coupled] == [1, 2, 3], "coupled levels missing")

    regge = s["regge"]
    require(regge["method"] != "product_proxy", "rejected Regge proxy")
    regge_pass = False
    if regge["method"] == "physical_five_point":
        require(len(regge["rows"]) >= 4, "missing fixed-transfer rows")
        prev_t = (-math.inf, -math.inf)
        prev_alpha = -math.inf
        for i, r in enumerate(regge["rows"]):
            t1, t2 = map(number, r["t"])
            alpha = number(r["alpha"])
            require(prev_t[0] < t1 < 0 and prev_t[1] < t2 < 0 and alpha > prev_alpha,
                    "invalid forward trajectory")
            cap = DESIGN["reference_regge_upper"] if i == 0 else DESIGN["forward_regge_upper"]
            require(alpha < cap, "Regge exponent outside frozen bound")
            require(len(r["local_slopes"]) >= 3 and
                    all(number(x) < cap for x in r["local_slopes"]), "unresolved Regge tail")
            prev_t, prev_alpha = (t1, t2), alpha
        regge_pass = prev_alpha > DESIGN["forward_regge_last_floor"]
    else:
        require(regge == {"method": "unresolved", "rows": []}, "unrecognized Regge evidence")

    scale = evidence["scale"]
    require(scale["W"] == card["W"] == 411 and scale["g_uv"] == card["g*_UV"] == 186, "wrong species card")
    require(agrees(scale["canonical"], card["Lambda_sp"]) and agrees(scale["M_SMG"], 3.29e15),
            "missing or inconsistent ledger reference")
    require(agrees(scale["prior"], 4.012193641e16, 2e-10), "wrong prior calibration")
    require(agrees(scale["shift_relative"], (scale["prior"]-scale["canonical"])/scale["canonical"]),
            "calibration shift does not close")
    require(number(scale["alpha"]) == 1000.5 and 1.048e16 < number(scale["high_alpha_ceiling"]) < 1.050e16,
            "missing high-alpha ceiling")
    require(all(agrees(mins[str(w)], 4*math.pi*8*math.pi*(2.43536e18/scale["canonical"])**2*w/411)
                for w in (292, 411)), "canonical areas inconsistent")

    return {
        "dense": all(r["max_error"] <= DESIGN["dense_tolerance"] for r in dense),
        "counting": all(abs(number(r["c_log"])+1.5) <= DESIGN["clog_tolerance"] for r in counting),
        "rotation": all(residual(r["root_comm_defect"]) <= DESIGN["rotation_tolerance"] and
                        residual(r["intertwiner_defect"]) <= DESIGN["rotation_tolerance"] and
                        residual(r["casimir_defect"]) <= DESIGN["rotation_tolerance"] for r in rotation),
        "native_embedding": all(residual(r["native_comm_defect"]) <= DESIGN["rotation_tolerance"] and
                                residual(r["native_intertwiner_defect"]) <= DESIGN["rotation_tolerance"]
                                for r in rotation),
        "page": min(ablation) >= DESIGN["ablation_signal_floor"] and
                all(residual(r["norm_error"]) <= DESIGN["entropy_tolerance"] for r in page),
        "cavity": (number(cavity["gsl"]) > 0 and number(cavity["ssa"]) >= 0 and
                   abs(number(cavity["gsl"]) - number(cavity["relative_entropy"])) <= DESIGN["entropy_tolerance"]
                   and residual(cavity["kms_error"]) <= DESIGN["entropy_tolerance"]),
        "tree_soft": max(map(residual, s["tree_soft"]+s["double_soft"])) <= DESIGN["soft_tolerance"],
        "collinear": max(map(residual, s["collinear"])) <= DESIGN["collinear_tolerance"],
        "contour": max(map(residual, s["contour"])) <= DESIGN["contour_tolerance"],
        "contact_soft": max(map(residual, contacts["soft_residuals"])) <= DESIGN["soft_tolerance"],
        "contact_completion": contacts["completion"] == "global" and number(contacts["ward_error"]) >= 0
                              and contacts["ward_error"] <= DESIGN["soft_tolerance"],
        "elastic": all(min(map(number, r["active"])) > 0 for r in elastic),
        "coupled": all(len(r["minima"]) == 2 and min(map(number, r["minima"])) >= -1e-12 for r in coupled),
        "regge": regge_pass,
        "scale": True,
    }


def evaluate(payload, ledger, transport, card_bytes):
    """Check bytes and mandatory measurements before selecting a scientific verdict."""
    try:
        verify_transport(payload, ledger, transport)
        require(digest(card_bytes) == DESIGN["card_sha256"], "unpinned parameter card")
        evidence = parse(payload)
        outcome = flags(evidence, parse(card_bytes))
        # Evaluate even fields masked behind a failed condition for sign/finiteness.
        for section in (evidence["horizon"]["rotation"],):
            for row in section:
                for key, value in row.items():
                    if key.endswith("defect"):
                        residual(value)
        if evidence["scattering"]["contacts"]["ward_error"] is not None:
            residual(evidence["scattering"]["contacts"]["ward_error"])
    except (KeyError, ValueError, TypeError, OverflowError, ArithmeticError, zlib.error) as exc:
        return {"verdict": INVALID, "error": str(exc), "flags": {}}
    if all(outcome.values()):
        label = VERIFIED
    elif not outcome["native_embedding"] and not outcome["coupled"]:
        label = OBSTRUCTED
    else:
        label = PARTIAL
    return {"verdict": label, "flags": outcome}
