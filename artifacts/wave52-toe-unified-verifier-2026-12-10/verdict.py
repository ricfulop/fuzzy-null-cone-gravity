"""Frozen verification contract for the pinned Finish Line A benchmark."""
from base64 import b64decode
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import subprocess
import zlib

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "design_gate.json").read_bytes())
REJECT = "INVALID_FAIL_CLOSED"
PASS = "PINNED_FINISH_LINE_A_VERIFIED"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def finite_tree(value, *, no_null=False):
    if isinstance(value, dict):
        for item in value.values():
            finite_tree(item, no_null=no_null)
    elif isinstance(value, list):
        for item in value:
            finite_tree(item, no_null=no_null)
    elif isinstance(value, float):
        require(math.isfinite(value), "nonfinite report value")
    elif value is None:
        require(not no_null, "null card value")


def _unique(pairs):
    data = {}
    for key, value in pairs:
        require(key not in data, f"duplicate JSON key {key}")
        data[key] = value
    return data


def parse(blob):
    value = json.loads(blob, object_pairs_hook=_unique)
    finite_tree(value)
    return value


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def digest(blob):
    return sha256(blob).hexdigest()


def read_sources(repo):
    sources = {}
    for name, item in DESIGN["sources"].items():
        raw = subprocess.check_output(
            ["git", "show", item["commit"] + ":" + item["path"]], cwd=repo
        )
        require(digest(raw) == item["sha256"], f"pinned bytes: {name}")
        sources[name] = parse(raw)
    return sources


def close(archived, fresh, label, *, rel=2e-8, absolute=0):
    require(type(archived) in (float, int) and type(fresh) in (float, int)
            and math.isclose(archived, fresh, rel_tol=rel, abs_tol=absolute), label)


def verify_rank(evidence, fresh):
    decay = evidence["rge"]["decay"]
    mix = evidence["parameters"]["y_mix"]
    close(decay["y_mix"], mix, "VL mixing")
    for species in ("q", "d"):
        singular = decay[species + "_singular_values"]
        require(len(singular) == 2 and all(s > 0 for s in singular), "VL rank")
        widths = decay[species + "_width_matrix_eigenvalues_GeV"]
        require(len(widths) == 2 and all(w > 0 for w in widths), "VL widths")
        mass = decay[f"fixed_M_{species.upper()}_GeV"]
        for index, (s, width) in enumerate(zip(singular, widths, strict=True)):
            close(s, abs(mix), "VL singular values vs texture")
            close(width, mass * s * s / (32 * math.pi if species == "q" else 16 * math.pi),
                  "VL widths vs singular values")
            if fresh:
                close(width, fresh[species + "_width_matrix_eigenvalues_GeV"][index], "VL width replay")
        close(decay[f"tau_{species.upper()}_s"], 6.582119569e-25 / min(widths), "VL lifetime")
        require(decay[f"n_stable_{species.upper()}"] == 0, "VL stable state")


def verify_reheat(evidence, fresh):
    rh = evidence["cosmology"]["reheating"]
    quad = rh["quadrature_verification"]
    for key, ceiling in DESIGN["quadrature_errors"].items():
        require(0 < quad[key] <= ceiling, f"quadrature error: {key}")
        if fresh:
            close(quad[key], fresh["quadrature"][key], f"quadrature replay: {key}",
                  rel=0.05, absolute=5e-14)

    stress = rh["tfrag_2to2_sensitivity"]
    rows = stress["rows"]
    control = stress["no_2to2_control"]
    expected = set(product((.25, .5, 1., 2.), ("none", "sqrt_one_minus_mH_over_ES_squared", "one_minus_mH_over_ES_squared"),
                           ("bose", "maxwell_boltzmann")))
    actual = {(r["rate_normalization"], r["phase_space"], r["statistics"]) for r in rows}
    require(len(rows) == 24 and actual == expected, "T_frag stress grid")
    m_phi = evidence["parameters"]["M_Phi1"]
    for row in (*rows, control):
        require(row["solved"] is True and row["T_frag_GeV"] > m_phi, "T_frag thermal floor")
        close(row["T_over_MPhi1"], row["T_frag_GeV"] / m_phi, "T_frag ratio")
        if row is not control:
            close(row["rel_to_baseline"], row["T_frag_GeV"] / rh["T_frag_GeV"] - 1, "T_frag baseline ratio")
    temps = [row["T_frag_GeV"] for row in (*rows, control)]
    for key, expected_value in (("T_frag_min_GeV", min(temps)), ("T_frag_max_GeV", max(temps)),
                                ("T_frag_over_MPhi1_min", min(temps) / m_phi),
                                ("rel_spread", max(temps) / min(temps) - 1)):
        close(stress[key], expected_value, "T_frag " + key)
    if fresh:
        for row, replay in zip((*rows, control), fresh["stress"], strict=True):
            for key in ("T_frag_GeV", "T_max_GeV"):
                close(row[key], replay[key], "T_frag solver replay", rel=1e-6)
            if row is not control:
                close(row["G_22_eq_GeV"], replay["G_22_eq_GeV"], "T_frag scattering replay",
                      rel=1e-5, absolute=1e-10)

    wall = evidence["cosmology"]["wall"]
    t_ann = max(wall["T_ann"], wall["physical_gstar"]["T_ann_GeV"])
    tc = wall["T_c_unbiased"]
    close(tc, rh["T_c_Z2_GeV"], "wall T_c cross-bind")
    for key, bath in (("coherent", rh["T_reh_GeV"]), ("fragmented", rh["T_frag_GeV"])):
        row = wall["histories"][key]
        t_form = tc if bath > tc else rh["fragmented_switch_point"]["T_GeV"]
        close(row["T_form_GeV"], t_form, "wall T_form")
        close(row["T_form_over_T_ann"], t_form / t_ann, "wall T_form/T_ann")
        require(row["forms_before_annihilation"] is True and t_form > t_ann, "wall ordering")
    if fresh:
        wall_replay = fresh["wall"]
        for key in ("T_c_unbiased", "T_ann"):
            close(wall[key], wall_replay[key], "wall solver replay")
        close(wall["physical_gstar"]["T_ann_GeV"], wall_replay["physical_gstar"]["T_ann_GeV"],
              "wall physical T_ann replay")
        for key in wall["histories"]:
            close(wall["histories"][key]["T_form_GeV"],
                  wall_replay["histories"][key]["T_form_GeV"], "wall formation replay")


def verify_kinetics(evidence, fresh):
    kinetics = evidence["kinetics"]
    names = [f"{history}_{initial}_Phi1" for history in ("coherent", "fragmented")
             for initial in ("empty", "equilibrium")]
    phase = kinetics["canonical_sin_delta"]
    for name in names:
        close(kinetics[name]["sin_delta"], phase, "shared solver phase")
    # The archived spread was evaluated at unit phase. A common linear phase
    # rescaling preserves the spread up to the integrator's rounding error.
    etas = [kinetics[name]["Radau"]["eta_B"] for name in names]
    spread = 2 * (max(etas) - min(etas)) / (max(etas) + min(etas))
    close(kinetics["four_way_relative_spread"], spread, "four-history spread", rel=0, absolute=1e-12)
    if fresh:
        close(kinetics["four_way_relative_spread"], fresh["four_way_relative_spread"],
              "four-history fresh unit-phase spread", rel=0, absolute=1e-11)


def verify_horizon(packet, ledger, transport):
    expected = DESIGN["horizon_transport"]
    lines = transport.splitlines()
    require(lines[0].startswith(b"R3_ADMITTED ") and lines[-1].startswith(b"R3_LEDGER "),
            "Horizon transport framing")
    start, end = (parse(line.split(b" ", 1)[1]) for line in (lines[0], lines[-1]))
    for key in ("runId", "commit", "runner_exp_ref"):
        require(start[key] == end[key] == ledger[key] == expected[key], f"Horizon Spark identity {key}")
    require(ledger["expId"] == expected["expId"], "Horizon Spark experiment identity")
    chunks = []
    for index, line in enumerate(lines[1:-1]):
        marker, ordinal, chunk = line.split(b" ", 2)
        require(marker == b"R3_DATA" and ordinal == str(index).encode(), "Horizon chunk order")
        chunks.append(chunk)
    raw = zlib.decompress(b64decode(b"".join(chunks), validate=True))
    require(len(chunks) == ledger["chunks"] == end["chunks"]
            and len(raw) == ledger["bytes"] == end["bytes"]
            and digest(raw) == ledger["sha256"] == end["sha256"]
            and digest(transport) == ledger["transport_sha256"], "Horizon chunk ledger")
    require(canonical(parse(raw)) == canonical(packet), "Horizon transport payload")
    block = packet["h2"]["four"]["fixed"][0]["blocks"][2]
    matrix = [[Fraction(entry) for entry in row] for row in block["exact"]]
    a, b = matrix[0]
    c, d = matrix[1]
    det = a*d - b*c
    scaled_det = float(det) * math.prod(scale**2 for scale in block["scale"])
    require(math.isclose(scaled_det, 1/72, rel_tol=1e-14) and packet["h2"]["four"]["klt_det_n1_J3"] == [1,72],
            "Horizon KLT determinant")


def validate(sources, transport, *, fresh=None, card=None):
    finite_tree(sources)
    if fresh is not None:
        finite_tree(fresh, no_null=True)
    if card is not None:
        finite_tree(card, no_null=True)
    require(set(sources) == set(DESIGN["sources"]), "source coverage")

    evidence = sources["desert"]
    old = sources["desert_card"]
    p = evidence["parameters"]
    for key in ("y_u_Phi", "y_nu_Phi", "y_mix", "r_QD"):
        require(old["canonical_parameters"][key] == p[key], f"card/evidence {key}")
        if card is not None:
            require(card["canonical_parameters"][key] == p[key], f"unified card/evidence {key}")

    verify_horizon(sources["horizon"], sources["horizon_ledger"], transport)
    horizon = old["cross_pillar_continuity"]["horizon_page_5pt_pillar"]
    for label, pr in (("primary", "96"), ("cross_family_audit", "98")):
        require(horizon[label + "_commit"] == DESIGN["prs"][pr][:8], "Horizon card commit")
        if card is not None:
            require(card["provenance"][pr]["commit"] == DESIGN["prs"][pr], "unified Horizon commit")
    require(horizon["primary_spark_run_id"] == DESIGN["horizon_transport"]["runId"]
            and horizon["primary_spark_payload_sha256"] == sources["horizon_ledger"]["sha256"]
            and horizon["cross_family_audit_spark_run_id"] == sources["horizon_audit_ledger"]["run"],
            "Horizon card/ledger metadata")
    verify_rank(evidence, fresh["rank"] if fresh is not None else None)
    verify_reheat(evidence, fresh["reheat"] if fresh is not None else None)
    verify_kinetics(evidence, fresh["kinetics"] if fresh is not None else None)
    for key, item in DESIGN["sources"].items():
        require(digest(canonical(sources[key])) == item["semantic_sha256"], f"pinned content: {key}")
    require(digest(transport) == DESIGN["horizon_transport"]["transport_sha256"], "pinned Horizon transport")


def evaluate(sources, transport, **kwargs):
    try:
        validate(sources, transport, **kwargs)
    except (KeyError, IndexError, TypeError, AttributeError, ValueError, OverflowError,
            ZeroDivisionError, zlib.error) as exc:
        return {"verdict": REJECT, "reason": str(exc)}
    return {"verdict": PASS}


def hygiene(root):
    forbidden = [bytes(codes) for codes in DESIGN["forbidden_byte_sequences"]]
    for path in sorted(root.rglob("*")):
        if path.is_file():
            raw = path.read_bytes().lower()
            require(not any(token in raw for token in forbidden), f"forbidden content in {path.name}")
