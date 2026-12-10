"""Freeze adversarial controls with an explicitly synthetic evidence packet."""
import base64
from copy import deepcopy
import json
import math
from pathlib import Path
import subprocess
import sys
import zlib

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verdict import DESIGN, INVALID, VERIFIED, digest, evaluate

CARD = "artifacts/wave50-unified-desert-cosmo-z2fix-2026-12-09/results/toe_parameter_card.json"
LAMBDA = 3.9890272957338536e16
PRIOR = 4.012193641e16


@pytest.fixture(scope="module")
def card():
    bundled = Path(__file__).resolve().parents[1] / "inputs" / "toe_parameter_card.json"
    if bundled.is_file():
        return bundled.read_bytes()
    return subprocess.check_output(["git", "show", DESIGN["baseline"] + ":" + CARD])


def packet():
    areas = DESIGN["areas"]
    return {
        "horizon": {
            "dense": [{"A": a, "compared": 12, "skipped": 0, "errors": [1e-15]*12,
                       "matrix_dims": [16]*12, "max_error": 1e-15} for a in areas[:2]],
            "counting": [{"W": w, "c_log": -1.5, "rows": [
                {"A": a, "actual": a, "uv_edge": 10., "staircase_abs": .1} for a in areas
            ]} for w in (292, 411)],
            "rotation": [{"A": a, "native_comm_defect": 1e-15, "native_intertwiner_defect": 0.,
                          "root_comm_defect": 0., "intertwiner_defect": 0., "casimir_defect": 0.}
                         for a in areas],
            "page": [{"W": w, "full": [0,.2,.3,.4,.5,.4,.3,.2,0],
                      "control": [0,.1,.2,.3,.4,.3,.2,.1,0],
                      "norm_error": 1e-14, "hamiltonian_delta": .1} for w in (292, 411)],
            "cavity": {"gsl": .2, "ssa": .03, "relative_entropy": .2, "kms_error": 1e-14},
        },
        "scattering": {
            "tree_soft": [1e-14]*24, "collinear": [1e-13]*24, "double_soft": [1e-8]*4,
            "contour": [1e-15]*5, "elastic": [{"n": n, "active": [.1]*(2*n-1)} for n in range(1,6)],
            "coupled": [{"n": n, "minima": [.1, .2]} for n in range(1,4)],
            "contacts": {"photon": DESIGN["contact_targets"][0], "fermion": DESIGN["contact_targets"][1],
                         "box_scope": "eikonal", "completion": "global", "ward_error": 1e-14,
                         "soft_residuals": [1e-13]*12},
            "regge": {"method": "physical_five_point", "rows": [
                {"t": [t, 2*t], "alpha": p, "local_slopes": [p]*3} for t,p in
                ((-.3,1.85),(-.05,1.95),(-.005,1.995),(-.0005,1.9995))
            ]},
        },
        "scale": {"M_SMG": 3.29e15, "W": 411, "g_uv": 186, "canonical": LAMBDA, "prior": PRIOR,
                  "shift_relative": (PRIOR-LAMBDA)/LAMBDA, "alpha": 1000.5, "high_alpha_ceiling": 1.049e16,
                  "A_min": {str(w): 4*math.pi*8*math.pi*(2.43536e18/LAMBDA)**2*w/411 for w in (292,411)}},
    }


def encode(data):
    payload = json.dumps(data, allow_nan=False, sort_keys=True).encode()
    admission = {"host": "spark-0808", "arch": "aarch64", "mem_available_KiB": 8*1024**2,
                 "workers": 1, "paid_usd": 0, "openblas_num_threads": 2, "omp_num_threads": 2,
                 "runId": "aaaaaaaa-aaaa-aaaa-aaaa-aaaaaaaaaaaa", "commit": "a"*40,
                 "runner_exp_ref": "synthetic"}
    completion = dict(admission, rss_peak_KiB=1000, wall_s=1., chunks=1, bytes=len(payload), sha256=digest(payload))
    transport = b"\n".join((b"R2_ADMITTED " + json.dumps(admission).encode(),
                            b"R2_DATA 0 " + base64.b64encode(zlib.compress(payload)),
                            b"R2_LEDGER " + json.dumps(completion).encode())) + b"\n"
    ledger = dict(completion, transport_sha256=digest(transport), archive_gzip_bytes=70_000,
                  expId="bbbbbbbb-bbbb-bbbb-bbbb-bbbbbbbbbbbb")
    return payload, ledger, transport


def test_complete_synthetic_fixture(card):
    assert evaluate(*encode(packet()), card)["verdict"] == VERIFIED


@pytest.mark.parametrize(("path", "value", "expected"), [
    (("scattering","contour",2), 1e20, "contour"),
    (("scale","M_SMG"), None, INVALID),
    (("scattering","collinear",0), -1e-15, INVALID),
    (("horizon","dense",0,"skipped"), 1, INVALID),
    (("horizon","dense",1,"errors"), [0.0]*12, INVALID),
    (("horizon","dense",1,"max_error"), 0.0, INVALID),
    (("horizon","dense",1,"compared"), 0, INVALID),
    (("scattering","regge","rows",0,"alpha"), 1.95, INVALID),
    (("scattering","regge","rows",0,"alpha"), 1.99955, INVALID),
    (("scattering","regge","rows",3,"alpha"), 2.0, INVALID),
    (("scattering","regge","method"), "product_proxy", INVALID),
    (("scattering","contacts","photon"), None, INVALID),
    (("scattering","contacts","fermion"), 0.0, INVALID),
    (("scattering","contacts","photon"), .09266, INVALID),
    (("scattering","contacts","box_scope"), "contact", INVALID),
    (("horizon","page",0,"full",8), .3, INVALID),
    (("horizon","counting",1,"rows",0,"actual"), 2**20, INVALID),
    (("scale","canonical"), 4.012193641e16, INVALID),
    (("scale","high_alpha_ceiling"), None, INVALID),
])
def test_adversarial_reencoded_evidence(card, path, value, expected):
    data = packet()
    at = data
    for key in path[:-1]:
        at = at[key]
    if value is None:
        del at[path[-1]]
    else:
        at[path[-1]] = value
    result = evaluate(*encode(data), card)
    if expected == INVALID:
        assert result["verdict"] == INVALID
    else:
        assert result["verdict"] != VERIFIED and result["flags"][expected] is False


@pytest.mark.parametrize("mutation", ["payload", "transport", "sha256", "transport_sha256", "card", "skip_chunk"])
def test_unverified_checksums_fail_closed(card, mutation):
    payload, ledger, transport = encode(packet())
    if mutation == "payload":
        payload += b" "
    elif mutation == "transport":
        transport += b" "
    elif mutation in ("sha256", "transport_sha256"):
        del ledger[mutation]
    elif mutation == "skip_chunk":
        transport = b"\n".join(line for line in transport.splitlines() if not line.startswith(b"R2_DATA"))
        ledger["transport_sha256"] = digest(transport)
    else:
        card += b" "
    assert evaluate(payload, ledger, transport, card)["verdict"] == INVALID


def test_missing_physical_result_stays_partial(card):
    data = deepcopy(packet())
    data["scattering"]["regge"] = {"method": "unresolved", "rows": []}
    decision = evaluate(*encode(data), card)
    assert decision["verdict"] != VERIFIED
    assert not decision["flags"]["regge"]
