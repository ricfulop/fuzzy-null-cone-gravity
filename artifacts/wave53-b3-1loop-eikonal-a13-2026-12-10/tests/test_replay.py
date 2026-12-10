"""Replay controls for transport, finite-model diagnostics, and evidence scope."""
import base64
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cuts import leading_cut, NCH
from disk import secants
from harvest import decode
from reproduce import BAN, safe_relative
from summarize import build, load
from verdict import PARTIAL


def packet(value):
    plain = json.dumps(value).encode()
    packed = gzip.compress(plain, mtime=0)
    hash_plain = sha256(plain).hexdigest()
    hash_packed = sha256(packed).hexdigest()
    header = f"PAYLOAD example 1 {hash_plain} {hash_packed}\n"
    chunk = f"CHUNK example 0 {hash_packed} {base64.b64encode(packed).decode()}\n"
    completion = "COMPLETE " + json.dumps({"digests":{"example":hash_plain}}) + "\n"
    return [header.encode(),chunk.encode(),completion.encode()]


def test_transport_round_trip():
    out, receipts, final = decode(b"".join(packet({"number":19})))
    assert json.loads(out["example"]) == {"number":19}
    assert receipts["example"]["chunks"] == 1
    assert receipts["example"]["sha256"] == final["digests"]["example"]


@pytest.mark.parametrize("damage", ["missing_chunk","duplicate_chunk","changed_chunk","missing_completion"])
def test_transport_detects_damage(damage):
    header,chunk,complete = packet({"number":19})
    broken = {"missing_chunk":header+complete, "duplicate_chunk":header+chunk+chunk+complete,
              "changed_chunk":header+chunk[:30]+b"00"+chunk[32:]+complete,
              "missing_completion":header+chunk}
    with pytest.raises(ValueError):
        decode(broken[damage])


def test_projected_inelastic_from_retained_block():
    tree = np.zeros((1,NCH+3),dtype=complex)
    tree[0,NCH:] = [2+4j,3,5]
    gram, projected, error = leading_cut(tree)
    np.testing.assert_equal(projected,[[13.,29.,34.]])
    np.testing.assert_equal(np.diagonal(gram,axis1=1,axis2=2),projected)
    assert error == 0


@pytest.mark.parametrize("value,allowed", [("file",True),("a/b",True),("../x",False),("/x",False)])
def test_safe_relative(value,allowed):
    assert safe_relative(Path(value)) is allowed


def test_reference_model_scope():
    _, verdict = build()
    evidence = verdict["evidence"]
    assert evidence["loop"]["anchor_count"] == 220
    assert evidence["loop"]["nodes"] == [1344,5088]
    assert evidence["loop"]["resolved_anchors"] == 212
    assert verdict["verdict"] == PARTIAL
    assert not evidence["certified_tree_order_optical_obstruction"]


def test_reduced_all_52_inherited_witnesses():
    summary,_ = build()
    variants = summary["cuts"]["conventions"]
    assert variants["inherited_w50"]["negative_delays"] == 52
    assert variants["symmetric_prefactor"]["remaining_of_w50_witnesses"] == 12
    assert variants["optical_gram_control"]["positive_log_norms"] == 0


def test_ir_stencil_pole_excluded():
    summary,_ = build()
    assert summary["shapiro"]["stencil_exclusions"] == [
        {"alpha":1e-4,"mu_squared":1e-4,"excluded_pole":True}
    ]


def test_disk_rejects_repeated_energy():
    with pytest.raises(ValueError,match="distinct"):
        secants([{"energy":64},{"energy":64}])


def test_raw_run_data_parses_and_replays():
    assert load("summary") == build()[0]
    assert BAN not in Path(__file__).read_bytes().lower()


def test_fast_regge_kernel_matches_registered_recurrence():
    from phase_source import w46_amp as uv

    x = np.array([.75,1.0000104,2.7,21.51,200.112,999.977,4000.5,9999.123])
    epsilon = np.minimum(np.abs(x-np.round(x))*.05,1e-4)
    reference = []
    for x_i, eps in zip(x,epsilon):
        series = uv.small_eps_coeffs(float(x_i))
        acc = np.polynomial.polynomial.polyval(eps,np.array(series))
        exponent = acc*eps
        ratio = 1+exponent/2 if abs(exponent)<1e-12 else np.expm1(exponent)/exponent
        reference.append(acc*ratio/(x_i*(x_i-eps)))
    np.testing.assert_allclose(uv.vm1_over_xyz(x,epsilon,x-epsilon),reference,rtol=1e-12,atol=1e-20)
