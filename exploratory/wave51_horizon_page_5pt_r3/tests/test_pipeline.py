"""Transport, scheduling and custody constants of the R3 Spark pipeline (no Spark access needed)."""
import gzip
import json
from pathlib import Path
import sys
import uuid

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(LANE))

import pytest  # noqa: E402

import harvest  # noqa: E402
import reproduce  # noqa: E402
import spark_runner  # noqa: E402
from verdict import digest, verify_transport  # noqa: E402

EVENT = "::" + "".join(map(chr, (111, 114, 120))) + ":: "


def fake_meta():
    return {"host": "spark-0808", "arch": "aarch64", "mem_available_KiB": 100_000_000,
            "runId": str(uuid.UUID(int=1)), "runner_exp_ref": "w51-horizon-5pt-r3-spark-sweep",
            "commit": "0" * 40, "workers": spark_runner.WORKERS, "paid_usd": 0,
            "openblas_num_threads": 2, "omp_num_threads": 2}


def transport_case():
    payload = (json.dumps({"h1": {"x": list(range(4000))}}, sort_keys=True, indent=2) + "\n").encode()
    meta = fake_meta()
    admitted = spark_runner.admitted_line(meta)
    meta.update({"rss_peak_KiB": 300_000, "worker_processes_peak": 3, "wall_s": 12.5,
                 "stage_wall_s": {"horizon": 1.0}})
    lines = spark_runner.export_lines(payload, meta)
    raw = "\n".join([EVENT + "{}", admitted, "worker text", *lines, EVENT + "{}"]).encode() + b"\n"
    return payload, raw


def test_transport_round_trip_passes_frozen_reducer():
    payload, raw = transport_case()
    transport, decoded, ledger = harvest.decode(raw)
    assert decoded == payload and ledger["chunks"] > 1
    ledger.update({"expId": str(uuid.UUID(int=2)), "transport_sha256": digest(transport),
                   "archive_gzip_bytes": 50_000})
    verify_transport(decoded, ledger, transport)


def test_transport_tamper_is_rejected():
    payload, raw = transport_case()
    transport, decoded, ledger = harvest.decode(raw)
    ledger.update({"expId": str(uuid.UUID(int=2)), "transport_sha256": digest(transport),
                   "archive_gzip_bytes": 50_000})
    with pytest.raises(ValueError):
        verify_transport(decoded + b" ", ledger, transport)
    with pytest.raises(ValueError):
        verify_transport(decoded, dict(ledger, workers=4), transport)


def test_scheduler_never_exceeds_three_worker_processes():
    assert spark_runner.WORKERS == 3
    assert set(spark_runner.STAGES) == {"horizon", "klt_four", "klt_five", "regge", "h3"}
    assert all(1 <= slots <= spark_runner.WORKERS for slots in spark_runner.STAGES.values())
    # The h3 stage starts one helper interpreter, so it reserves two slots.
    assert spark_runner.STAGES["h3"] == 2
    assert spark_runner.LIMIT_KIB * 1024 < 2_500_000_000


def test_transport_gzip_is_clean_and_lossless():
    _, raw = transport_case()
    transport, _, _ = harvest.decode(raw)
    packed = harvest.clean_gzip(transport)
    assert gzip.decompress(packed) == transport
    assert not any(t in packed.lower() for t in reproduce.BANNED)


def test_snapshot_dependencies_exist_outside_the_lane():
    repo = LANE.parents[1]
    for name in reproduce.DEPENDENCIES:
        assert (repo / name).is_file(), name
        assert not name.startswith(reproduce.LANE)
