"""Round trip of the Spark transport: spark_sweep.emit/serialize -> log -> harvest.decode_transport, plus fail-closed cases."""
from __future__ import annotations

import contextlib
import importlib.util
import io
import json
import sys
from pathlib import Path

import pytest

LANE = Path(__file__).resolve().parents[1]


def _load(name: str):
    spec = importlib.util.spec_from_file_location(f"w49_test_{name}", LANE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


SWEEP = _load("spark_sweep")
HARVEST = _load("harvest")


def _payloads() -> dict:
    return {name: SWEEP.serialize({"mechanism": name.split("_")[0], "values": [i * 0.5 for i in range(400 * (k + 1))]})
            for k, name in enumerate(HARVEST.FILES)}


def _log(payloads: dict, **ledger_overrides) -> bytes:
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        SWEEP.report({"phase": "export", "step": 0, "of": 5, "unit": "files"})
        hashes = {name: SWEEP.emit(name, raw) for name, raw in payloads.items()}
    ledger = {"host": "spark-0808", "arch": "aarch64", "paid_usd": 0.0, "peak_rss_mb": 1500.0, "threads": 4,
              "max_workers": 3, "summary_complete": True, "errors": [], "mode": "full", "file_sha256": hashes,
              "run": "run-x", "commit": "abc"}
    ledger.update(ledger_overrides)
    text = buf.getvalue() + "LEDGER " + json.dumps(ledger, sort_keys=True) + "\n" + "SUMMARY complete\n"
    return text.encode("utf-8")


def test_round_trip_is_byte_exact():
    payloads = _payloads()
    raw = _log(payloads)
    got, ledger_bytes = HARVEST.decode_transport(raw, run_id="run-x", commit="abc")
    assert got == payloads
    ledger = json.loads(ledger_bytes)
    assert ledger["harvest"]["raw_log_bytes"] == len(raw)
    assert all(n >= 1 for n in ledger["harvest"]["chunk_counts"].values())
    assert max(ledger["harvest"]["chunk_counts"].values()) > 1      # multi-chunk payloads are exercised


def test_lines_with_surrounding_whitespace_still_parse():
    payloads = _payloads()
    raw = b"\n".join(b"  " + ln + b" \r" for ln in _log(payloads).splitlines())
    got, _ = HARVEST.decode_transport(raw)
    assert got == payloads


@pytest.mark.parametrize("override", [{"host": HARVEST.GATE["integrity"]["forbidden_hosts"][0]}, {"arch": "x86_64"}, {"paid_usd": 1.0},
                                      {"threads": 8}, {"max_workers": 4}, {"peak_rss_mb": 3000.0},
                                      {"summary_complete": False}, {"errors": ["w3:exchange:gf"]}, {"mode": "smoke"},
                                      {"run": "other"}, {"commit": "def"}])
def test_ledger_violations_fail_closed(override):
    with pytest.raises(HARVEST.HarvestError):
        HARVEST.decode_transport(_log(_payloads(), **override), run_id="run-x", commit="abc")


def test_missing_summary_or_chunk_or_tamper_fails_closed():
    payloads = _payloads()
    raw = _log(payloads)
    lines = raw.decode().splitlines()
    no_summary = "\n".join(ln for ln in lines if not ln.startswith("SUMMARY")).encode()
    with pytest.raises(HARVEST.HarvestError):
        HARVEST.decode_transport(no_summary)
    first_data = next(i for i, ln in enumerate(lines) if ln.startswith("DATA "))
    dropped = "\n".join(lines[:first_data] + lines[first_data + 1:]).encode()
    with pytest.raises(HARVEST.HarvestError):
        HARVEST.decode_transport(dropped)
    name = HARVEST.FILES[0]
    other = dict(payloads)
    other[name] = SWEEP.serialize({"mechanism": "tampered"})
    tampered_log = _log(other).decode().splitlines()
    good_hash = next(ln for ln in lines if ln.startswith(f"HASH {name} "))
    swapped = [good_hash if ln.startswith(f"HASH {name} ") else ln for ln in tampered_log]
    with pytest.raises(HARVEST.HarvestError):
        HARVEST.decode_transport("\n".join(swapped).encode())


def test_banned_token_in_payload_fails_closed():
    payloads = _payloads()
    payloads[HARVEST.FILES[1]] = SWEEP.serialize({"note": bytes([79, 114, 88]).decode("ascii")})
    with pytest.raises(HARVEST.HarvestError):
        HARVEST.decode_transport(_log(payloads))


def test_admission_rejects_thread_caps_and_forbidden_hosts(monkeypatch):
    for var in SWEEP.THREAD_VARS:
        monkeypatch.setenv(var, "4")
    monkeypatch.setenv(SWEEP.THREAD_VARS[0], "8")
    with contextlib.redirect_stdout(io.StringIO()), pytest.raises(RuntimeError):
        SWEEP.admission(local=True)
    monkeypatch.setenv(SWEEP.THREAD_VARS[0], "4")
    monkeypatch.setattr(SWEEP.platform, "node", lambda: SWEEP.FORBIDDEN_HOSTS[-1] + ".local")
    with contextlib.redirect_stdout(io.StringIO()), pytest.raises(RuntimeError):
        SWEEP.admission(local=True)
    monkeypatch.setattr(SWEEP.platform, "node", lambda: "some-laptop")
    with contextlib.redirect_stdout(io.StringIO()), pytest.raises(RuntimeError):
        SWEEP.admission(local=False)                     # wrong host for a real run
