import json
from types import SimpleNamespace

import pytest

import spark_memory_guard as guard


ARGS = ["--estimated-peak-rss-mib", "1024", "--threads", "2", "--", "python3", "job.py"]


@pytest.fixture
def fake_spark(monkeypatch):
    monkeypatch.setattr(guard.socket, "gethostname", lambda: "spark-0808")
    monkeypatch.setattr(guard.platform, "system", lambda: "Linux")
    monkeypatch.setattr(guard.platform, "machine", lambda: "aarch64")
    monkeypatch.setattr(guard.os, "getloadavg", lambda: (2.5, 1.0, 0.9))

    def set_available(kib):
        monkeypatch.setattr(guard.Path, "read_text", lambda _: f"MemAvailable: {kib} kB\n")

    return set_available


def test_one_kib_under_threshold_backs_off(fake_spark, monkeypatch, capsys):
    fake_spark(2 * 1024**2 - 1)
    monkeypatch.setattr(guard.subprocess, "run", lambda *_a, **_kw: pytest.fail("Started workload"))
    assert guard.main(ARGS) == 75
    record = json.loads(capsys.readouterr().out)
    assert record["status"] == "MEMORY_BACKOFF"
    assert record["available_kib"] + 1 == record["required_kib"]


@pytest.mark.parametrize("max_load", [None, "2.5"])
def test_exact_threshold_launches_and_records_peak(fake_spark, monkeypatch, capsys, max_load):
    fake_spark(2 * 1024**2)

    def run(command, *, env, check):
        assert command == ["python3", "job.py"]
        assert all(env[var] == "2" for var in guard.THREAD_VARIABLES)
        assert check is False
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(guard.subprocess, "run", run)
    monkeypatch.setattr(guard.resource, "getrusage", lambda _: SimpleNamespace(ru_maxrss=12345))
    cap_args = [] if max_load is None else ["--max-load", max_load]
    assert guard.main([*cap_args, *ARGS]) == 0
    formats = [json.loads(line) for line in capsys.readouterr().out.splitlines()]
    assert formats[0]["status"] == "START"
    assert formats[0]["one_minute_load"] == 2.5
    assert formats[0]["max_load_1m"] == (None if max_load is None else 2.5)
    assert formats[1]["peak_child_rss_kib"] == 12345


def test_wrong_host_blocks_without_starting(fake_spark, monkeypatch, capsys):
    monkeypatch.setattr(guard.socket, "gethostname", lambda: "spark-5da5")
    monkeypatch.setattr(guard.subprocess, "run", lambda *_a, **_kw: pytest.fail("Started workload"))
    assert guard.main(ARGS) == 2
    assert json.loads(capsys.readouterr().out)["status"] == "HOST_MISMATCH"


def test_above_configured_load_backs_off_even_with_available_memory(fake_spark, monkeypatch, capsys):
    fake_spark(10 * 1024**2)
    monkeypatch.setattr(guard.subprocess, "run", lambda *_a, **_kw: pytest.fail("Started workload"))
    assert guard.main(["--max-load", "2.49", *ARGS]) == 75
    output = json.loads(capsys.readouterr().out)
    assert output["status"] == "LOAD_BACKOFF"
    assert output["one_minute_load"] > output["max_load_1m"]


@pytest.mark.parametrize("limit", ["0", "-1", "nan", "inf"])
def test_invalid_load_limit_rejected(limit):
    with pytest.raises(SystemExit) as error:
        guard.main([f"--max-load={limit}", *ARGS])
    assert error.value.code == 2


@pytest.mark.parametrize("text", ["MemFree: 14 kB", "MemAvailable: 14 MB", "MemAvailable: -1 kB",
                                  "MemAvailable: 14 kB\nMemAvailable: 20 kB"])
def test_ambiguous_or_invalid_meminfo_rejected(text):
    with pytest.raises(ValueError):
        guard.available_kib(text)


def test_thread_cap_rejects_excess_threads():
    with pytest.raises(SystemExit) as error:
        guard.main([*ARGS[:3], "17", *ARGS[4:]])
    assert error.value.code == 2
